"""Secondary composition and geometry analyses. Never alter gate thresholds."""

from keys import *
import h5py
import statsmodels.api as sm

out = R / "01_spatial_protein_gate1"
with h5py.File(A / "orion.mat") as f:
    d = {
        "".join(map(chr, f[k][:].ravel())): f[v]
        for k, v in zip(f["#refs#/jm"][:, 0], f["#refs#/h"][:, 0])
    }
    t = table(K / "orion_clinical.tsv")
    assert t.slideName.tolist() == [
        "".join(map(chr, f[q][:].ravel())) for q in d["slideName"][:].ravel()
    ]
    for k in [
        "GroupCount",
        "mean_Pan_CKp",
        "mean_SMAp",
        "mean_CD68p",
        "mean_CD163p",
        "mean_CD8ap",
        "mean_CD31p",
        "mean_CD45p",
    ]:
        t[k] = d[k][:].ravel()
    assert (t.GroupCount == 50000).all()
    for k in ["CD68", "CD163"]:
        t["co_" + k] = np.cbrt(t.mean_Pan_CKp * t.mean_SMAp * t["mean_" + k + "p"])
    t["OS_disagreement"] = (1 - t.OSCensor) != t.Death
    t["PFS_vs_recurrence"] = (1 - t.PFSCensor) != t.Recurrence
    save(t, out / "Orion_author40.tsv")
results = []
qc = []
for tag in ["CODEX", "IMC", "Orion", "Strip"]:
    a = table(out / (tag + "_nests.tsv"))
    a = a[a.groupby("slide").coverage.transform("size") > 1].copy()
    a["log_boundary"] = np.log(a.boundary_um)
    a["area_balance"] = np.log(a.area_in / a.area_out)
    a["density"] = np.log(a.cells / (a.area_in + a.area_out))
    sel = ["CAF", "TAM", "CD8", "epi", "log_boundary", "area_balance", "density"]
    for var in ["coverage", "excess", "run_max_um", "gap_max_um", "adjacency"]:
        controls = sel + (["null_mean"] if var == "excess" else [])
        cols = [var] + controls + ["log_entry"]
        b = a[cols] - a.groupby("slide")[cols].transform("mean")
        b[var] /= 100 if var.endswith("_um") else 0.1
        model = sm.OLS(b.log_entry, b[[var] + controls]).fit(
            cov_type="cluster",
            cov_kwds=dict(groups=a.patient, use_correction=True),
            use_t=True,
        )
        results.append(
            [
                tag,
                var,
                "100 um" if var.endswith("_um") else "10 pp",
                a.patient.nunique(),
                len(a),
                model.params[var],
                *model.conf_int().loc[var],
                model.pvalues[var],
            ]
        )
    reg = table(out / (tag + "_regions.tsv"))
    qc.append(
        dict(
            platform=tag,
            cells=reg.n_cells.sum(),
            raw_F=reg.n_f_raw.sum(),
            perivascular=reg.n_perivascular.sum(),
            dense=reg.n_dense.sum(),
            retained_F=reg.n_f.sum(),
            myeloid=reg.n_m.sum(),
            T=reg.n_t.sum(),
            epi=reg.n_epi.sum(),
            vascular=reg.n_v.sum(),
            paired_nests=len(a),
            median_coverage=a.coverage.median(),
            median_excess=a.excess.median(),
            median_run=a.run_max_um.median(),
            median_gap=a.gap_max_um.median(),
            median_adj=a.adjacency.median(),
            no_pair=(1 - a.MF_pairs_possible).sum(),
        )
    )
s = pd.DataFrame(
    results, columns="platform exposure unit patients nests beta lo hi p".split()
)
s["q"] = s.groupby("platform").p.transform(qval)
save(s, out / "geometry_sensitivity.tsv")
save(pd.DataFrame(qc), out / "filter_qc.tsv")
ref = table(out / "followup.tsv")
a = table(out / "IMC_patients.tsv")
for row in ref.loc[ref.measure == "OR"].itertuples():
    cols = row.model.split("+")
    d = a.dropna(subset=[row.endpoint] + cols)
    fit = sm.Logit(d[row.endpoint], sm.add_constant(z(d[cols]))).fit(disp=0)
    np.testing.assert_allclose(np.exp(fit.params[cols[0]]), row.effect, rtol=1e-5)
print("All IMC regression coefficients independently reproduced.")
