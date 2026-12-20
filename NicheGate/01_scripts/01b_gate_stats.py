from keys import *
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.special import expit

out = R / "01_spatial_protein_gate1"


def cluster(y, X, groups):
    fit = sm.OLS(y, X).fit(
        cov_type="cluster",
        cov_kwds={"groups": groups, "use_correction": True},
        use_t=True,
    )
    return fit.params[0], *fit.conf_int()[0], fit.pvalues[0]


def conditional(d):
    # binomial FE with area offset, no pseudocounts. Only strata with both outcomes identify slope.
    a = d.loc[(d.cd8_in + d.cd8_out) > 0].copy()
    g = a.groupby("slide")
    a = a.loc[
        g.cd8_in.transform("sum").gt(0)
        & g.cd8_out.transform("sum").gt(0)
        & g.slide.transform("size").gt(1)
    ]
    if a.patient.nunique() < 2:
        return {}
    X = np.c_[
        a.coverage * 10,
        a[["CAF", "TAM", "CD8", "epi"]],
        pd.get_dummies(a.slide).to_numpy(float),
    ]
    model = sm.GLM(
        a[["cd8_in", "cd8_out"]].values,
        X,
        family=sm.families.Binomial(),
        offset=np.log(a.area_in / a.area_out).values,
    )
    f = model.fit(
        cov_type="cluster", cov_kwds={"groups": a.patient.to_numpy()}, use_t=True
    )
    return dict(
        count_patients=a.patient.nunique(),
        count_nests=len(a),
        count_slope=f.params[0],
        count_lo=f.conf_int()[0, 0],
        count_hi=f.conf_int()[0, 1],
        count_p=f.pvalues[0],
    )


def run(tag):
    d = table(out / (tag + "_nests.tsv"), dtype={"patient": str, "slide": str})
    null = np.load(out / (tag + "_perm.npy"))
    reg = table(out / (tag + "_regions.tsv"), dtype={"patient": str, "slide": str})
    g = reg.groupby("patient").sum(numeric_only=True)
    for key, c in [("CAF", "n_f"), ("TAM", "n_m"), ("CD8", "n_t"), ("epi", "n_epi")]:
        g[key] = g[c] / g.n_cells
    g["MST"] = (g.CAF * g.TAM * g.epi) ** (1 / 3)
    pt = g[
        ["n_cells", "n_epi", "n_f", "n_m", "n_t", "CAF", "TAM", "CD8", "epi", "MST"]
    ].copy()
    for var in ["coverage", "adjacency", "gap_max_um", "run_max_um", "excess"]:
        pt[var] = (d[var] * d.boundary_um).groupby(d.patient).sum() / d.groupby(
            "patient"
        ).boundary_um.sum()
    pt["n_nests"] = d.groupby("patient").size()
    h = d.groupby("patient").sum(numeric_only=True)
    pt["entry"] = np.log(
        (h.cd8_in + 0.5) * h.area_out / ((h.cd8_out + 0.5) * h.area_in)
    )
    pt = pt.reset_index()
    plat = tag.split("_")[0]
    if plat == "IMC":
        a = pd.read_csv(A / "imc.csv").rename(columns={"alt_identifier": "patient"})
        a["recur"] = a.Reccurrance.map({"recur": 1, "no recur": 0})
        a["under5"] = a["5YearSurvival"].map({"<5": 1, ">5": 0})
        pt = pt.merge(
            a[
                [
                    "patient",
                    "recur",
                    "under5",
                    "Reccurrance",
                    "DaysSurvival",
                    "MSI_any",
                    "DxAge",
                    "Gender",
                    "Treatment",
                ]
            ],
            how="left",
            validate="1:1",
        )
    if plat == "CODEX":
        a = pd.read_excel(A / "codex.xlsx")
        a = a[a.Patient.notna()].copy()
        a["patient"] = a.Patient.astype(int).astype(str)
        pt = pt.merge(
            a[
                [
                    "patient",
                    "OS",
                    "OS_Censor",
                    "DFS",
                    "DFS_Censor",
                    "Group",
                    "Age",
                    "Sex",
                ]
            ],
            validate="1:1",
        )
    if plat == "Orion":
        pt = pt.merge(table(K / "orion_clinical.tsv"), validate="1:1")
    save(pt, out / (tag + "_patients.tsv"))
    good = d.groupby("slide").coverage.transform("size") >= 2
    a = d.loc[good].reset_index(drop=True)
    g = a.groupby("slide")
    ctr = lambda x: x - x.groupby(a.slide).transform("mean")
    X = ctr(a[["coverage", "CAF", "TAM", "CD8", "epi", "log_entry", "MST"]])
    y = X.log_entry.values
    cov = X[["CAF", "TAM", "CD8", "epi"]].values
    u = a.patient.to_numpy()
    pairs = []
    for slide, h in g:
        lo = h.coverage.min()
        hi = h.coverage.max()
        if hi > lo:
            pairs.append(
                [
                    h.patient.iloc[0],
                    slide,
                    lo,
                    hi,
                    h.loc[h.coverage == hi, "log_entry"].mean()
                    - h.loc[h.coverage == lo, "log_entry"].mean(),
                ]
            )
    b = pd.DataFrame(pairs, columns=["patient", "slide", "low", "high", "delta"])
    save(b, out / (tag + "_paired.tsv"))
    pp = b.groupby("patient").delta.mean()
    result = dict(
        platform=tag,
        patients=reg.patient.nunique(),
        regions=len(reg),
        cells=reg.n_cells.sum(),
        eligible=d.patient.nunique(),
        nests=len(d),
        paired_FE_patients=a.patient.nunique(),
        paired_slides=a.slide.nunique(),
        paired_nests=len(a),
        informative_patients=len(pp),
        paired_delta=pp.median(),
        paired_p=stats.wilcoxon(pp).pvalue if len(pp) > 1 else np.nan,
        zero_counts=((a.cd8_in + a.cd8_out) == 0).mean(),
    )
    beta = cluster(y, np.c_[X.coverage * 10, cov], u)
    result.update(dict(zip(["beta", "lo", "hi", "p"], beta)))
    result["unadjusted_beta"] = cluster(y, (X.coverage * 10).values[:, None], u)[0]
    result["MST_beta"] = cluster(y, np.c_[X.MST * 10, X.CD8, X.epi], u)[0]
    result["MST_p"] = cluster(y, np.c_[X.MST * 10, X.CD8, X.epi], u)[3]
    # permute within the same nest and project nuisance effects out of all randomized predictors
    z = ctr(pd.DataFrame(null[good.values])).values * 10
    z -= cov @ np.linalg.lstsq(cov, z, rcond=None)[0]
    bs = y @ z / (z * z).sum(0)
    result["perm_median"] = np.median(bs)
    result["perm_p"] = min(
        1,
        2
        * min(
            (1 + (bs >= beta[0]).sum()) / (1 + len(bs)),
            (1 + (bs <= beta[0]).sum()) / (1 + len(bs)),
        ),
    )
    save(pd.DataFrame({"beta_null": bs}), out / (tag + "_null.tsv"))
    result.update(conditional(a))
    result["pt_rho"], result["pt_p"] = stats.spearmanr(
        pt.MST, pt.entry, nan_policy="omit"
    )
    return result


if __name__ == "__main__":
    res = pd.DataFrame([run(t) for t in sys.argv[1:]])
    res["q"] = qval(res.p)
    res["supported"] = (
        (res.informative_patients >= 10)
        & (res.hi < 0)
        & (res.q < 0.05)
        & (res.perm_p < 0.05)
    )
    print(res.T.to_string())
    save(
        res,
        out
        / (
            "gate1.tsv"
            if "Orion" in sys.argv
            else "sensitivity.tsv"
            if "Strip" in sys.argv
            else "bandwidth.tsv"
        ),
    )
