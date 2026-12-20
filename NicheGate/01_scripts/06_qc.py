from keys import *

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "05_gpu_pipeline"))
from make_labels import targets, classify, check
import gc

out = R / "05_qc"
out.mkdir(exist_ok=True)


def region():
    listing = table(K / "orion_s3.tsv")
    log = []
    for fn in sorted((D / "spatial_protein/orion").glob("*.csv")):
        item = listing.loc[listing.url.str.endswith("/" + fn.name)].iloc[0].to_dict()
        digest = check(fn, item)
        labels = targets(
            classify(fn, item["mpp_if"]), item["slide"], item["patient"], np.eye(2, 3)
        )
        d = pd.DataFrame(labels)
        save(d, out / (item["slide"] + "_mIF_grid_only.tsv"))
        log.append(
            [
                item["slide"],
                digest,
                len(d),
                d.interface.sum(),
                d.loc[d.interface > 0, "structure"].mean(),
            ]
        )
        gc.collect()
    save(
        pd.DataFrame(
            log, columns="slide cell_sha256 n_grid n_interface mean_coverage".split()
        ),
        out / "mIF_grid_QC.tsv",
    )


def compare():
    from scipy.stats import spearmanr

    root = R / "04_bulk"
    d = table(root / "GSE17538_scores.tsv")
    d["center"] = d.patient.str[:3]
    y = table(root / "GSE17538_expression.tsv", index_col=0)
    x = table(root / "GSE17536_expression.tsv", index_col=0)
    assert set(x) <= set(y)
    diff = np.abs(x - y[x.columns]).max().max()
    print("nested GSM expression max abs diff", diff)
    d["within_center_MST"] = d.id.map(
        pd.concat([agg(y[b.id]).MST for _, b in d.groupby("center")])
    )
    save(d, root / "GSE17538_center_audit.tsv")
    z = table(R / "03_visium/zones.tsv")
    rows = []
    for name, a in z.groupby("sample"):
        if "NAT" in name:
            continue
        h = a.set_index("zone")
        bw = "50" if "in50" in h.index else "125"
        row = {"sample": name, "study": a.cohort.iloc[0], "width_um": int(bw)}
        for k in [
            "CD8",
            "CAF",
            "TAM",
            "geo_MST",
            "near_both_singlets",
            "CD8_singlet_fraction",
        ]:
            v = h.loc["in" + bw, k]
            w = h.loc["out" + bw, k]
            row[k + "_inner"] = v
            row[k + "_outer"] = w
            row[k + "_ratio"] = v / w if w > 0 else np.nan
        if "out150" in h.index:
            row["both_50_150"] = h.loc["out150", "near_both_singlets"]
        rows.append(row)
    save(pd.DataFrame(rows), R / "03_visium/gradient.tsv")
    files = sorted((R / "03_visium").glob("*_typed_neighbors.tsv"))
    z = pd.concat([table(k) for k in files])
    z["fraction"] = z.near_positive / z.ligand_bins.replace(0, np.nan)
    save(z, R / "03_visium/hd_pairs.tsv")
    a = []
    for p in (R / "02_scrna").glob("*_subtype_detection.tsv.gz"):
        v = table(p)
        v = v[(v.n >= 10) & v.type.isin(["M", "F"])]
        fields = F + M + ["THBS2", "PLAU", "PLAUR", "TGFB1", "CXCL12", "CD44", "ITGAV"]
        for k, g in v.groupby(["tissue", "type", "subtype"]):
            a.append(
                dict(
                    cohort=p.name.split("_")[0],
                    tissue=k[0],
                    lineage=k[1],
                    subtype=k[2],
                    patients=g.patient.nunique(),
                    cells=g.n.sum(),
                    **g[fields].median().to_dict(),
                )
            )
    save(pd.DataFrame(a), R / "02_scrna/subtype_patient_medians.tsv")
    if (D / "spatial_protein/transects").exists():
        s = pd.DataFrame(
            [
                json.loads(p.read_text())
                for p in sorted((D / "spatial_protein/transects").glob("*.json"))
            ]
        )
        save(s, K / "orion_transects.tsv")


if __name__ == "__main__":
    compare()
    if "mif" in sys.argv:
        region()
