"""Orthogonal, descriptive localization of the single surviving pair. No signalling claim."""

from keys import *
import importlib, gc
from scipy.spatial import cKDTree

st = importlib.import_module("03_visium")
out = R / "06_candidate"
out.mkdir(exist_ok=True)
selected = table(R / "02_scrna/GSE132465_replication.tsv").query("replicated")
assert list(zip(selected.ligand, selected.receptor)) == [("COL4A2", "ITGB5")]
targets = ["COL4A2", "ITGB5", "ITGAV"]
st.genes = targets


def project(fn):
    base = fn.parent
    name = fn.name.split("_filtered")[0]
    raw = st.assay(fn)
    pos = st.parquet(one(base, "*positions.parquet.gz")).loc[raw.index]
    x = raw.loc[pos.in_tissue.eq(1) & raw.UMI.gt(0)]
    pos = pos.loc[x.index]
    a = st.parquet(one(base, "*Metadata*")).loc[x.index]
    label = a.DeconvolutionLabel1.where(a.DeconvolutionClass == "singlet", "unassigned")
    z = np.load(R / "03_visium" / (name + "_map.npz"))
    xy = z["xy"]
    ds = z["signed"]
    assert np.array_equal(xy, pos[["array_col", "array_row"]].values * 8)
    cf = label.isin(["CAF", "Myofibroblast"]).values
    cm = label.isin(["Macrophage", "Proliferating Macrophages"]).values
    res = []
    for zone, k in [
        ("inner50", (ds < 0) & (ds >= -50)),
        ("outer50", (ds > 0) & (ds <= 50)),
        ("outer50_150", (ds > 50) & (ds <= 150)),
    ]:
        row = dict(
            sample=name,
            zone=zone,
            bins=k.sum(),
            features=",".join(x.columns),
            F=(k & cf).sum(),
            M=(k & cm).sum(),
        )
        if set(targets) <= set(x):
            lig = x.COL4A2.gt(0).values
            rec = x.ITGB5.gt(0).values
            itga = x.ITGAV.gt(0).values
            row.update(
                F_lig=(k & cf & lig).sum(),
                M_rec=(k & cm & rec).sum(),
                M_alphaV_beta5=(k & cm & rec & itga).sum(),
            )
            for tag, mask in [
                ("col4a2_pos", k & cf & lig),
                ("col4a2_neg", k & cf & ~lig),
            ]:
                row[tag + "_F_n"] = mask.sum()
                n = (cKDTree(xy[cm & rec]).query(xy[mask])[0] <= 32).sum()
                row[tag + "_near"] = n
                row[tag + "_fraction"] = n / mask.sum() if mask.any() else np.nan
        res.append(row)
    return res


rows = []
for fn in sorted((C / "Spatial_VisiumHD").glob("GSE280318*/*/*CRC_filtered*h5")):
    rows.extend(project(fn))
    gc.collect()
assert len(rows) == 9
save(pd.DataFrame(rows), out / "COL4A2_ITGB5_HD.tsv")
d = one(C / "Proteomics", "CPTAC*") / "coad_cptac_2019"
layers = {}
for assay, fn in [
    ("RNA", "data_mrna_seq_v2_rsem.txt"),
    ("protein", "data_protein_quantification.txt"),
]:
    y = table(d / fn, index_col=0).drop(columns="Entrez_Gene_Id", errors="ignore")
    y.index = y.index.str.split("|", regex=False).str[0]
    y = y[y.index.isin(targets)].groupby(level=0).mean().T.reindex(columns=targets)
    y = y.join(
        table(R / "04_bulk" / ("CPTAC_" + assay + "_scores.tsv"), index_col=0)[
            ["CAF", "TAM"]
        ]
    )
    layers[assay] = y
    save(y, out / ("CPTAC_candidate_" + assay + ".tsv"), True)
rows = []
for name, x in layers.items():
    sub = x.dropna(subset=["COL4A2", "ITGB5"])
    if len(sub) < 4:
        rows.append([name, len(sub), np.nan, np.nan, np.nan])
        continue
    q = sub[["COL4A2", "ITGB5"]].rank().values
    cov = np.c_[np.ones(len(sub)), sub[["CAF", "TAM"]].rank()]
    res = q - cov @ np.linalg.lstsq(cov, q, rcond=None)[0]
    rows.append(
        [name, len(sub), *stats.spearmanr(q[:, 0], q[:, 1]), np.corrcoef(res.T)[0, 1]]
    )
for gene in targets:
    x = pd.concat([a[gene] for a in layers.values()], axis=1).dropna()
    rows.append(
        [
            gene + "_RNA_vs_MS",
            len(x),
            *(
                stats.spearmanr(x.iloc[:, 0], x.iloc[:, 1])
                if len(x) > 3
                else (np.nan, np.nan)
            ),
            np.nan,
        ]
    )
save(
    pd.DataFrame(rows, columns="layer n rho p partial_rho_CAF_TAM".split()),
    out / "CPTAC_candidate_summary.tsv",
)
