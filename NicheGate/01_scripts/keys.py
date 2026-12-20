from pathlib import Path
import numpy as np, pandas as pd, sys, os, gzip, glob, json, re, hashlib
from scipy import stats
from statsmodels.stats.multitest import multipletests

D = Path("02_data")
C = D / "CRC"
A = D / "sources"
R = Path("03_results")
K = D / "clinical_registries"
F = "FAP POSTN ACTA2 COL1A1".split()
M = "SPP1 C1QC DAB2 CD163".split()
T = "CD8A CD8B".split()
E = "EPCAM KRT8 KRT18 KRT19 KRT20".split()
extra = "CD3D CD3E PTPRC CD68 LYZ C1QA CSF1R TYROBP LST1 FCER1G COL1A2 DCN LUM PDGFRA RGS5 MYH11 MCAM PECAM1 VWF CD44 ITGAV ITGB1 ITGB3 ITGB5 PLAU PLAUR THBS2 CD36 CD47 TGFB1 TGFBR1 TGFBR2 CXCL12 CXCR4".split()
genes = list(dict.fromkeys(F + M + T + E + extra))


def save(df, p, index=False):
    p = Path(p)
    p.parent.mkdir(exist_ok=True, parents=True)
    df.to_csv(p, sep="\t", index=index, float_format="%.10g")


def table(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


def z(x):
    return (x - x.mean()) / x.std()


def qval(x):
    a = np.asarray(x, float)
    b = np.full(a.shape, np.nan)
    ok = np.isfinite(a)
    if ok.any():
        b[ok] = multipletests(a[ok], method="fdr_bh")[1]
    return b


def one(root, pat):
    items = list(Path(root).glob(pat))
    assert len(items) == 1, (root, pat, len(items))
    return items[0]


def agg(mat):
    mat = mat.groupby(level=0).mean().T
    scores = pd.DataFrame(index=mat.index)
    for k, group in {"CAF": F, "TAM": M, "CD8": T, "Epi": E}.items():
        g = [a for a in group if a in mat and mat[a].std() > 0]
        if k in ["CAF", "TAM"]:
            assert len(g) >= 2, (k, g)
        scores[k] = (
            z(mat[g]).mean(axis=1).where(mat[g].notna().sum(axis=1) >= min(2, len(g)))
        )
    scores["MST"] = z((scores.CAF + scores.TAM) / 2)
    return scores
