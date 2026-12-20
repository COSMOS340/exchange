"""Post hoc check of all discovery hits in GSE132465 without altering the phase-1 screen."""

from keys import *
import importlib

sc = importlib.import_module("02_scrna")
out = R / "02_scrna"
d = table(out / "lr_screen.tsv").query("cohort=='GSE178341' & q<0.05").copy()
sc.genes = set(d.ligand) | set(d.receptor) | set(genes)
base = sc.root / "GSE132465"
a, x, lib = sc.text_counts(
    "GSE132465", one(base, "*annotation*"), one(base, "*raw_UMI*")
)
assert a.index.equals(x.index) or len(a) == len(x)
a = a.reset_index(drop=True)
x = x.reset_index(drop=True)
a["lib"] = lib


def profile(typ):
    z = a[(a.type == typ) & (a.tissue == "T")]
    meta = (
        z.groupby("patient")
        .agg(n=("lib", "size"), depth=("lib", "mean"), total=("lib", "sum"))
        .query("n>=10")
    )
    y = x.loc[z.index]
    u = np.log1p(
        y.groupby(z.patient).sum().loc[meta.index].div(meta.total, axis=0) * 1e4
    )
    frac = y.gt(0).groupby(z.patient).mean().loc[meta.index]
    return meta, u, frac


f, m = profile("F"), profile("M")
ii = f[0].index.intersection(m[0].index)
assert len(ii) == 18
cov = np.c_[
    np.ones(len(ii)),
    f[0].loc[ii, ["n", "depth"]].rank(),
    m[0].loc[ii, ["n", "depth"]].rank(),
]


def check(u):
    r, s = (f, m) if u.sender == "F" else (m, f)
    if u.ligand not in r[1] or u.receptor not in s[1]:
        return [0, np.nan, np.nan, np.nan]
    n = ((r[2].loc[ii, u.ligand] >= 0.05) & (s[2].loc[ii, u.receptor] >= 0.05)).sum()
    x = r[1].loc[ii, u.ligand]
    y = s[1].loc[ii, u.receptor]
    if n < 3 or min(x.nunique(), y.nunique()) < 2:
        return [n, np.nan, np.nan, np.nan]
    rho, p = stats.spearmanr(x, y)
    ranks = np.c_[x.rank(), y.rank()]
    res = ranks - cov @ np.linalg.lstsq(cov, ranks, rcond=None)[0]
    return [n, rho, p, np.corrcoef(res.T)[0, 1]]


d["rep_n"] = len(ii)
d[["rep_detected", "rep_rho", "rep_p", "rep_partial_rho"]] = np.array(
    [check(u) for u in d.itertuples()]
)
d["rep_q"] = qval(d.rep_p.fillna(1))
d["same_direction"] = d.rho * d.rep_rho > 0
d["replicated"] = d.same_direction & (d.rep_q < 0.05)
d = d.sort_values(["rep_q", "rep_p"])
save(d, out / "GSE132465_replication.tsv")
print(
    "discovery/tested/nominal same direction/q same direction",
    len(d),
    d.rep_p.notna().sum(),
    (d.same_direction & (d.rep_p < 0.05)).sum(),
    d.replicated.sum(),
)
print(
    d[
        [
            "sender",
            "ligand",
            "receptor",
            "rho",
            "rep_rho",
            "rep_p",
            "rep_q",
            "rep_partial_rho",
        ]
    ]
    .head(6)
    .to_string(index=False)
)
print(
    d.query("ligand=='SPP1'")
    .loc[:, ["sender", "receptor", "rho", "rep_rho", "rep_q"]]
    .to_string(index=False)
)
