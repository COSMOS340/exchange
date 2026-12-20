from keys import *

p = R / "02_scrna"
results = []
per = []
for fn in sorted(p.glob("*_four_markers.tsv.gz")):
    x = table(fn, dtype={"pattern": str})
    key = ["patient", "tissue", "mmr", "type"]
    for t, v in x.groupby("type"):
        assert np.allclose(v.groupby(key).fraction.sum(), 1)
        for k in ["1111", "11..", "10..", "01..", "00..", "..11", "1.1.", "1..1"]:
            a = (
                v[v.pattern.str.fullmatch(k)]
                .groupby(key)
                .agg(positive=("positive", "sum"), n=("denominator", "first"))
                .reset_index()
            )
            a["fraction"] = a.positive / a.n
            a["pattern"] = k
            a["cohort"] = fn.name.split("_")[0]
            a["order"] = v.markers.iloc[0]
            per.append(a)
            for tissue, h in a[a.n >= 10].groupby("tissue"):
                results.append(
                    [
                        fn.name.split("_")[0],
                        tissue,
                        t,
                        v.markers.iloc[0],
                        k,
                        len(h),
                        h.n.sum(),
                        h.positive.sum(),
                        h.fraction.median(),
                        h.fraction.quantile(0.25),
                        h.fraction.quantile(0.75),
                    ]
                )
save(pd.concat(per), p / "state_patient.tsv.gz")
save(
    pd.DataFrame(
        results,
        columns="cohort tissue type marker_order pattern patients total_cells cells_detected median q25 q75".split(),
    ),
    p / "state_summary.tsv",
)
