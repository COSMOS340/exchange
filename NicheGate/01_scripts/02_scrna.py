"""Patient x tissue x lineage pseudobulk. No regional identity is assigned to dissociated cells."""

from keys import *
import h5py, scipy.sparse as sp
from scipy.io import mmread
from threadpoolctl import threadpool_limits
from scipy.stats import spearmanr
import gc

out = R / "02_scrna"
out.mkdir(exist_ok=True)
root = C / "scRNA"
axes = [
    ("SPP1", "CD44"),
    ("SPP1", "ITGAV"),
    ("PLAU", "PLAUR"),
    ("THBS2", "CD36"),
    ("THBS2", "CD47"),
    ("TGFB1", "TGFBR1"),
    ("TGFB1", "TGFBR2"),
    ("CXCL12", "CXCR4"),
]
lr = table(A / "lr.tsv").iloc[:, :2].dropna().drop_duplicates()
pairs = sorted(set(map(tuple, lr.values)).union(axes))
key = ["patient", "tissue", "mmr", "type"]


def states(name, ann, count, gs):
    # Single-cell detection combinations are descriptive. Zero counts may reflect dropout.
    mat = pd.DataFrame(count.toarray() > 0, columns=gs)
    assert set(F + M) <= set(mat)
    rows = []
    for typ, markers in [("F", F), ("M", M)]:
        mask = ann.type.eq(typ)
        x = ann.loc[mask, key].copy()
        bits = mat.loc[mask, markers].to_numpy(int) @ np.array([8, 4, 2, 1])
        x["pattern"] = bits
        counts = (
            x.groupby(key + ["pattern"])
            .size()
            .unstack("pattern", fill_value=0)
            .reindex(columns=range(16), fill_value=0)
        )
        n = counts.sum(axis=1)
        for i in range(16):
            g = counts[[i]].rename(columns={i: "positive"}).reset_index()
            g["denominator"] = n.values
            g["fraction"] = g.positive / g.denominator
            g["pattern"] = format(i, "04b")
            g["markers"] = "|".join(markers)
            rows.append(g)
    save(pd.concat(rows, ignore_index=True), out / (name + "_four_markers.tsv.gz"))


def export(name, ann, count, overall, gs, full=None):
    # sparse counts: cells x selected genes
    assert len(ann) == count.shape[0] == len(overall)
    ann = ann.reset_index(drop=True)
    states(name, ann, count, gs)
    print(name, ann.groupby(["tissue", "type"]).size(), flush=True)
    assert ann[key + ["subtype"]].notna().all().all()
    for lvl in [key, key + ["subtype"]]:
        gr = ann.groupby(lvl, sort=True, observed=True).ngroup().values
        meta = ann[lvl].drop_duplicates().sort_values(lvl).reset_index(drop=True)
        assert (meta.iloc[gr].values == ann[lvl].values).all()
        w = sp.csr_matrix(
            (np.ones(len(gr)), (gr, np.arange(len(gr)))), shape=(len(meta), len(gr))
        )
        meta["n"] = np.bincount(gr)
        meta["library"] = w @ overall
        if len(lvl) == 4 and full is not None:
            g, xx, ff = full(meta, w)
        else:
            g = gs
            xx = (w @ count).toarray()
            ff = (w @ (count > 0)).toarray()
        x = pd.DataFrame(
            np.log1p(xx * 10000 / np.maximum(1, meta.library.to_numpy()[:, None])),
            columns=g,
        )
        f = pd.DataFrame(ff / meta.n.to_numpy()[:, None], columns=g)
        p = name + ("_subtype" if len(lvl) == 5 else "_lineage")
        save(pd.concat([meta, x], axis=1), out / (p + ".tsv.gz"))
        save(pd.concat([meta, f], axis=1), out / (p + "_detection.tsv.gz"))


def big():
    d = root / "GSE178341"
    a = pd.read_csv(one(d, "*cluster*"), index_col=0)
    b = pd.read_csv(one(d, "*metatables*"), index_col=0)
    with h5py.File(one(d, "*h5")) as f:
        m = f["matrix"]
        bar = pd.Index(m["barcodes"][:].astype(str))
        assert (
            bar.is_unique
            and a.index.is_unique
            and b.index.is_unique
            and bar.isin(a.index).all()
            and bar.isin(b.index).all()
        )
        a = a.loc[bar]
        b = b.loc[bar]
        ann = pd.DataFrame(
            dict(
                patient=b.PID,
                tissue=b.SPECIMEN_TYPE,
                mmr=b.MMRStatus.fillna("NA_"),
                type=a.clMidwayPr.map(
                    {"Fibro": "F", "Macro": "M", "TCD8": "CD8", "Epi": "E"}
                ),
                subtype=a.cl295v11SubFull,
            )
        )
        keep = ann.type.notna() & ann.tissue.isin(["T", "N"])
        print(b.SPECIMEN_TYPE.value_counts(), b.MMRStatus.value_counts())
        g = m["features/name"][:].astype(str)
        sel = np.flatnonzero(
            np.isin(g, list(set(lr.values.ravel()) | set(genes)))
            & ~pd.Index(g).duplicated()
        )
        targets = g[sel]
        ip = m["indptr"][:].astype("int64")
        from chunks import StreamDataset

        indices = StreamDataset(m["indices"])
        data = StreamDataset(m["data"])
        print("deflated", flush=True)
        rows = []
        total = []
        for i in range(0, len(bar), 4000):
            e = min(i + 4000, len(bar))
            s, t = ip[i], ip[e]
            mat = sp.csr_matrix(
                (data[s:t].astype("float32"), indices[s:t], ip[i : e + 1] - s),
                shape=(e - i, len(g)),
            )[keep.iloc[i:e].values]
            total.extend(np.asarray(mat.sum(1)).ravel())
            rows.append(mat[:, sel])
        X = sp.vstack(rows, format="csr")
        del rows

        def full(meta, w):
            return targets, (w @ X).toarray(), (w @ (X > 0)).toarray()

        idx = np.isin(targets, genes)
        export("GSE178341", ann[keep], X[:, idx], np.asarray(total), targets[idx], full)


def text_counts(name, mp, fn):
    meta = pd.read_csv(mp, sep="\t", index_col=0)
    if name == "GSE132465":
        idx = meta.Cell_subtype
        ct = np.select(
            [
                idx.str.match("Myofibro|Stromal"),
                idx.isin(["SPP1+", "Pro-inflammatory"]),
                idx.eq("CD8+ T cells"),
                meta.Cell_type.str.contains("Epithelial"),
            ],
            ["F", "M", "CD8", "E"],
            default="-",
        )
        ann = pd.DataFrame(
            dict(
                patient=meta.Patient,
                tissue=meta.Class.map({"Tumor": "T", "Normal": "N"}),
                mmr="unavailable",
                type=ct,
                subtype=idx,
            )
        )
    else:
        idx = meta.cluster
        ct = np.select(
            [
                idx.str.match("F0[1345]_"),
                idx.str.contains("_Mac_"),
                idx.str.contains("_CD8_"),
                idx.str.match("Tu"),
            ],
            ["F", "M", "CD8", "E"],
            default="-",
        )
        ann = pd.DataFrame(
            dict(
                patient=meta.patients,
                tissue=meta.organs.map(
                    {"CCT": "primary", "CCL": "primary", "LCT": "liver", "LCL": "liver"}
                ),
                mmr="unavailable",
                type=ct,
                subtype=idx,
            )
        )
    with gzip.open(fn, "rb") as f:
        ids = pd.Index(f.readline().strip().decode().replace('"', "").split("\t")[1:])
        if not ids.equals(ann.index):
            ids = ids.str.replace("-", ".", regex=False)
            ann.index = ann.index.str.replace("-", ".", regex=False)
        assert ids.is_unique and ann.index.is_unique and ids.isin(ann.index).all(), (
            len(ids),
            len(ann),
            ids[~ids.isin(ann.index)][:2],
        )
        ann = ann.loc[ids]
        k = (ann.type != "-") & ann.tissue.notna()
        vals = {}
        total = np.zeros(len(ids), np.int64)
        for row in f:
            sym, _, v = row.partition(b"\t")
            sym = sym.strip(b'"').decode()
            if name == "GSE132465" or sym in genes:
                a = np.fromstring(v, sep="\t", dtype=np.int32)
                assert len(a) == len(ids), (sym, len(a), len(ids))
                if sym in genes:
                    vals[sym] = a[k.values]
                if name == "GSE132465":
                    total += a
        if name != "GSE132465":
            total = (
                meta.nCount_RNA.values
                if meta.index.equals(ids)
                else pd.Series(
                    meta.nCount_RNA.to_numpy(),
                    index=meta.index.str.replace("-", ".", regex=False),
                )
                .loc[ids]
                .values
            )
    return ann[k], pd.DataFrame(vals), total[k.values]


def geo(name):
    d = root / name
    if name == "GSE132465":
        triples = [text_counts(name, one(d, "*annotation*"), one(d, "*raw_UMI*"))]
    else:
        triples = [
            text_counts(name, p, Path(str(p).replace("meta.txt", "counts.txt")))
            for p in sorted((d / "解压文件").glob("*meta*gz"))
        ]
    anns, xx, tt = zip(*triples)
    xx = pd.concat(xx, ignore_index=True)
    assert not xx.isna().any().any()
    export(
        name, pd.concat(anns), sp.csr_matrix(xx.values), np.concatenate(tt), xx.columns
    )


def neoadj():
    d = root / "GSE205506/unpacked"
    meta = table(one(d / "metadata", "*geo_sample*"))
    labels = table(one(d / "metadata", "*response_mapping*"))
    meta = meta.merge(labels[["subject", "response"]], validate="m:1", on="subject")
    meta["time"] = np.where(
        meta.genotype != "tumor",
        "normal_post",
        np.where(meta.treatment.str.lower() == "untreated", "pre", "post"),
    )
    xs = []
    anns = []
    tt = []
    totals = []
    bank = {
        "F": "COL1A2 DCN LUM PDGFRA",
        "M": "CD68 LYZ C1QA CSF1R TYROBP LST1 FCER1G",
        "CD8": "CD3D CD3E CD8A CD8B",
        "E": "EPCAM KRT8 KRT18 KRT19 KRT20",
        "vascular": "RGS5 MYH11 MCAM PECAM1 VWF",
    }
    for r in meta.itertuples():
        sym = table(one(d / "extracted", r.geo_accession + "*features*"), header=None)[
            1
        ]
        with threadpool_limits(1):
            mat = mmread(one(d / "extracted", r.geo_accession + "*mtx*")).tocsr()
        assert mat.shape[0] == len(sym)
        lib = np.asarray(mat.sum(0)).ravel()
        ok = (np.asarray((mat > 0).sum(0)).ravel() >= 200) & (lib > 0)
        sub = (
            pd.DataFrame(
                mat[sym.isin(genes).values].toarray(), index=sym[sym.isin(genes)]
            )
            .groupby(level=0)
            .sum()
            .T
        )
        ind = pd.DataFrame(
            {
                t: (sub.reindex(columns=g.split(), fill_value=0) > 0).sum(axis=1)
                for t, g in bank.items()
            }
        )
        hits = ind.ge(2)
        hits["CD8"] = (sub[["CD3D", "CD3E"]].sum(axis=1) > 0) & (sub[T].sum(axis=1) > 0)
        call = hits.idxmax(axis=1).where(hits.sum(axis=1) == 1, "-")
        take = ok & call.isin(["F", "M", "E", "CD8"])
        totals.append(
            dict(
                patient=r.subject,
                sample=r.geo_accession,
                time=r.time,
                response=r.response,
                n_raw=len(lib),
                n_qc=ok.sum(),
                **{t: int(((call == t) & ok).sum()) for t in bank},
                **{
                    "pb_" + g: np.log1p(sub.loc[ok, g].sum() * 1e4 / lib[ok].sum())
                    for g in F + M + T
                },
            )
        )
        anns.append(
            pd.DataFrame(
                dict(
                    patient=r.subject,
                    tissue=r.time,
                    mmr="dMMR",
                    type=call[take],
                    subtype="marker_proxy",
                )
            )
        )
        xs.append(sub.loc[take])
        tt.append(lib[take])
        del mat
    x = pd.concat(xs)
    export(
        "GSE205506",
        pd.concat(anns),
        sp.csr_matrix(x.values),
        np.concatenate(tt),
        x.columns,
    )
    score = pd.DataFrame(totals)
    score["MST"] = (
        score.groupby("time")[[f"pb_{i}" for i in F + M]].transform(z).mean(axis=1)
    )
    score["MST"] = score.groupby("time").MST.transform(z)
    save(score, out / "GSE205506_timing.tsv")
    print(score.groupby(["time", "response"]).size())


def read(name, det=False):
    return table(out / (name + "_lineage" + ("_detection" if det else "") + ".tsv.gz"))


def signal():
    results = []
    diff = []
    summ = []
    for name in ["GSE178341", "GSE132465", "GSE225857", "GSE205506"]:
        x = read(name)
        f = read(name, True)
        for line, gg in [("F", F), ("M", M)]:
            t = f[(f.type == line) & (f.n >= 10)]
            for (tissue, mmr), a in t.groupby(["tissue", "mmr"]):
                for g in gg + [
                    "THBS2",
                    "PLAU",
                    "PLAUR",
                    "TGFB1",
                    "CXCL12",
                    "CD44",
                    "ITGAV",
                ]:
                    summ.append(
                        [
                            name,
                            tissue,
                            mmr,
                            line,
                            g,
                            len(a),
                            a.n.sum(),
                            a[g].median(),
                            a[g].mean(),
                        ]
                    )
            if name in ["GSE178341", "GSE225857"]:
                for g in gg + [
                    "THBS2",
                    "PLAU",
                    "PLAUR",
                    "TGFB1",
                    "CXCL12",
                    "CD44",
                    "ITGAV",
                ]:
                    if name == "GSE178341":
                        a = t.loc[(t.tissue == "T") & (t.mmr == "MMRd"), g]
                        b = t.loc[(t.tissue == "T") & (t.mmr == "MMRp"), g]
                        lab = "dMMR-pMMR"
                        p = (
                            stats.mannwhitneyu(a, b).pvalue
                            if min(len(a), len(b))
                            else np.nan
                        )
                    else:
                        h = t.pivot(
                            index="patient", columns="tissue", values=g
                        ).dropna()
                        a = h.liver
                        b = h.primary
                        lab = "liver-primary"
                        p = (
                            stats.wilcoxon(a, b).pvalue
                            if len(a) > 1 and (a != b).any()
                            else np.nan
                        )
                    diff.append(
                        [
                            name,
                            lab,
                            line,
                            g,
                            len(a),
                            len(b),
                            a.median(),
                            b.median(),
                            np.median(a - b)
                            if name == "GSE225857"
                            else a.median() - b.median(),
                            p,
                        ]
                    )
        for tissue in ["T", "primary", "liver", "pre", "post"]:
            for s, r in [("F", "M"), ("M", "F")]:

                def get(df, c):
                    return df[
                        (df.type == c) & (df.n >= 10) & (df.tissue == tissue)
                    ].set_index("patient")

                a, b = get(x, s), get(x, r)
                ii = a.index.intersection(b.index)
                if len(ii) < 2:
                    continue
                af, bf = get(f, s).loc[ii], get(f, r).loc[ii]
                a = a.loc[ii]
                b = b.loc[ii]
                for l, h in pairs if name == "GSE178341" else axes:
                    if l not in a or h not in b:
                        continue
                    lval = a[l].to_numpy()
                    hval = b[h].to_numpy()
                    mask = (af[l] >= 0.05) & (bf[h] >= 0.05)
                    rho, p = (
                        stats.spearmanr(lval, hval)
                        if len(ii) >= 8
                        and np.std(lval) > 0
                        and np.std(hval) > 0
                        and mask.sum() >= 3
                        else (np.nan, np.nan)
                    )
                    results.append(
                        [
                            name,
                            tissue,
                            s,
                            r,
                            l,
                            h,
                            len(ii),
                            mask.sum(),
                            mask.mean(),
                            np.median(np.sqrt(lval * hval)),
                            rho,
                            p,
                            (l, h) in axes,
                        ]
                    )
    a = pd.DataFrame(
        results,
        columns="cohort tissue sender receiver ligand receptor patients both_detected prevalence median_geomean_logCP10K rho p priority".split(),
    )
    a["q"] = a.groupby(["cohort", "tissue"]).p.transform(qval)
    a = a.sort_values(
        ["cohort", "tissue", "prevalence", "median_geomean_logCP10K"],
        ascending=[True, True, False, False],
    )
    save(a, out / "lr_screen.tsv")
    save(a[a.priority], out / "lr_priority.tsv")
    d = pd.DataFrame(
        diff,
        columns="cohort contrast lineage gene n1 n2 median1 median2 delta p".split(),
    )
    d["q"] = d.groupby("contrast").p.transform(qval)
    save(d, out / "contrasts.tsv")
    save(
        pd.DataFrame(
            summ,
            columns="cohort tissue mmr type gene patients cells median_detected mean_detected".split(),
        ),
        out / "patient_detection.tsv",
    )


if __name__ == "__main__":
    for job in sys.argv[1:]:
        if job == "178341":
            big()
        elif job == "205506":
            neoadj()
        elif job == "signal":
            signal()
        else:
            geo("GSE" + job)
        gc.collect()
