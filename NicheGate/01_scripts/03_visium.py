from keys import *
import pyarrow.parquet as pq, scipy.sparse as sp, h5py, gc
from scipy.spatial import cKDTree
from scipy import ndimage as nd

out = R / "03_visium"
out.mkdir(exist_ok=True)


def parquet(p):
    with gzip.open(p, "rb") as f:
        return pq.read_table(f, use_threads=False).to_pandas().set_index("barcode")


def assay(p):
    with h5py.File(p) as f:
        m = f["matrix"]
        g = m["features/name"][:].astype(str)
        k = np.isin(g, genes)
        ip = m["indptr"][:].astype(int)
        bar = pd.Index(m["barcodes"][:].astype(str))
        res = []
        lib = []
        for i in range(0, len(bar), 30000):
            end = min(i + 30000, len(bar))
            a, b = ip[i], ip[end]
            v = sp.csr_matrix(
                (m["data"][a:b], m["indices"][a:b], ip[i : end + 1] - a),
                shape=(end - i, len(g)),
            )
            res.append(v[:, k].toarray())
            lib.append(np.asarray(v.sum(1)).ravel())
        x = (
            pd.DataFrame(np.vstack(res), columns=g[k], index=bar)
            .T.groupby(level=0)
            .sum()
            .T
        )
        x["UMI"] = np.concatenate(lib)
        assert bar.is_unique
        return x


def main(p, study):
    hd = study == "GSE280318"
    name = p.name.split("_filtered")[0]
    sid = name.split("_")[-1]
    x = assay(p)
    base = p.parent
    if hd:
        pos = parquet(one(base, "*positions.parquet.gz"))
        with gzip.open(one(base, "*scalefactors*gz")) as f:
            assert json.load(f)["bin_size_um"] == 8.0
    else:
        fp = one(base, name + "*positions*")
        pos = pd.read_csv(
            fp,
            header=None if "list" in fp.name else 0,
            names=[
                "barcode",
                "in_tissue",
                "array_row",
                "array_col",
                "pxl_row_in_fullres",
                "pxl_col_in_fullres",
            ],
            index_col=0,
        )
    assert pos.index.is_unique and x.index.isin(pos.index).all()
    pos = pos.loc[x.index]
    mask = pos.in_tissue.eq(1) & x.UMI.gt(0)
    nraw = len(x)
    pos = pos.loc[mask]
    x = x.loc[mask]
    if hd:
        rc = pos[["array_row", "array_col"]].values.astype(int)
        xy = rc[:, ::-1] * 8.0
        assert np.all(np.array([int(i.split("_")[2]) for i in pos.index]) == rc[:, 0])
        meta = next(base.glob("*Metadata*"), None)
        if meta:
            a = parquet(meta)
            assert a.index.is_unique and x.index.isin(a.index).all()
            a = a.loc[x.index]
            region = a.Periphery
            label = a.DeconvolutionLabel1.where(
                a.DeconvolutionClass == "singlet", "unassigned"
            )
            # Project the broad epithelial signal onto a smoothed grid. Independent of CD8 and F/M labels.
            sh = tuple(rc.max(0) + 1)
            ii = tuple(rc.T)

            def blur(v):
                grid = np.zeros(sh, "f")
                grid[ii] = v
                return nd.gaussian_filter(grid, 3)[ii]

            epi = blur(x[x.columns.intersection(E)].sum(axis=1).values) / np.maximum(
                1, blur(x.UMI.values)
            )
            # use epithelial-only distribution, retain the provided Periphery as audit labels
            from skimage.filters import threshold_otsu

            inside = epi > threshold_otsu(np.clip(epi, 0, np.quantile(epi, 0.99)))
            origin = "smoothed_epithelial_24um_Otsu"
            save(
                pd.crosstab(region, np.where(inside, "epithelial", "external")),
                out / (name + "_periphery_crosswalk.tsv"),
                True,
            )
        else:
            inside = None
            origin = "normal_reference"
    else:
        fp = next(base.glob(name + "*scale*json*"))
        with gzip.open(fp) if fp.suffix == ".gz" else open(fp) as f:
            mpp = 55 / json.load(f)["spot_diameter_fullres"]
        xy = pos[["pxl_col_in_fullres", "pxl_row_in_fullres"]].values * mpp
        epi = x[x.columns.intersection(E)].sum(axis=1) / x.UMI
        inside = (epi >= epi.quantile(0.60)).values if "NAT" not in sid else None
        origin = (
            "epithelial_top40pct_proxy" if inside is not None else "normal_reference"
        )
    print(study, sid, nraw, len(x), origin, flush=True)
    key = dict(
        cohort=study,
        sample=name,
        patient_or_sample=sid,
        raw=nraw,
        kept=len(x),
        unit="8um_bin" if hd else "spot",
        definition=origin,
    )
    if inside is None:
        zone = np.repeat("NAT", len(x))
    elif hd:
        shape = tuple(rc.max(axis=0) + 1)
        a0 = np.zeros(shape, bool)
        a0[tuple(rc.T)] = inside
        outside = np.zeros(shape, bool)
        outside[tuple(rc.T)] = ~inside
        di = nd.distance_transform_edt(~outside)[tuple(rc.T)] * 8
        do = nd.distance_transform_edt(~a0)[tuple(rc.T)] * 8
        signed = np.where(inside, -di, do)
        zone = np.select(
            [signed < -50, signed < 0, signed <= 50, signed <= 150],
            ["deep", "in50", "out50", "out150"],
            "far",
        )
    else:
        signed = np.where(
            inside, -cKDTree(xy[~inside]).query(xy)[0], cKDTree(xy[inside]).query(xy)[0]
        )
        zone = np.select(
            [signed < -125, signed < 0, signed <= 125, signed <= 250],
            ["deep", "in125", "out125", "out250"],
            "far",
        )
    y = x.copy()
    for k, ss in [("CAF", F), ("TAM", M), ("CD8", T), ("Epi", E)]:
        y[k] = x[x.columns.intersection(ss)].sum(axis=1)
    # zone-level count per 10,000 transcripts and 8-µm neighbourhood cross-cell readouts
    tab = y.groupby(zone).sum()
    data = tab.drop(columns="UMI").div(tab.UMI, axis=0) * 1e4
    data["UMI"] = tab.UMI
    data["units"] = y.groupby(zone).size()
    data["geo_MST"] = np.sqrt(data.CAF * data.TAM)
    axes = [
        ("SPP1", "CD44"),
        ("SPP1", "ITGAV"),
        ("PLAU", "PLAUR"),
        ("THBS2", "CD47"),
        ("TGFB1", "TGFBR2"),
        ("CXCL12", "CXCR4"),
    ]
    for l, r in axes:
        if l not in y or r not in y:
            continue
        # rates among ligand-positive units which have distinct receptor-positive neighbour within radius
        idx = y[l].gt(0).values
        rr = y[r].gt(0).values
        if rr.sum() == 0:
            continue
        ds, ix = cKDTree(xy[rr]).query(xy[idx], k=2)
        near = np.where(ds[:, 0] > 0, ds[:, 0], ds[:, 1]) <= (32 if hd else 125)
        ns = pd.Series(near).groupby(zone[idx])
        data[l + "_" + r + "_near"] = ns.mean()
        data[l + "_" + r + "_denom"] = ns.size()
    if hd and meta:
        for g, lev in [
            ("CAF", ["CAF", "Myofibroblast"]),
            ("TAM", ["Macrophage", "Proliferating Macrophages"]),
            ("CD8", ["CD8 T cell"]),
        ]:
            data[g + "_singlet_n"] = label.isin(lev).groupby(zone).sum()
            data[g + "_singlet_fraction"] = data[g + "_singlet_n"] / data.units
        data["SPP1_mac_author"] = (
            a.MacrophageSubtype.eq("Macrophage-SPP1+").groupby(zone).sum()
        )
        for g in ["CAF", "TAM"]:
            v = np.zeros(shape, "f")
            v[tuple(rc.T)] = label.isin(
                ["CAF", "Myofibroblast"]
                if g == "CAF"
                else ["Macrophage", "Proliferating Macrophages"]
            ).values
            y[g + "_local"] = nd.maximum_filter(v, size=7)[tuple(rc.T)]
        y["co"] = (y.CAF_local * y.TAM_local).astype("f")
        data["near_both_singlets"] = y.co.groupby(zone).mean()
        np.savez_compressed(
            out / (name + "_map.npz"),
            xy=xy.astype("f"),
            signed=signed.astype("f"),
            co=y.co.to_numpy(),
            cd8=label.eq("CD8 T cell").to_numpy(),
            SPP1=x.SPP1.to_numpy(),
            ITGAV=x.ITGAV.to_numpy(),
        )
        # independently track source-specific ligand expression using author singlet labels
        obs = []
        for l, r in axes:
            if not {l, r} <= set(x.columns):
                continue
            for s, recv in [("M", "F"), ("F", "M")]:
                cm = label.isin(["Macrophage", "Proliferating Macrophages"]).values
                cf = label.isin(["CAF", "Myofibroblast"]).values
                is_l = (cm if s == "M" else cf) & x[l].gt(0).values
                is_r = (cf if recv == "F" else cm) & x[r].gt(0).values
                if not is_l.any() or not is_r.any():
                    continue
                near = cKDTree(xy[is_r]).query(xy[is_l])[0] <= 32
                for zname in np.unique(zone):
                    here = zone[is_l] == zname
                    obs.append(
                        [
                            name,
                            l,
                            r,
                            s,
                            recv,
                            zname,
                            int(here.sum()),
                            int(near[here].sum()),
                        ]
                    )
        save(
            pd.DataFrame(
                obs,
                columns="sample ligand receptor sender receiver zone ligand_bins near_positive".split(),
            ),
            out / (name + "_typed_neighbors.tsv"),
        )
    for k, v in key.items():
        data[k] = v
    data.index.name = "zone"
    return data.reset_index()


if __name__ == "__main__":
    results = []
    for study in ["GSE280318", "GSE280313", "GSE285505"]:
        root = C / ("Spatial_VisiumHD" if study == "GSE280318" else "Spatial_Visium")
        for path in sorted(root.glob(study + "*/*/*filtered*h5")):
            results.append(main(path, study))
            gc.collect()
    # Never replace an accepted 12-section table with a partially completed run.
    complete = pd.concat(results, ignore_index=True)
    if (
        complete.groupby("cohort")["sample"].nunique().to_dict()
        != {"GSE280318": 5, "GSE280313": 3, "GSE285505": 4}
        or complete.duplicated(["sample", "zone"]).any()
    ):
        raise ValueError("incomplete or duplicate spatial sections")
    tmp = out / "zones.tsv.tmp"
    save(complete, tmp)
    tmp.replace(out / "zones.tsv")
