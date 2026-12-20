import pandas as pd, numpy as np, hashlib
from scipy import ndimage as nd
from scipy.spatial import cKDTree
from skimage.measure import find_contours
from skimage.filters import threshold_otsu
from collections import defaultdict

step = 10.0


def classify(path, mpp=0.325):
    cols = [
        "Pan-CK",
        "CD31",
        "CD3e",
        "CD8a",
        "CD45",
        "SMA",
        "CD68",
        "CD163",
        "X_centroid",
        "Y_centroid",
    ]
    a = pd.read_csv(path, usecols=cols, dtype="float32")
    xy = a[["X_centroid", "Y_centroid"]].values
    t = {}
    b = {}
    for col in cols[:-2]:
        v = np.log1p(a[col].values)
        t[col] = float(
            np.expm1(threshold_otsu(np.clip(v, *np.quantile(v, [0.05, 0.9995]))))
        )
        b[col] = a[col].values > t[col]
    ep = b["Pan-CK"] & ~b["CD45"]
    v = b["CD31"] & ~b["CD45"] & ~ep
    m = (b["CD68"] | b["CD163"]) & b["CD45"] & ~b["CD3e"] & ~ep
    f = b["SMA"] & ~b["CD45"] & ~ep & ~v
    return xy * float(mpp), ep, f, m, b["CD3e"] & b["CD8a"] & b["CD45"], v, t


def runs(cond, closed):
    if not len(cond) or not cond.any():
        return []
    if cond.all():
        return [len(cond)]
    if closed:
        cond = np.roll(cond, -np.flatnonzero(~cond)[0])
    d = np.diff(np.r_[0, cond, 0])
    return list(np.where(d == -1)[0] - np.where(d == 1)[0])


def analyze(
    platform,
    p,
    slide,
    xy,
    e,
    f,
    m,
    t,
    v,
    threshold,
    rad=30,
    band=50,
    teacher=None,
    P=199,
    edge_guard=False,
):
    rng = np.random.default_rng(
        int(hashlib.sha256((platform + slide).encode()).hexdigest()[:12], 16)
    )
    # all-cell support and epithelial fraction, never T-cell intensity
    xy = np.asarray(xy, float)
    ij = (xy[:, ::-1] / step).astype(int) + 5
    shape = tuple(ij.max(0) + 6)

    def hist(mask):
        h = np.zeros(shape, "f")
        np.add.at(h, tuple(ij[mask].T), 1)
        return h

    def smooth(h, sigma=1.65):
        return nd.gaussian_filter(h, sigma, mode="constant")

    density = smooth(hist(np.ones(len(xy), bool)))
    tissue = density >= 0.10
    frac = smooth(hist(e)) / np.maximum(0.01, density)
    tum = (frac >= 0.50) & tissue
    tum = nd.binary_closing(tum, iterations=1) & tissue
    lab, n = nd.label(tum)
    sz = np.bincount(lab.ravel())
    lab[sz[lab] < 35] = 0
    lab, n = nd.label(lab > 0)
    tum = lab > 0
    fraw = f.copy()
    if v.any() and f.any():
        f[f] = cKDTree(xy[v]).query(xy[f], distance_upper_bound=20)[0] >= 20
    nperi = fraw.sum() - f.sum()
    # suppress dense SMA/mesenchymal bundles, do not infer absence of muscularis from expression alone
    ff = smooth(hist(f), 3) / np.maximum(0.01, smooth(hist(np.ones(len(e), bool)), 3))
    f &= ff[tuple(ij.T)] < 0.70
    if platform == "Orion":
        f &= ~e
    reg = dict(
        platform=platform,
        patient=p,
        slide=slide,
        n_cells=len(e),
        n_epi=e.sum(),
        n_f_raw=fraw.sum(),
        n_perivascular=nperi,
        n_dense=fraw.sum() - nperi - f.sum(),
        n_f=f.sum(),
        n_m=m.sum(),
        n_t=t.sum(),
        n_v=v.sum(),
        n_components=n,
        **threshold,
    )
    if not n:
        return reg, [], [], []
    din = nd.distance_transform_edt(tum)
    dout, nearest = nd.distance_transform_edt(~tum, return_indices=True)
    owner = lab[tuple(nearest)]
    del nearest
    interior = tum & (din <= band / step) & tissue
    exterior = ~tum & (dout <= band / step) & tissue
    yx = tuple(ij.T)
    incell = interior[yx]
    outcell = exterior[yx]
    ids = owner[yx]

    def cnt(mask):
        return np.bincount(ids[mask], minlength=n + 1)

    ai = np.bincount(lab[interior], minlength=n + 1) * step**2
    ao = np.bincount(owner[exterior], minlength=n + 1) * step**2
    local = incell | outcell
    counts = [cnt(u & local) for u in [np.ones(len(e), bool), e, f, m, t]]
    ti = cnt(incell & t)
    to = cnt(outcell & t)
    # allocate each exterior cell to one component, condition null on its M/F counts and pooled sites
    order = np.flatnonzero(outcell & (m | f))
    groups = defaultdict(list)
    for j in order:
        groups[ids[j]].append(j)
    # Exclude contour points facing blank tissue, not biological gaps
    support = nd.distance_transform_edt(tissue) * step
    rows = []
    null = []
    gaps = []
    for k, sl in enumerate(nd.find_objects(lab), 1):
        if sl is None or min(ai[k], ao[k]) < 2000 or counts[0][k] < 30:
            continue
        if edge_guard and (
            (sl[0].start - 5) * step - xy[:, 1].min() < 60
            or xy[:, 1].max() - (sl[0].stop - 5) * step < 60
        ):
            continue
        paths = find_contours(np.pad(lab[sl] == k, 1).astype("f"), 0.5)
        xycont = []
        segments = []
        for path in paths:
            if len(path) < 5:
                continue
            cum = (
                np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
                * step
            )
            zc = np.arange(0, cum[-1], step)
            loc = np.stack(
                [np.interp(zc, cum, path[:, j]) + sl[j].start - 1 for j in range(2)], 1
            )
            ok = support[tuple(np.rint(loc).astype(int).T)] >= 20
            xycont.extend((loc[ok, ::-1] - 4.5) * step)
            segments.append(ok)
        if len(xycont) < 12:
            continue
        points = np.asarray(xycont)
        idx = np.asarray(groups[k], int)
        typ = f[idx]
        coord = xy[idx]
        ad = 0.0
        perm = np.zeros(P)
        if typ.any() and (~typ).any():
            ad = (
                cKDTree(coord[typ]).query(coord[~typ], distance_upper_bound=20)[0] <= 20
            ).mean()
            mat = cKDTree(points).sparse_distance_matrix(
                cKDTree(coord), rad, output_type="coo_matrix"
            )
            mat.data[:] = 1
            mat = mat.astype("float32").tocsr()
            tot = np.asarray(mat.sum(1)).ravel()
            num = mat @ typ.astype("f")
            both = (num > 0) & (num < tot)
            for start in range(0, P, 25):
                nperm = min(25, P - start)
                pats = rng.permuted(np.broadcast_to(typ, (nperm, len(typ))), axis=1)
                num = mat @ np.ascontiguousarray(pats.T, dtype="float32")
                perm[start : start + nperm] = ((num > 0) & (num < tot[:, None])).mean(0)
        else:
            both = np.zeros(len(points), bool)
        if teacher is not None:
            teacher.append((points, both))
        lengths = []
        gap = []
        base = 0
        for ok in segments:
            val = np.zeros(len(ok), bool)
            val[ok] = both[base : base + ok.sum()]
            base += ok.sum()
            lengths += runs(val, True)
            gap += runs(ok & ~val, True)
        gaps.extend((p, slide, k, i * step) for i in gap)
        whole, ec, fc, mc, tc = [int(x[k]) for x in counts]
        cv = both.mean()
        rows.append(
            dict(
                platform=platform,
                patient=p,
                slide=slide,
                nest=k,
                x_um=points[:, 0].mean(),
                y_um=points[:, 1].mean(),
                boundary_um=len(points) * step,
                coverage=cv,
                run_max_um=max(lengths, default=0) * step,
                gaps=len(gap),
                gap_max_um=max(gap, default=0) * step,
                gap_median_um=np.median(gap) * step if gap else 0,
                adjacency=ad,
                MF_pairs_possible=int(typ.any() and (~typ).any()),
                cells=whole,
                epi=ec / whole,
                CAF=fc / whole,
                TAM=mc / whole,
                CD8=tc / whole,
                MST=(ec * fc * mc) ** (1 / 3) / whole,
                area_in=ai[k],
                area_out=ao[k],
                cd8_in=ti[k],
                cd8_out=to[k],
                log_entry=np.log((ti[k] + 0.5) * ao[k] / (to[k] + 0.5) / ai[k]),
                null_mean=perm.mean() if P else None,
                excess=cv - perm.mean() if P else None,
            )
        )
        null.append(perm)
    return reg, rows, null, gaps
