from ngio import *
import numpy as np
from scipy.spatial import cKDTree
import torch
from torch import nn
from torch.nn import functional as F
from sklearn.model_selection import GroupKFold
from scipy.stats import spearmanr


def graph(xy):
    dist, nb = cKDTree(xy).query(xy, k=9, distance_upper_bound=325)
    valid = np.isfinite(dist)
    nb[~valid] = np.broadcast_to(np.arange(len(xy))[:, None], nb.shape)[~valid]
    return torch.from_numpy(nb).long(), torch.from_numpy(valid)


class Niche(nn.Module):
    def __init__(self, dim, arch="gat", width=96, local_only=False):
        super().__init__()
        self.arch = arch
        self.local_only = local_only
        self.emb = nn.Sequential(nn.LayerNorm(dim), nn.Linear(dim, width), nn.GELU())
        self.fuse = nn.Linear(width * (1 if local_only else 2), width)
        self.q = nn.Linear(width, width)
        self.k = nn.Linear(width, width)
        self.v = nn.Linear(width, width)
        self.attn = nn.Sequential(nn.Linear(width, 48), nn.Tanh(), nn.Linear(48, 1))
        self.norm = nn.LayerNorm(width)
        self.head = nn.Sequential(
            nn.Linear(width, 48), nn.GELU(), nn.Dropout(0.15), nn.Linear(48, 5)
        )

    def forward(self, x, nb, valid):
        h = self.emb(x)
        h = self.fuse(h[:, 0] if self.local_only else h.flatten(1))
        if self.arch == "gat":
            alpha = (self.q(h)[:, None] * self.k(h)[nb]).sum(-1) / h.size(-1) ** 0.5
            alpha = alpha.masked_fill(~valid, -1e4).softmax(1)
            h = self.norm(h + (alpha[:, :, None] * self.v(h)[nb]).sum(1))
        if self.arch == "abmil":
            a = self.attn(h).softmax(0)
            h = self.norm((h * a).sum(0, keepdim=True)).expand_as(h)
        y = self.head(h)
        return y[:, :2].sigmoid(), y[:, 2:4].clamp(-6, 2), y[:, 4]


def objective(pred, tgt, mode, abmil):
    mean, logvar, logit = pred
    mask = tgt[:, 2] >= 0
    if not mask.any():
        raise ValueError("no reviewed tiles")
    pos = tgt[:, 2] > 0
    if abmil:
        if not pos.any():
            raise ValueError("no labelled interface in bag")
        tgt = torch.stack(
            [tgt[pos, 0].mean(), tgt[mask, 1].mean(), tgt[mask, 2].mean()]
        )[None]
        mask = pos = torch.ones(1, dtype=torch.bool, device=tgt.device)
        mean = mean[:1]
        logvar = logvar[:1]
        logit = logit[:1]
    loss = F.binary_cross_entropy_with_logits(logit[mask], tgt[mask, 2])
    for j, good in enumerate([pos, mask]):
        if mode == ["abundance", "structure"][j] or not good.any():
            continue
        err = mean[good, j] - tgt[good, j]
        lv = logvar[good, j]
        loss = loss + 0.5 * (lv + err.square() * torch.exp(-lv)).mean()
    return loss


def load(row, cache, labels=None, encoder=None):
    with np.load(Path(cache) / (row["slide"] + ".npz"), allow_pickle=False) as z:
        x = z["features"]
        xy = z["xy"]
        name = str(z["encoder"])
        if row.get("sha256") and str(z["source_sha256"]) != row["sha256"]:
            raise ValueError("cache SHA256 mismatch")
        if encoder is not None and name != encoder:
            raise ValueError("encoder mismatch")
        if (
            str(z["patient"]) != row["patient"]
            or z["side"] != 200
            or z["context"] != 800
        ):
            raise ValueError("cache mismatch")
    if len(x) != len(xy) or x.ndim != 3 or x.shape[1] != 2 or not np.isfinite(x).all():
        raise ValueError("invalid features")
    y = None
    if labels:
        lab = read(Path(labels) / (row["slide"] + ".tsv"))
        if any(
            i["patient"] != row["patient"] or i["slide"] != row["slide"] for i in lab
        ):
            raise ValueError("label mismatch")
        lookup = {
            (float(i["x_um"]), float(i["y_um"])): [
                float(i[k]) for k in ["structure", "abundance", "interface"]
            ]
            for i in lab
        }
        if len(lookup) != len(lab):
            raise ValueError("duplicate label")
        y = np.array([lookup.get(tuple(i), [0, 0, -1]) for i in xy], dtype="f")
        if not (y[:, 2] > 0).any() or not np.isfinite(y).all():
            raise ValueError("no paired interface labels")
    return x, xy, y, name


def predict(model, x, xy, device, maxnodes=8192):
    model.eval()
    nb, valid = graph(xy)
    pred = []
    with torch.no_grad():
        if model.arch == "abmil":
            maxnodes = len(x)
        for off in range(0, len(x), maxnodes):
            # Exact one-hop halo. Avoid seams when slides exceed GPU memory.
            ii = np.arange(off, min(off + maxnodes, len(x)))
            allids, inv = np.unique(
                np.r_[ii, nb[ii].numpy().ravel()], return_inverse=True
            )
            block = torch.arange(len(allids))[:, None].repeat(1, nb.shape[1])
            mask = torch.zeros_like(block, dtype=torch.bool)
            mask[:, 0] = True
            block[inv[: len(ii)]] = torch.from_numpy(
                inv[len(ii) :].reshape(len(ii), -1)
            )
            mask[inv[: len(ii)]] = valid[ii]
            mean, lv, logit = model(
                torch.from_numpy(x[allids]).float().to(device),
                block.to(device),
                mask.to(device),
            )
            pred.append(
                torch.cat([mean, lv.exp(), logit.sigmoid()[:, None]], 1)
                .cpu()
                .numpy()[inv[: len(ii)]]
            )
    return np.vstack(pred)


def inputs(rows, cache, labels):
    return {
        r["slide"]: {
            "cache": sha(Path(cache) / (r["slide"] + ".npz")),
            "labels": sha(Path(labels) / (r["slide"] + ".tsv")),
        }
        for r in rows
    }


def train(
    rows,
    cache,
    labels,
    dest,
    device="cpu",
    epochs=15,
    folds=5,
    arch="gat",
    control="aligned",
    mode="joint",
    local_only=False,
    seed=20261220,
    maxnodes=4096,
):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    dest = Path(dest)
    dest.mkdir(exist_ok=True, parents=True)
    if (dest / "lock.json").exists():
        raise FileExistsError("locked model, select a new run directory")
    names = [r["patient"] for r in rows]
    enc = None
    dim = 0
    if min(folds, len(set(names))) < 2:
        raise ValueError("need at least two patient groups")
    for r in rows:
        x, xy, y, enc = load(r, cache, labels, enc)
        if dim and x.shape[-1] != dim:
            raise ValueError("feature dimension mismatch")
        dim = x.shape[-1]
    cfg = dict(dim=dim, arch=arch, local_only=local_only)
    oof = []
    scores = []
    foldmap = []
    weights = []
    for f, (tr, va) in enumerate(GroupKFold(folds).split(rows, groups=names)):
        assert not set(np.array(names)[tr]) & set(np.array(names)[va])
        net = Niche(**cfg).to(device)
        opt = torch.optim.AdamW(net.parameters(), lr=3e-4)
        sources = {}
        for i in tr:
            donors = [j for j in tr if names[j] != names[i]]
            if control == "mismatch" and not donors:
                raise ValueError("need distinct training donors")
            sources[i] = rng.choice(donors) if control == "mismatch" else i
            foldmap.append(
                dict(
                    fold=f,
                    role="train",
                    patient=names[i],
                    slide=rows[i]["slide"],
                    target_source=names[sources[i]],
                )
            )
        for epoch in range(epochs):
            net.train()
            for i in rng.permutation(tr):
                x, xy, y, _ = load(rows[i], cache, labels, enc)
                if control == "mismatch":
                    target = load(rows[sources[i]], cache, labels, enc)[2]
                    target = target[target[:, 2] >= 0]
                    y = target[rng.integers(0, len(target), size=len(y))].copy()
                    y[0] = target[target[:, 2] > 0][0]
                if len(x) > maxnodes:
                    center = xy[rng.choice(np.flatnonzero(y[:, 2] > 0))]
                    ids = cKDTree(xy).query(center, k=maxnodes)[1]
                    x, xy, y = x[ids], xy[ids], y[ids]
                if control == "shuffle":
                    xy = xy[rng.permutation(len(xy))]
                nb, valid = graph(xy)
                opt.zero_grad(set_to_none=True)
                pred = net(
                    torch.from_numpy(x).float().to(device),
                    nb.to(device),
                    valid.to(device),
                )
                loss = objective(
                    pred, torch.from_numpy(y).to(device), mode, arch == "abmil"
                )
                if not torch.isfinite(loss):
                    raise ValueError("non-finite loss")
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
        fn = dest / f"fold_{f}.pt"
        torch.save(net.cpu().state_dict(), fn)
        weights.append({"file": fn.name, "sha256": sha(fn)})
        net.to(device)
        for i in va:
            r = rows[i]
            foldmap.append(
                dict(
                    fold=f,
                    role="test",
                    patient=names[i],
                    slide=r["slide"],
                    target_source=names[i],
                )
            )
            x, xy, y, _ = load(r, cache, labels, enc)
            pr = predict(net, x, xy, device)
            for k in np.flatnonzero(y[:, 2] >= 0):
                oof.append(
                    dict(
                        fold=f,
                        patient=names[i],
                        slide=r["slide"],
                        x=xy[k, 0],
                        y=xy[k, 1],
                        actual=y[k, 0],
                        pred=pr[k, 0],
                        abundance=y[k, 1],
                        pred_abundance=pr[k, 1],
                        interface=y[k, 2],
                        prob=pr[k, 4],
                        var=pr[k, 2],
                    )
                )
    for p in sorted(set(names)):
        a = [r for r in oof if r["patient"] == p and r["interface"] > 0]
        b = np.array([r["actual"] for r in a])
        c = np.array([r["pred"] for r in a])
        rho = (
            spearmanr(b, c).statistic
            if len(b) > 2 and np.ptp(c) > 0 and np.ptp(b) > 0
            else np.nan
        )
        scores.append(dict(patient=p, n=len(b), rho=rho, mae=np.abs(b - c).mean()))
    write(dest / "folds.tsv", foldmap)
    write(dest / "oof.tsv", oof)
    write(dest / "oof_patient.tsv", scores)
    rho = np.array([r["rho"] for r in scores])
    rho = rho[np.isfinite(rho)]
    metrics = {
        "n_informative": len(rho),
        "mean_rho": float(rho.mean()) if len(rho) else None,
        "ci": np.quantile(
            rng.choice(rho, (2000, len(rho))).mean(1), [0.025, 0.975]
        ).tolist()
        if len(rho)
        else None,
    }
    lock = dict(
        inputs=inputs(rows, cache, labels),
        model=cfg,
        encoder=enc,
        control=control,
        mode=mode,
        weights=weights,
        seed=seed,
        epochs=epochs,
        metrics=metrics,
        train_patients=sorted(set(names)),
        torch_version=str(torch.__version__),
    )
    (dest / "lock.json").write_text(json.dumps(lock, indent=2))
    return lock
