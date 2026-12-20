"""Convert paired mIF cells to paired H&E tile targets. All transforms are physical-to-physical."""

import argparse
import numpy as np
from ngio import *
from spatial_engine import classify, analyze


def targets(data, slide, patient, affine, side=200):
    xy, e, f, m, t, v, g = data
    teacher = []
    f = f.copy()
    # Suppress CD8 entirely on this code path. Counts are used only in Phase 1 analysis.
    analyze(
        "Orion",
        patient,
        slide,
        xy,
        e,
        f,
        m,
        np.zeros_like(t),
        v,
        g,
        teacher=teacher,
        P=0,
    )
    if not teacher:
        raise ValueError(f"no valid epithelial interface in {slide}")

    def cells_to_grid(points):
        return np.floor((points @ affine[:, :2].T + affine[:, 2]) / side).astype(
            np.int64
        )

    grid = cells_to_grid(xy)
    where, back = np.unique(grid, axis=0, return_inverse=True)
    back = back.ravel()
    counts = np.bincount(back)
    a = np.stack([np.bincount(back, weights=k) / counts for k in (e, f, m)])
    ab = np.cbrt(np.prod(a, axis=0))
    pts = cells_to_grid(np.vstack([q for q, y in teacher]))
    key, idx = np.unique(pts, axis=0, return_inverse=True)
    idx = idx.ravel()
    num = np.bincount(idx, weights=np.concatenate([y for q, y in teacher]))
    den = np.bincount(idx)
    labels = {tuple(k): (n, d) for k, n, d in zip(key, num, den)}
    rows = []
    for (i, j), n, abundance in zip(where, counts, ab):
        if i < 0 or j < 0 or n < 20:
            continue
        hits, boundary = labels.get((i, j), (0, 0))
        if 0 < boundary < 5:
            continue
        rows.append(
            dict(
                slide=slide,
                patient=patient,
                x_um=(i + 0.5) * side,
                y_um=(j + 0.5) * side,
                interface=int(boundary > 0),
                structure=hits / max(1, boundary),
                abundance=abundance,
                boundary_um=10 * boundary,
                cells=n,
            )
        )
    return rows


def generate(man, cells, registration, dest):
    reg = {r["slide"]: r for r in read(registration)}
    dest = Path(dest)
    dest.mkdir(exist_ok=True, parents=True)
    for r in manifest(man):
        tr = reg[r["slide"]]
        if tr["verified"] != "1" or tr["patient"] != r["patient"]:
            raise ValueError("review registration for " + r["slide"])
        matrix = np.array([float(tr[k]) for k in "abcdef"]).reshape(2, 3)
        if not np.isfinite(matrix).all() or abs(np.linalg.det(matrix[:, :2])) < 1e-6:
            raise ValueError("invalid affine")
        path = Path(cells) / r["file"]
        digest = check(path, r)
        rows = targets(
            classify(path, float(r["mpp"])), r["slide"], r["patient"], matrix
        )
        if not any(y["interface"] for y in rows):
            raise ValueError("no positive training tiles")
        write(dest / (r["slide"] + ".tsv"), rows)
        (dest / (r["slide"] + ".json")).write_text(
            json.dumps(
                dict(
                    cell_sha256=digest,
                    transform=tr,
                    positive=sum(y["interface"] for y in rows),
                )
            )
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for s in ["manifest", "cells", "registration", "dest"]:
        p.add_argument(s, type=Path)
    a = p.parse_args()
    generate(a.manifest, a.cells, a.registration, a.dest)
