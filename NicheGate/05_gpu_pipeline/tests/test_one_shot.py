"""End-to-end smoke test for one_shot_pc_runner (stream + delete-raw + handoff)."""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PIL import Image

import one_shot_pc_runner as runner
from ngio import sha, write


def _make_synthetic_slide(path: Path, size: int = 128) -> None:
    arr = np.full((size, size, 3), 235, dtype=np.uint8)
    arr[20:108, 20:108, :] = [190, 95, 130]
    Image.fromarray(arr).save(path)


def _make_synthetic_cells(path: Path, n: int = 1600, seed: int = 7) -> None:
    rng = np.random.default_rng(seed)
    # Create a dense epithelial nest centered at (320, 320) um surrounded by stroma + myeloid + CD8
    ang = rng.uniform(0, 2 * np.pi, n)
    rad = np.concatenate([rng.uniform(0, 120, n // 2), rng.uniform(125, 220, n - n // 2)])
    x = 320.0 + rad * np.cos(ang)
    y = 320.0 + rad * np.sin(ang)
    is_epi = rad <= 120.0
    is_caf = (~is_epi) & (rng.random(n) < 0.45)
    is_tam = (~is_epi) & (~is_caf) & (rng.random(n) < 0.45)
    is_cd8 = (~is_epi) & (~is_caf) & (~is_tam)
    rows = []
    for i in range(n):
        rows.append(
            {
                "X_centroid": round(float(x[i] / 0.5), 2),
                "Y_centroid": round(float(y[i] / 0.5), 2),
                "Pan-CK": 100.0 if is_epi[i] else 1.0,
                "CD45": 100.0 if (is_tam[i] or is_cd8[i]) else 1.0,
                "SMA": 100.0 if is_caf[i] else 1.0,
                "CD68": 100.0 if is_tam[i] else 1.0,
                "CD163": 100.0 if is_tam[i] else 1.0,
                "CD3e": 100.0 if is_cd8[i] else 1.0,
                "CD8a": 100.0 if is_cd8[i] else 1.0,
                "CD31": 1.0,
            }
        )
    import pandas as pd

    pd.DataFrame(rows).to_csv(path, index=False)


def test_one_shot_stream_delete_and_handoff(tmp_path: Path):
    src = tmp_path / "remote_src"
    src.mkdir()
    manifests = tmp_path / "manifests"
    manifests.mkdir()
    root = tmp_path / "work"
    handoff = tmp_path / "handoff"

    orion_rows = []
    cell_rows = []
    for i in range(4):
        slide = f"SYN0{i+1}"
        pt = f"PT0{i+1}"
        he = src / f"{slide}.png"
        csv_f = src / f"{slide}.csv"
        _make_synthetic_slide(he, size=128)
        _make_synthetic_cells(csv_f, n=600, seed=10 + i)
        orion_rows.append(
            dict(
                cohort="synthetic",
                patient=pt,
                slide=slide,
                file=he.name,
                url="https://example.invalid/" + he.name,
                size=str(he.stat().st_size),
                sha256=sha(he),
                etag="",
                mpp="5.0",
                site="S1",
                site_fold="0",
                tissue="primary",
                clinical_release="1",
            )
        )
        cell_rows.append(
            dict(
                cohort="synthetic",
                patient=pt,
                slide=slide,
                file=csv_f.name,
                url="https://example.invalid/" + csv_f.name,
                size=str(csv_f.stat().st_size),
                sha256=sha(csv_f),
                etag="",
                mpp="0.5",
                site="S1",
                site_fold="0",
                tissue="primary",
                clinical_release="1",
            )
        )
    write(manifests / "Orion.tsv", orion_rows)
    write(manifests / "Orion_cells.tsv", cell_rows)

    def fake_download(row, dest):
        dest.mkdir(parents=True, exist_ok=True)
        target = dest / row["file"]
        target.write_bytes((src / row["file"]).read_bytes())
        return dict(row, sha256=sha(target), size=target.stat().st_size)

    with patch.object(runner, "_download_with_retry", side_effect=fake_download):
        man_out, _ = runner.run_orion_streaming(
            manifests,
            root,
            encoders=["toy"],
            dev="cpu",
            amp="off",
            batch=16,
            num_workers=0,
            slide_cache_mb=64,
            delete_raw=True,
            orion_limit=4,
            gate1_perms=0,
        )
        # Verify raw files were deleted immediately after caching!
        for r in orion_rows:
            assert not (root / "raw" / "Orion" / r["file"]).exists()
            assert (root / "cache" / "toy" / "Orion" / f"{r['slide']}.npz").is_file()
            assert (root / "labels" / f"{r['slide']}.tsv").is_file()
            assert (root / "orion40_qc_thumbs" / f"{r['slide']}.png").is_file()

        assert man_out.is_file()
        pkg = runner.package_handoff(root, handoff)
        assert (pkg / "SHA256SUMS_pc_run.tsv").is_file()
        assert (pkg / "orion40_alignment_qc.tsv").is_file()
        assert not (pkg / "cache").exists()
        assert not (pkg / "raw").exists()
