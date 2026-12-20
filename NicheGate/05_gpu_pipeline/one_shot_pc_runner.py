"""One-shot streaming PC GPU runner for NicheGate (Windows RTX 5070 Ti optimized).

Downloads one slide/pair at a time, extracts dual-encoder FP16 tile features
(phikon-v2 + resnet50 by default), runs full 40-patient Orion Gate 1 & spatial
label generation, immediately deletes raw WSI/CSV files to keep peak disk tiny,
trains all spatial GNN models + ablations, runs multi-center clinical inference,
and exports a compact handoff bundle ready to push back to COSMOS340/exchange.
"""

from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
import requests

from ngio import check, manifest, read, sha, write
from spatial_engine import analyze, classify
from tiles import (
    DEFAULT_BATCH,
    DEFAULT_CACHE_MB,
    DEFAULT_WORKERS,
    AdaptiveEncoder,
    Slide,
    device_name,
    encoder as build_encoder,
    extract,
)

HERE = Path(__file__).resolve().parent


def _download_with_retry(row: dict, dest: Path, retries: int = 4) -> dict:
    from importlib import import_module

    dl_mod = import_module("01_download_manifest_wsi")
    last_err: Exception | None = None
    for i in range(retries):
        try:
            return dl_mod.download(row, dest)
        except (requests.RequestException, OSError) as exc:
            last_err = exc
            if i == retries - 1:
                raise
            time.sleep(2**i)
    assert last_err is not None
    raise last_err


def _append_receipt(receipt_path: Path, item: dict) -> None:
    rows = manifest(receipt_path) if receipt_path.is_file() else []
    rows = [r for r in rows if r["slide"] != item["slide"]]
    rows.append(item)
    tmp = receipt_path.with_suffix(".tmp")
    write(tmp, rows)
    tmp.replace(receipt_path)


def _append_tsv(path: Path, row: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    exists = path.is_file() and path.stat().st_size > 0
    cols = list(row.keys())
    if exists:
        with path.open("r", encoding="utf-8", newline="") as fh:
            cols = next(csv.reader(fh, delimiter="\t"))
    with path.open("a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        if not exists:
            w.writeheader()
        w.writerow(row)


def _safe_unlink(path: Path) -> None:
    for p in (path, path.with_suffix(path.suffix + ".part")):
        try:
            if p.exists():
                p.unlink()
        except OSError:
            pass


def _cache_valid(npz_path: Path, enc_name: str, amp: str, patient: str) -> bool:
    if not npz_path.is_file():
        return False
    try:
        with np.load(npz_path, allow_pickle=False) as z:
            return (
                str(z["encoder"]) == enc_name
                and str(z["amp"]) == amp
                and str(z["patient"]) == patient
                and z["features"].ndim == 3
                and len(z["xy"]) > 0
                and np.isfinite(z["features"]).all()
            )
    except Exception:
        return False


def _save_orion_qc_thumb(
    sl: Slide, xy_um: np.ndarray, e_mask: np.ndarray, out_png: Path
) -> dict:
    """Save compact alignment QC thumbnail and return physical extent overlap stats."""
    w_um = sl.w * sl.mpp
    h_um = sl.h * sl.mpp
    xmin, ymin = float(xy_um[:, 0].min()), float(xy_um[:, 1].min())
    xmax, ymax = float(xy_um[:, 0].max()), float(xy_um[:, 1].max())
    in_bounds = float(
        np.mean(
            (xy_um[:, 0] >= 0)
            & (xy_um[:, 0] <= w_um)
            & (xy_um[:, 1] >= 0)
            & (xy_um[:, 1] <= h_um)
        )
    )
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    step = max(1, len(xy_um) // 15000)
    pts = xy_um[::step]
    em = e_mask[::step]
    ax.scatter(pts[~em, 0], pts[~em, 1], s=0.4, c="#8C96A0", alpha=0.35, label="Stroma/Other")
    ax.scatter(pts[em, 0], pts[em, 1], s=0.5, c="#D64550", alpha=0.45, label="Epithelial")
    ax.plot([0, w_um, w_um, 0, 0], [0, 0, h_um, h_um, 0], color="#1B4F72", lw=1.0, ls="--", label="H&E bounds")
    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.set_title(f"{out_png.stem} | in-bounds={in_bounds*100:.1f}%", fontsize=8)
    ax.set_xlabel("X (µm)", fontsize=7)
    ax.set_ylabel("Y (µm)", fontsize=7)
    ax.legend(fontsize=6, markerscale=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    return dict(
        he_w_um=round(w_um, 1),
        he_h_um=round(h_um, 1),
        cell_xmin_um=round(xmin, 1),
        cell_xmax_um=round(xmax, 1),
        cell_ymin_um=round(ymin, 1),
        cell_ymax_um=round(ymax, 1),
        in_bounds_frac=round(in_bounds, 5),
    )


def _extract_encoders_for_slide(
    sl: Slide,
    row: dict,
    digest: str,
    encoders: list[str],
    loaded_encoders: dict[str, AdaptiveEncoder],
    root: Path,
    cohort: str,
    dev: str,
    amp: str,
    batch: int,
    num_workers: int,
) -> None:
    for enc_name in encoders:
        cache_dir = root / "cache" / enc_name / cohort
        cache_dir.mkdir(parents=True, exist_ok=True)
        out = cache_dir / f"{row['slide']}.npz"
        eff_amp = amp if (dev == "cuda" and enc_name != "toy") else "off"
        if _cache_valid(out, enc_name, eff_amp, row["patient"]):
            continue
        if enc_name not in loaded_encoders:
            loaded_encoders[enc_name] = AdaptiveEncoder(
                build_encoder(enc_name, dev, eff_amp), batch
            )
        enc = loaded_encoders[enc_name]
        xy, v = extract(sl, enc, batch, num_workers=num_workers)
        tmp = out.with_suffix(".tmp")
        with tmp.open("wb") as dest:
            np.savez(
                dest,
                features=v,
                xy=xy,
                encoder=enc_name,
                amp=eff_amp,
                batch_limit=enc.limit,
                source_sha256=digest,
                mpp=sl.mpp,
                side=200,
                context=800,
                patient=row["patient"],
            )
        tmp.replace(out)
        print(
            f"[extract] {cohort}/{row['slide']} {enc_name} shape={v.shape} amp={eff_amp} batch_limit={enc.limit}",
            flush=True,
        )


def _filter_cohort_rows(cohort: str, rows: list[dict], manifests_dir: Path, all_slides: bool) -> list[dict]:
    if all_slides or cohort == "Orion":
        return rows
    if cohort == "CPTAC":
        clin_path = manifests_dir / "CPTAC_clinical.tsv"
        if clin_path.is_file():
            keep_pts = {r["patient"] for r in read(clin_path)}
            return [r for r in rows if r["patient"] in keep_pts]
    if cohort in ("MISSONI", "BRAF"):
        prim = [r for r in rows if (r.get("tissue") or "").lower() == "primary"]
        if prim:
            return prim
    return rows


def run_orion_streaming(
    manifests_dir: Path,
    root: Path,
    encoders: list[str],
    dev: str,
    amp: str,
    batch: int,
    num_workers: int,
    slide_cache_mb: int,
    delete_raw: bool,
    orion_limit: int | None,
    gate1_perms: int,
) -> tuple[Path, Path]:
    from make_labels import targets

    orion_rows = manifest(manifests_dir / "Orion.tsv")[:orion_limit]
    cell_rows = manifest(manifests_dir / "Orion_cells.tsv")[:orion_limit]
    cell_by_slide = {r["slide"]: r for r in cell_rows}

    raw_he = root / "raw" / "Orion"
    raw_cells = root / "raw" / "Orion_cells"
    labels_dir = root / "labels"
    gate1_dir = root / "orion40_gate1"
    thumbs_dir = root / "orion40_qc_thumbs"
    for d in (raw_he, raw_cells, labels_dir, gate1_dir, thumbs_dir):
        d.mkdir(parents=True, exist_ok=True)

    loaded_encoders: dict[str, AdaptiveEncoder] = {}
    verified_he_rows: list[dict] = []
    verified_cell_rows: list[dict] = []
    reg_rows: list[dict] = []
    gate1_nests_all: list[dict] = []
    gate1_regions_all: list[dict] = []
    gate1_summary_rows: list[dict] = []

    affine = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=float)
    align_qc_path = root / "orion40_alignment_qc.tsv"
    skipped_path = root / "skipped_slides.tsv"

    for idx, he_row in enumerate(orion_rows, 1):
        slide = he_row["slide"]
        patient = he_row["patient"]
        cell_row = cell_by_slide[slide]
        label_tsv = labels_dir / f"{slide}.tsv"
        label_json = labels_dir / f"{slide}.json"
        g1_marker = gate1_dir / f"{slide}_done.json"

        all_cached = (
            label_tsv.is_file()
            and label_json.is_file()
            and g1_marker.is_file()
            and all(
                _cache_valid(
                    root / "cache" / enc / "Orion" / f"{slide}.npz",
                    enc,
                    amp if (dev == "cuda" and enc != "toy") else "off",
                    patient,
                )
                for enc in encoders
            )
        )
        if all_cached:
            print(f"[Orion {idx}/{len(orion_rows)}] {slide} already complete, skipping.", flush=True)
            meta = json.loads(g1_marker.read_text())
            verified_he_rows.append(meta["he_row"])
            verified_cell_rows.append(meta["cell_row"])
            reg_rows.append(meta["reg_row"])
            continue

        print(f"[Orion {idx}/{len(orion_rows)}] Streaming {slide} ({patient})...", flush=True)
        try:
            v_he = _download_with_retry(he_row, raw_he)
            _append_receipt(raw_he / "verified.tsv", v_he)
            v_cell = _download_with_retry(cell_row, raw_cells)
            _append_receipt(raw_cells / "verified.tsv", v_cell)

            he_path = raw_he / v_he["file"]
            cell_path = raw_cells / v_cell["file"]

            # 1. Classify cells once and run BOTH full Gate 1 (with CD8!) and CD8-free tile targets
            cell_data = classify(cell_path, float(v_cell["mpp"]))
            xy, e, f, m, t, v, g = cell_data

            reg_dict, nests_slide, null_slide, _gaps = analyze(
                "Orion",
                patient,
                slide,
                xy,
                e,
                f,
                m,
                t,
                v,
                g,
                P=gate1_perms,
            )
            regs_slide = [reg_dict] if isinstance(reg_dict, dict) and reg_dict else []
            if nests_slide:
                write(gate1_dir / f"{slide}_nests.tsv", nests_slide)
                gate1_nests_all.extend(nests_slide)
            if regs_slide:
                write(gate1_dir / f"{slide}_regions.tsv", regs_slide)
                gate1_regions_all.extend(regs_slide)
            if gate1_perms > 0 and null_slide:
                np.save(gate1_dir / f"{slide}_perm.npy", np.asarray(null_slide, dtype=np.float32))

            # 2. Generate CD8-free spatial training labels (identity physical-to-physical Orion grid)
            lbl_rows = targets(cell_data, slide, patient, affine)
            if not any(y["interface"] for y in lbl_rows):
                raise ValueError(f"no positive interface tiles in {slide}")
            write(label_tsv, lbl_rows)

            reg_row = dict(
                slide=slide,
                patient=patient,
                mpp=str(v_he["mpp"]),
                verified="1",
                a="1",
                b="0",
                c="0",
                d="0",
                e="1",
                f="0",
            )
            label_json.write_text(
                json.dumps(
                    dict(
                        cell_sha256=v_cell["sha256"],
                        transform=reg_row,
                        positive=sum(y["interface"] for y in lbl_rows),
                    ),
                    indent=2,
                )
            )

            # 3. Open H&E once: save alignment QC thumbnail + extract all encoders
            sl = Slide(he_path, v_he.get("mpp"), slide_cache_mb)
            try:
                qc = _save_orion_qc_thumb(sl, xy, e, thumbs_dir / f"{slide}.png")
                _append_tsv(align_qc_path, dict(slide=slide, patient=patient, n_cells=len(xy), n_tiles=len(lbl_rows), **qc))
                _extract_encoders_for_slide(
                    sl,
                    v_he,
                    v_he["sha256"],
                    encoders,
                    loaded_encoders,
                    root,
                    "Orion",
                    dev,
                    amp,
                    batch,
                    num_workers,
                )
            finally:
                sl.close()

            g1_marker.write_text(
                json.dumps(
                    dict(
                        slide=slide,
                        patient=patient,
                        n_cells=len(xy),
                        n_nests=len(nests_slide),
                        n_label_tiles=len(lbl_rows),
                        he_row=v_he,
                        cell_row=v_cell,
                        reg_row=reg_row,
                    ),
                    indent=2,
                )
            )
            gate1_summary_rows.append(
                dict(slide=slide, patient=patient, n_cells=len(xy), n_nests=len(nests_slide), n_tiles=len(lbl_rows))
            )
            verified_he_rows.append(v_he)
            verified_cell_rows.append(v_cell)
            reg_rows.append(reg_row)

            # 4. Delete raw H&E and raw CSV immediately after atomic verification
            if delete_raw:
                _safe_unlink(he_path)
                _safe_unlink(cell_path)
                print(f"[cleanup] Deleted raw Orion files for {slide}", flush=True)
            gc.collect()
        except Exception as exc:
            print(f"[WARN] Skipping Orion {slide}: {exc}", flush=True)
            if delete_raw:
                _safe_unlink(raw_he / he_row["file"])
                _safe_unlink(raw_cells / cell_row["file"])
            _append_tsv(
                skipped_path,
                dict(cohort="Orion", slide=slide, patient=patient, error=str(exc).replace("\n", " ")[:300]),
            )
            continue

    reviewed_dir = root / "reviewed"
    reviewed_dir.mkdir(parents=True, exist_ok=True)
    orion_manifest_out = reviewed_dir / "Orion.tsv"
    reg_out = root / "registration_verified.tsv"
    write(orion_manifest_out, verified_he_rows)
    write(reviewed_dir / "Orion_cells.tsv", verified_cell_rows)
    write(reg_out, reg_rows)
    if gate1_summary_rows:
        write(gate1_dir / "orion40_slide_summary.tsv", gate1_summary_rows)
    if gate1_nests_all:
        write(gate1_dir / "orion40_all_nests.tsv", gate1_nests_all)
    if gate1_regions_all:
        write(gate1_dir / "orion40_all_regions.tsv", gate1_regions_all)

    # Free GPU memory before training
    loaded_encoders.clear()
    gc.collect()
    try:
        import torch

        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    except Exception:
        pass
    return orion_manifest_out, reg_out


def run_orion_training(
    orion_manifest: Path,
    root: Path,
    encoders: list[str],
    dev: str,
    epochs: int,
    folds: int,
    run_ablations: bool,
) -> None:
    from run_pipeline import gate2

    def _run_py(*args):
        print(">", *map(str, args), flush=True)
        subprocess.run([sys.executable, *map(str, args)], check=True)

    for enc in encoders:
        cache = root / "cache" / enc / "Orion"
        base = root / "models" / enc
        for control in ("aligned", "shuffle", "mismatch"):
            dest = base / control
            if (dest / "lock.json").is_file():
                continue
            _run_py(
                HERE / "03_train_spatial_niche_gnn.py",
                orion_manifest,
                cache,
                root / "labels",
                dest,
                "--control",
                control,
                "--epochs",
                str(epochs),
                "--folds",
                str(folds),
                "--device",
                dev,
            )
        gate2(base)

    if run_ablations and encoders:
        primary = encoders[0]
        cache = root / "cache" / primary / "Orion"
        abl_specs = [
            ("abmil", ["--arch", "abmil"]),
            ("abundance", ["--mode", "abundance"]),
            ("structure", ["--mode", "structure"]),
            ("local", ["--local-only"]),
        ]
        for name, extra in abl_specs:
            dest = root / "ablations" / primary / name
            if (dest / "lock.json").is_file():
                continue
            _run_py(
                HERE / "03_train_spatial_niche_gnn.py",
                orion_manifest,
                cache,
                root / "labels",
                dest,
                "--epochs",
                str(epochs),
                "--folds",
                str(folds),
                "--device",
                dev,
                *extra,
            )


def run_external_cohort_streaming(
    cohort: str,
    manifests_dir: Path,
    root: Path,
    encoders: list[str],
    dev: str,
    amp: str,
    batch: int,
    num_workers: int,
    slide_cache_mb: int,
    delete_raw: bool,
    all_slides: bool,
    limit: int | None,
) -> None:
    rows = _filter_cohort_rows(cohort, manifest(manifests_dir / f"{cohort}.tsv"), manifests_dir, all_slides)[:limit]
    raw_dir = root / "raw" / cohort
    raw_dir.mkdir(parents=True, exist_ok=True)
    skipped_path = root / "skipped_slides.tsv"

    loaded_encoders: dict[str, AdaptiveEncoder] = {}
    verified_rows: list[dict] = []

    for idx, row in enumerate(rows, 1):
        slide = row["slide"]
        patient = row["patient"]
        all_cached = all(
            _cache_valid(
                root / "cache" / enc / cohort / f"{slide}.npz",
                enc,
                amp if (dev == "cuda" and enc != "toy") else "off",
                patient,
            )
            for enc in encoders
        )
        if all_cached:
            verified_rows.append(row)
            continue

        print(f"[{cohort} {idx}/{len(rows)}] Streaming {slide} ({patient})...", flush=True)
        try:
            v_row = _download_with_retry(row, raw_dir)
            _append_receipt(raw_dir / "verified.tsv", v_row)
            img_path = raw_dir / v_row["file"]
            sl = Slide(img_path, v_row.get("mpp"), slide_cache_mb)
            try:
                _extract_encoders_for_slide(
                    sl,
                    v_row,
                    v_row["sha256"],
                    encoders,
                    loaded_encoders,
                    root,
                    cohort,
                    dev,
                    amp,
                    batch,
                    num_workers,
                )
            finally:
                sl.close()
            verified_rows.append(v_row)
            if delete_raw:
                _safe_unlink(img_path)
            gc.collect()
        except Exception as exc:
            print(f"[WARN] Skipping {cohort}/{slide}: {exc}", flush=True)
            if delete_raw:
                _safe_unlink(raw_dir / row["file"])
            _append_tsv(
                skipped_path,
                dict(cohort=cohort, slide=slide, patient=patient, error=str(exc).replace("\n", " ")[:300]),
            )
            continue

    loaded_encoders.clear()
    gc.collect()
    if not verified_rows:
        print(f"[WARN] No verified slides for {cohort}, skipping inference.", flush=True)
        return

    rev_man = root / "reviewed" / f"{cohort}.tsv"
    write(rev_man, verified_rows)
    clin_src = manifests_dir / f"{cohort}_clinical.tsv"

    for enc in encoders:
        model_dir = root / "models" / enc / "aligned"
        if not (model_dir / "lock.json").is_file():
            continue
        dest = root / "external" / enc / cohort
        cmd = [
            sys.executable,
            str(HERE / "04_infer_multicenter_clinical.py"),
            str(rev_man),
            str(root / "cache" / enc / cohort),
            str(model_dir),
            str(dest),
            "--device",
            dev,
        ]
        if clin_src.is_file():
            cmd += ["--clinical", str(clin_src)]
        print(">", *cmd, flush=True)
        subprocess.run(cmd, check=True)


def package_handoff(root: Path, out_dir: Path) -> Path:
    """Copy all lightweight results, tables, weights, QC thumbnails and manifests (excludes GB feature caches & raw WSIs)."""
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    copy_items = [
        "smoke_gpu.json",
        "packages.txt",
        "nvidia-smi.txt",
        "orion40_alignment_qc.tsv",
        "registration_verified.tsv",
        "skipped_slides.tsv",
        "orion40_gate1",
        "orion40_qc_thumbs",
        "reviewed",
        "models",
        "ablations",
        "external",
    ]
    for name in copy_items:
        src = root / name
        if not src.exists():
            continue
        dst = out_dir / name
        if src.is_dir():
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)

    sha_rows = []
    for p in sorted(out_dir.rglob("*")):
        if p.is_file():
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            sha_rows.append(
                dict(
                    sha256=h,
                    bytes=p.stat().st_size,
                    path=p.relative_to(out_dir).as_posix(),
                )
            )
    write(out_dir / "SHA256SUMS_pc_run.tsv", sha_rows)
    total_mb = sum(r["bytes"] for r in sha_rows) / (1024**2)
    print(f"[handoff] Packaged {len(sha_rows)} files ({total_mb:.2f} MiB) into {out_dir}", flush=True)
    return out_dir


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path("work_oneshot"))
    ap.add_argument("--manifests", type=Path, default=HERE / "manifests")
    ap.add_argument(
        "--encoders",
        nargs="+",
        default=["phikon-v2", "resnet50"],
        choices=["phikon-v2", "resnet50", "uni2-h", "virchow2", "toy"],
    )
    ap.add_argument(
        "--cohorts",
        nargs="*",
        default=["MISSONI", "CPTAC", "TCGA", "VALENTINO", "BRAF"],
        help="External clinical cohorts to stream after Orion training (pass empty to run Orion only).",
    )
    ap.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    ap.add_argument("--amp", choices=["bf16", "fp16", "off"], default="bf16")
    ap.add_argument("--batch", type=int, default=DEFAULT_BATCH)
    ap.add_argument("--num-workers", type=int, default=DEFAULT_WORKERS)
    ap.add_argument("--slide-cache-mb", type=int, default=DEFAULT_CACHE_MB)
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--gate1-perms", type=int, default=199)
    ap.add_argument("--orion-limit", type=int, default=None)
    ap.add_argument("--external-limit", type=int, default=None)
    ap.add_argument("--all-slides", action="store_true", help="Do not filter CPTAC/MISSONI/BRAF to primary/proteomics-matched slides.")
    ap.add_argument("--keep-raw", action="store_true", help="Keep raw WSIs after extraction (default deletes immediately).")
    ap.add_argument("--skip-smoke", action="store_true")
    ap.add_argument("--skip-ablations", action="store_true")
    ap.add_argument("--handoff-dir", type=Path, default=Path("pc_results_nichegate"))
    args = ap.parse_args()

    dev = device_name(args.device)
    delete_raw = not args.keep_raw
    args.root.mkdir(parents=True, exist_ok=True)

    if not args.skip_smoke:
        if dev == "cuda":
            subprocess.run(
                [
                    sys.executable,
                    str(HERE / "smoke_gpu.py"),
                    "--num-workers",
                    str(args.num_workers),
                    "--output",
                    str(args.root / "smoke_gpu.json"),
                ],
                check=True,
            )
        else:
            subprocess.run([sys.executable, "-m", "pytest", "-q", str(HERE / "tests")], check=True)

    orion_man, _ = run_orion_streaming(
        args.manifests,
        args.root,
        args.encoders,
        dev,
        args.amp,
        args.batch,
        args.num_workers,
        args.slide_cache_mb,
        delete_raw,
        args.orion_limit,
        args.gate1_perms,
    )
    run_orion_training(
        orion_man,
        args.root,
        args.encoders,
        dev,
        args.epochs,
        args.folds,
        run_ablations=not args.skip_ablations,
    )
    for co in args.cohorts:
        run_external_cohort_streaming(
            co,
            args.manifests,
            args.root,
            args.encoders,
            dev,
            args.amp,
            args.batch,
            args.num_workers,
            args.slide_cache_mb,
            delete_raw,
            args.all_slides,
            args.external_limit,
        )
    package_handoff(args.root, args.handoff_dir)


if __name__ == "__main__":
    from multiprocessing import freeze_support

    freeze_support()
    main()
