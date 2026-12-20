"""Portable orchestrator. No WSI download or clinical release by default."""

from pathlib import Path
import argparse, subprocess, os, sys, json
from ngio import manifest, read, sha, write
from tiles import DEFAULT_BATCH, DEFAULT_CACHE_MB, DEFAULT_WORKERS

here = Path(__file__).resolve().parent
cohorts = ["Orion", "TCGA", "CPTAC", "BRAF", "VALENTINO", "MISSONI"]


def run(*args):
    print(">", *map(str, args), flush=True)
    subprocess.run([sys.executable, *map(str, args)], check=True)


def gate2(base):
    data = {}
    for label in ["aligned", "mismatch", "shuffle"]:
        d = base / label
        a = json.loads((d / "lock.json").read_text())
        if a["control"] != label or a["mode"] != "joint" or a["model"]["arch"] != "gat":
            raise ValueError("incorrect controls")
        signature = (
            a["train_patients"],
            a["encoder"],
            a["model"],
            a["epochs"],
            a["seed"],
            a["inputs"],
        )
        if data and signature != ref:
            raise ValueError("controls must use identical inputs")
        ref = signature
        test = {
            (i["patient"], i["slide"], i["fold"])
            for i in read(d / "folds.tsv")
            if i["role"] == "test"
        }
        if data and test != previous:
            raise ValueError("mismatched patient split")
        previous = test
        data[label] = a["metrics"]
    m = data["aligned"]
    ok = bool(
        m["ci"]
        and m["ci"][0] > 0
        and m["mean_rho"] >= 0.3
        and all(
            data[k]["mean_rho"] is not None and m["mean_rho"] > data[k]["mean_rho"]
            for k in ["mismatch", "shuffle"]
        )
    )
    audit = dict(
        metrics=data,
        meets_numeric_criteria=ok,
        model_sha256=sha(base / "aligned" / "lock.json"),
        folds=len({r[2] for r in test}),
    )
    (base / "gate2.json").write_text(json.dumps(audit, indent=2))
    print(audit)
    return audit


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "stage",
        choices=[
            "audit",
            "smoke",
            "smoke-gpu",
            "prepare",
            "extract",
            "fit",
            "external",
        ],
    )
    ap.add_argument("--cohort", choices=cohorts, default="Orion")
    ap.add_argument("--root", type=Path, default=Path("work"))
    ap.add_argument("--manifests", type=Path, default=here / "manifests")
    ap.add_argument("--registration", type=Path)
    ap.add_argument("--execute", action="store_true")
    ap.add_argument("--batch", type=int, default=DEFAULT_BATCH)
    ap.add_argument("--num-workers", type=int, default=DEFAULT_WORKERS)
    ap.add_argument("--slide-cache-mb", type=int, default=DEFAULT_CACHE_MB)
    ap.add_argument("--amp", choices=["bf16", "fp16", "off"], default="bf16")
    ap.add_argument(
        "--limit", type=int, help="First N files, only for prepare or Orion extract"
    )
    ap.add_argument(
        "--encoder",
        choices=["phikon-v2", "uni2-h", "virchow2", "resnet50"],
        default="phikon-v2",
    )
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument(
        "--review",
        type=Path,
        help="Gate 1, masks, registration and external release review JSON",
    )
    a = ap.parse_args()
    root = a.root
    m = a.manifests
    co = a.cohort
    if a.limit is not None and (a.limit < 1 or a.stage not in ["prepare", "extract"]):
        ap.error("--limit requires prepare or extract and a positive integer")
    if a.num_workers < 0 or a.slide_cache_mb < 0 or a.batch < 1 or a.epochs < 1:
        ap.error(
            "batch and epochs must be positive; workers and cache must be non-negative"
        )
    if a.stage == "smoke-gpu":
        run(
            here / "smoke_gpu.py",
            "--num-workers",
            a.num_workers,
            "--output",
            root / "smoke_gpu.json",
        )
        return
    if a.stage == "smoke":
        run("-m", "pytest", "-q", here / "tests")
        return
    if a.stage == "audit":
        for c in cohorts + ["Orion_cells"]:
            rows = manifest(m / (c + ".tsv"))
            print(
                c,
                len(rows),
                len({r["patient"] for r in rows}),
                "patients",
                sum(int(r["size"] or 0) for r in rows),
                "known bytes",
                sum(not r["size"] for r in rows),
                "unknown sizes",
            )
        return
    if a.stage == "prepare":
        if co == "Orion":

            def keys(source):
                return [
                    (r["patient"], r["slide"])
                    for r in manifest(m / (source + ".tsv"))[: a.limit]
                ]

            if sorted(keys("Orion")) != sorted(keys("Orion_cells")):
                raise ValueError("unpaired Orion download selection")
        for c in ["Orion_cells", "Orion"] if co == "Orion" else [co]:
            run(
                here / "01_download_manifest_wsi.py",
                m / (c + ".tsv"),
                root / "raw" / c,
                *(["--limit", a.limit] if a.limit else []),
                *(["--execute"] if a.execute else []),
            )
        return
    base = root / "models" / a.encoder
    cache = root / "cache" / a.encoder / co

    def verified(c):
        rows = manifest(m / (c + ".tsv"))[: a.limit]
        downloaded = manifest(root / "raw" / c / "verified.tsv")
        index = {i["slide"]: i for i in downloaded}
        for r in rows:
            item = index[r["slide"]]
            if (
                any(item[k] != r[k] for k in ["file", "cohort", "patient", "url"])
                or not item.get("sha256")
                or (r.get("sha256") and r["sha256"] != item["sha256"])
            ):
                raise ValueError("unverified download")
            r.update(sha256=item["sha256"], size=item["size"])
        path = root / ("pilot" if a.limit else "reviewed") / (c + ".tsv")
        write(path, rows)
        return path

    def extract(man):
        run(
            here / "02_extract_tiles_and_fm.py",
            man,
            root / "raw" / co,
            cache,
            "--encoder",
            a.encoder,
            "--batch",
            a.batch,
            "--num-workers",
            a.num_workers,
            "--slide-cache-mb",
            a.slide_cache_mb,
            "--amp",
            a.amp,
            "--device",
            a.device,
        )

    if a.stage == "extract":
        if co != "Orion":
            raise ValueError(
                "standalone extraction is for Orion only; use reviewed external"
            )
        extract(verified(co))
        return
    if a.stage == "fit":
        if co != "Orion" or not a.registration:
            raise ValueError("Orion and reviewed registration required")
        images = verified("Orion")
        cells = verified("Orion_cells")
        if {(r["slide"], r["patient"]) for r in manifest(images)} != {
            (r["slide"], r["patient"]) for r in manifest(cells)
        }:
            raise ValueError("unpaired Orion slides")
        run(
            here / "make_labels.py",
            cells,
            root / "raw" / "Orion_cells",
            a.registration,
            root / "labels",
        )
        extract(images)
        for control in ["aligned", "shuffle", "mismatch"]:
            dest = base / control
            if (dest / "lock.json").exists():
                lock = json.loads((dest / "lock.json").read_text())
                from graph import inputs

                if (
                    lock["inputs"] != inputs(manifest(images), cache, root / "labels")
                    or lock["epochs"] != a.epochs
                ):
                    raise ValueError("new inputs require fresh model directory")
                continue
            run(
                here / "03_train_spatial_niche_gnn.py",
                images,
                cache,
                root / "labels",
                dest,
                "--control",
                control,
                "--epochs",
                a.epochs,
                "--device",
                a.device,
            )
        gate2(base)
        return
    if co == "Orion" or not a.review:
        raise ValueError("external cohort and scientific review required")
    audit = gate2(base)
    review = json.loads(a.review.read_text(encoding="utf-8-sig"))
    if (
        not audit["meets_numeric_criteria"]
        or audit["folds"] != 5
        or not all(
            review.get(k) is True
            for k in [
                "gate1_passed",
                "masks_checked",
                "registration_checked",
                "gate2_accepted",
            ]
        )
        or review.get("model_sha256") != audit["model_sha256"]
    ):
        raise ValueError("biological or technical criteria not met")
    man = verified(co)
    extract(man)
    run(
        here / "04_infer_multicenter_clinical.py",
        man,
        cache,
        base / "aligned",
        root / "inference" / a.encoder / co,
        "--clinical",
        m / (co + "_clinical.tsv"),
        "--device",
        a.device,
    )


if __name__ == "__main__":
    main()
