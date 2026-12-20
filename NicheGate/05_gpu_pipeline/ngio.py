"""All paths come from the CLI or a local, relative TSV. No machine-specific state."""

import hashlib, csv, re, os, json
from pathlib import Path


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    rows = list(rows)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf8", newline="") as f:
        if rows:
            w = csv.DictWriter(
                f, list(dict.fromkeys(k for row in rows for k in row)), delimiter="\t"
            )
            w.writeheader()
            w.writerows(rows)


def manifest(path):
    rows = read(path)
    if not rows:
        raise ValueError("empty manifest")
    for r in rows:
        for k in ["file", "patient", "slide", "cohort"]:
            if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*", r[k]):
                raise ValueError(f"invalid {k} " + str(r[k]))
    for k in ["file", "slide"]:
        if len({r[k].lower() for r in rows}) != len(rows):
            raise ValueError("duplicate " + k)
    return rows


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(path, r):
    if r.get("size") and int(r["size"]) != path.stat().st_size:
        raise ValueError(f"size mismatch {path}")
    digest = sha(path)
    if r.get("sha256") and digest.lower() != r["sha256"].lower():
        raise ValueError(f"SHA256 mismatch {path}")
    if r.get("etag") and "-" in r["etag"]:
        with open(path, "rb") as f:
            parts = [
                hashlib.md5(b).digest() for b in iter(lambda: f.read(8388608), b"")
            ]
        if (
            hashlib.md5(b"".join(parts)).hexdigest() + "-" + str(len(parts))
            != r["etag"]
        ):
            raise ValueError(f"ETag mismatch {path}")
    return digest


def device_name(option):
    import torch

    if option == "auto":
        return "cuda" if torch.cuda.is_available() else "cpu"
    if option == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA unavailable")
    return option
