"""Portable Phase 2 code and metadata only. Run from the NicheGate root."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile
from tempfile import TemporaryDirectory

root = Path("05_gpu_pipeline")
dest = Path("NicheGate_win_cu128.zip")


def package():
    files = sorted(
        [
            *root.glob("*.py"),
            *root.glob("tests/test_*.py"),
            *root.glob("manifests/*.tsv"),
            root / "environment_gpu.yml",
            root / "PC_GPU_RUNBOOK.md",
            root / "requirements_win_cu128.txt",
            root / "review_template.json",
        ]
    )
    if len(list(root.glob("manifests/*.tsv"))) != 13:
        raise ValueError("unexpected manifest inventory")
    tmp = dest.with_suffix(".tmp")
    with ZipFile(tmp, "w", ZIP_DEFLATED) as arc:
        for p in files:
            if p.is_symlink():
                raise ValueError(f"unexpected symlink {p}")
            arc.write(p, p.as_posix())
    with TemporaryDirectory(dir=dest.parent) as work, ZipFile(tmp) as arc:
        if arc.testzip() is not None:
            raise ValueError("bad zip CRC")
        arc.extractall(work)
        for p in files:
            if p.read_bytes() != (Path(work) / p).read_bytes():
                raise ValueError(f"copy mismatch: {p}")
    tmp.replace(dest)
    print(
        f"{dest}: {len(files)} files, {dest.stat().st_size} bytes, zip CRC and extracted bytes OK"
    )


if __name__ == "__main__":
    package()
