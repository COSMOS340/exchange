"""Checksum delivery and raw files without following data-lake directory links recursively."""

from pathlib import Path
import csv, hashlib, sys, fcntl

BASE = Path("03_results")
DELIVERY = BASE / "SHA256SUMS_phase0_1.tsv"
SOURCES = BASE / "SHA256SUMS_inputs.tsv"


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_manifest(paths, output):
    paths = sorted(set(paths), key=str)
    with output.with_suffix(".tmp").open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sha256", "bytes", "path"])
        for p in paths:
            assert p.is_file(), p
            w.writerow([digest(p), p.stat().st_size, str(p)])
    output.with_suffix(".tmp").replace(output)
    print(output, len(paths), sum(p.stat().st_size for p in paths), "bytes", flush=True)


def external():
    root = Path("02_data/CRC")
    pats = [
        "scRNA/GSE178341/*cluster*",
        "scRNA/GSE178341/*metatables*",
        "scRNA/GSE178341/*h5",
        "scRNA/GSE132465/*annotation*",
        "scRNA/GSE132465/*raw_UMI*",
        "scRNA/GSE225857/解压文件/*meta*gz",
        "scRNA/GSE225857/解压文件/*counts*gz",
        "scRNA/GSE205506/unpacked/metadata/*geo_sample*",
        "scRNA/GSE205506/unpacked/metadata/*response_mapping*",
        "scRNA/GSE205506/unpacked/extracted/*features*",
        "scRNA/GSE205506/unpacked/extracted/*mtx*",
        "Bulk_RNA/GSE39582/*series*gz",
        "Bulk_RNA/GSE17538/*GPL570*series*gz",
        "Bulk_RNA/GSE17536/*series*gz",
        "Bulk_RNA/Chemo*/GSE179351_series*",
        "Bulk_RNA/Chemo*/GSE179351_DE*",
        "Bulk_RNA/Chemo*/Parikh*txt",
        "Bulk_RNA/Chemo*/IMvigor210_cds.RData",
    ]
    pats += [
        "Proteomics/CPTAC*/coad_cptac_2019/" + file
        for file in [
            "data_mrna_seq_v2_rsem.txt",
            "data_protein_quantification.txt",
            "data_clinical_sample.txt",
            "data_clinical_patient.txt",
        ]
    ]
    for p in pats:
        files = [f for f in root.glob(p) if f.is_file()]
        assert files, p
        yield from files
    for study in [
        "Spatial_VisiumHD/GSE280318",
        "Spatial_Visium/GSE285505",
        "Spatial_Visium/GSE280313",
    ]:
        for p in root.glob(study + "*/*/*filtered*h5"):
            yield p
            name = p.name.split("_filtered")[0]
            for pattern in ["*positions*", "*scale*json*", "*Metadata*"]:
                yield from p.parent.glob(name + pattern)
    ref = Path("../00_Raw_Data_Lake/Reference_DB")
    yield ref / "Platform_Annot/GPL570.annot.gz"
    yield from ref.glob("Prior_Network/Niche*/lr_network*.rds")
    prev = Path("../CRC-Deconvolution-CellType-Prognosis/03_results")
    meta = next(prev.glob("02_tcga*/tcga_coadread_clinical_meta.tsv"))
    yield meta
    yield next(prev.glob("03_tcga*/tcga_patient_manifest.tsv"))
    with meta.open() as f:
        rows = [
            i
            for i in csv.DictReader(f, delimiter="\t")
            if i["Tissue"] == "Primary_Tumor"
            and i["Representative"].lower() in ["1", "true"]
        ]
        assert len(rows) == 624, len(rows)
        for i in rows:
            yield Path("02_data/tcga/rna_star_counts", *Path(i["File"]).parts[-3:])
    bench = Path("02_data/bench")
    yield bench / "orion/manifest.xml"
    yield from (bench / "orion").glob("CRC*.ome.json")
    yield bench / "schurch/mendeley.json"
    yield bench / "13901180/zenodo.json"
    yield Path("02_data/tcga_inventory.csv")


def project():
    def visit(d):
        for p in d.iterdir():
            if (
                p == DELIVERY
                or p.name.startswith(".")
                or p.name in ["__pycache__", "work"]
                or p.suffix in [".tmp", ".part", ".pyc"]
            ):
                continue
            if p.is_file():
                yield p
            elif p.is_dir() and not p.is_symlink():
                yield from visit(p)

    yield from visit(Path("."))


def verify(path):
    with path.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows or len({i["path"] for i in rows}) != len(rows):
        raise ValueError(f"empty or duplicate digests: {path}")
    bad = []
    for i in rows:
        p = Path(i["path"])
        if (
            not p.is_file()
            or p.stat().st_size != int(i["bytes"])
            or digest(p) != i["sha256"]
        ):
            bad.append(str(p))
    print(f"{path}: {len(rows)} files, {len(bad)} mismatch")
    if bad:
        raise ValueError("\n".join(bad))


if __name__ == "__main__":
    Path(".cache").mkdir(exist_ok=True)
    with open(".cache/serial.lock", "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for k in sys.argv[1:]:
            if k == "inputs":
                write_manifest(external(), SOURCES)
            elif k == "project":
                write_manifest(project(), DELIVERY)
            elif k == "verify":
                verify(DELIVERY)
            elif k == "verify-inputs":
                verify(SOURCES)
            else:
                raise SystemExit("Choose inputs, project, verify or verify-inputs")
