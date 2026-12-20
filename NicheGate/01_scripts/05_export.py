from keys import *

out = Path("05_gpu_pipeline/manifests")
cols = "cohort patient slide file url size sha256 etag mpp site site_fold tissue clinical_release".split()


def emit(name, x):
    assert not x.slide.duplicated().any()
    save(x.reindex(columns=cols), out / (name + ".tsv"))


a = table(K / "orion_s3.tsv")
a["cohort"] = "Orion"
a["file"] = a.url.str.split("/").str[-1]
a["mpp"] = a.mpp_if
a["clinical_release"] = 0
emit("Orion", a[a.kind == "HE"])
emit("Orion_cells", a[a.kind == "cells"])
reg = a[a.kind == "HE"][["slide", "patient", "mpp"]].copy()
reg["verified"] = 0
for k, v in zip("a b c d e f".split(), [1, 0, 0, 0, 1, 0]):
    reg[k] = v
save(reg, out / "registration_template.tsv")
for name in ["MISSONI", "VALENTINO", "BRAF"]:
    a = table(K / (name.lower() + "_clean.tsv"))
    a["file"] = a.path.str.split("/").str[-1]
    a["size"] = a.bytes
    a["clinical_release"] = 0
    emit(name, a)
    a["primary_candidate"] = a.groupby("patient").primary_candidate.transform("max")
    s = a.drop_duplicates("patient").copy()
    s = s.rename(columns={"pfs": "time", "os": "OS", "pd": "progression_only"})
    s["event"] = np.nan
    save(
        s[
            [
                "cohort",
                "patient",
                "time",
                "progression_only",
                "event",
                "OS",
                "death",
                "primary_candidate",
                "unit_likely",
                "clinical_release",
            ]
        ],
        out / (name + "_clinical.tsv"),
    )
a = table(K / "tcga_coadread_splits.tsv", dtype={"TSS": str})
a["cohort"] = "TCGA"
a["tissue"] = "primary"
a["slide"] = a.file_name.str.split(".").str[0]
a["clinical_release"] = 1
a = a.rename(
    columns={
        "patient_id": "patient",
        "file_name": "file",
        "file_size_bytes": "size",
        "source_site": "site",
    }
)
emit("TCGA", a)
c = table(R / "04_bulk/TCGA_scores.tsv")
c = c[["patient", "OS", "death", "age", "sex", "stage", "CMS", "MMR"]].rename(
    columns={"OS": "time", "death": "event"}
)
c["clinical_release"] = 1
save(c, out / "TCGA_clinical.tsv")
b = table(K / "cptac_coad_matched.tsv")
b = b[b.url.notna()].copy()
b["cohort"] = "CPTAC"
b["file"] = b.url.str.split("/").str[-1]
b["slide"] = b.file.str[:-4]
b["clinical_release"] = 0
b["tissue"] = "unresolved"
emit("CPTAC", b)
s = table(R / "04_bulk/CPTAC_protein_scores.tsv")
s["clinical_release"] = 0
save(
    s[["patient", "MST", "clinical_release"]].rename(columns={"MST": "protein"}),
    out / "CPTAC_clinical.tsv",
)
