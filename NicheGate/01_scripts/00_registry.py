from keys import *
import csv, html, h5py, openpyxl, zipfile, io, xml.etree.ElementTree as et
from urllib.parse import quote
from collections import Counter


def number(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return np.nan


def yn(x):
    return {"Y": 1, "N": 0, "Dead": 1, "Alive": 0, "1": 1, "0": 0}.get(
        str(x).strip(), np.nan
    )


def trials():
    z = zipfile.ZipFile(A / "clinical.zip")
    doc = et.fromstring(
        zipfile.ZipFile(
            io.BytesIO(z.read(next(x for x in z.namelist() if x.endswith("docx"))))
        ).read("word/document.xml")
    )
    (A / "clinical_methods.txt").write_text(
        "\n".join(
            "".join(t.text or "" for t in p.findall(".//{*}t"))
            for p in doc.findall(".//{*}p")
        )
    )
    (A / "clinical.xlsx").write_bytes(
        z.read(next(x for x in z.namelist() if x.endswith("xlsx")))
    )
    w = openpyxl.load_workbook(A / "clinical.xlsx", data_only=True, read_only=True)
    files = json.load(open(A / "ebi_files.json"))
    rows = []
    summary = []
    dic = []
    for cohort in ["MISSONI", "BRAF", "VALENTINO"]:
        sheet = w[cohort]
        h = next(sheet.values)
        dic.extend([dict(cohort=cohort, col=i + 1, name=x) for i, x in enumerate(h)])
        tab = {
            str(r[0]).strip(): (i, r)
            for i, r in enumerate(sheet.values, 1)
            if i > 1 and r[0] is not None
        }
        assert len(tab) == sum(r[0] != None for r in sheet.values) - 1
        data = []
        for item in files:
            fn = item["path"]
            if not fn.startswith(cohort + "/"):
                continue
            stem = Path(fn).stem
            pid = (
                re.sub("([MP])$", "", stem)
                if cohort == "VALENTINO"
                else stem.rsplit("_", 1)[0]
            )
            idx, r = tab[pid]
            a = {f["name"]: f["value"] for f in item["attributes"]}
            suffix = stem[len(pid) :].strip("_")
            tissue = {"P": "primary", "M": "metastasis"}.get(suffix[:1], "unspecified")
            d = dict(
                cohort=cohort,
                patient=pid,
                slide=stem,
                sheet_row=idx,
                tissue=tissue,
                site_basis="suffix" if suffix else "not_provided",
                path=fn,
                url="https://www.ebi.ac.uk/biostudies/files/S-BIAD1407/" + quote(fn),
                bytes=item["size"],
                attribute_bytes=number(a.get("Size (Bytes)")),
                mpp=number(a["Image Resolution (microns/pixel)"]),
                preprocessed=a.get(
                    "Pre-processing applied (image resize + sharpening)"
                ),
            )
            if cohort == "MISSONI":
                d.update(
                    ici=yn(r[1]),
                    regimen=r[2],
                    pd=yn(r[3]),
                    pfs=number(r[4]),
                    best_response=r[5],
                    death=yn(r[6]),
                    os_met=number(r[7]),
                    os=number(r[8]),
                    raw_OS_censoring=r[9],
                    timing=r[12 if tissue == "primary" else 13],
                    ffpe=r[10 if tissue == "primary" else 11],
                    grade=r[15],
                    origin="ICI start",
                    unit_likely="months",
                )
            elif cohort == "BRAF":
                d.update(
                    age=r[4],
                    sex=r[3],
                    regimen=r[39],
                    pd=yn(r[44]),
                    pfs=number(r[45]),
                    best_response=r[41],
                    death=yn(r[65]),
                    os_met=number(r[67]),
                    os=number(r[68]),
                    timing=r[90 if tissue == "primary" else 91],
                    mmr=r[84],
                    ici=yn(r[59]),
                    anti_braf=r[52],
                    grade=r[77],
                    origin="first-line start",
                    unit_likely="months",
                    site_basis="S1_confirmed"
                    if stem in str(r[1 if tissue == "primary" else 2])
                    else "suffix_only",
                )
            else:
                d.update(
                    age=r[14],
                    sex=r[2],
                    arm=r[1],
                    regimen={
                        "A": "panitumumab + fluorouracil/leucovorin maintenance",
                        "B": "panitumumab maintenance",
                    }.get(r[1]),
                    maintenance_received=r[41],
                    pd=yn(r[45]),
                    pfs=number(r[46]),
                    death=yn(r[47]),
                    os=number(r[48]),
                    best_response=r[30],
                    msi=r[13],
                    ras_braf=r[12],
                    timing="unknown",
                    origin="randomization per trial",
                    unit_likely="days",
                )
            d.update(
                unit_confirmed=False,
                composite_event_confirmed=False,
                pd0_dead=int(d["pd"] == 0 and d["death"] == 1),
                pfs_gt_os=int(d["pfs"] > d["os"]),
                size_conflict=d["bytes"] != d["attribute_bytes"],
            )
            d["reported_pair"] = bool(
                np.isfinite(d["pfs"])
                and d["pd"] in [0, 1]
                and (cohort != "MISSONI" or d["ici"] == 1)
            )
            d["observed_pair"] = bool(
                d["pfs"] > 0
                and d["pd"] in [0, 1]
                and (cohort != "MISSONI" or d["ici"] == 1)
            )
            d["primary_candidate"] = (
                d["observed_pair"]
                and tissue == "primary"
                and d["timing"] == "Non-treated"
                and (cohort != "MISSONI" or d["ffpe"] == "Y")
            )
            d["pfs_release"] = False
            data.append(d)
        t = pd.DataFrame(data)
        assert not t.slide.duplicated().any() and set(t.patient) == set(tab)
        save(t, K / (cohort.lower() + "_clean.tsv"))
        pt = t.drop_duplicates("patient")
        for label, sel in [
            ("all", t),
            ("primary", t[t.tissue == "primary"]),
            ("metastasis", t[t.tissue == "metastasis"]),
            ("unspecified", t[t.tissue == "unspecified"]),
            ("reported_pair", t[t.reported_pair]),
            ("observed_pair", t[t.observed_pair]),
            ("primary_candidate", t[t.primary_candidate]),
            ("os_observed", t[(t.os > 0) & t.death.notna()]),
            ("PFS_locked", t[t.pfs_release]),
        ]:
            s = sel.drop_duplicates("patient")
            summary.append(
                dict(
                    cohort=cohort,
                    criterion=label,
                    patients=len(s),
                    slides=len(sel),
                    progression_yes=(s.pd == 1).sum(),
                    death_yes=(s.death == 1).sum(),
                    dead_without_pd=s.pd0_dead.sum(),
                    pfs_gt_os=s.pfs_gt_os.sum(),
                    bytes_disagree=sel.size_conflict.sum(),
                )
            )
        rows.append(t)
        print(
            cohort,
            pt.patient.nunique(),
            pt.pfs.describe().to_dict(),
            pt.death.value_counts(dropna=False).to_dict(),
            t.tissue.value_counts().to_dict(),
        )
    save(pd.DataFrame(dic), K / "S1_columns.tsv")
    save(pd.DataFrame(summary), K / "clinical_flow.tsv")
    return pd.concat(rows)


def tcga():
    x = pd.read_csv(D / "tcga_inventory.csv")
    u = x.query("modality=='diagnostic_slide'").copy()
    assert (
        u.file_name.str[:12].eq(u.patient_id).all() and not u.file_id.duplicated().any()
    )
    tss = {}
    for row in re.findall("<tr[^>]*>(.*?)</tr>", (A / "tss.html").read_text(), re.S):
        cols = [
            html.unescape(re.sub("<[^>]*>", "", s)).strip()
            for s in re.findall("<td[^>]*>(.*?)</td>", row, re.S)
        ]
        if len(cols) == 4:
            tss[cols[0]] = cols[1]
    u["TSS"] = u.patient_id.str[5:7]
    u["source_site"] = u.TSS.map(tss).fillna(u.TSS)
    u["has_rna"] = u.patient_id.isin(x.query("modality=='primary_rna'").patient_id)
    a = u.drop_duplicates("patient_id").copy()
    weight = np.zeros((5, 2))
    sites = {}
    for k, g in a.groupby("source_site").size().sort_values(ascending=False).items():
        b = (
            a.loc[a.source_site == k, "project"]
            .value_counts()
            .reindex(["TCGA-COAD", "TCGA-READ"], fill_value=0)
            .values
        )
        ix = (weight.sum(1) + weight @ (b / b.sum())).argmin()
        weight[ix] += b
        sites[k] = ix
    u["site_fold"] = u.source_site.map(sites)
    u["patient_fold"] = u.patient_id.map(
        lambda v: int(hashlib.sha256(("ng-v1" + v).encode()).hexdigest(), 16) % 5
    )
    u["split"] = u.site_fold.map(
        {
            0: "heldout",
            1: "validation",
            2: "development",
            3: "development",
            4: "development",
        }
    )
    u["url"] = "https://api.gdc.cancer.gov/data/" + u.file_id
    assert all(
        u.groupby(i).site_fold.nunique().max() == 1
        for i in ["TSS", "patient_id", "source_site"]
    )
    save(u, K / "tcga_coadread_splits.tsv")
    save(
        u.groupby(["project", "TSS", "source_site", "site_fold", "split"])
        .agg(patients=("patient_id", "nunique"), slides=("file_id", "size"))
        .reset_index(),
        K / "tcga_sites.tsv",
    )
    print(
        "TCGA",
        len(u),
        u.patient_id.nunique(),
        u.TSS.nunique(),
        u.source_site.nunique(),
        u.groupby("site_fold").patient_id.nunique().to_dict(),
    )
    return u


def cptac():
    with open(A / "pathdb.csv", errors="replace") as f:
        h = f.readline()
        raw = [r for r in f if r.startswith("CPTAC-COAD,")]
    t = pd.read_csv(io.StringIO(h + "".join(raw)))
    assert not t.wsiimage_url.duplicated().any()
    d = one(C / "Proteomics", "CPTAC*") / "coad_cptac_2019"
    a = table(d / "data_clinical_sample.txt", comment="#")
    prot = set(table(d / "data_protein_quantification.txt", nrows=0).columns[1:])
    rna = set(table(d / "data_mrna_seq_v2_rsem.txt", nrows=0).columns[2:])
    a["protein_column"] = a.SAMPLE_ID.isin(prot)
    a["rna_column"] = a.SAMPLE_ID.isin(rna)
    t["url"] = t.wsiimage_url.str.replace("http:", "https:", regex=False)
    t["mpp"] = pd.to_numeric(t.par.str.extract(r"\(([0-9.]+)")[0], errors="coerce")
    s = t.merge(
        a,
        left_on="patient_id",
        right_on="PATIENT_ID",
        how="outer",
        validate="m:1",
        indicator=True,
    )
    s["patient"] = s.patient_id.fillna(s.PATIENT_ID)
    s["slide_tissue"] = "unresolved"
    s["tissue_match_confirmed"] = False
    s["protein_id_match"] = s.protein_column.eq(True) & s._merge.eq("both")
    save(s, K / "cptac_coad_matched.tsv")
    save(
        s.drop_duplicates("patient").assign(
            slide_count=lambda x: x.patient.map(t.patient_id.value_counts()).fillna(0)
        )[
            [
                "patient",
                "slide_count",
                "protein_column",
                "rna_column",
                "PATHOLOGY_STATUS",
                "protein_id_match",
                "slide_tissue",
            ]
        ],
        K / "cptac_patient.tsv",
    )
    print(
        "CPTAC",
        t.patient_id.nunique(),
        len(t),
        len(prot),
        len(prot & set(t.patient_id)),
        len(prot & rna),
        s.protein_id_match.sum(),
        prot - set(a.SAMPLE_ID),
    )
    return t


def orion():
    def chars(a):
        return "".join(map(chr, a[:].ravel()))

    with h5py.File(A / "orion.mat") as f:
        d = {}
        for k, v in zip(f["#refs#/jm"][:, 0], f["#refs#/h"][:, 0]):
            key = chars(f[k])
            val = f[v]
            if key in [
                "slideName",
                "Stage",
                "Death",
                "PFSCensor",
                "Recurrence",
                "OSCensor",
                "PFSDays",
                "OSDays",
            ]:
                d[key] = (
                    [chars(f[i]) for i in val[:].ravel()]
                    if val.dtype.kind == "O"
                    else val[:].ravel()
                )
    a = pd.DataFrame(d)
    a["patient"] = a.slideName.str.replace("C", "CRC", regex=False)
    assert len(a) == 40 and a.patient.is_unique
    print(
        "Orion",
        pd.crosstab(a.PFSCensor, a.Recurrence),
        pd.crosstab(a.OSCensor, a.Death),
    )
    save(a, K / "orion_clinical.tsv")


if __name__ == "__main__":
    trials()
    tcga()
    cptac()
    orion()
