from keys import *
import csv

out = R / "04_bulk"
out.mkdir(exist_ok=True)
bulk = C / "Bulk_RNA"
icb = one(bulk, "Chemo*")
ref = Path("../00_Raw_Data_Lake/Reference_DB/Platform_Annot/GPL570.annot.gz")


def geo_header(p):
    with gzip.open(p, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            k, *w = next(csv.reader([line], delimiter="\t"))
            if k == "!Sample_title":
                d = [dict(title=v) for v in w]
            if k == "!Sample_geo_accession":
                for row, v in zip(d, w):
                    row["id"] = v
            if k == "!Sample_source_name_ch1":
                for row, v in zip(d, w):
                    row["source"] = v
            if k == "!Sample_characteristics_ch1":
                for row, v in zip(d, w):
                    name, _, v = v.partition(": ")
                    row[name] = v
    return pd.DataFrame(d).set_index("id").replace({"N/A": np.nan, "NA": np.nan})


def gpl():
    annot = {}
    for line in gzip.open(ref, "rt", errors="replace"):
        w = line.split("\t", 3)
        if len(w) >= 3 and w[2] in genes:
            annot[w[0]] = w[2]
    assert set(F + M) <= set(annot.values())
    save(
        pd.DataFrame(annot.items(), columns=["probe", "symbol"]),
        out / "GPL570_mapping.tsv",
    )
    return annot


def geo(s, annot):
    p = one(bulk / s, ("*GPL570*series*gz" if s == "GSE17538" else "*series*gz"))
    a = geo_header(p)
    xx = []
    with gzip.open(p, "rt", errors="replace") as f:
        for line in f:
            if line.startswith('"ID_REF"'):
                columns = line.replace('"', "").strip().split("\t")[1:]
                assert list(a.index) == columns
            probe = line.partition("\t")[0].strip('"')
            if probe in annot:
                xx.append([annot[probe]] + line.rstrip().split("\t")[1:])
    y = (
        pd.DataFrame(xx, columns=["gene"] + columns)
        .set_index("gene")
        .apply(pd.to_numeric, errors="coerce")
        .groupby(level=0)
        .median()
    )
    if s == "GSE39582":
        a = a[a.source.str.contains("primary colorectal", case=False, na=False)]
        c = a[
            [
                "title",
                "age.at.diagnosis (year)",
                "Sex",
                "tnm.stage",
                "os.delay (months)",
                "os.event",
                "rfs.delay",
                "rfs.event",
                "mmr.status",
            ]
        ].copy()
        c.columns = [
            "patient",
            "age",
            "sex",
            "stage",
            "OS",
            "death",
            "secondary_time",
            "secondary_event",
            "MMR",
        ]
        c["secondary"] = "RFS"
    else:
        a = a[a.ajcc_stage.notna()]
        c = a[
            [
                "title",
                "age",
                "gender",
                "ajcc_stage",
                "overall survival follow-up time",
                "overall_event (death from any cause)",
                "dfs_time",
                "dfs_event (disease free survival; cancer recurrence)",
            ]
        ].copy()
        c.columns = [
            "patient",
            "age",
            "sex",
            "stage",
            "OS",
            "death",
            "secondary_time",
            "secondary_event",
        ]
        c["secondary"] = "DFS"
        c["death"] = c.death.map({"death": 1, "no death": 0})
        c["secondary_event"] = c.secondary_event.map(
            {"recurrence": 1, "no recurrence": 0}
        )
    c["time_unit"] = "months" if s == "GSE39582" else "months_likely"
    add(s, c, y[c.index])
    return set(c.index)


def add(name, c, y):
    assert c.index.is_unique and y.columns.is_unique
    sc = agg(y)
    sc.index.name = "id"
    save(y, out / (name + "_expression.tsv"), True)
    d = c.join(sc, how="inner")
    d.index.name = "id"
    d["cohort"] = name
    print(name, len(d), "features", [i for i in F + M + T if i in y.index], flush=True)
    save(d, out / (name + "_scores.tsv"), True)
    return d


def tcga():
    prev = Path("../CRC-Deconvolution-CellType-Prognosis/03_results")
    a = table(one(prev, "02_tcga*/tcga_coadread_clinical_meta.tsv"))
    a = a[(a.Tissue == "Primary_Tumor") & a.Representative].copy()
    b = table(one(prev, "03_tcga*/tcga_patient_manifest.tsv"))
    a = a.merge(b[["Patient", "CMS"]], how="left", validate="1:1")
    a["MMR"] = (
        a.Subtype.str.split("_")
        .str[-1]
        .map({"CIN": "other", "MSI": "MSI", "POLE": "other", "GS": "other"})
    )
    a = a.set_index("Patient", drop=False)
    y = {}
    for r in a.itertuples():
        p = D / "tcga/rna_star_counts" / Path(*Path(r.File).parts[-3:])
        assert p.stat().st_size == r.Bytes
        row = {}
        with open(p, "rb") as f:
            next(f)
            hdr = next(f).decode().strip().split("\t")
            assert hdr[6] == "tpm_unstranded"
            for line in f:
                col = line.split(b"\t")
                symbol = col[1].decode()
                if symbol in genes:
                    row[symbol] = row.get(symbol, 0) + float(col[6])
        y[r.Patient] = row
    c = a[
        [
            "Patient",
            "Age",
            "Sex",
            "Stage",
            "OS_time",
            "OS_event",
            "CMS",
            "MMR",
            "OS_source",
            "Cancer",
        ]
    ].copy()
    c.columns = [
        "patient",
        "age",
        "sex",
        "stage",
        "OS",
        "death",
        "CMS",
        "MMR",
        "OS_source",
        "project",
    ]
    c["time_unit"] = "days"
    c["TSS"] = c.patient.str[5:7]
    add("TCGA", c, np.log2(1 + pd.DataFrame(y)))


def cptac():
    d = one(C / "Proteomics", "CPTAC*") / "coad_cptac_2019"
    a = table(d / "data_clinical_patient.txt", comment="#").set_index("PATIENT_ID")
    b = table(d / "data_clinical_sample.txt", comment="#").set_index("SAMPLE_ID")
    c = a[
        ["AGE", "SEX", "STAGE", "OS_MONTHS", "OS_STATUS", "DFS_MONTHS", "DFS_STATUS"]
    ].copy()
    c.columns = [
        "age",
        "sex",
        "stage",
        "OS",
        "death",
        "secondary_time",
        "secondary_event",
    ]
    c["patient"] = c.index
    c["secondary"] = "DFS"
    c["time_unit"] = "months"
    c["MMR"] = b.MSI_STATUS
    for k in ["death", "secondary_event"]:
        c[k] = pd.to_numeric(c[k].str.split(":").str[0], errors="coerce")
    for assay, f in [
        ("RNA", "data_mrna_seq_v2_rsem.txt"),
        ("protein", "data_protein_quantification.txt"),
    ]:
        y = table(d / f, index_col=0).drop(columns="Entrez_Gene_Id", errors="ignore")
        y.index = y.index.str.split("|", regex=False).str[0]
        y = y[y.index.isin(genes)].groupby(level=0).mean()
        assert set(y.columns) <= set(c.index)
        add("CPTAC_" + assay, c, y)
    a = table(out / "CPTAC_RNA_scores.tsv", index_col=0)
    b = table(out / "CPTAC_protein_scores.tsv", index_col=0)
    m = table(out / "CPTAC_RNA_expression.tsv", index_col=0).T
    n = table(out / "CPTAC_protein_expression.tsv", index_col=0).T
    both = (
        a[["MST", "CAF", "TAM"]]
        .join(m)
        .join(
            b[["MST", "CAF", "TAM"]].join(n), how="inner", lsuffix="_rna", rsuffix="_ms"
        )
    )
    save(both, out / "CPTAC_matched.tsv", True)
    results = []
    for g in ["MST", "CAF", "TAM"] + F + M + T:
        if g + "_ms" not in both:
            continue
        x = both[[g + "_rna", g + "_ms"]].dropna()
        if len(x) > 2:
            results.append([g, len(x), *stats.spearmanr(x.iloc[:, 0], x.iloc[:, 1])])
    z = pd.DataFrame(results, columns=["feature", "n", "rho", "p"])
    z["q"] = qval(z.p)
    save(z, out / "CPTAC_concordance.tsv")


def cb():
    a = table(A / "imv_pheno.tsv", index_col=0)
    c = a[
        [
            "ANONPT_ID",
            "Sex",
            "binaryResponse",
            "Immune phenotype",
            "os",
            "censOS",
            "Baseline ECOG Score",
            "Best Confirmed Overall Response",
        ]
    ].copy()
    c.columns = ["patient", "sex", "response", "immune", "OS", "death", "ECOG", "BOR"]
    c["time_unit"] = "months"
    c["response"] = c.response.map({"CR/PR": 1, "SD/PD": 0})
    add("IMvigor210", c, table(A / "imv_logcpm.tsv", index_col=0))
    a = geo_header(one(icb, "GSE179351_series*"))
    t = table(one(icb, "GSE179351_DE*"), index_col=0)
    t = t[t["gene.symbol"].isin(genes)].set_index("gene.symbol")
    t = t[[k for k in t.columns if k.startswith("X")]].groupby(level=0).sum()
    a["sample"] = "X" + a.title.str.replace("-", ".", regex=False)
    a["matrix_match"] = a["sample"].isin(t.columns)
    save(
        pd.DataFrame({"matrix_only": sorted(set(t.columns) - set(a["sample"]))}),
        out / "GSE179351_matrix_only.tsv",
    )
    a = a.set_index("sample")
    a["patient"] = a.title.str.split("-").str[0]
    s = one(icb, "Parikh*txt").read_text()
    crc = dict(
        re.findall(
            r"(\d+)-(CR|PR|SD|PD)\b", s.split("Supplementary Table 9. Somatic")[1][:430]
        )
    )
    pdac = dict(
        re.findall(
            r"(\d+)-(CR|PR|SD|PD)\b",
            s.split("Supplementary Table 10. Somatic")[1][:430],
        )
    )
    a["BOR"] = a.patient.map(crc)
    a["geo_crc"] = a["cancer type"].eq("MSS CRC")
    a["S9_crc"] = a.patient.isin(crc)
    a["S10_pdac"] = a.patient.isin(pdac)
    a["response"] = a.BOR.map({"PR": 1, "CR": 1, "SD": 0, "PD": 0})
    save(a, out / "GSE179351_audit.tsv", True)
    a = a[a.geo_crc & a.S9_crc & ~a.S10_pdac & a.matrix_match]
    for time, h in a.groupby("time point"):
        add("GSE179351_" + time, h, np.log2(1 + t[h.index]))


if __name__ == "__main__":
    jobs = sys.argv[1:] or ["cptac", "cb", "geo", "tcga"]
    for job in jobs:
        if job == "geo":
            annot = gpl()
            a = geo("GSE17538", annot)
            b = geo("GSE17536", annot)
            print("overlap", len(a & b))
            save(pd.DataFrame({"GSM": sorted(a & b)}), out / "nested_GSM.tsv")
            geo("GSE39582", annot)
        else:
            globals()[job]()
