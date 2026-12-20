"""Test project-specific invariants, construct cohort/contrast denominators and record versions."""

from keys import *
import platform, importlib.metadata as md, subprocess
from PIL import Image

sys.path.insert(0, "05_gpu_pipeline")
from ngio import sha, manifest

doc = Path("00_docs")
out = R / "05_qc"
p = R / "01_spatial_protein_gate1"
s = R / "02_scrna"
b = R / "04_bulk"
v = R / "03_visium"
entries = []
checks = []


def add(name, modality, n, units, nobs, key, notes):
    entries.append([name, modality, n, units, nobs, key, notes])


def verify(test, name):
    if not test:
        raise AssertionError(name)
    checks.append([name, "PASS"])


verify(
    sha(doc / "protocol_v1_frozen.md")
    == (doc / "protocol_v1_frozen.sha256").read_text().split()[0],
    "Frozen protocol digest",
)
flow = table(K / "clinical_flow.tsv")
manifests = Path("05_gpu_pipeline/manifests")
eligibility = []


def record(cohort, criterion, frame, events=None):
    people = frame.drop_duplicates("patient")
    eligibility.append(
        dict(
            cohort=cohort,
            criterion=criterion,
            patients=len(people),
            slides=len(frame),
            event_field=events,
            events=int(people[events].sum()) if events else None,
        )
    )


for crit, n, m in [
    ("all", 431, 527),
    ("reported_pair", 375, 458),
    ("observed_pair", 374, 457),
    ("PFS_locked", 0, 0),
]:
    a = flow[flow.criterion == crit]
    verify((a.patients.sum(), a.slides.sum()) == (n, m), f"S-BIAD1407 {crit} counts")
for co in ["MISSONI", "BRAF", "VALENTINO"]:
    a = table(K / (co.lower() + "_clean.tsv"), dtype={"patient": str})
    published = table(manifests / (co + ".tsv"), dtype={"patient": str})
    clinical = table(manifests / (co + "_clinical.tsv"), dtype={"patient": str})
    verify(
        set(zip(a.patient, a.slide)) == set(zip(published.patient, published.slide))
        and clinical.patient.is_unique
        and set(a.patient) == set(clinical.patient)
        and not published.clinical_release.any()
        and not clinical.clinical_release.any()
        and clinical.event.isna().all(),
        co + " manifest alignment and PFS lock",
    )
    reported = a.pfs.notna() & a.pd.isin([0, 1])
    if co == "MISSONI":
        reported &= a.ici.eq(1)
    positive = reported & a.pfs.gt(0)
    primary = positive & a.tissue.eq("primary") & a.timing.eq("Non-treated")
    if co == "MISSONI":
        primary &= a.ffpe.eq("Y")
        verify(
            a[primary].drop_duplicates("patient").best_response.value_counts().to_dict()
            == {"CR": 4, "PR": 24, "SD": 13, "PD": 8, "NE": 1},
            "MISSONI unique candidate response counts",
        )
    for name, sub, ev in [
        ("all", a, None),
        ("reported_pair", a[reported], "pd"),
        ("observed_pair", a[positive], "pd"),
        ("primary_candidate", a[primary], "pd"),
        ("os_observed", a[a.os.gt(0) & a.death.isin([0, 1])], "death"),
        ("PFS_locked", a[a.pfs_release], None),
    ]:
        ref = flow[(flow.cohort == co) & (flow.criterion == name)].iloc[0]
        verify(
            (sub.patient.nunique(), len(sub)) == (ref.patients, ref.slides),
            co + " clinical flow " + name,
        )
        record(co, name, sub, ev)
    verify(
        a.slide.is_unique
        and not a.pfs_release.any()
        and a.groupby("patient").sheet_row.nunique().max() == 1,
        co + " slide to patient and release",
    )
    add(
        co,
        "WSI",
        a.patient.nunique(),
        "slides",
        len(a),
        "patient",
        "PFS on hold. Positive PFS and PD flag in "
        + str(a[a.observed_pair].patient.nunique()),
    )
t = table(K / "tcga_coadread_splits.tsv", dtype={"TSS": str})
tc = table(manifests / "TCGA.tsv")
verify(
    set(zip(tc.patient, tc.file, tc.site_fold))
    == set(zip(t.patient_id, t.file_name, t.site_fold))
    and tc.groupby("site_fold").patient.nunique().tolist() == [253, 91, 88, 95, 89],
    "TCGA WSI manifest and fold counts",
)
tc = tc.merge(
    table(manifests / "TCGA_clinical.tsv"), on="patient", how="left", validate="m:1"
)
for prefix, frame in [("all", tc), ("holdout", tc[tc.site_fold.eq(0)])]:
    record("TCGA", prefix, frame)
    ok = frame[frame.time.gt(0) & frame.event.isin([0, 1])]
    record("TCGA", prefix + "_OS", ok, "event")
    record(
        "TCGA",
        prefix + "_OS_adjustable",
        ok.dropna(subset=["age", "sex", "stage"]),
        "event",
    )
verify(
    t.patient_id.nunique() == 616
    and all(
        t.groupby(k).site_fold.nunique().max() == 1
        for k in ["patient_id", "source_site", "TSS"]
    ),
    "TCGA patients and sources do not cross folds",
)
add(
    "TCGA-COAD/READ",
    "WSI",
    t.patient_id.nunique(),
    "slides",
    len(t),
    "patient_id",
    "37 TSS, 24 sources, heldout fold 0",
)
q = table(K / "cptac_coad_matched.tsv")
q = q[q.url.notna()]
cm = table(manifests / "CPTAC.tsv")
protein = table(manifests / "CPTAC_clinical.tsv")
verify(
    set(zip(q.patient, q.url)) == set(zip(cm.patient, cm.url))
    and set(q[q.protein_id_match].patient) == set(protein.patient)
    and not cm.clinical_release.any()
    and not protein.clinical_release.any(),
    "CPTAC files and paired IDs with clinical release held",
)
record("CPTAC", "PathDB_inventory", q)
record("CPTAC", "protein_ID_match", q[q.protein_id_match])
record("CPTAC", "tissue_verified", q[q.tissue_match_confirmed])
verify(
    len(q) == 369
    and q.url.is_unique
    and q[q.protein_id_match].patient.nunique() == 97
    and q.protein_id_match.sum() == 209
    and not q.tissue_match_confirmed.any(),
    "PathDB unique inventory and identity-only linkage",
)
add(
    "CPTAC-COAD",
    "WSI",
    q.patient.nunique(),
    "SVS",
    len(q),
    "patient",
    "PathDB IDs. TCIA aggregate counts differ. Tissue unverified",
)
ori = table(K / "orion_s3.tsv")
for kind, a in ori.groupby("kind"):
    verify(
        len(a) == 41 and a.patient.nunique() == 40 and a.url.is_unique,
        "Orion S3 manifest " + kind,
    )
    add(
        "Orion",
        "inventory_" + kind,
        a.patient.nunique(),
        "files",
        len(a),
        "patient",
        "metadata only inventory",
    )
for co in ["MISSONI", "BRAF", "VALENTINO", "CPTAC", "TCGA", "Orion", "Orion_cells"]:
    a = manifest("05_gpu_pipeline/manifests/" + co + ".tsv")
    verify(
        all(i["url"].startswith("https://") for i in a), co + " portable file manifest"
    )
a = table(p / "gate1.tsv")
verify(
    len(a) == 3 and not a.supported.any() and np.allclose(qval(a.p), a.q),
    "Gate 1 family and verdict",
)
for t in pd.concat(
    [a, table(p / "sensitivity.tsv"), table(p / "bandwidth.tsv")]
).itertuples():
    h = table(p / (t.platform + "_nests.tsv"))
    reg = table(p / (t.platform + "_regions.tsv"))
    paired = h[h.groupby("slide").coverage.transform("size") >= 2]
    patients = table(p / (t.platform + "_patients.tsv"))
    perms = np.load(p / (t.platform + "_perm.npy"), allow_pickle=False)
    verify(
        (
            reg.patient.nunique(),
            len(reg),
            len(patients),
            patients.coverage.notna().sum(),
        )
        == (t.patients, t.regions, t.patients, t.eligible)
        and (paired.patient.nunique(), len(paired))
        == (t.paired_FE_patients, t.paired_nests)
        and table(p / (t.platform + "_paired.tsv")).patient.nunique()
        == t.informative_patients
        and perms.shape == (len(h), 199)
        and np.isfinite(perms).all(),
        t.platform + " raw, eligible, paired, informative and permutation denominators",
    )
    verify(
        len(h) == t.nests
        and h.coverage.between(0, 1).all()
        and (h.run_max_um <= h.boundary_um).all()
        and reg.n_cells.sum() == t.cells
        and (reg.n_f == reg.n_f_raw - reg.n_perivascular - reg.n_dense).all(),
        t.platform + " structural bounds and exclusions",
    )
    null = table(p / (t.platform + "_null.tsv")).beta_null
    expected = min(
        1,
        2 * (1 + min((null >= t.beta).sum(), (null <= t.beta).sum())) / (1 + len(null)),
    )
    verify(
        len(null) == 199
        and np.isclose(expected, t.perm_p)
        and np.allclose(
            h.log_entry,
            np.log((h.cd8_in + 0.5) * h.area_out / (h.cd8_out + 0.5) / h.area_in),
        ),
        t.platform + " empirical null and area correction",
    )
    if "_" in t.platform:
        continue
    add(
        t.platform,
        "spatial_protein",
        t.patients,
        "analysed cells",
        t.cells,
        "patient",
        f"{t.regions} regions, {t.paired_FE_patients} FE patients. "
        + ("Overlaps Orion, sampled strips only" if t.platform == "Strip" else ""),
    )
a = table(p / "Orion_author40.tsv")
verify(
    len(a) == 40 and (a.GroupCount == 50000).all(),
    "Author-level abundance, distinct from coordinate analysis",
)
add(
    "Orion",
    "author_marker_fractions",
    len(a),
    "subsampled cells",
    a.GroupCount.sum(),
    "patient",
    "No boundary structure. Overlaps Orion",
)
for f in sorted(s.glob("*_lineage.tsv.gz")):
    a = table(f)
    co = f.name.split("_")[0]
    verify(
        not a.duplicated(["patient", "tissue", "mmr", "type"]).any(),
        co + " unique lineage strata",
    )
    add(
        co,
        "scRNA",
        a.patient.nunique(),
        "selected cells",
        a.n.sum(),
        "patient",
        "Summed across selected tissue and cell classes",
    )
a = table(s / "GSE205506_timing.tsv")
verify(
    len(a) == 40
    and not a.duplicated(["patient", "time"]).any()
    and (a.time == "pre").sum() == 10,
    "PD-1 timepoints and subject identities",
)
zones = table(v / "zones.tsv")
v1 = zones.drop_duplicates("sample")
verify(
    len(zones) == 43
    and not zones.duplicated(["sample", "zone"]).any()
    and (
        zones.groupby("sample").units.sum() == zones.groupby("sample").kept.first()
    ).all()
    and v1.groupby("cohort").kept.sum().to_dict()
    == {"GSE280318": 2506624, "GSE280313": 10794, "GSE285505": 12944},
    "Spatial partitions sum to the 12 accepted libraries",
)
gradient = table(v / "gradient.tsv")
verify(
    len(gradient) == 8
    and set(gradient["sample"])
    == set(v1.loc[v1.definition != "normal_reference", "sample"]),
    "Eight tumour gradients",
)
for item in gradient.itertuples():
    section = zones[zones["sample"] == item.sample].set_index("zone")
    agree = []
    for col in [
        "CD8",
        "CAF",
        "TAM",
        "geo_MST",
        "near_both_singlets",
        "CD8_singlet_fraction",
    ]:
        inside, outside = section.loc[
            ["in" + str(item.width_um), "out" + str(item.width_um)], col
        ]
        agree.append(
            np.allclose(
                [inside, outside, inside / outside],
                [getattr(item, col + "_" + k) for k in ("inner", "outer", "ratio")],
                equal_nan=True,
                rtol=1e-7,
                atol=1e-12,
            )
        )
    if item.width_um == 50:
        with np.load(v / (item.sample + "_map.npz"), allow_pickle=False) as im:
            ds = im["signed"]
            both, cd8 = im["co"], im["cd8"]
            code = np.select(
                [ds < -50, ds < 0, ds <= 50, ds <= 150],
                ["deep", "in50", "out50", "out150"],
                "far",
            )
            verify(
                im["xy"].shape == (section.kept.iloc[0], 2)
                and all(
                    (code == k).sum() == z.units
                    and cd8[code == k].sum() == z.CD8_singlet_n
                    and np.isclose(both[code == k].mean(), z.near_both_singlets)
                    for k, z in section.iterrows()
                )
                and np.isclose(
                    item.both_50_150, section.loc["out150", "near_both_singlets"]
                ),
                item.sample + " saved map, partition, CD8 and neighbourhood",
            )
    verify(all(agree), item.sample + " matched gradient and ratios")
typed = pd.concat(
    [table(f) for f in sorted(v.glob("*_typed_neighbors.tsv"))], ignore_index=True
)
pair = table(v / "hd_pairs.tsv")
verify(
    len(pair) == 180
    and typed.equals(pair[typed.columns])
    and np.allclose(
        pair.fraction,
        pair.near_positive / pair.ligand_bins.replace(0, np.nan),
        equal_nan=True,
    ),
    "HD sender and receptor neighbourhood denominators",
)
for c, x in v1.groupby("cohort"):
    add(
        c,
        "spatial_RNA",
        "",
        "bins" if c == "GSE280318" else "spots",
        x.kept.sum(),
        "sample",
        f"{len(x)} sections, {(x.definition != 'normal_reference').sum()} tumour. P2 shared between HD and conventional",
    )
verify(
    v1["sample"].is_unique and len(v1) == 12 and (v1.kept <= v1.raw).all(),
    "Visium sections and library QC",
)
for file in sorted(b.glob("*_scores.tsv")):
    a = table(file)
    co = a.cohort.iloc[0]
    n = a.patient.nunique()
    add(
        co,
        "MS" if co == "CPTAC_protein" else "bulk",
        n,
        "profiles",
        len(a),
        "patient",
        "Nested within GSE17538"
        if co == "GSE17536"
        else "Before endpoint-specific filtering",
    )
verify(
    len(table(b / "CPTAC_matched.tsv")) == 96
    and len(table(b / "nested_GSM.tsv")) == 177,
    "Paired proteogenomics and nested GEO cohort",
)
verify(
    len(table(b / "cox.tsv").dropna(subset=["q"])) == 3,
    "Three independent CRC OS tests",
)
cox = table(b / "cox.tsv")
os_family = cox.dropna(subset=["q"])
verify(
    set(os_family.cohort) == {"TCGA", "GSE39582", "GSE17538"}
    and os_family.endpoint.eq("OS").all()
    and os_family.model.eq("clinical").all()
    and np.allclose(qval(os_family.p), os_family.q),
    "CRC primary OS family and BH",
)
for row in cox[
    cox.model.isin(["clinical", "crude"]) & cox.cohort.ne("IMvigor210")
].itertuples():
    score = table(
        b / (row.cohort + "_scores.tsv"),
        na_values=["[Not Available]", "[Not Applicable]"],
    )
    time, event = (
        ("OS", "death")
        if row.endpoint == "OS"
        else ("secondary_time", "secondary_event")
    )
    score = score[
        pd.to_numeric(score[time], errors="coerce").gt(0)
        & score[event].isin([0, 1])
        & score.MST.notna()
    ].copy()
    if row.model == "clinical":
        score = score.dropna(subset=["age", "sex", "stage"])
        score = score[
            score.stage.astype(str)
            .str.removeprefix("Stage ")
            .isin("I II III IV 0 1 2 3 4".split())
        ]
    verify(
        (score.patient.nunique(), score[event].sum()) == (row.n, row.events)
        and (row.flag != "low_events" or np.isnan(row.HR)),
        f"{row.cohort} {row.endpoint} {row.model} patients and events",
    )
rep = table(s / "GSE132465_replication.tsv")
verify(
    len(rep) == 253
    and rep.rep_p.notna().sum() == 208
    and rep.replicated.sum() == 1
    and np.allclose(rep.rep_q, qval(rep.rep_p.fillna(1))),
    "Independent follow-up across all 253 hits",
)
a = table(R / "06_candidate/COL4A2_ITGB5_HD.tsv")
for i in a.itertuples():
    zone = {"inner50": "in50", "outer50": "out50", "outer50_150": "out150"}[i.zone]
    z = zones[(zones["sample"] == i.sample) & (zones.zone == zone)].iloc[0]
    verify(
        (i.bins, i.F, i.M) == (z.units, z.CAF_singlet_n, z.TAM_singlet_n),
        i.sample + " " + zone + " candidate bins and cell types",
    )
verify(
    len(a) == 9
    and (a.col4a2_pos_F_n + a.col4a2_neg_F_n == a.F).all()
    and (a.col4a2_pos_near <= a.F_lig).all(),
    "HD candidate strata and distinct denominators",
)
q = table(s / "state_summary.tsv", dtype={"pattern": str})
verify(
    (q.cells_detected <= q.total_cells).all() and q["median"].between(0, 1).all(),
    "Marker co-detection denominators",
)
for name in ["01_Gate1", "02_RNA_spatial", "03_Bulk_CPTAC", "04_Clinical_audit"]:
    base = Path("04_figures/Phase1") / name
    with Image.open(base.with_suffix(".png")) as im:
        verify(
            im.size == (3600, 2280)
            and abs(im.info["dpi"][0] - 300) < 0.02
            and base.with_suffix(".pdf").stat().st_size > 1000,
            name + " PNG size, DPI and PDF",
        )
        im.verify()
save(
    pd.DataFrame(
        entries,
        columns="study modality patients observation_unit observations id_field notes".split(),
    ),
    K / "cohort_registry.tsv",
)
save(pd.DataFrame(eligibility), R / "00_clinical/eligibility.tsv")
save(pd.DataFrame(checks, columns=["test", "result"]), out / "checks.tsv")
versions = ["Python " + platform.python_version(), platform.platform()]
for k in [
    "pandas",
    "numpy",
    "scipy",
    "h5py",
    "statsmodels",
    "scikit-image",
    "threadpoolctl",
    "openpyxl",
    "pyarrow",
    "matplotlib",
    "Pillow",
    "scikit-learn",
    "torch",
    "pytest",
    "requests",
]:
    versions.append(k + "==" + md.version(k))
versions.append(
    subprocess.check_output(
        [
            "Rscript",
            "--vanilla",
            "-e",
            'cat(R.version.string, "\\n");for(k in c("survival","Biobase"))cat(k,as.character(packageVersion(k)),"\\n")',
        ],
        text=True,
    )
)
(doc / "software_versions.txt").write_text("\n".join(versions))
print("PASS", len(checks), "invariants;", len(entries), "cohort/assay records.")
