"""Figures are built exclusively from the current Phase 0–1 tables and coordinate arrays."""

from keys import *
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter
from PIL import Image

ink = "#142E43"
muted = "#506778"
teal = "#007D79"
aqua = "#70C7B6"
red = "#B8442C"
blue = "#416CAD"
light = "#E9F0F3"
gray = "#8399A8"
gold = "#D8912F"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.labelpad": 7,
        "axes.titlecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#B8C7CF",
        "xtick.color": muted,
        "ytick.color": muted,
        "xtick.major.size": 3,
        "ytick.major.size": 0,
        "pdf.fonttype": 42,
        "axes.axisbelow": True,
    }
)
dest = Path("04_figures/Phase1")
dest.mkdir(exist_ok=True, parents=True)
g = R / "01_spatial_protein_gate1"
u = R / "02_scrna"
v = R / "03_visium"
w = R / "04_bulk"


def fig(n, title, sub):
    f = plt.figure(figsize=(12, 7.6), facecolor="white")
    f.text(0.05, 0.93, title, fontsize=18.5, fontweight="bold")
    f.text(0.05, 0.888, sub, fontsize=11, color=muted)
    f.text(
        0.954,
        0.936,
        f"NG   /   {n:02}",
        fontsize=10,
        color=teal,
        ha="right",
        weight="bold",
    )
    f.add_artist(Line2D([0.05, 0.95], [0.853, 0.853], color=light, lw=1.6))
    return f


def panel(f, x, y, letter, title):
    f.text(x, y, letter, color=teal, weight="bold", fontsize=13)
    f.text(x + 0.026, y, title, fontsize=12.2, weight="bold")


def finish(f, fn, footer):
    f.add_artist(Line2D([0.05, 0.95], [0.08, 0.08], color=light, lw=1.6))
    f.text(0.05, 0.041, footer, color=muted, fontsize=9.5)
    f.savefig(dest / (fn + ".png"), dpi=300)
    f.savefig(
        dest / (fn + ".pdf"), dpi=300, metadata={"CreationDate": None, "ModDate": None}
    )
    plt.close(f)
    with Image.open(dest / (fn + ".png")) as a:
        assert a.size == (3600, 2280) and abs(a.info["dpi"][0] - 300) < 0.01
        a.thumbnail((1080, 684))
        a.save(".cache/" + fn + ".png")


def strip(ax, kind="x"):
    ax.grid(axis=kind, color=light, lw=1)
    ax.spines["left"].set_visible(False)


def rowtable(f, xy, cols, pos, rows, scale=10.6, highlight=None):
    a = f.add_axes(xy)
    a.set_xlim(0, 1)
    a.set_ylim(-0.5, len(rows) + 0.6)
    a.axis("off")
    for x, k in zip(pos, cols):
        a.text(x, len(rows), k, weight="bold", va="center", color=muted, fontsize=9.6)
    for i, row in enumerate(rows):
        j = len(rows) - 1 - i
        if i % 2 == 0:
            a.add_patch(Rectangle((0, j - 0.48), 1, 0.96, color="#F1F6F8", lw=0))
        for t, (x, k) in enumerate(zip(pos, row)):
            a.text(
                x,
                j,
                k,
                va="center",
                weight="bold" if t == 0 else "normal",
                fontsize=scale,
                color=red if t == highlight else ink,
            )


def first():
    a = table(g / "gate1.tsv")
    q = (
        table(g / "geometry_sensitivity.tsv")
        .query("exposure=='excess'")
        .set_index("platform")
    )
    f = fig(
        1,
        "Interface coverage and CD8 entry across three platforms",
        "Within-region comparisons of epithelial nests   /   30 µm coverage radius   /   50 µm bands on both sides",
    )
    panel(f, 0.05, 0.791, "A", "Adjusted association with CD8 entry")
    panel(f, 0.54, 0.791, "B", "Abundance-preserving null distribution")
    ax = f.add_axes([0.122, 0.488, 0.327, 0.246])
    bx = f.add_axes([0.607, 0.488, 0.334, 0.246])
    for b in [ax, bx]:
        strip(b)
        b.axvline(0, color=gray, lw=1.1)
        b.set_yticks([2, 1, 0], ["CODEX", "IMC", "Orion"])
        b.set_ylim(-0.52, 2.52)
    ax.set_xlim(-0.38, 0.23)
    bx.set_xlim(-0.19, 0.185)
    for i, t in a.iterrows():
        y = 2 - i
        z = q.loc[t.platform]
        for y1, rec, c, mk in [(y + 0.115, t, teal, "o"), (y - 0.115, z, blue, "s")]:
            ax.plot([rec.lo, rec.hi], [y1] * 2, color=c, lw=2)
            ax.plot(rec.beta, y1, marker=mk, color=c, ms=6)
        vals = table(g / (t.platform + "_null.tsv")).beta_null
        violin = bx.violinplot(
            vals, positions=[y], vert=False, widths=0.56, showextrema=False
        )
        for el in violin["bodies"]:
            el.set_facecolor("#A7BECB")
            el.set_edgecolor(gray)
            el.set_alpha(0.8)
        bx.plot(
            [np.quantile(vals, 0.025), np.quantile(vals, 0.975)],
            [y] * 2,
            c=muted,
            lw=1.4,
        )
        bx.plot(t.beta, y, "D", ms=6, color=red)
    ax.set_xlabel("Change in log density ratio per 10 pp (95% CI)")
    bx.set_xlabel("Regression coefficient across 199 label permutations")
    ax.legend(
        [
            Line2D([], [], color=teal, marker="o"),
            Line2D([], [], color=blue, marker="s"),
        ],
        ["Observed coverage", "Residual coverage¹"],
        ncol=2,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        fontsize=9,
    )
    bx.legend(
        [Line2D([], [], color=red, marker="D", lw=0), Line2D([], [], color=gray, lw=5)],
        ["Observed", "Permutation distribution"],
        ncol=2,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        fontsize=9,
    )
    panel(f, 0.05, 0.326, "C", "No platform met all Gate 1 criteria")
    rows = []
    for r in a.itertuples():
        rows.append(
            [
                r.platform,
                f"{r.paired_FE_patients} / {r.patients}",
                str(r.paired_nests),
                f"{r.beta:.3f}",
                f"{r.q:.4f}",
                f"{r.perm_p:.2f}",
                f"{r.count_p:.3f}",
                f"{r.paired_p:.3f}",
            ]
        )
    rowtable(
        f,
        [0.05, 0.145, 0.9, 0.16],
        [
            "Platform",
            "Patients²",
            "Nests",
            "Slope",
            "BH q",
            "Permutation P",
            "Count P",
            "Paired P",
        ],
        [0.012, 0.154, 0.28, 0.379, 0.49, 0.60, 0.775, 0.899],
        rows,
        highlight=5,
    )
    f.text(
        0.05,
        0.107,
        "¹ Observed minus expected coverage, adjusted for expectation and tissue geometry.   ² Same-region model / cohort. Orion uses four whole slides.",
        fontsize=9.1,
        color=muted,
    )
    finish(
        f,
        "01_Gate1",
        "Lower log ratios indicate lower relative CD8 density inside the nest. Patient-clustered intervals. IMC lacks vascular annotation. Orion is descriptive.",
    )


def second():
    f = fig(
        2,
        "Myeloid and stromal signals near epithelial regions",
        "CRC single-cell RNA and Visium HD   /   independent epithelial segmentation   /   three tumour specimens at 8 µm",
    )
    panel(f, 0.05, 0.79, "A", "Marker detection by cell population")
    d = table(u / "subtype_patient_medians.tsv")
    d = d[(d.cohort == "GSE178341") & (d.tissue == "T")].copy()
    d.index = d.subtype.str[:4]
    d = d.loc[["cS26", "cS27", "cS28", "cS29", "cM02"]]
    ax = f.add_axes([0.206, 0.554, 0.265, 0.177])
    h = d[F + M].values
    ax.imshow(
        h,
        aspect="auto",
        vmin=0,
        vmax=1,
        cmap=LinearSegmentedColormap.from_list("p", ["#F0F6F7", "#79CCBF", "#006968"]),
    )
    for (i, j), a in np.ndenumerate(h):
        ax.text(
            j,
            i,
            str(round(a * 100)),
            ha="center",
            va="center",
            fontsize=8.2,
            color="white" if a > 0.69 else ink,
        )
    ax.set_yticks(
        range(5),
        [
            f"{k} ({n})"
            for k, n in zip(
                [
                    "Myofibro",
                    "CXCL14+ CAF",
                    "GREM1+ CAF",
                    "MMP3+ CAF",
                    "Macrophage-like",
                ],
                d.patients,
            )
        ],
        fontsize=9,
    )
    ax.set_xticks(range(8), F + M, rotation=38, ha="right", fontsize=8.5)
    ax.axvline(3.5, color="white", lw=2)
    ax.spines[:].set_visible(False)
    f.text(
        0.05,
        0.457,
        "GSE178341  ·  median % positive per patient  ·  (n) patients",
        color=muted,
        fontsize=9.2,
    )
    panel(f, 0.05, 0.39, "B", "Cross-lineage RNA correlation")
    lr = table(u / "GSE132465_replication.tsv")
    data = []
    for L, W, S in [("SPP1", "ITGAV", "M"), ("COL4A2", "ITGB5", "F")]:
        y = lr[(lr.ligand == L) & (lr.receptor == W) & (lr.sender == S)].iloc[0]
        data.append(
            [L + " / " + W, f"{y.rho:+.3f}", f"{y.rep_rho:+.3f}", f"{y.rep_q:.3f}"]
        )
    f.text(
        0.05,
        0.346,
        "Discovery, GSE178341 (42)    ·    Check, GSE132465 (18)",
        fontsize=9.3,
        color=muted,
    )
    rowtable(
        f,
        [0.05, 0.177, 0.428, 0.144],
        ["RNA pair", "First ρ", "Check ρ", "Check q"],
        [0.014, 0.408, 0.594, 0.814],
        data,
        10.1,
    )
    f.text(
        0.05,
        0.128,
        "One of 253 discovery hits passed the post hoc replication test.",
        fontsize=9.15,
        color=teal,
    )
    panel(f, 0.522, 0.79, "C", "Spatial neighbourhoods in P2")
    z = np.load(one(v, "*P2CRC_map.npz"))
    xy = (z["xy"] / 8).astype(int)
    ix = tuple(xy[:, ::-1].T)
    img = np.zeros((xy[:, 1].max() + 1, xy[:, 0].max() + 1), np.uint8)
    img[ix] = np.where(z["signed"] < 0, 2, 1)
    img[tuple(xy[z["co"] > 0, ::-1].T)] = 3
    ax = f.add_axes([0.522, 0.466, 0.193, 0.277])
    ax.imshow(
        img,
        cmap=ListedColormap(["white", "#E7EDF0", "#91A7BD", teal]),
        interpolation="nearest",
    )
    ax.axis("off")
    ax.plot([26, 151], [img.shape[0] - 39] * 2, color=ink, lw=2)
    bx = f.add_axes([0.739, 0.481, 0.215, 0.244])
    bx.axis("off")
    for j, (c, s) in enumerate(
        [
            ("#91A7BD", "Epithelial-rich"),
            ("#E7EDF0", "Other tissue"),
            (teal, "Both populations nearby"),
        ]
    ):
        bx.add_patch(Rectangle((0, 0.88 - j * 0.18), 0.055, 0.072, fc=c, lw=0))
        bx.text(0.09, 0.91 - j * 0.18, s, va="center", fontsize=9.6)
    bx.text(
        0,
        0.18,
        "CAF / myofibroblast and\nmacrophage singlet calls\nwithin a 7 × 7 bin window.",
        fontsize=9.2,
        linespacing=1.4,
        color=muted,
    )
    bx.text(0, 0, "Scale bar   1 mm", fontsize=9, color=ink)
    panel(f, 0.522, 0.39, "D", "Gradient across the epithelial edge")
    a = table(v / "gradient.tsv").query("study=='GSE280318'")
    rowtable(
        f,
        [0.522, 0.153, 0.432, 0.192],
        ["Case", "Outer 0–50", "50–150 µm", "CD8A I/O"],
        [0.02, 0.212, 0.502, 0.79],
        [
            [
                r["sample"].split("_")[1][:2],
                f"{r['near_both_singlets_outer']:.1%}",
                f"{r['both_50_150']:.1%}",
                f"{r['CD8_ratio']:.2f}",
            ]
            for _, r in a.iterrows()
        ],
        10.2,
    )
    f.text(
        0.522,
        0.115,
        "Both-population fractions outside  ·  CD8A inside / outside",
        fontsize=9.2,
        color=muted,
    )
    finish(
        f,
        "02_RNA_spatial",
        "CD8A is normalized to total transcripts in each 50 µm band. Mixed bins and cross-patient RNA correlations cannot establish signalling or T-cell transit.",
    )


def third():
    f = fig(
        3,
        "Bulk prognosis varies across colorectal cancer cohorts",
        "Equal-weight stromal and myeloid modules   /   continuous scores   /   independent RNA and protein measurements",
    )
    panel(f, 0.05, 0.789, "A", "Overall survival per SD of bulk RNA score")
    a = table(w / "cox.tsv")
    a = (
        a[(a.model == "clinical") & (a.endpoint == "OS")]
        .set_index("cohort")
        .loc[["TCGA", "GSE39582", "GSE17538", "GSE17536"]]
    )
    ax = f.add_axes([0.181, 0.493, 0.225, 0.246])
    strip(ax)
    ax.axvline(1, c=gray, lw=1)
    tx = f.add_axes([0.416, 0.493, 0.189, 0.246])
    tx.set_xlim(0, 1)
    tx.set_ylim(-0.5, 3.5)
    tx.axis("off")
    for i, (name, r) in enumerate(a.iterrows()):
        y = 3 - i
        c = teal if i != 3 else gray
        ax.plot([r.lo, r.hi], [y, y], lw=2, color=c)
        ax.plot(r.HR, y, marker="o", color=c, ms=7)
        tx.text(
            0, y, f"{r.HR:.3f}  ({r.lo:.3f}–{r.hi:.3f})", va="center", fontsize=10.3
        )
        tx.text(
            0.805,
            y,
            f"{r.q:.3f}" if i != 3 else "Nested",
            va="center",
            fontsize=9.4,
            color=muted,
        )
    for x, k in [(0, "HR  (95% CI)"), (0.805, "BH q")]:
        tx.text(x, 3.61, k, weight="bold", fontsize=9, color=muted)
    ax.set_yticks(
        [3, 2, 1, 0],
        [f"{k}\n{r.n} / {r.events}" for k, r in a.iterrows()],
        fontsize=9.6,
    )
    ax.set_xscale("log")
    ax.set_xlim(0.75, 2.05)
    ax.set_ylim(-0.5, 3.5)
    ax.set_xticks([0.8, 1, 1.25, 1.6, 2], ["0.8", "1.0", "1.25", "1.6", "2.0"])
    ax.minorticks_off()
    ax.set_xlabel("Age, sex and stage-adjusted HR")
    f.text(
        0.05,
        0.396,
        "Patients / deaths. All 177 GSE17536 samples are present in GSE17538.",
        color=muted,
        fontsize=9.7,
    )
    panel(f, 0.64, 0.789, "B", "Paired CPTAC measurements")
    b = table(w / "CPTAC_matched.tsv")
    s = table(w / "CPTAC_concordance.tsv").iloc[0]
    bx = f.add_axes([0.692, 0.486, 0.255, 0.252])
    bx.scatter(
        b.MST_rna,
        b.MST_ms,
        s=22,
        color=teal,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.35,
    )
    bx.grid(color=light)
    bx.set(
        xlabel="RNA score",
        ylabel="Mass spectrometry score",
        xticks=[-2, -1, 0, 1, 2],
        yticks=[-2, -1, 0, 1, 2],
        ylim=(-2.4, 2.6),
    )
    bx.text(
        0.02,
        0.89,
        f"ρ = {s.rho:.3f}     n = {s.n}",
        transform=bx.transAxes,
        fontsize=10.4,
        fontweight="bold",
    )
    f.text(
        0.64,
        0.396,
        "Seven of eight markers measured in protein. SPP1 is absent.",
        fontsize=9.1,
        color=muted,
    )
    panel(f, 0.05, 0.332, "C", "Checks on reproducibility and immune response")
    df = table(w / "GSE17538_by_center.tsv").set_index("center")
    rr = table(w / "response.tsv").query("cohort=='IMvigor210'").set_index("test")
    rows = []
    for k in ["MCC", "VMC"]:
        t = df.loc[k]
        rows.append(
            [
                "GSE17538  ·  " + k,
                "Overall survival",
                f"{int(t.n)} / {int(t.deaths)}",
                f"HR  {t.HR:.2f}  ({t.lo:.2f}–{t.hi:.2f})",
                f"{t.P:.4f}",
            ]
        )
    for k, label in [
        ("response", "Response vs no response"),
        ("immune", "Excluded vs inflamed"),
    ]:
        t = rr.loc[k]
        rows.append(
            [
                "IMvigor210  ·  UC",
                label,
                f"{t.n} / {t.positive}",
                f"OR  {t.OR:.2f}  ({t.lo:.2f}–{t.hi:.2f})",
                f"{t.p:.4f}",
            ]
        )
    rowtable(
        f,
        [0.05, 0.103, 0.90, 0.209],
        [
            "Source",
            "Endpoint or phenotype",
            "N / positive¹",
            "Per SD (95% CI)",
            "Nominal P",
        ],
        [0.012, 0.255, 0.55, 0.681, 0.897],
        rows,
        10.2,
    )
    finish(
        f,
        "03_Bulk_CPTAC",
        "¹ Deaths, responses or excluded phenotypes. UC denotes urothelial cancer. The bulk score measures composition and expression, without spatial information.",
    )


def fourth():
    f = fig(
        4,
        "Clinical slide audit and external validation design",
        "Five target cohorts   /   patient-level joins   /   image metadata only   /   no clinical WSI predictions",
    )
    panel(f, 0.05, 0.792, "A", "S-BIAD1407 eligibility by cohort")
    a = table(K / "clinical_flow.tsv")
    rows = []
    for co, mpp in [("MISSONI", "0.11"), ("BRAF", "0.11"), ("VALENTINO", "0.44")]:
        v1 = a[a.cohort == co].set_index("criterion")

        def fmt(k):
            x = v1.loc[k]
            return f"{x.patients} / {x.slides}"

        rows.append(
            [
                co,
                mpp,
                *[
                    fmt(k)
                    for k in [
                        "all",
                        "reported_pair",
                        "observed_pair",
                        "primary_candidate",
                    ]
                ],
                "Hold",
            ]
        )
    rowtable(
        f,
        [0.05, 0.568, 0.90, 0.194],
        ["Cohort", "µm/px", "All", "PD + time", "Time > 0", "Primary¹", "PFS"],
        [0.013, 0.196, 0.301, 0.458, 0.61, 0.752, 0.922],
        rows,
        10.9,
        6,
    )
    f.text(
        0.05,
        0.528,
        "Patients / slides. The published totals are recovered from 375 patients and 458 slides with a PD flag and time, including one zero interval.",
        fontsize=9.7,
    )
    f.text(
        0.05,
        0.488,
        "¹ Positive time, untreated primary and, for MISSONI, FFPE and ICI. Most VALENTINO tissue sites are unspecified. Composite event coding remains unresolved.",
        fontsize=9.2,
        color=muted,
    )
    panel(f, 0.05, 0.416, "B", "TCGA patients by source-site fold")
    t = table(K / "tcga_coadread_splits.tsv")
    x = t.groupby("site_fold").patient_id.nunique()
    ax = f.add_axes([0.135, 0.171, 0.31, 0.198])
    strip(ax)
    ax.barh(range(5), x.values, color=[teal, blue, gray, gray, gray], height=0.61)
    ax.invert_yaxis()
    ax.set_xlim(0, 295)
    ax.set_yticks(
        range(5),
        ["0   Held out", "1   Validation", "2   Dev.²", "3   Dev.²", "4   Dev.²"],
        fontsize=9.1,
    )
    for j, n in enumerate(x):
        ax.text(n + 5, j, str(n), va="center", fontsize=9.6, weight="bold")
    f.text(
        0.05,
        0.101,
        "616 patients  ·  624 slides  ·  37 TSS codes  ·  24 grouped sources",
        fontsize=9.2,
        color=muted,
    )
    panel(f, 0.515, 0.416, "C", "CPTAC linkage requires tissue review")
    q = table(K / "cptac_coad_matched.tsv")
    q = q[q.url.notna()]
    c = q[q.protein_id_match]
    rows = [
        ["TCIA summary", "106", "373"],
        ["PathDB file inventory", str(q.patient.nunique()), str(len(q))],
        ["Proteomic ID match", str(c.patient.nunique()), str(len(c))],
        [
            "Slide tissue verified",
            str(c[c.tissue_match_confirmed].patient.nunique()),
            str(c.tissue_match_confirmed.sum()),
        ],
    ]
    rowtable(
        f,
        [0.515, 0.145, 0.435, 0.24],
        ["Source or restriction", "IDs", "Slides"],
        [0.022, 0.64, 0.834],
        rows,
        10.4,
    )
    f.text(
        0.515,
        0.101,
        "The portal summary and the file inventory describe different sets.",
        fontsize=9.2,
        color=muted,
    )
    finish(
        f,
        "04_Clinical_audit",
        "² Development folds are reserved for downstream analyses. The image model is learned in Orion. Tissue-source codes do not prove distinct hospitals or scanners.",
    )


if __name__ == "__main__":
    first()
    second()
    third()
    fourth()
