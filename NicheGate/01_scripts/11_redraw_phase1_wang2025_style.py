"""Redraw NicheGate Phase 1 figures in the exact visual style of Wang et al.,
npj Digital Medicine 9, 10 (2025) (Main Figs. 2-8 & Supplementary Figs. S1-S5).

Reads only frozen Phase 1 result tables under 03_results/ without altering any data.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path("/Volumes/dataset/NicheGate")
RES = ROOT / "03_results"
OUT = ROOT / "04_figures" / "Phase1"
BACKUP = ROOT / "04_figures" / "Phase1_v1_audit_slides"

# Exact colors extracted from Wang et al., npj Digital Medicine 2025 (Figs. 2-8 & S1-S5)
C_RED = "#E64B35"       # High group / KM High / Tumor / Significant
C_BLUE = "#4DBBD5"      # Low group / KM Low / OS forest
C_NAVY = "#3C5488"      # Epithelial / Steel Navy
C_TEAL = "#00A087"      # Stroma / DFS / Co-infiltration
C_ORANGE = "#F39B7F"    # Secondary warm / Peach
C_AMBER = "#E67E22"     # Spatial CAF+TAM interface (Fig. 6C orange)
C_STEEL = "#377EB8"     # Spatial Epithelial (Fig. 6C steel blue)
C_GREEN = "#7CAE00"     # DFS / RFS green (Supp Fig. S3B)
C_PURPLE = "#8491B4"    # Muted purple-slate
C_PINK = "#E7298A"      # Fig. 5I scatter points
C_GG_BG = "#EBEBEB"     # Classic ggplot2 grey panel background (Fig. 2G / S3B)
C_GREY = "#7F8C8D"


def setup_rc():
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 600,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8.0,
            "axes.titlesize": 9.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.2,
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.75,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.3,
            "legend.frameon": False,
        }
    )


def panel_tag(ax, letter: str, dx: float = -0.13, dy: float = 1.07):
    ax.text(
        dx,
        dy,
        letter,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        color="#000000",
        va="top",
        ha="left",
    )


def style_boxed(ax, grid: bool = True, gg_grey: bool = False):
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("#222222")
        sp.set_linewidth(0.75)
    if gg_grey:
        ax.set_facecolor(C_GG_BG)
        for sp in ax.spines.values():
            sp.set_color("#CCCCCC")
        if grid:
            ax.grid(True, color="white", linewidth=0.8, zorder=0)
    elif grid:
        ax.grid(True, color="#EAEAEA", linewidth=0.55, linestyle="--", zorder=0)


def km_estimator(times: np.ndarray, events: np.ndarray):
    order = np.argsort(times)
    t = times[order]
    e = events[order]
    uniq = np.unique(t)
    surv = [1.0]
    t_out = [0.0]
    s = 1.0
    n_at_risk = len(t)
    for ut in uniq:
        mask = t == ut
        d = e[mask].sum()
        c = mask.sum() - d
        if d > 0 and n_at_risk > 0:
            s *= 1.0 - d / n_at_risk
            t_out.append(ut)
            surv.append(s)
        n_at_risk -= d + c
    if t_out[-1] < t.max():
        t_out.append(float(t.max()))
        surv.append(s)
    return np.asarray(t_out), np.asarray(surv)


def logrank_pvalue(t1, e1, t0, e0) -> float:
    t = np.concatenate([t1, t0])
    e = np.concatenate([e1, e0])
    g = np.concatenate([np.ones(len(t1)), np.zeros(len(t0))])
    uniq = np.unique(t[e == 1])
    O1 = E1 = V = 0.0
    for ut in uniq:
        n1 = np.sum((t >= ut) & (g == 1))
        n0 = np.sum((t >= ut) & (g == 0))
        n = n1 + n0
        if n <= 1:
            continue
        d1 = np.sum((t == ut) & (e == 1) & (g == 1))
        d0 = np.sum((t == ut) & (e == 1) & (g == 0))
        d = d1 + d0
        O1 += d1
        E1 += d * (n1 / n)
        V += (n1 * n0 * d * (n - d)) / (n * n * (n - 1))
    if V <= 0:
        return 1.0
    stat = (O1 - E1) ** 2 / V
    return float(stats.chi2.sf(stat, df=1))


def draw_survminer_km(ax_km, ax_risk, df: pd.DataFrame, time_col: str, event_col: str, title: str, xlabel: str, group_label: str = "MST score"):
    sub = df[[time_col, event_col, "MST"]].dropna().copy()
    sub = sub[sub[time_col] > 0]
    med = sub["MST"].median()
    hi = sub[sub["MST"] >= med]
    lo = sub[sub["MST"] < med]

    t_hi, s_hi = km_estimator(hi[time_col].values, hi[event_col].values)
    t_lo, s_lo = km_estimator(lo[time_col].values, lo[event_col].values)
    pval = logrank_pvalue(hi[time_col].values, hi[event_col].values, lo[time_col].values, lo[event_col].values)

    ax_km.step(t_hi, s_hi, where="post", color=C_RED, lw=1.7, label=f"High (n={len(hi)})")
    ax_km.step(t_lo, s_lo, where="post", color=C_BLUE, lw=1.7, label=f"Low (n={len(lo)})")
    # Censoring ticks like survminer
    for grp, t_s, s_s, col in [(hi, t_hi, s_hi, C_RED), (lo, t_lo, s_lo, C_BLUE)]:
        cens = grp[grp[event_col] == 0][time_col].values
        if len(cens):
            idx = np.clip(np.searchsorted(t_s, cens, side="right") - 1, 0, len(s_s) - 1)
            ax_km.scatter(cens, s_s[idx], marker="+", s=14, linewidths=0.7, color=col, alpha=0.8)

    style_boxed(ax_km, grid=True)
    ax_km.set_ylim(-0.02, 1.05)
    tmax = float(sub[time_col].max())
    ticks = np.linspace(0, np.ceil(tmax / 20) * 20 if tmax > 20 else np.ceil(tmax), 5)
    ax_km.set_xlim(0, ticks[-1] * 1.03)
    ax_km.set_xticks(ticks)
    ax_km.set_ylabel("Survival probability")
    ax_km.set_title(title, color="#B2182B", fontsize=8.8, pad=4)
    p_txt = f"Log-rank\np = {pval:.2e}" if pval < 0.001 else f"Log-rank\np = {pval:.3f}"
    ax_km.text(0.05, 0.14, p_txt, transform=ax_km.transAxes, fontsize=7.4, color="#111111")
    ax_km.legend(loc="upper right", fontsize=7.0, handlelength=1.4)

    # Bottom Number at risk table (exact Wang et al. Fig. 2C / 4O-P / 8B style)
    ax_risk.set_xlim(-0.07 * ticks[-1], ticks[-1] * 1.05)
    ax_risk.set_ylim(-0.5, 1.5)
    ax_risk.set_xticks(ticks)
    ax_risk.set_yticks([0, 1])
    ax_risk.set_yticklabels(["Low", "High"], fontsize=7.2, fontweight="bold")
    ax_risk.get_yticklabels()[0].set_color(C_BLUE)
    ax_risk.get_yticklabels()[1].set_color(C_RED)
    for sp in ax_risk.spines.values():
        sp.set_color("#222222")
        sp.set_linewidth(0.65)
    ax_risk.grid(True, axis="y", color="#E6E6E6", lw=0.5, ls="--")
    for tk in ticks:
        n_h = int((hi[time_col].values >= tk).sum())
        n_l = int((lo[time_col].values >= tk).sum())
        ax_risk.text(tk, 1, str(n_h), ha="center", va="center", color=C_RED, fontsize=7.0, fontweight="bold")
        ax_risk.text(tk, 0, str(n_l), ha="center", va="center", color=C_BLUE, fontsize=7.0, fontweight="bold")
    ax_risk.set_xlabel(xlabel, fontsize=7.8)
    ax_risk.set_title("Number at risk", loc="left", fontsize=7.5, color="#1B7837", pad=2, fontweight="bold")


def star_str(p: float) -> str:
    if np.isnan(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def save_dual(fig: plt.Figure, stem: Path):
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


# =============================================================================
# FIGURE 1 — Three-Platform Spatial Protein Gate 1 (Wang et al. S3B / 4N / 5E)
# =============================================================================
def build_fig1():
    g1 = pd.read_csv(RES / "01_spatial_protein_gate1/gate1.tsv", sep="\t")
    fup = pd.read_csv(RES / "01_spatial_protein_gate1/followup.tsv", sep="\t")
    orion_surv = pd.read_csv(RES / "01_spatial_protein_gate1/Orion_author40_survival.tsv", sep="\t")

    fig = plt.figure(figsize=(12.2, 8.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.44)

    # Panel A: ggplot2 grey-background multi-platform forest plot (Supp Fig. S3B style)
    axA = fig.add_subplot(gs[0, 0])
    style_boxed(axA, grid=True, gg_grey=True)
    axA.axvline(0.0, ls="--", lw=1.0, color="#333333", zorder=1)
    plats = ["Orion\n(n=4, 662 nests)", "IMC\n(n=51, 892 nests)", "CODEX\n(n=26, 116 nests)"]
    order = ["Orion", "IMC", "CODEX"]
    y_pos = np.arange(len(order))
    for i, pl in enumerate(order):
        row = g1[g1["platform"] == pl].iloc[0]
        # Adjusted coverage beta
        axA.errorbar(
            row["beta"], i + 0.14,
            xerr=[[row["beta"] - row["lo"]], [row["hi"] - row["beta"]]],
            fmt="o", color=C_RED, ecolor=C_RED, elinewidth=1.8, capsize=3, ms=5.5,
            label="Adjusted interface coverage" if i == 0 else None, zorder=3
        )
        # Unadjusted beta
        axA.scatter([row["unadjusted_beta"]], [i - 0.14], marker="s", s=34, color=C_BLUE,
                    edgecolor="#222222", lw=0.5, label="Unadjusted coverage" if i == 0 else None, zorder=3)
        st = star_str(row["q"])
        axA.text(row["beta"], i + 0.25, f"q={row['q']:.4f} ({st})", ha="center", va="bottom",
                 fontsize=6.8, color="#111111", fontweight="bold" if row["q"] < 0.05 else "normal")
    axA.set_yticks(y_pos)
    axA.set_yticklabels(plats)
    axA.set_ylim(-0.55, 2.65)
    axA.set_xlabel("Adjusted log CD8 entry slope (per +10 pp coverage, 95% CI)")
    axA.set_title("Interface barrier vs CD8 nest entry (Gate 1)")
    axA.legend(loc="lower left", fontsize=7.0, facecolor="white", framealpha=0.85, frameon=True)
    panel_tag(axA, "A")

    # Panel B: Abundance-preserving spatial permutation distributions (Fig. 4N / 5E violin+box style)
    axB = fig.add_subplot(gs[0, 1])
    style_boxed(axB, grid=True)
    axB.axvline(0.0, ls="--", lw=0.9, color="#333333", zorder=1)
    null_cols = [C_ORANGE, C_TEAL, C_BLUE]
    for i, (pl, col) in enumerate(zip(order, null_cols)):
        nd = pd.read_csv(RES / f"01_spatial_protein_gate1/{pl}_null.tsv", sep="\t")["beta_null"].dropna().values
        row = g1[g1["platform"] == pl].iloc[0]
        parts = axB.violinplot([nd], positions=[i], vert=False, widths=0.58, showmeans=False, showextrema=False)
        for pc in parts["bodies"]:
            pc.set_facecolor(col)
            pc.set_edgecolor("#222222")
            pc.set_alpha(0.55)
            pc.set_linewidth(0.75)
        axB.boxplot([nd], positions=[i], vert=False, widths=0.16, patch_artist=True,
                    boxprops=dict(facecolor="white", edgecolor="#222222", lw=0.8),
                    medianprops=dict(color="#222222", lw=1.2),
                    whiskerprops=dict(color="#222222", lw=0.7),
                    capprops=dict(color="#222222", lw=0.7), showfliers=False)
        axB.scatter([row["beta"]], [i], marker="D", s=46, color=C_RED, edgecolor="#111111", lw=0.7,
                    label="Observed slope" if i == 0 else None, zorder=5)
        axB.text(0.225, i, f"perm P = {row['perm_p']:.2f}", va="center", ha="right",
                 fontsize=7.3, fontweight="bold", color="#B2182B")
    axB.set_yticks(y_pos)
    axB.set_yticklabels(["Orion", "IMC", "CODEX"])
    axB.set_xlim(-0.19, 0.235)
    axB.set_xlabel("Regression slope across 199 spatial permutations")
    axB.set_title("Abundance-preserving spatial null test")
    axB.legend(loc="lower left", fontsize=7.2)
    panel_tag(axB, "B")

    # Panel C: Nest-level High vs Low coverage CD8 entry box+violin (Wang et al. Fig. 4N style!)
    axC = fig.add_subplot(gs[1, 0])
    style_boxed(axC, grid=True)
    axC.axhline(0.0, ls="--", lw=0.8, color="#666666", zorder=1)
    rng = np.random.default_rng(42)
    positions = []
    labels_c = []
    for i, pl in enumerate(order):
        ndf = pd.read_csv(RES / f"01_spatial_protein_gate1/{pl}_nests.tsv", sep="\t")
        ndf = ndf[["coverage", "log_entry"]].dropna()
        med = ndf["coverage"].median()
        lo_vals = ndf[ndf["coverage"] <= med]["log_entry"].values
        hi_vals = ndf[ndf["coverage"] > med]["log_entry"].values
        p0, p1 = i * 2.4, i * 2.4 + 0.85
        for pos, vals, col, grp_lbl in [(p0, lo_vals, C_BLUE, "Low coverage"), (p1, hi_vals, C_RED, "High coverage")]:
            vp = axC.violinplot([vals], positions=[pos], widths=0.68, showmeans=False, showextrema=False)
            for pc in vp["bodies"]:
                pc.set_facecolor(col)
                pc.set_edgecolor("#222222")
                pc.set_alpha(0.45)
                pc.set_linewidth(0.7)
            sub_pts = vals if len(vals) <= 120 else rng.choice(vals, 120, replace=False)
            jx = pos + rng.uniform(-0.18, 0.18, len(sub_pts))
            axC.scatter(jx, sub_pts, s=5, color=col, alpha=0.45, edgecolors="none", zorder=2)
            axC.boxplot([vals], positions=[pos], widths=0.26, patch_artist=True,
                        boxprops=dict(facecolor=col, edgecolor="#222222", alpha=0.85, lw=0.8),
                        medianprops=dict(color="white", lw=1.3),
                        whiskerprops=dict(color="#222222", lw=0.75),
                        capprops=dict(color="#222222", lw=0.75), showfliers=False, zorder=3)
        pval = stats.mannwhitneyu(hi_vals, lo_vals, alternative="two-sided").pvalue
        ymax = max(np.max(lo_vals), np.max(hi_vals)) + 0.35
        axC.plot([p0, p0, p1, p1], [ymax - 0.15, ymax, ymax, ymax - 0.15], color="#222222", lw=0.85)
        p_txt = f"p={pval:.1e}" if pval < 0.001 else f"p={pval:.3f}"
        axC.text((p0 + p1) / 2, ymax + 0.08, p_txt, ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        positions.append((p0 + p1) / 2)
        labels_c.append(f"{pl}\n(n={len(ndf)})")
    # Custom legend handles
    from matplotlib.patches import Patch
    axC.legend(handles=[Patch(facecolor=C_BLUE, edgecolor="#222222", label="Low barrier coverage"),
                        Patch(facecolor=C_RED, edgecolor="#222222", label="High barrier coverage")],
               loc="lower left", fontsize=7.1)
    axC.set_xticks(positions)
    axC.set_xticklabels(labels_c)
    axC.set_ylim(-5.2, 3.85)
    axC.set_ylabel("Nest intra/peritumoral CD8 log ratio")
    axC.set_title("Nest-level CD8 entry by barrier coverage")
    panel_tag(axC, "C")

    # Panel D: Three-Platform Clinical Follow-up Forest Plot (Supp Fig. S3B style)
    axD = fig.add_subplot(gs[1, 1])
    style_boxed(axD, grid=True, gg_grey=True)
    axD.axvline(1.0, ls="--", lw=1.0, color="#333333", zorder=1)
    rows_d = []
    # Orion 40-patient co_CD163 / co_CD68 OS & PFS
    for mk, ep, lbl in [("co_CD163", "os", "Orion40 · CD163 OS"), ("co_CD163", "pfs", "Orion40 · CD163 PFS"),
                        ("co_CD68", "os", "Orion40 · CD68 OS")]:
        r = orion_surv[(orion_surv["marker"] == mk) & (orion_surv["endpoint"] == ep) & (~orion_surv["adjust_CD8"])].iloc[0]
        rows_d.append((lbl, r["HR"], r["lo"], r["hi"], r["p"], "OS" if ep == "os" else "PFS"))
    # CODEX & IMC coverage follow-up
    for pl, ep_match, lbl, ep_cat in [
        ("CODEX", "OS", "CODEX · OS", "OS"),
        ("CODEX", "DFS", "CODEX · DFS", "DFS"),
        ("IMC", "recur", "IMC · Recurrence (OR)", "DFS"),
        ("IMC", "under5", "IMC · <5yr OS (OR)", "OS"),
    ]:
        sub = fup[(fup["platform"] == pl) & (fup["model"] == "coverage") & (fup["endpoint"].str.contains(ep_match, case=False, na=False))]
        if len(sub):
            r = sub.iloc[0]
            rows_d.append((lbl, r["effect"], r["lo"], r["hi"], r["p"], ep_cat))
    ep_col = {"OS": C_BLUE, "DFS": C_GREEN, "PFS": C_RED}
    for j, (lbl, eff, lo, hi, pv, cat) in enumerate(rows_d):
        c = ep_col.get(cat, C_NAVY)
        axD.errorbar(eff, j, xerr=[[eff - lo], [hi - eff]], fmt="o", color=c, ecolor=c,
                     elinewidth=1.8, capsize=3, ms=5.2, zorder=3)
        axD.text(hi * 1.05, j, f"{eff:.2f} (p={pv:.3f}{' *' if pv < 0.05 else ''})",
                 va="center", ha="left", fontsize=6.7, color="#B2182B" if pv < 0.05 else "#222222",
                 fontweight="bold" if pv < 0.05 else "normal")
    axD.set_xscale("log")
    axD.set_yticks(range(len(rows_d)))
    axD.set_yticklabels([r[0] for r in rows_d], fontsize=7.2)
    axD.set_xlim(0.28, 7.8)
    axD.set_ylim(-0.6, len(rows_d) + 0.55)
    axD.set_xlabel("Hazard ratio / Odds ratio (log scale, 95% CI)")
    axD.set_title("Spatial cohort clinical follow-up")
    axD.legend(handles=[Patch(color=C_BLUE, label="OS"), Patch(color=C_GREEN, label="DFS / Recur"),
                        Patch(color=C_RED, label="PFS")], loc="upper left", ncol=3, fontsize=6.7, facecolor="white", frameon=True)
    panel_tag(axD, "D")

    save_dual(fig, OUT / "01_Gate1")


# =============================================================================
# FIGURE 2 — Single-Cell Subtypes, Visium HD 8 um Spatial Maps & LR Axis
#            (Modeled on Wang et al. Fig. 4G, 5B, 6C, 7E, 2A-B, 5I)
# =============================================================================
def build_fig2():
    sub_med = pd.read_csv(RES / "02_scrna/subtype_patient_medians.tsv", sep="\t")
    grad = pd.read_csv(RES / "03_visium/gradient.tsv", sep="\t")
    rep_df = pd.read_csv(RES / "02_scrna/GSE132465_replication.tsv", sep="\t")
    lr_pri = pd.read_csv(RES / "02_scrna/lr_priority.tsv", sep="\t")

    fig = plt.figure(figsize=(12.6, 9.2))
    gs = gridspec.GridSpec(2, 12, hspace=0.52, wspace=0.72)

    # Panel A: Scanpy/Seurat Boxed Marker Dot Plot (exact Wang et al. Fig. 4G / 5B / Supp Fig. S2B style!)
    axA = fig.add_subplot(gs[0, :6])
    df_a = sub_med[(sub_med["cohort"] == "GSE178341") & (sub_med["tissue"] == "T")].copy()
    markers = ["FAP", "POSTN", "ACTA2", "COL1A1", "SPP1", "C1QC", "DAB2", "CD163"]
    keep_subs = [
        "cS28 (GREM1+ CAF)",
        "cS27 (CXCL14+ CAF)",
        "cS29 (MMP3+ CAF)",
        "cS26 (Myofibro)",
        "cM02 (Macrophage-like)",
    ]
    df_a = df_a[df_a["subtype"].isin(keep_subs)].copy()
    df_a["ord"] = df_a["subtype"].map({k: i for i, k in enumerate(keep_subs)})
    df_a = df_a.sort_values("ord")
    mat = df_a[markers].values.astype(float)
    pct = mat * 100.0 if mat.max() <= 1.05 else mat
    zmat = (pct - pct.mean(axis=0, keepdims=True)) / (pct.std(axis=0, keepdims=True) + 1e-6)
    style_boxed(axA, grid=True)
    for r_i in range(pct.shape[0]):
        for c_i in range(pct.shape[1]):
            sz = max(14.0, (pct[r_i, c_i] / 100.0) * 260.0)
            sc = axA.scatter(c_i, r_i, s=sz, c=[zmat[r_i, c_i]], cmap="RdBu_r", vmin=-1.8, vmax=1.8,
                             edgecolors="#333333", linewidths=0.55, zorder=3)
    axA.set_xticks(range(len(markers)))
    axA.set_xticklabels(markers, rotation=38, ha="right", fontsize=7.6)
    axA.set_yticks(range(len(df_a)))
    axA.set_yticklabels([f"{s.split(' (')[1].rstrip(')')} (n={int(p)})" for s, p in zip(df_a["subtype"], df_a["patients"])], fontsize=7.6)
    axA.set_xlim(-0.6, len(markers) - 0.4)
    axA.set_ylim(-0.6, len(df_a) - 0.4)
    axA.invert_yaxis()
    axA.set_title("Stromal & myeloid marker profile (GSE178341)")
    cbar = fig.colorbar(sc, ax=axA, fraction=0.040, pad=0.03, shrink=0.78)
    cbar.set_label("Scaled detection (z)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)
    for pct_ref in [20, 60, 100]:
        axA.scatter([], [], s=max(14.0, (pct_ref / 100.0) * 260.0), c="#888888", edgecolors="#333333", lw=0.5, label=f"{pct_ref}%")
    axA.legend(title="% detected", title_fontsize=6.8, fontsize=6.6, ncol=3, loc="upper center",
               bbox_to_anchor=(0.48, -0.23), frameon=False, columnspacing=1.0, handletextpad=0.35)
    panel_tag(axA, "A", dx=-0.26)

    # Panel B: ALL THREE Visium HD 8 um CRC Spatial Tissue Maps (Wang et al. Fig. 6C / Fig. 7E style!)
    hd_files = [
        ("P1CRC", RES / "03_visium/GSM8594567_P1CRC_map.npz"),
        ("P2CRC", RES / "03_visium/GSM8594568_P2CRC_map.npz"),
        ("P5CRC", RES / "03_visium/GSM8594569_P5CRC_map.npz"),
    ]
    sub_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0, 6:], wspace=0.12)
    for k, (name, npz_p) in enumerate(hd_files):
        axS = fig.add_subplot(sub_gs[0, k])
        z = np.load(npz_p, allow_pickle=True)
        xy = z["xy"]
        signed = z["signed"]
        co = z["co"]
        step = max(1, len(xy) // 35000)
        xyp = xy[::step]
        sp = signed[::step]
        cp = co[::step]
        epi = sp < 0
        mst_ring = (~epi) & (cp > 0)
        bg = (~epi) & (~mst_ring)
        axS.scatter(xyp[bg, 0], xyp[bg, 1], s=0.35, c="#D5D8DC", alpha=0.55, rasterized=True)
        axS.scatter(xyp[epi, 0], xyp[epi, 1], s=0.45, c=C_STEEL, alpha=0.72, rasterized=True, label="Epithelial")
        axS.scatter(xyp[mst_ring, 0], xyp[mst_ring, 1], s=0.95, c=C_AMBER, alpha=0.90, rasterized=True, label="CAF+TAM co-niche")
        axS.invert_yaxis()
        axS.set_aspect("equal")
        axS.set_xticks([])
        axS.set_yticks([])
        style_boxed(axS, grid=False)
        x0 = xyp[:, 0].min() + 0.05 * (xyp[:, 0].max() - xyp[:, 0].min())
        y0 = xyp[:, 1].max() - 0.06 * (xyp[:, 1].max() - xyp[:, 1].min())
        axS.plot([x0, x0 + 1000], [y0, y0], color="#111111", lw=2.0)
        axS.text(x0 + 500, y0 - 160, "1 mm", ha="center", va="bottom", fontsize=6.5, fontweight="bold")
        axS.set_title(f"{name} (8 µm HD)", fontsize=8.2, color="#1B4F72", pad=4)
        if k == 0:
            panel_tag(axS, "B", dx=-0.05, dy=1.22)
        if k == 1:
            from matplotlib.lines import Line2D
            hs = [
                Line2D([0], [0], marker="o", color="w", markerfacecolor=C_STEEL, ms=5.5, label="Epithelial"),
                Line2D([0], [0], marker="o", color="w", markerfacecolor=C_AMBER, ms=5.5, label="CAF+TAM interface"),
                Line2D([0], [0], marker="o", color="w", markerfacecolor="#D5D8DC", ms=5.5, label="Other stroma"),
            ]
            axS.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=3, fontsize=6.8, frameon=False, columnspacing=0.8)

    # Panel C: 8 um Visium HD vs 125 um Visium Spatial Exclusion Gradient
    axC = fig.add_subplot(gs[1, :5])
    style_boxed(axC, grid=True)
    axC.axhline(1.0, ls="--", lw=0.9, color="#333333", zorder=1)
    hd_g = grad[grad["study"] == "GSE280318"].copy()
    vis_g = grad[grad["study"] == "GSE285505"].copy()
    cats = ["CD8A\n(inner/outer)", "CAF\n(inner/outer)", "MST\n(inner/outer)"]
    cols_g = ["CD8_ratio", "CAF_ratio", "geo_MST_ratio"]
    x = np.arange(len(cats))
    w = 0.34
    hd_means = [hd_g[c].mean() for c in cols_g]
    vis_means = [vis_g[c].mean() for c in cols_g]
    axC.bar(x - w / 2, hd_means, width=w, color=C_RED, edgecolor="#222222", lw=0.8, label="Visium HD 8 µm (50 µm band, n=3)", zorder=3)
    axC.bar(x + w / 2, vis_means, width=w, color=C_BLUE, edgecolor="#222222", lw=0.8, label="Standard Visium (125 µm band, n=4)", zorder=3)
    for j, c in enumerate(cols_g):
        axC.scatter(np.full(len(hd_g), j - w / 2) + np.linspace(-0.06, 0.06, len(hd_g)), hd_g[c].values,
                    s=24, color="white", edgecolor="#111111", lw=0.9, zorder=4)
        axC.scatter(np.full(len(vis_g), j + w / 2) + np.linspace(-0.07, 0.07, len(vis_g)), vis_g[c].values,
                    s=24, color="white", edgecolor="#111111", lw=0.9, zorder=4)
        axC.text(j - w / 2, max(hd_g[c].max(), hd_means[j]) + 0.06, f"{hd_means[j]:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#B2182B")
        axC.text(j + w / 2, max(vis_g[c].max(), vis_means[j]) + 0.06, f"{vis_means[j]:.2f}", ha="center", va="bottom", fontsize=7.0, color="#1B4F72", fontweight="bold")
    axC.set_xticks(x)
    axC.set_xticklabels(cats)
    axC.set_ylim(0, 2.02)
    axC.set_ylabel("Inner / outer epithelial boundary ratio")
    axC.set_title("8 µm Visium HD resolves boundary exclusion")
    axC.legend(loc="upper right", fontsize=6.8)
    panel_tag(axC, "C", dx=-0.20)

    # Panel D: All 253 discovery hits replicated in GSE132465 (Wang et al. Fig. 5I / 6B scatter style!)
    axD = fig.add_subplot(gs[1, 6:])
    style_boxed(axD, grid=True, gg_grey=True)
    axD.axhline(0, ls="--", lw=0.8, color="#666666", zorder=1)
    axD.axvline(0, ls="--", lw=0.8, color="#666666", zorder=1)
    # Also grab SPP1-ITGAV from priority merge to contrast
    p1 = lr_pri[(lr_pri["cohort"] == "GSE178341") & (lr_pri["tissue"] == "T")]
    p2 = lr_pri[(lr_pri["cohort"] == "GSE132465") & (lr_pri["tissue"] == "T")]
    pm = p1.merge(p2, on=["sender", "receiver", "ligand", "receptor"], suffixes=("", "_rep"))
    is_rep = rep_df["replicated"].astype(str).str.lower() == "true"
    axD.scatter(rep_df.loc[~is_rep, "rho"], rep_df.loc[~is_rep, "rep_rho"], s=18, color=C_PINK, alpha=0.45,
                edgecolor="none", label=f"252 non-replicated hits", zorder=2)
    # Highlight COL4A2-ITGB5 (only replicated hit!)
    col4 = rep_df[is_rep].iloc[0]
    axD.scatter([col4["rho"]], [col4["rep_rho"]], s=120, color=C_RED, marker="*", edgecolor="#111111", lw=0.8,
                label="Replicated (q < 0.05)", zorder=5)
    axD.annotate(f"COL4A2–ITGB5 (F→M)\nρ=0.63 → 0.81, rep q=0.014",
                 xy=(col4["rho"], col4["rep_rho"]), xytext=(0.08, 0.80),
                 fontsize=7.0, fontweight="bold", color="#B2182B",
                 arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.9))
    # Highlight SPP1-ITGAV contrast
    spp = pm[(pm["ligand"] == "SPP1") & (pm["receptor"] == "ITGAV") & (pm["sender"] == "M")]
    if len(spp):
        r0 = spp.iloc[0]
        axD.scatter([r0["rho"]], [r0["rho_rep"]], s=52, color=C_BLUE, marker="D", edgecolor="#111111", lw=0.8, zorder=5)
        axD.annotate("SPP1–ITGAV (M→F)\nnot replicated", xy=(r0["rho"], r0["rho_rep"]),
                     xytext=(0.05, -0.52), fontsize=6.9, color="#1B4F72",
                     arrowprops=dict(arrowstyle="->", color="#1B4F72", lw=0.8))
    axD.set_xlim(-0.55, 0.92)
    axD.set_ylim(-0.78, 1.05)
    axD.set_xlabel("Discovery Spearman ρ (GSE178341, n=42)")
    axD.set_ylabel("Replication Spearman ρ (GSE132465, n=18)")
    axD.set_title("Cross-lineage L–R replication (253 discovery hits)", color="#B2182B")
    axD.legend(loc="lower right", fontsize=6.8, facecolor="white", frameon=True)
    panel_tag(axD, "D", dx=-0.16)

    save_dual(fig, OUT / "02_RNA_spatial")


# =============================================================================
# FIGURE 3 — Bulk Prognosis (Forest + Real KM w/ Risk Tables), CPTAC Protein,
#            and Bulk-Hot vs Immune-Excluded Paradox (Wang et al. 2C/2G/4N/5I/S3B)
# =============================================================================
def build_fig3():
    cox = pd.read_csv(RES / "04_bulk/cox.tsv", sep="\t")
    g17538 = pd.read_csv(RES / "04_bulk/GSE17538_scores.tsv", sep="\t")
    g39582 = pd.read_csv(RES / "04_bulk/GSE39582_scores.tsv", sep="\t")
    cptac = pd.read_csv(RES / "04_bulk/CPTAC_matched.tsv", sep="\t")
    cptac_c = pd.read_csv(RES / "04_bulk/CPTAC_concordance.tsv", sep="\t")
    imv = pd.read_csv(RES / "04_bulk/IMvigor210_patient.tsv", sep="\t")

    fig = plt.figure(figsize=(12.6, 8.8))
    gs = gridspec.GridSpec(2, 3, hspace=0.42, wspace=0.34, height_ratios=[1.08, 1.0])

    # Panel A: Multi-cohort Cox forest plot (exact Supp Fig. S3B ggplot2 style)
    axA = fig.add_subplot(gs[0, 0])
    style_boxed(axA, grid=True, gg_grey=True)
    axA.axvline(1.0, ls="--", lw=1.0, color="#333333", zorder=1)
    picks = [
        ("GSE17538", "OS", "clinical", "GSE17538 · OS (adj)"),
        ("GSE17538", "DFS", "clinical", "GSE17538 · DFS (adj)"),
        ("GSE17536", "OS", "clinical", "GSE17536 · OS (nested)"),
        ("GSE17536", "DFS", "clinical", "GSE17536 · DFS (nested)"),
        ("GSE39582", "OS", "clinical", "GSE39582 · OS (adj)"),
        ("GSE39582", "RFS", "extended", "GSE39582 · RFS (+MMR)"),
        ("TCGA", "OS", "clinical", "TCGA-COAD/READ · OS (adj)"),
        ("IMvigor210", "OS", "clinical", "IMvigor210 · OS (adj)"),
    ]
    ep_colors = {"OS": C_BLUE, "DFS": C_GREEN, "RFS": C_AMBER}
    y_lbls = []
    for i, (co, ep, mod, lbl) in enumerate(picks):
        sub = cox[(cox["cohort"] == co) & (cox["endpoint"] == ep) & (cox["model"] == mod)]
        if not len(sub):
            continue
        r = sub.iloc[0]
        col = ep_colors.get(ep, C_NAVY)
        axA.errorbar(r["HR"], i, xerr=[[r["HR"] - r["lo"]], [r["hi"] - r["HR"]]],
                     fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=3, ms=5.0, zorder=3)
        st = star_str(r["p"])
        if st != "ns":
            axA.text(r["HR"], i - 0.16, st, ha="center", va="bottom", fontsize=8.0, color="#B2182B", fontweight="bold")
        y_lbls.append(lbl)
    axA.set_xscale("log")
    axA.set_yticks(range(len(y_lbls)))
    axA.set_yticklabels(y_lbls, fontsize=7.1)
    axA.set_ylim(-0.6, len(y_lbls) - 0.35)
    axA.invert_yaxis()
    axA.set_xlim(0.75, 2.75)
    axA.set_xlabel("Hazard ratio per SD (log scale, 95% CI)")
    axA.set_title("Multivariable Cox regression")
    from matplotlib.patches import Patch
    axA.legend(handles=[Patch(color=C_BLUE, label="OS"), Patch(color=C_GREEN, label="DFS"), Patch(color=C_AMBER, label="RFS")],
               loc="lower right", fontsize=6.7, facecolor="white", frameon=True)
    panel_tag(axA, "A", dx=-0.34)

    # Panel B: GSE17538 DFS Kaplan-Meier + Number at risk (exact Wang et al. Fig. 2C / 4O-P style)
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[3.2, 1.15], hspace=0.32)
    axB_km = fig.add_subplot(gsB[0])
    axB_rk = fig.add_subplot(gsB[1])
    draw_survminer_km(axB_km, axB_rk, g17538, "secondary_time", "secondary_event", "GSE17538 (DFS)", "Time (months)")
    panel_tag(axB_km, "B", dx=-0.18)

    # Panel C: GSE39582 OS Kaplan-Meier + Number at risk
    gsC = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 2], height_ratios=[3.2, 1.15], hspace=0.32)
    axC_km = fig.add_subplot(gsC[0])
    axC_rk = fig.add_subplot(gsC[1])
    draw_survminer_km(axC_km, axC_rk, g39582, "OS", "death", "GSE39582 (OS)", "Time (months)")
    panel_tag(axC_km, "C", dx=-0.18)

    # Panel D: CPTAC RNA vs Mass-Spec Protein scatter + marginal densities (exact Wang et al. Fig. 2G / 5I style!)
    gsD = gridspec.GridSpecFromSubplotSpec(4, 4, subplot_spec=gs[1, 0], hspace=0.06, wspace=0.06)
    axD_main = fig.add_subplot(gsD[1:, :3])
    axD_top = fig.add_subplot(gsD[0, :3], sharex=axD_main)
    axD_rt = fig.add_subplot(gsD[1:, 3], sharey=axD_main)
    style_boxed(axD_main, grid=True, gg_grey=True)
    x_r = cptac["MST_rna"].values
    y_m = cptac["MST_ms"].values
    mask = np.isfinite(x_r) & np.isfinite(y_m)
    x_r, y_m = x_r[mask], y_m[mask]
    axD_main.scatter(x_r, y_m, s=22, color=C_PINK, alpha=0.80, edgecolor="white", lw=0.35, zorder=3)
    slope, intercept = np.polyfit(x_r, y_m, 1)
    xs = np.linspace(x_r.min(), x_r.max(), 100)
    ys = slope * xs + intercept
    se = np.sqrt(np.sum((y_m - (slope * x_r + intercept)) ** 2) / (len(x_r) - 2))
    ci = 1.96 * se * np.sqrt(1 / len(x_r) + (xs - x_r.mean()) ** 2 / np.sum((x_r - x_r.mean()) ** 2))
    axD_main.fill_between(xs, ys - ci, ys + ci, color="#888888", alpha=0.30, zorder=2)
    axD_main.plot(xs, ys, color="#222222", lw=1.4, zorder=4)
    rho_v, p_v = stats.spearmanr(x_r, y_m)
    axD_main.text(0.05, 0.87, f"ρ = {rho_v:.3f}\nP = {p_v:.1e}\nn = {len(x_r)}",
                  transform=axD_main.transAxes, fontsize=7.0, fontweight="bold",
                  bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=2))
    axD_main.set_xlabel("CPTAC bulk RNA MST score")
    axD_main.set_ylabel("CPTAC MS protein MST score")
    # Marginal densities (Fig. 2G cyan fill!)
    for ax_m, vals, horiz in [(axD_top, x_r, False), (axD_rt, y_m, True)]:
        kde = stats.gaussian_kde(vals)
        grid_v = np.linspace(vals.min() - 0.3, vals.max() + 0.3, 120)
        dens = kde(grid_v)
        if not horiz:
            ax_m.fill_between(grid_v, 0, dens, color=C_BLUE, alpha=0.75)
            ax_m.plot(grid_v, dens, color="#1B4F72", lw=0.8)
            ax_m.set_title("CPTAC-COAD", color="#B2182B", fontsize=8.5, pad=3)
        else:
            ax_m.fill_betweenx(grid_v, 0, dens, color=C_BLUE, alpha=0.75)
            ax_m.plot(dens, grid_v, color="#1B4F72", lw=0.8)
        ax_m.axis("off")
    panel_tag(axD_top, "D", dx=-0.28, dy=1.22)

    # Panel E: Marker-level RNA–Protein concordance bar chart (Wang et al. Fig. 2A-B crisp bars)
    axE = fig.add_subplot(gs[1, 1])
    style_boxed(axE, grid=True)
    sub_c = cptac_c[cptac_c["feature"].isin(["FAP", "POSTN", "COL1A1", "ACTA2", "DAB2", "CD163", "C1QC", "CD8A"])].sort_values("rho")
    bar_cols = [C_TEAL if f in ("FAP", "POSTN", "COL1A1", "ACTA2") else (C_BLUE if f == "CD8A" else C_AMBER) for f in sub_c["feature"]]
    axE.barh(range(len(sub_c)), sub_c["rho"].values, color=bar_cols, edgecolor="#222222", lw=0.75, height=0.68, zorder=3)
    for idx_b, (_, r) in enumerate(sub_c.iterrows()):
        axE.text(r["rho"] + 0.02, idx_b, f"{r['rho']:.2f}", va="center", ha="left", fontsize=7.0, fontweight="bold")
    axE.set_yticks(range(len(sub_c)))
    axE.set_yticklabels(sub_c["feature"].values, fontsize=7.6)
    axE.set_xlim(0, 0.96)
    axE.set_xlabel("RNA–Protein Spearman ρ (CPTAC)")
    axE.set_title("Marker concordance across RNA & MS")
    axE.legend(handles=[Patch(facecolor=C_TEAL, edgecolor="#222222", label="CAF"),
                        Patch(facecolor=C_AMBER, edgecolor="#222222", label="TAM"),
                        Patch(facecolor=C_BLUE, edgecolor="#222222", label="CD8A")],
               loc="lower right", fontsize=6.7)
    panel_tag(axE, "E", dx=-0.18)

    # Panel F: IMvigor210 Immune Phenotype (Desert / Excluded / Inflamed) Violin + Box (Wang et al. Fig. 4N style!)
    axF = fig.add_subplot(gs[1, 2])
    style_boxed(axF, grid=True)
    imv_sub = imv[imv["immune"].isin(["desert", "excluded", "inflamed"])][["immune", "MST"]].dropna()
    order_im = ["desert", "excluded", "inflamed"]
    cols_im = [C_PURPLE, C_RED, C_BLUE]
    rng = np.random.default_rng(7)
    vals_list = [imv_sub[imv_sub["immune"] == k]["MST"].values for k in order_im]
    for i, (k, vals, col) in enumerate(zip(order_im, vals_list, cols_im)):
        vp = axF.violinplot([vals], positions=[i], widths=0.70, showmeans=False, showextrema=False)
        for pc in vp["bodies"]:
            pc.set_facecolor(col)
            pc.set_edgecolor("#222222")
            pc.set_alpha(0.45)
            pc.set_linewidth(0.75)
        axF.scatter(i + rng.uniform(-0.16, 0.16, len(vals)), vals, s=11, color=col, alpha=0.65, edgecolors="none", zorder=2)
        axF.boxplot([vals], positions=[i], widths=0.25, patch_artist=True,
                    boxprops=dict(facecolor=col, edgecolor="#222222", alpha=0.88, lw=0.8),
                    medianprops=dict(color="white", lw=1.4),
                    whiskerprops=dict(color="#222222", lw=0.75),
                    capprops=dict(color="#222222", lw=0.75), showfliers=False, zorder=3)
    kw_p = stats.kruskal(*vals_list).pvalue
    mw_p = stats.mannwhitneyu(vals_list[1], vals_list[2]).pvalue
    axF.text(0.5, 0.96, f"Kruskal–Wallis, p = {kw_p:.2e}", transform=axF.transAxes, ha="center", va="top", fontsize=7.3, fontweight="bold")
    y_br = max(vals_list[1].max(), vals_list[2].max()) + 0.20
    axF.plot([1, 1, 2, 2], [y_br - 0.12, y_br, y_br, y_br - 0.12], color="#222222", lw=0.85)
    axF.text(1.5, y_br + 0.06, f"p = {mw_p:.3f}", ha="center", va="bottom", fontsize=7.0, color="#B2182B", fontweight="bold")
    axF.set_xticks([0, 1, 2])
    axF.set_xticklabels([f"Desert\n(n={len(vals_list[0])})", f"Excluded\n(n={len(vals_list[1])})", f"Inflamed\n(n={len(vals_list[2])})"], fontsize=7.3)
    axF.set_ylim(imv_sub["MST"].min() - 0.35, y_br + 1.05)
    axF.set_ylabel("Bulk MST niche score")
    axF.set_title("IMvigor210 immune phenotype", color="#B2182B")
    panel_tag(axF, "F", dx=-0.18)

    save_dual(fig, OUT / "03_Bulk_CPTAC")


# =============================================================================
# FIGURE 4 — Multi-Center Clinical WSI Audit & Validation Architecture
#            (Modeled on Wang et al. Fig. 4C, 5C, Supp Fig. S1E-F, Fig. 8G)
# =============================================================================
def build_fig4():
    elig = pd.read_csv(RES / "00_clinical/eligibility.tsv", sep="\t")
    tcga_m = pd.read_csv(ROOT / "05_gpu_pipeline/manifests/TCGA.tsv", sep="\t")
    miss_c = pd.read_csv(ROOT / "05_gpu_pipeline/manifests/MISSONI_clinical.tsv", sep="\t")

    fig = plt.figure(figsize=(11.8, 8.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.30)

    # Panel A: Grouped attrition bars across 5 external WSI cohorts (Wang et al. Fig. 4C style)
    axA = fig.add_subplot(gs[0, 0])
    style_boxed(axA, grid=True)
    cohs = ["TCGA", "CPTAC", "VALENTINO", "BRAF", "MISSONI"]
    all_pts = [616, 178, 176, 165, 90]
    paired_pts = [584, 97, 174, 141, 59]
    primary_pts = [253, 97, 0, 125, 50]  # TCGA holdout fold0; CPTAC protein-ID matched; EBI primary candidates
    x = np.arange(len(cohs))
    w = 0.25
    axA.bar(x - w, all_pts, width=w, color=C_PURPLE, edgecolor="#222222", lw=0.75, label="Total WSI patients", zorder=3)
    axA.bar(x, paired_pts, width=w, color=C_BLUE, edgecolor="#222222", lw=0.75, label="Outcome / protein matched", zorder=3)
    axA.bar(x + w, primary_pts, width=w, color=C_RED, edgecolor="#222222", lw=0.75, label="Holdout / primary candidate", zorder=3)
    for i in range(len(cohs)):
        axA.text(i - w, all_pts[i] + 10, str(all_pts[i]), ha="center", va="bottom", fontsize=6.6)
        axA.text(i, paired_pts[i] + 10, str(paired_pts[i]), ha="center", va="bottom", fontsize=6.6)
        axA.text(i + w, primary_pts[i] + 10, str(primary_pts[i]), ha="center", va="bottom", fontsize=6.6, color="#B2182B", fontweight="bold")
    axA.set_xticks(x)
    axA.set_xticklabels(cohs, fontsize=7.8, fontweight="bold")
    axA.set_ylim(0, 700)
    axA.set_ylabel("Number of patients")
    axA.set_title("Multi-center WSI cohort attrition")
    axA.legend(loc="upper right", fontsize=6.9)
    panel_tag(axA, "A")

    # Panel B: TCGA Source-Site Fold Allocation (Wang et al. Supp Fig. S1E-F stacked/grouped bar style)
    axB = fig.add_subplot(gs[0, 1])
    style_boxed(axB, grid=True)
    tcga_pt = tcga_m.drop_duplicates("patient")
    fold_counts = tcga_pt.groupby("site_fold").size().sort_index()
    site_counts = tcga_pt.groupby("site_fold")["site"].nunique().sort_index()
    f_cols = [C_RED, C_BLUE, C_TEAL, C_AMBER, C_PURPLE]
    labels_f = [f"Fold {f}\n({'Held-out' if str(f)=='0' else 'Dev'})" for f in fold_counts.index]
    bars = axB.bar(range(len(fold_counts)), fold_counts.values, color=f_cols[: len(fold_counts)],
                   edgecolor="#222222", lw=0.8, width=0.62, zorder=3)
    for idx_f, (cnt, ns) in enumerate(zip(fold_counts.values, site_counts.values)):
        unit_s = "site" if ns == 1 else "sites"
        axB.text(idx_f, cnt + 5, f"{cnt} pts\n({ns} {unit_s})", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    axB.set_xticks(range(len(fold_counts)))
    axB.set_xticklabels(labels_f, fontsize=7.4)
    axB.set_ylim(0, 305)
    axB.set_ylabel("Patients")
    axB.set_title("TCGA-COAD/READ source-site stratified folds")
    panel_tag(axB, "B")

    # Panel C: Cross-scanner physical resolution & slide volume landscape (bubble + bar)
    axC = fig.add_subplot(gs[1, 0])
    style_boxed(axC, grid=True, gg_grey=True)
    plat_specs = [
        ("Orion (train)", 0.325, 41, C_TEAL),
        ("MISSONI (ICI)", 0.11, 115, C_RED),
        ("BRAF (1st-line)", 0.11, 234, C_AMBER),
        ("CPTAC (MS)", 0.25, 369, C_PURPLE),
        ("TCGA (multi-site)", 0.25, 624, C_NAVY),
        ("VALENTINO (RCT)", 0.44, 178, C_BLUE),
    ]
    for i, (nm, mpp, nsl, col) in enumerate(plat_specs):
        axC.scatter([mpp], [nsl], s=max(70, nsl * 0.65), color=col, edgecolor="#111111", lw=0.9, alpha=0.88, zorder=4)
        dx = 0.015 if mpp < 0.38 else -0.015
        ha = "left" if mpp < 0.38 else "right"
        dy = 30 if nm != "BRAF (1st-line)" else 22
        axC.text(mpp + dx, nsl + dy, f"{nm}\n({nsl} slides, {mpp} µm/px)", ha=ha, va="center", fontsize=6.8, fontweight="bold")
    axC.set_xlim(0.05, 0.50)
    axC.set_ylim(0, 740)
    axC.set_xlabel("Native slide physical resolution (µm / pixel)")
    axC.set_ylabel("Total slides in manifest")
    axC.set_title("Cross-scanner resolution & cohort scale")
    panel_tag(axC, "C")

    # Panel D: Readiness heatmap across cohorts (exact Wang et al. Fig. 8G / Supp Fig. S1G heatmap style!)
    axD = fig.add_subplot(gs[1, 1])
    mat_ready = np.array(
        [
            [1.00, 1.00, 0.41, 0.95, 1.00],  # TCGA
            [1.00, 0.54, 0.54, 0.00, 0.54],  # CPTAC (protein ID matched, tissue unverified)
            [1.00, 0.66, 0.56, 0.66, 0.00],  # MISSONI (primary 50/90, OS 59/90, PFS hold)
            [1.00, 0.85, 0.76, 0.86, 0.00],  # BRAF (primary 125/165, OS 142/165, PFS hold)
            [1.00, 0.99, 0.00, 0.99, 0.00],  # VALENTINO (primary unspecified, OS 175/176, PFS hold)
        ]
    )
    txt_ready = [
        ["616/616", "584/616", "253 (F0)", "584 OS", "Ready"],
        ["178/178", "97/178", "97 MS-ID", "0 verified", "ID only"],
        ["90/90", "59/90", "50/90", "59 OS", "Hold"],
        ["165/165", "141/165", "125/165", "142 OS", "Hold"],
        ["176/176", "174/176", "0/176", "175 OS", "Hold"],
    ]
    im = axD.imshow(mat_ready, cmap="YlOrRd", vmin=0.0, vmax=1.0, aspect="auto")
    for r_i in range(mat_ready.shape[0]):
        for c_i in range(mat_ready.shape[1]):
            val = mat_ready[r_i, c_i]
            axD.text(c_i, r_i, txt_ready[r_i][c_i], ha="center", va="center",
                     fontsize=7.0, fontweight="bold", color="white" if val > 0.62 else "#111111")
    axD.set_xticks(range(5))
    axD.set_xticklabels(["WSI\nmanifest", "Clinical\npaired", "Primary /\nHoldout", "OS /\nTissue", "PFS\nlocked"], fontsize=7.2)
    axD.set_yticks(range(5))
    axD.set_yticklabels(["TCGA", "CPTAC", "MISSONI", "BRAF", "VALENTINO"], fontsize=7.8, fontweight="bold")
    style_boxed(axD, grid=False)
    cbar = fig.colorbar(im, ax=axD, fraction=0.045, pad=0.03)
    cbar.set_label("Completeness fraction", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)
    axD.set_title("Endpoint & metadata readiness audit")
    panel_tag(axD, "D")

    save_dual(fig, OUT / "04_Clinical_audit")


def main():
    setup_rc()
    BACKUP.mkdir(parents=True, exist_ok=True)
    for stem in ["01_Gate1", "02_RNA_spatial", "03_Bulk_CPTAC", "04_Clinical_audit"]:
        for ext in [".png", ".pdf"]:
            src = OUT / f"{stem}{ext}"
            dst = BACKUP / f"{stem}{ext}"
            if src.is_file() and not dst.is_file():
                shutil.copy2(src, dst)

    build_fig1()
    print("OK 01_Gate1")
    build_fig2()
    print("OK 02_RNA_spatial")
    build_fig3()
    print("OK 03_Bulk_CPTAC")
    build_fig4()
    print("OK 04_Clinical_audit")


if __name__ == "__main__":
    main()
