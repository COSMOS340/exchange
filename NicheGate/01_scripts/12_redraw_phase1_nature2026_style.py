"""Redraw NicheGate Phase 1 figures (01-04) in modern 2025-2026 Nature / Nature Genetics /
Nature Communications visual style (modeled directly on Oliveira et al. Nature Genetics 2025
Visium HD CRC, Chen et al. Nature Communications 2026 scMagnify, and Wang et al. Nature 2024 CHIEF).

Design principles:
- Pure white airy canvas, open top/right spines, thin 0.65 pt dark-grey axes (#333333)
- Bold lowercase panel tags (a, b, c, d, e, f) per Nature Portfolio house style
- Sophisticated desaturated Morandi/Nature palette (terracotta, slate blue, sage, plum, warm sand)
- Zoom-in 8 um Visium HD spatial callout insets, Greenwood 95% CI KM ribbons, white-gap heatmaps,
  lollipop/dot-whisker plots, and right-aligned statistical columns.
"""

from __future__ import annotations

from pathlib import Path
import gzip
import io
import json

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, ConnectionPatch, Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from skimage.color import lab2rgb, rgb2lab

Image.MAX_IMAGE_PIXELS = None

ROOT = Path("/Volumes/dataset/NicheGate")
RES = ROOT / "03_results"
OUT = ROOT / "04_figures" / "Phase1"
HD_RAW = Path("/Volumes/dataset/00_Raw_Data_Lake/CRC/Spatial_VisiumHD/GSE280318_VisiumHD")

# Modern 2025-2026 Nature Portfolio desaturated palette (from scMagnify NatComm 2026 & Visium HD NatGenet 2025)
N_TERRA = "#C85A3A"      # Primary focal terracotta / burnt sienna
N_BORDEAUX = "#9E2A2B"   # Deep crimson highlight (NatGenet 2025 Fig. 3d)
N_SLATE = "#4E79A7"      # Primary slate steel blue
N_SLATE_LT = "#89A7C2"   # Soft steel blue
N_SAGE = "#5E9B78"       # Muted botanical sage green
N_SAGE_LT = "#96C2A8"    # Soft sage
N_SAND = "#D6A15C"       # Warm ochre / sand
N_PLUM = "#866B90"       # Dusty plum
N_ROSE = "#C98995"       # Soft dusty rose (background cloud)
N_GREY_BG = "#F5F6F8"    # Ultra-light editorial highlight strip
N_GREY_LINE = "#E8EAEE"  # Faint gridline
N_GREY_MID = "#8E96A0"   # Neutral text / reference
N_INK = "#22252A"        # Rich charcoal ink (softer than harsh #000000)


def setup_nature_rc():
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 600,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
            "font.size": 8.0,
            "axes.titlesize": 9.0,
            "axes.titleweight": "regular",
            "axes.titlecolor": N_INK,
            "axes.labelsize": 8.0,
            "axes.labelcolor": N_INK,
            "axes.edgecolor": "#444850",
            "axes.linewidth": 0.65,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.color": "#333740",
            "ytick.color": "#333740",
            "xtick.labelsize": 7.4,
            "ytick.labelsize": 7.4,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "legend.fontsize": 7.2,
            "legend.frameon": False,
        }
    )


def tag(ax, letter: str, dx: float = -0.14, dy: float = 1.09):
    """Nature Portfolio bold lowercase panel label."""
    ax.text(
        dx,
        dy,
        letter.lower(),
        transform=ax.transAxes,
        fontsize=12.5,
        fontweight="bold",
        color="#111111",
        va="top",
        ha="left",
    )


def open_axes(ax, grid_axis: str = "x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#444850")
    ax.spines["bottom"].set_color("#444850")
    ax.spines["left"].set_linewidth(0.65)
    ax.spines["bottom"].set_linewidth(0.65)
    if grid_axis:
        ax.grid(True, axis=grid_axis, color=N_GREY_LINE, linewidth=0.55, zorder=0)
    else:
        ax.grid(False)


def km_with_ci(times: np.ndarray, events: np.ndarray):
    """Kaplan-Meier survival curve with Greenwood 95% CI."""
    order = np.argsort(times)
    t = times[order]
    e = events[order]
    uniq = np.unique(t)
    t_out, s_out, lo_out, hi_out = [0.0], [1.0], [1.0], [1.0]
    s = 1.0
    var_sum = 0.0
    n_risk = len(t)
    for ut in uniq:
        mask = t == ut
        d = int(e[mask].sum())
        c = int(mask.sum()) - d
        if d > 0 and n_risk > 0:
            s *= 1.0 - d / n_risk
            if n_risk > d:
                var_sum += d / (n_risk * (n_risk - d))
            se = s * np.sqrt(var_sum)
            t_out.append(float(ut))
            s_out.append(s)
            lo_out.append(max(0.0, s - 1.96 * se))
            hi_out.append(min(1.0, s + 1.96 * se))
        n_risk -= d + c
    if t_out[-1] < t.max():
        t_out.append(float(t.max()))
        s_out.append(s_out[-1])
        lo_out.append(lo_out[-1])
        hi_out.append(hi_out[-1])
    return np.asarray(t_out), np.asarray(s_out), np.asarray(lo_out), np.asarray(hi_out)


def logrank_p(t1, e1, t0, e0) -> float:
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
    return float(stats.chi2.sf((O1 - E1) ** 2 / V, df=1)) if V > 0 else 1.0


def draw_nature_km(ax_km, ax_rk, df: pd.DataFrame, time_col: str, event_col: str, title: str, xlabel: str):
    sub = df[[time_col, event_col, "MST"]].dropna().copy()
    sub = sub[sub[time_col] > 0]
    med = sub["MST"].median()
    hi = sub[sub["MST"] >= med]
    lo = sub[sub["MST"] < med]

    t_hi, s_hi, lo_hi, hi_hi = km_with_ci(hi[time_col].values, hi[event_col].values)
    t_lo, s_lo, lo_lo, hi_lo = km_with_ci(lo[time_col].values, lo[event_col].values)
    pv = logrank_p(hi[time_col].values, hi[event_col].values, lo[time_col].values, lo[event_col].values)

    open_axes(ax_km, grid_axis="y")
    ax_km.fill_between(t_hi, lo_hi, hi_hi, step="post", color=N_TERRA, alpha=0.14, linewidth=0)
    ax_km.fill_between(t_lo, lo_lo, hi_lo, step="post", color=N_SLATE, alpha=0.14, linewidth=0)
    ax_km.step(t_hi, s_hi, where="post", color=N_TERRA, lw=1.6, label=f"MST-high (n = {len(hi)})")
    ax_km.step(t_lo, s_lo, where="post", color=N_SLATE, lw=1.6, label=f"MST-low (n = {len(lo)})")
    for grp, t_s, s_s, col in [(hi, t_hi, s_hi, N_TERRA), (lo, t_lo, s_lo, N_SLATE)]:
        cens = grp[grp[event_col] == 0][time_col].values
        if len(cens):
            idx = np.clip(np.searchsorted(t_s, cens, side="right") - 1, 0, len(s_s) - 1)
            ax_km.scatter(cens, s_s[idx], marker="|", s=14, linewidths=0.7, color=col, alpha=0.65)

    tmax = float(sub[time_col].max())
    step_t = 40 if tmax <= 170 else 50
    ticks = np.arange(0, np.ceil(tmax / step_t) * step_t + 1, step_t)
    ax_km.set_xlim(-0.02 * ticks[-1], ticks[-1] * 1.03)
    ax_km.set_ylim(0.0, 1.04)
    ax_km.set_xticks(ticks)
    ax_km.set_ylabel("Survival probability")
    ax_km.set_title(title, pad=5, loc="left", fontsize=8.8)
    p_str = f"Log-rank P = {pv:.2e}" if pv < 0.001 else f"Log-rank P = {pv:.3f}"
    ax_km.text(0.04, 0.12, p_str, transform=ax_km.transAxes, fontsize=7.3, color=N_INK)
    ax_km.legend(loc="upper right", fontsize=6.9, handlelength=1.4)

    # Ultra-clean borderless Number at risk strip (Nature Medicine style)
    ax_rk.set_xlim(-0.09 * ticks[-1], ticks[-1] * 1.04)
    ax_rk.set_ylim(-0.4, 1.55)
    ax_rk.set_xticks(ticks)
    ax_rk.set_yticks([0, 1])
    ax_rk.set_yticklabels(["Low", "High"], fontsize=7.1, fontweight="bold")
    ax_rk.get_yticklabels()[0].set_color(N_SLATE)
    ax_rk.get_yticklabels()[1].set_color(N_TERRA)
    for sp in ("top", "right", "left"):
        ax_rk.spines[sp].set_visible(False)
    ax_rk.spines["bottom"].set_color("#CCCCCC")
    ax_rk.spines["bottom"].set_linewidth(0.5)
    ax_rk.tick_params(axis="y", length=0)
    ax_rk.tick_params(axis="x", labelsize=7.0, length=2.5)
    ax_rk.text(0.0, 1.18, "No. at risk", transform=ax_rk.transAxes, fontsize=7.0, color=N_GREY_MID, va="bottom")
    for tk in ticks:
        ax_rk.text(tk, 1.0, str(int((hi[time_col].values >= tk).sum())), ha="center", va="center", color=N_TERRA, fontsize=6.9)
        ax_rk.text(tk, 0.0, str(int((lo[time_col].values >= tk).sum())), ha="center", va="center", color=N_SLATE, fontsize=6.9)
    ax_rk.set_xlabel(xlabel, fontsize=7.6)


def save_dual(fig: plt.Figure, stem: Path):
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


# =============================================================================
# FIGURE 1 — Three-Platform Spatial Gate 1 & Clinical Follow-up (Nature 2026 style)
# =============================================================================
def build_fig1():
    g1 = pd.read_csv(RES / "01_spatial_protein_gate1/gate1.tsv", sep="\t")
    fup = pd.read_csv(RES / "01_spatial_protein_gate1/followup.tsv", sep="\t")
    orion_surv = pd.read_csv(RES / "01_spatial_protein_gate1/Orion_author40_survival.tsv", sep="\t")

    fig = plt.figure(figsize=(12.4, 8.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.42, width_ratios=[1.05, 1.0])

    # a: Multi-platform dot-whisker forest plot with soft editorial zebra bands + aligned stats column
    axA = fig.add_subplot(gs[0, 0])
    open_axes(axA, grid_axis="x")
    order = ["Orion", "IMC", "CODEX"]
    labels_a = ["Orion\n(n = 4, 662 nests)", "Stage III IMC\n(n = 51, 892 nests)", "Schürch CODEX\n(n = 26, 116 nests)"]
    axA.axvline(0.0, ls="--", lw=0.85, color="#888D96", zorder=1)
    for i, pl in enumerate(order):
        if i % 2 == 1:
            axA.axhspan(i - 0.44, i + 0.44, color=N_GREY_BG, zorder=0)
        r = g1[g1["platform"] == pl].iloc[0]
        # Adjusted coverage (terracotta)
        axA.plot([r["lo"], r["hi"]], [i + 0.13, i + 0.13], color=N_TERRA, lw=1.7, zorder=3)
        axA.scatter([r["beta"]], [i + 0.13], s=46, color=N_TERRA, edgecolor="white", lw=0.8,
                    label="Adjusted interface coverage" if i == 0 else None, zorder=4)
        # Unadjusted coverage (slate)
        axA.scatter([r["unadjusted_beta"]], [i - 0.13], s=32, marker="s", color=N_SLATE, edgecolor="white", lw=0.7,
                    label="Unadjusted coverage" if i == 0 else None, zorder=4)
        q_lbl = f"q = {r['q']:.4f}" + (" **" if r["q"] < 0.01 else " (n.s.)")
        axA.text(0.14, i + 0.13, f"β = {r['beta']:+.3f}  ({q_lbl})", va="center", ha="left",
                 fontsize=7.0, fontweight="bold" if r["q"] < 0.05 else "normal",
                 color=N_BORDEAUX if r["q"] < 0.05 else "#444850")
    axA.set_yticks(range(len(order)))
    axA.set_yticklabels(labels_a, fontsize=7.5)
    axA.set_xlim(-0.36, 0.36)
    axA.set_ylim(-0.55, 2.65)
    axA.set_xlabel("Log CD8 entry slope per +10 pp coverage (95% CI)")
    axA.set_title("Interface barrier association with CD8 nest entry", loc="left", pad=6)
    axA.legend(loc="upper left", ncol=2, fontsize=6.9, bbox_to_anchor=(0.0, 1.02))
    tag(axA, "a", dx=-0.26)

    # b: Ridgeline / Half-violin spatial permutation null distributions
    axB = fig.add_subplot(gs[0, 1])
    open_axes(axB, grid_axis="x")
    axB.axvline(0.0, ls="--", lw=0.85, color="#888D96", zorder=1)
    null_cols = [N_SAND, N_SAGE, N_SLATE_LT]
    for i, (pl, col) in enumerate(zip(order, null_cols)):
        nd = pd.read_csv(RES / f"01_spatial_protein_gate1/{pl}_null.tsv", sep="\t")["beta_null"].dropna().values
        r = g1[g1["platform"] == pl].iloc[0]
        kde = stats.gaussian_kde(nd)
        xs = np.linspace(nd.min() - 0.015, nd.max() + 0.015, 180)
        ys = kde(xs)
        ys = ys / ys.max() * 0.42
        axB.fill_between(xs, i, i + ys, color=col, alpha=0.55, zorder=2)
        axB.plot(xs, i + ys, color=col, lw=1.0, zorder=3)
        q25, q50, q75 = np.percentile(nd, [25, 50, 75])
        axB.plot([q25, q75], [i - 0.06, i - 0.06], color="#333740", lw=2.2, solid_capstyle="round", zorder=3)
        axB.scatter([q50], [i - 0.06], s=14, color="white", edgecolor="#333740", lw=0.8, zorder=4)
        axB.scatter([r["beta"]], [i + 0.02], marker="D", s=42, color=N_BORDEAUX, edgecolor="white", lw=0.75,
                    label="Observed slope" if i == 0 else None, zorder=5)
        axB.text(0.165, i + 0.14, f"perm P = {r['perm_p']:.2f}", va="center", ha="left",
                 fontsize=7.2, color=N_BORDEAUX, fontweight="bold")
    axB.set_yticks(range(len(order)))
    axB.set_yticklabels(["Orion", "IMC", "CODEX"], fontsize=7.6)
    axB.set_xlim(-0.18, 0.26)
    axB.set_ylim(-0.35, 2.65)
    axB.set_xlabel("Slope across 199 abundance-preserving permutations")
    axB.set_title("Spatial permutation null calibration", loc="left", pad=6)
    axB.legend(loc="upper right", fontsize=7.0)
    tag(axB, "b", dx=-0.16)

    # c: Clean raincloud-style nest CD8 entry comparison (half-violin + jitter + inner IQR box)
    axC = fig.add_subplot(gs[1, 0])
    open_axes(axC, grid_axis="y")
    axC.axhline(0.0, ls="--", lw=0.75, color="#888D96", zorder=1)
    rng = np.random.default_rng(42)
    centers, x_lbls = [], []
    for i, pl in enumerate(order):
        ndf = pd.read_csv(RES / f"01_spatial_protein_gate1/{pl}_nests.tsv", sep="\t")[["coverage", "log_entry"]].dropna()
        med = ndf["coverage"].median()
        lo_v = ndf[ndf["coverage"] <= med]["log_entry"].values
        hi_v = ndf[ndf["coverage"] > med]["log_entry"].values
        p0, p1 = i * 2.5, i * 2.5 + 0.90
        for pos, vals, col, side in [(p0, lo_v, N_SLATE, -1), (p1, hi_v, N_TERRA, 1)]:
            kde = stats.gaussian_kde(vals)
            yg = np.linspace(vals.min(), vals.max(), 120)
            dg = kde(yg)
            dg = dg / dg.max() * 0.34
            axC.fill_betweenx(yg, pos, pos + side * dg, color=col, alpha=0.35, zorder=2)
            axC.plot(pos + side * dg, yg, color=col, lw=0.85, zorder=3)
            pts = vals if len(vals) <= 90 else rng.choice(vals, 90, replace=False)
            axC.scatter(pos - side * rng.uniform(0.04, 0.19, len(pts)), pts, s=5.5, color=col, alpha=0.40, edgecolors="none", zorder=2)
            q25, q50, q75 = np.percentile(vals, [25, 50, 75])
            axC.plot([pos, pos], [np.percentile(vals, 5), np.percentile(vals, 95)], color="#333740", lw=0.85, zorder=3)
            axC.plot([pos, pos], [q25, q75], color=col, lw=4.5, solid_capstyle="butt", zorder=4)
            axC.scatter([pos], [q50], s=14, color="white", edgecolor="#22252A", lw=0.8, zorder=5)
        pv = stats.mannwhitneyu(hi_v, lo_v).pvalue
        ym = max(np.max(lo_v), np.max(hi_v)) + 0.35
        axC.plot([p0, p0, p1, p1], [ym - 0.14, ym, ym, ym - 0.14], color="#444850", lw=0.7)
        axC.text((p0 + p1) / 2, ym + 0.08, f"P = {pv:.1e}" if pv < 0.001 else f"P = {pv:.3f}",
                 ha="center", va="bottom", fontsize=7.0, color=N_INK)
        centers.append((p0 + p1) / 2)
        x_lbls.append(f"{pl}\n(n = {len(ndf)})")
    axC.set_xticks(centers)
    axC.set_xticklabels(x_lbls, fontsize=7.5)
    axC.set_ylim(-5.1, 3.85)
    axC.set_ylabel("Nest intra / peritumoral CD8 log ratio")
    axC.set_title("Nest-level CD8 entry stratified by barrier coverage", loc="left", pad=6)
    axC.legend(handles=[Patch(facecolor=N_SLATE, alpha=0.7, label="Low coverage"),
                        Patch(facecolor=N_TERRA, alpha=0.7, label="High coverage")],
               loc="lower left", ncol=2, fontsize=7.0)
    tag(axC, "c", dx=-0.18)

    # d: Clean Nature clinical follow-up forest plot with zebra rows & aligned right stats
    axD = fig.add_subplot(gs[1, 1])
    open_axes(axD, grid_axis="x")
    axD.axvline(1.0, ls="--", lw=0.85, color="#888D96", zorder=1)
    rows_d = []
    for mk, ep, lbl in [("co_CD163", "os", "Orion40 · CD163 OS"), ("co_CD163", "pfs", "Orion40 · CD163 PFS"),
                        ("co_CD68", "os", "Orion40 · CD68 OS")]:
        r = orion_surv[(orion_surv["marker"] == mk) & (orion_surv["endpoint"] == ep) & (~orion_surv["adjust_CD8"])].iloc[0]
        rows_d.append((lbl, r["HR"], r["lo"], r["hi"], r["p"], "OS" if ep == "os" else "PFS"))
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
    ep_col = {"OS": N_SLATE, "DFS": N_SAGE, "PFS": N_TERRA}
    for j, (lbl, eff, lo, hi, pv, cat) in enumerate(rows_d):
        if j % 2 == 1:
            axD.axhspan(j - 0.45, j + 0.45, color=N_GREY_BG, zorder=0)
        c = ep_col[cat]
        axD.plot([lo, hi], [j, j], color=c, lw=1.6, zorder=3)
        axD.scatter([eff], [j], s=38, color=c, edgecolor="white", lw=0.75, zorder=4)
        axD.text(3.25, j, f"{eff:.2f} ({lo:.2f}–{hi:.2f})  P={pv:.3f}" + (" *" if pv < 0.05 else ""),
                 va="center", ha="left", fontsize=6.7,
                 fontweight="bold" if pv < 0.05 else "normal",
                 color=N_BORDEAUX if pv < 0.05 else "#444850")
    axD.set_xscale("log")
    axD.set_yticks(range(len(rows_d)))
    axD.set_yticklabels([r[0] for r in rows_d], fontsize=7.3)
    axD.set_xlim(0.28, 16.0)
    axD.set_xticks([0.5, 1.0, 2.0, 3.0])
    axD.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    axD.set_ylim(-0.6, len(rows_d) + 0.45)
    axD.set_xlabel("Hazard ratio / Odds ratio (log scale, 95% CI)")
    axD.set_title("Spatial cohort clinical follow-up", loc="left", pad=6)
    axD.legend(handles=[Line2D([0], [0], marker="o", color=N_SLATE, ms=5, label="OS"),
                        Line2D([0], [0], marker="o", color=N_SAGE, ms=5, label="DFS / Recur"),
                        Line2D([0], [0], marker="o", color=N_TERRA, ms=5, label="PFS")],
               loc="upper left", ncol=3, fontsize=6.8)
    tag(axD, "d", dx=-0.30)

    save_dual(fig, OUT / "01_Gate1")


# =============================================================================
# FIGURE 2 — Single-Cell Markers, L-R Replication & Real H&E-Backed Visium HD
#            Whole-Tissue + Magnified Micro-Spot Callout Insets
# =============================================================================
def _load_lab_matched_he(sid: str):
    """Load full-res 3200x3000 CytAssist TIFF and color-match tissue pixels in CIE-Lab
    space to the specimen's own true brightfield H&E (tissue_lowres_image.png), while
    softening the outer fiducial frame into pale microscopy gray."""
    sdir = HD_RAW / sid
    with gzip.open(sdir / f"{sid}_alignment_file.json.gz", "rt") as f:
        T = np.array(json.load(f)["transform"], dtype=float)
    with gzip.open(sdir / f"{sid}_image.tif.gz", "rb") as f:
        tif_rgb = np.array(Image.open(io.BytesIO(f.read())).convert("RGB"), dtype=np.float32) / 255.0
    with gzip.open(sdir / f"{sid}_tissue_lowres_image.png.gz", "rb") as f:
        lo_rgb = np.array(Image.open(f).convert("RGB"), dtype=np.float32) / 255.0

    # 1. White-balance glass background on CytAssist TIFF
    bg = np.percentile(tif_rgb.reshape(-1, 3), 96, axis=0)
    bg = np.clip(bg, 0.72, 1.0)
    tif_wb = np.clip(tif_rgb / bg[None, None, :] * 0.985, 0.0, 1.0)

    # 2. Match tissue pixels' CIE-Lab chromaticity & luminance to true brightfield H&E
    tif_lab = rgb2lab(tif_wb)
    lo_lab = rgb2lab(lo_rgb)

    # Tissue masks: exclude white glass background (L > 92) and very dark black fiducials (L < 38)
    m_tif = (tif_lab[..., 0] < 91.5) & (tif_lab[..., 0] > 38.0) & (
        (np.abs(tif_lab[..., 1]) + np.abs(tif_lab[..., 2])) > 5.0
    )
    m_lo = (lo_lab[..., 0] < 91.0) & (
        (np.abs(lo_lab[..., 1]) + np.abs(lo_lab[..., 2])) > 6.0
    )

    out_lab = tif_lab.copy()
    if m_tif.sum() > 1000 and m_lo.sum() > 500:
        for ch in range(3):
            src = tif_lab[..., ch][m_tif]
            ref = lo_lab[..., ch][m_lo]
            s_mu, s_sd = float(src.mean()), float(src.std()) + 1e-5
            r_mu, r_sd = float(ref.mean()), float(ref.std()) + 1e-5
            # Smoothly blend Lab statistics, then gently mute excess CytAssist magenta
            # toward classic brightfield hematoxylin (violet-blue) + pale-rose eosin
            scale = r_sd / s_sd
            if ch == 0:
                scale = np.clip(scale, 0.78, 1.15)
                transferred = (tif_lab[..., ch] - s_mu) * scale + r_mu
            elif ch == 1:
                # Dampen harsh CytAssist magenta (positive a*) so terracotta dots pop cleanly
                scale = np.clip(scale, 0.55, 0.90)
                transferred = ((tif_lab[..., ch] - s_mu) * scale + r_mu) * 0.52
            else:
                # Cool tissue slightly toward classic hematoxylin violet-indigo (negative b*)
                scale = np.clip(scale, 0.65, 1.05)
                transferred = (tif_lab[..., ch] - s_mu) * scale + r_mu - 6.5
            # Weight mask smoothly by distance from white glass so edges have zero hard halo
            w = np.clip((94.0 - tif_lab[..., 0]) / 12.0, 0.0, 1.0)
            # Exclude neutral-gray/black fiducial markers from H&E tinting
            chroma = np.sqrt(tif_lab[..., 1] ** 2 + tif_lab[..., 2] ** 2)
            w *= np.clip((chroma - 3.5) / 6.0, 0.0, 1.0)
            out_lab[..., ch] = tif_lab[..., ch] * (1.0 - w) + transferred * w

    he_rgb = np.clip(lab2rgb(out_lab), 0.0, 1.0)
    # Subtle micro-contrast enhancement so histological glands & nuclei read crisply under spots
    he_rgb = np.clip((he_rgb - 0.56) * 1.09 + 0.56, 0.0, 1.0)

    # 3. Lighten the neutral-gray/black fiducial border into delicate light-gray microscopy dots
    #    so it frames the capture area cleanly without overpowering the tissue histology.
    chroma_all = np.sqrt(tif_lab[..., 1] ** 2 + tif_lab[..., 2] ** 2)
    is_fid = (tif_lab[..., 0] < 65.0) & (chroma_all < 10.0)
    # Softly lift dark fiducial ink toward pale slate-gray (#C8CCD4)
    if is_fid.any():
        he_rgb[is_fid] = he_rgb[is_fid] * 0.28 + 0.72 * np.array([0.84, 0.85, 0.87], dtype=np.float32)

    return he_rgb, T


def _map_um_to_tif(xy_um: np.ndarray, T: np.ndarray) -> np.ndarray:
    pts = np.column_stack([xy_um[:, 0], xy_um[:, 1], np.ones(len(xy_um))])
    p = (T @ pts.T).T
    return p[:, :2] / p[:, 2:3]


def _select_triad_roi(xy: np.ndarray, signed: np.ndarray, co: np.ndarray, cd8: np.ndarray,
                      roi_w: float = 640.0, roi_h: float = 416.0):
    """Select an informative tumor-stroma interface ROI exhibiting all 3 features:
    epithelial tumor margin, dense MST (CAF+TAM) barrier, and outer CD8A+ T cells."""
    sub = slice(None, None, 4)
    xy_s, sig_s, co_s, cd8_s = xy[sub], signed[sub], co[sub], cd8[sub]
    xs_grid = np.linspace(xy[:, 0].min() + roi_w * 0.55, xy[:, 0].max() - roi_w * 0.55, 28)
    ys_grid = np.linspace(xy[:, 1].min() + roi_h * 0.55, xy[:, 1].max() - roi_h * 0.55, 28)
    best_score, best_box = -1e9, None
    for cx in xs_grid:
        mx = (xy_s[:, 0] >= cx - roi_w / 2) & (xy_s[:, 0] <= cx + roi_w / 2)
        if mx.sum() < 120:
            continue
        for cy in ys_grid:
            m = mx & (xy_s[:, 1] >= cy - roi_h / 2) & (xy_s[:, 1] <= cy + roi_h / 2)
            if m.sum() < 200:
                continue
            epi_f = float((sig_s[m] < 0).mean())
            if not (0.26 <= epi_f <= 0.62):
                continue
            hi_co = float(((co_s[m] >= 0.36) & (sig_s[m] >= -16)).mean())
            n_cd8_out = int((cd8_s[m] & (sig_s[m] > 0)).sum())
            n_cd8_in = int((cd8_s[m] & (sig_s[m] < 0)).sum())
            if n_cd8_out < 4:
                continue
            # Strongly reward presence of ALL THREE: outer CD8 + dense barrier + clean margin
            score = (
                min(hi_co, 0.35) * 14.0
                + min(n_cd8_out, 28) * 0.45
                - n_cd8_in * 0.25
                - abs(epi_f - 0.44) * 3.0
            )
            if score > best_score:
                best_score = score
                best_box = (cx - roi_w / 2, cx + roi_w / 2, cy - roi_h / 2, cy + roi_h / 2)
    if best_box is None:
        mx_c, my_c = float(np.median(xy[:, 0])), float(np.median(xy[:, 1]))
        best_box = (mx_c - roi_w / 2, mx_c + roi_w / 2, my_c - roi_h / 2, my_c + roi_h / 2)
    return best_box


def build_fig2():
    sub_med = pd.read_csv(RES / "02_scrna/subtype_patient_medians.tsv", sep="\t")
    grad = pd.read_csv(RES / "03_visium/gradient.tsv", sep="\t")
    rep_df = pd.read_csv(RES / "02_scrna/GSE132465_replication.tsv", sep="\t")
    lr_pri = pd.read_csv(RES / "02_scrna/lr_priority.tsv", sep="\t")

    fig = plt.figure(figsize=(14.4, 11.7), facecolor="white")
    outer = gridspec.GridSpec(
        2, 1, height_ratios=[0.80, 1.62], hspace=0.36,
        left=0.075, right=0.98, top=0.958, bottom=0.052
    )

    # -------------------------------------------------------------------------
    # TOP ROW: 3 crisp quantitative Nature panels (a: scRNA, b: L-R, c: resolution)
    # -------------------------------------------------------------------------
    top_gs = gridspec.GridSpecFromSubplotSpec(
        1, 3, subplot_spec=outer[0], width_ratios=[1.18, 1.0, 1.02], wspace=0.36
    )

    # a: Ultra-clean open-spine Nature dot plot
    axA = fig.add_subplot(top_gs[0, 0])
    open_axes(axA, grid_axis="both")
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
    pct = df_a[markers].values.astype(float) * 100.0
    zmat = (pct - pct.mean(axis=0, keepdims=True)) / (pct.std(axis=0, keepdims=True) + 1e-6)
    cmap_soft = mpl.colors.LinearSegmentedColormap.from_list(
        "nat_rdbu", ["#3A6692", "#A9C4D9", "#F7F6F4", "#E29578", "#A63429"]
    )
    for r_i in range(pct.shape[0]):
        for c_i in range(pct.shape[1]):
            sz = max(14.0, (pct[r_i, c_i] / 100.0) * 185.0)
            sc = axA.scatter(
                c_i, r_i, s=sz, c=[zmat[r_i, c_i]], cmap=cmap_soft, vmin=-1.7, vmax=1.7,
                edgecolors="#444850", linewidths=0.42, zorder=3
            )
    axA.axvline(3.5, ls=":", lw=0.8, color="#B0B6BE", zorder=1)
    axA.set_xticks(range(len(markers)))
    axA.set_xticklabels(markers, rotation=38, ha="right", fontsize=7.3)
    axA.set_yticks(range(len(df_a)))
    axA.set_yticklabels(
        [f"{s.split(' (')[1].rstrip(')')} (n={int(p)})" for s, p in zip(df_a["subtype"], df_a["patients"])],
        fontsize=7.3
    )
    axA.set_xlim(-0.6, len(markers) - 0.4)
    axA.set_ylim(-0.6, len(df_a) - 0.4)
    axA.invert_yaxis()
    axA.set_title("Stromal & myeloid marker profile (GSE178341)", loc="left", pad=6)
    cbar = fig.colorbar(sc, ax=axA, fraction=0.036, pad=0.03, shrink=0.76)
    cbar.outline.set_linewidth(0.5)
    cbar.set_label("Scaled (z)", fontsize=6.7)
    cbar.ax.tick_params(labelsize=6.2)
    for pref in [20, 60, 100]:
        axA.scatter([], [], s=max(14.0, (pref / 100.0) * 185.0), c="#9AA3AD",
                    edgecolors="#444850", lw=0.42, label=f"{pref}%")
    axA.legend(title="% detected", title_fontsize=6.4, fontsize=6.3, ncol=3, loc="upper center",
               bbox_to_anchor=(0.45, -0.21), frameon=False, columnspacing=0.8, handletextpad=0.25)
    tag(axA, "a", dx=-0.30, dy=1.10)

    # b: Cross-lineage L-R replication (253 discovery hits)
    axB = fig.add_subplot(top_gs[0, 1])
    open_axes(axB, grid_axis="both")
    axB.axhline(0, ls="--", lw=0.75, color="#B0B6BE", zorder=1)
    axB.axvline(0, ls="--", lw=0.75, color="#B0B6BE", zorder=1)
    p1 = lr_pri[(lr_pri["cohort"] == "GSE178341") & (lr_pri["tissue"] == "T")]
    p2 = lr_pri[(lr_pri["cohort"] == "GSE132465") & (lr_pri["tissue"] == "T")]
    pm = p1.merge(p2, on=["sender", "receiver", "ligand", "receptor"], suffixes=("", "_rep"))
    is_rep = rep_df["replicated"].astype(str).str.lower() == "true"
    axB.scatter(rep_df.loc[~is_rep, "rho"], rep_df.loc[~is_rep, "rep_rho"], s=16, color=N_ROSE, alpha=0.48,
                edgecolors="none", label="Non-replicated (n = 252)", zorder=2)
    col4 = rep_df[is_rep].iloc[0]
    axB.scatter([col4["rho"]], [col4["rep_rho"]], s=95, color=N_BORDEAUX, marker="*", edgecolor="white", lw=0.55,
                label="Replicated (q < 0.05)", zorder=5)
    axB.annotate("COL4A2–ITGB5 (F→M)\nρ = 0.63 → 0.81, q = 0.014",
                 xy=(col4["rho"], col4["rep_rho"]), xytext=(-0.48, 0.72),
                 fontsize=6.8, fontweight="bold", color=N_BORDEAUX,
                 arrowprops=dict(arrowstyle="->", color=N_BORDEAUX, lw=0.85))
    spp = pm[(pm["ligand"] == "SPP1") & (pm["receptor"] == "ITGAV") & (pm["sender"] == "M")]
    if len(spp):
        r0 = spp.iloc[0]
        axB.scatter([r0["rho"]], [r0["rho_rep"]], s=42, color=N_SLATE, marker="D", edgecolor="white", lw=0.65, zorder=5)
        axB.annotate("SPP1–ITGAV (M→F)\nnot replicated", xy=(r0["rho"], r0["rho_rep"]),
                     xytext=(-0.48, -0.56), fontsize=6.7, color=N_SLATE,
                     arrowprops=dict(arrowstyle="->", color=N_SLATE, lw=0.8))
    axB.set_xlim(-0.56, 0.92)
    axB.set_ylim(-0.76, 1.05)
    axB.set_xlabel("Discovery ρ (GSE178341, n = 42)")
    axB.set_ylabel("Replication ρ (GSE132465, n = 18)")
    axB.set_title("Cross-lineage ligand–receptor replication", loc="left", pad=6)
    axB.legend(loc="lower right", fontsize=6.5)
    tag(axB, "b", dx=-0.20, dy=1.10)

    # c: Connected Dumbbell Comparison (8 um HD vs 125 um Visium)
    axC = fig.add_subplot(top_gs[0, 2])
    open_axes(axC, grid_axis="x")
    axC.axvline(1.0, ls="--", lw=0.85, color="#888D96", zorder=1)
    hd_g = grad[grad["study"] == "GSE280318"].copy()
    vis_g = grad[grad["study"] == "GSE285505"].copy()
    cats = ["CD8A", "CAF module", "MST co-niche"]
    cols_g = ["CD8_ratio", "CAF_ratio", "geo_MST_ratio"]
    for i, (cat, c) in enumerate(zip(cats, cols_g)):
        if i % 2 == 1:
            axC.axhspan(i - 0.42, i + 0.42, color=N_GREY_BG, zorder=0)
        m_hd = hd_g[c].mean()
        m_vis = vis_g[c].mean()
        axC.plot([m_hd, m_vis], [i, i], color="#B5BCC4", lw=1.9, zorder=2)
        axC.scatter(hd_g[c].values, np.full(len(hd_g), i) + np.linspace(-0.12, 0.12, len(hd_g)),
                    s=17, color=N_TERRA, alpha=0.45, edgecolors="none", zorder=3)
        axC.scatter(vis_g[c].values, np.full(len(vis_g), i) + np.linspace(-0.12, 0.12, len(vis_g)),
                    s=17, color=N_SLATE, alpha=0.45, edgecolors="none", zorder=3)
        axC.scatter([m_hd], [i], s=62, color=N_TERRA, edgecolor="white", lw=0.85,
                    label="Visium HD 8 µm (n = 3)" if i == 0 else None, zorder=5)
        axC.scatter([m_vis], [i], s=62, color=N_SLATE, edgecolor="white", lw=0.85,
                    label="Standard Visium 125 µm (n = 4)" if i == 0 else None, zorder=5)
        axC.text(m_hd, i + 0.24, f"{m_hd:.2f}", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=N_BORDEAUX)
        axC.text(m_vis, i + 0.24, f"{m_vis:.2f}", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=N_SLATE)
    axC.set_yticks(range(len(cats)))
    axC.set_yticklabels(cats, fontsize=7.5)
    axC.set_xlim(0.05, 1.85)
    axC.set_ylim(-0.55, 2.75)
    axC.set_xlabel("Inner / outer epithelial boundary ratio")
    axC.set_title("Subcellular 8 µm HD resolves boundary exclusion", loc="left", pad=6)
    axC.legend(loc="lower right", fontsize=6.5)
    tag(axC, "c", dx=-0.22, dy=1.10)

    # -------------------------------------------------------------------------
    # BOTTOM HERO STAGE (d, e, f): Real H&E-Backed Whole-Tissue Visium HD
    #   + White Dashed ROI + Bold Charcoal Dashed Callout Lines + Magnified Micro-Spots
    # -------------------------------------------------------------------------
    bot_gs = gridspec.GridSpecFromSubplotSpec(
        2, 3, subplot_spec=outer[1], height_ratios=[1.12, 0.92], hspace=0.14, wspace=0.10
    )
    hd_samples = [
        ("GSM8594567_P1CRC", "P1CRC", "d"),
        ("GSM8594568_P2CRC", "P2CRC", "e"),
        ("GSM8594569_P5CRC", "P5CRC", "f"),
    ]
    # Clean, vibrant-yet-refined microscopy overlay palette matching modern H&E overlays
    C_EPI = "#3D9CD6"       # Cerulean blue — tumor epithelium
    C_EPI_EDGE = "#66B6E0"  # Soft sky blue — boundary epithelium
    C_MST_HI = "#C86026"    # Burnt terracotta — dense MST barrier (CAF+TAM)
    C_MST_MD = "#D9963B"    # Warm ochre — moderate MST barrier
    C_CD8_OUT = "#359E56"   # Emerald leaf green — outer CD8A+ T cell (excluded)
    C_CD8_IN = "#1B7A78"    # Deep teal — rare intra-epithelial CD8A+ T cell

    for col, (sid, short, panel_tag) in enumerate(hd_samples):
        he_rgb, T = _load_lab_matched_he(sid)
        z = np.load(RES / f"03_visium/{sid}_map.npz", allow_pickle=True)
        xy = z["xy"]
        signed = z["signed"]
        co = z["co"]
        cd8 = z["cd8"].astype(bool)

        px = _map_um_to_tif(xy, T)
        # Pixel scale (TIFF pixels per micron)
        px_per_um = float(np.hypot(T[0, 0], T[1, 0]))

        # Capture area extent including subtle softened fiducial frame
        pad_fid = 148.0
        x0_all, x1_all = float(px[:, 0].min() - pad_fid), float(px[:, 0].max() + pad_fid)
        y0_all, y1_all = float(px[:, 1].min() - pad_fid), float(px[:, 1].max() + pad_fid)

        # Select triad ROI (640 x 416 um) with epithelium + MST barrier + outer CD8A+ T cells
        rx0, rx1, ry0, ry1 = _select_triad_roi(xy, signed, co, cd8, roi_w=640.0, roi_h=416.0)
        corners_px = _map_um_to_tif(np.array([[rx0, ry0], [rx1, ry0], [rx1, ry1], [rx0, ry1]]), T)
        px0, px1 = float(corners_px[:, 0].min()), float(corners_px[:, 0].max())
        py0, py1 = float(corners_px[:, 1].min()), float(corners_px[:, 1].max())

        # Whole-tissue H&E + semi-transparent spatial overlay
        axS = fig.add_subplot(bot_gs[0, col])
        axS.imshow(he_rgb)
        # Layer 1: Epithelium (cerulean blue, semi-transparent so H&E crypts remain crisp)
        idx_e = np.where(signed < 0)[0][::4]
        axS.scatter(px[idx_e, 0], px[idx_e, 1], s=0.35, c=C_EPI, alpha=0.40, linewidths=0, rasterized=True)
        # Layer 2: MST CAF+TAM barrier (terracotta/ochre)
        idx_m = np.where((signed >= -16) & (co >= 0.35))[0][::3]
        axS.scatter(px[idx_m, 0], px[idx_m, 1], s=0.55, c=C_MST_HI, alpha=0.58, linewidths=0, rasterized=True)
        # Layer 3: CD8A+ T cells (emerald green)
        idx_t = np.where(cd8)[0]
        axS.scatter(px[idx_t, 0], px[idx_t, 1], s=1.05, c=C_CD8_OUT, alpha=0.76, linewidths=0, rasterized=True)

        # White dashed ROI selection box with subtle charcoal under-stroke
        axS.add_patch(Rectangle((px0, py0), px1 - px0, py1 - py0,
                                facecolor="none", edgecolor="#1E2024", lw=2.3, ls="--", alpha=0.38, zorder=9))
        axS.add_patch(Rectangle((px0, py0), px1 - px0, py1 - py0,
                                facecolor="none", edgecolor="white", lw=1.45, ls="--", zorder=10))

        # Clean 1 mm scale bar positioned cleanly inside lower-left capture corner
        sb_len = 1000.0 * px_per_um
        sb_x = x0_all + 0.095 * (x1_all - x0_all)
        sb_y = y1_all - 0.105 * (y1_all - y0_all)
        axS.plot([sb_x, sb_x + sb_len], [sb_y, sb_y], color="white", lw=3.6, solid_capstyle="butt", zorder=11)
        axS.plot([sb_x, sb_x + sb_len], [sb_y, sb_y], color="#22252A", lw=1.9, solid_capstyle="butt", zorder=12)
        axS.text(sb_x + sb_len * 0.5, sb_y - 24, "1 mm", ha="center", va="bottom",
                 fontsize=6.4, fontweight="bold", color="#22252A",
                 bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.88), zorder=12)

        axS.set_xlim(x0_all, x1_all)
        axS.set_ylim(y1_all, y0_all)
        axS.set_aspect("equal")
        axS.axis("off")

        # Per-sample CD8 inner/outer ratio subtitle directly from gradient.tsv
        gr_row = hd_g[hd_g["sample"].str.contains(short)]
        cd8_rat_txt = f"  ·  CD8 in/out = {gr_row['CD8_ratio'].iloc[0]:.2f}" if len(gr_row) else ""
        axS.set_title(f"{short} (Visium HD 8 µm{cd8_rat_txt})", fontsize=8.4, fontweight="bold", color=N_INK, pad=4)
        tag(axS, panel_tag, dx=-0.06, dy=1.06)

        # Magnified ROI inset on real H&E with semi-transparent 24 um circular micro-spots
        axZ = fig.add_subplot(bot_gs[1, col])
        axZ.imshow(he_rgb, interpolation="bicubic")

        in_roi = (xy[:, 0] >= rx0 - 16) & (xy[:, 0] <= rx1 + 16) & (xy[:, 1] >= ry0 - 16) & (xy[:, 1] <= ry1 + 16)
        xy_r, sig_r, co_r, cd8_r = xy[in_roi], signed[in_roi], co[in_roi], cd8[in_roi]

        # Aggregate native 8 um bins into 24 um (3x3) circular micro-spots for crystal-clear H&E overlay
        step_um = 24.0
        gx = np.floor((xy_r[:, 0] - rx0) / step_um).astype(int)
        gy = np.floor((xy_r[:, 1] - ry0) / step_um).astype(int)
        keys = gx * 10000 + gy
        ukeys, inv = np.unique(keys, return_inverse=True)

        spot_r_px = 0.455 * step_um * px_per_um  # Crisp slight spacing between adjacent circles so H&E shines through
        cx_l, cy_l, col_l, alp_l = [], [], [], []
        for k_i in range(len(ukeys)):
            m = inv == k_i
            if m.sum() < 2:
                continue
            sx = float(xy_r[m, 0].mean())
            sy = float(xy_r[m, 1].mean())
            epi_frac = float((sig_r[m] < 0).mean())
            co_mean = float(co_r[m].mean())
            has_cd8 = bool(cd8_r[m].any())
            if has_cd8:
                c = C_CD8_OUT if epi_frac < 0.5 else C_CD8_IN
                a = 0.78
            elif co_mean >= 0.34 and epi_frac < 0.65:
                c = C_MST_HI if co_mean >= 0.48 else C_MST_MD
                a = 0.70
            elif epi_frac >= 0.50:
                c = C_EPI if epi_frac >= 0.80 else C_EPI_EDGE
                a = 0.60
            else:
                # Keep low-signal stroma nearly transparent so H&E histology remains fully visible
                continue
            cx_l.append(sx)
            cy_l.append(sy)
            col_l.append(c)
            alp_l.append(a)

        if cx_l:
            spots_px = _map_um_to_tif(np.column_stack([cx_l, cy_l]), T)
            for (sp_x, sp_y), c_hex, alp in zip(spots_px, col_l, alp_l):
                axZ.add_patch(Circle((sp_x, sp_y), radius=spot_r_px, facecolor=c_hex,
                                     edgecolor="none", alpha=alp, zorder=4))

        # Crisp 100 um scale bar inside magnified ROI
        sb_z_len = 100.0 * px_per_um
        sb_zx = px1 - sb_z_len - 0.05 * (px1 - px0)
        sb_zy = py1 - 0.075 * (py1 - py0)
        axZ.plot([sb_zx, sb_zx + sb_z_len], [sb_zy, sb_zy], color="white", lw=3.0, solid_capstyle="butt", zorder=11)
        axZ.plot([sb_zx, sb_zx + sb_z_len], [sb_zy, sb_zy], color="#22252A", lw=1.6, solid_capstyle="butt", zorder=12)
        axZ.text(sb_zx + sb_z_len * 0.5, sb_zy - 3.2, "100 µm", ha="center", va="bottom",
                 fontsize=6.2, fontweight="bold", color="#22252A",
                 bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.80), zorder=12)

        axZ.set_xlim(px0, px1)
        axZ.set_ylim(py1, py0)
        axZ.set_aspect("equal")
        axZ.set_xticks([])
        axZ.set_yticks([])
        for sp_ax in axZ.spines.values():
            sp_ax.set_visible(True)
            sp_ax.set_color("#C6CBD2")
            sp_ax.set_linewidth(0.75)

        # Bold dark-charcoal dashed callout lines connecting ROI bottom corners -> inset top corners
        for (xA, yA), (xB, yB) in [((px0, py1), (px0, py0)), ((px1, py1), (px1, py0))]:
            fig.add_artist(ConnectionPatch(
                xyA=(xA, yA), coordsA=axS.transData,
                xyB=(xB, yB), coordsB=axZ.transData,
                color="#333740", linestyle="--", linewidth=1.65, zorder=20
            ))

    # Clean unified legend bar underneath the 3 magnified H&E insets
    hs = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_EPI, alpha=0.75, ms=7.2, label="Tumor epithelium"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_MST_MD, alpha=0.80, ms=7.2, label="MST barrier (moderate)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_MST_HI, alpha=0.82, ms=7.2, label="MST barrier (high CAF+TAM)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_CD8_OUT, alpha=0.85, ms=7.2, label="Outer CD8A+ T cell (excluded)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_CD8_IN, alpha=0.85, ms=7.2, label="Inner CD8A+ T cell"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="none", ms=0, label="(Insets: 24 µm micro-spots overlaid on real H&E)"),
    ]
    fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.52, 0.008),
               ncol=6, fontsize=7.0, frameon=False, columnspacing=1.1, handletextpad=0.35)

    save_dual(fig, OUT / "02_RNA_spatial")


# =============================================================================
# FIGURE 3 — Multi-Cohort Survival, CPTAC Proteomics & IMvigor210 Exclusion
# =============================================================================
def build_fig3():
    cox = pd.read_csv(RES / "04_bulk/cox.tsv", sep="\t")
    g17538 = pd.read_csv(RES / "04_bulk/GSE17538_scores.tsv", sep="\t")
    g39582 = pd.read_csv(RES / "04_bulk/GSE39582_scores.tsv", sep="\t")
    cptac = pd.read_csv(RES / "04_bulk/CPTAC_matched.tsv", sep="\t")
    cptac_c = pd.read_csv(RES / "04_bulk/CPTAC_concordance.tsv", sep="\t")
    imv = pd.read_csv(RES / "04_bulk/IMvigor210_patient.tsv", sep="\t")

    fig = plt.figure(figsize=(13.2, 8.8))
    gs = gridspec.GridSpec(2, 3, hspace=0.44, wspace=0.38, width_ratios=[1.25, 1.0, 1.0], height_ratios=[1.08, 1.0])

    # a: Clean Nature Multivariable Cox Forest Plot with right-aligned HR/P column
    axA = fig.add_subplot(gs[0, 0])
    open_axes(axA, grid_axis="x")
    axA.axvline(1.0, ls="--", lw=0.85, color="#888D96", zorder=1)
    picks = [
        ("GSE17538", "OS", "clinical", "GSE17538 · OS"),
        ("GSE17538", "DFS", "clinical", "GSE17538 · DFS"),
        ("GSE17536", "OS", "clinical", "GSE17536 · OS (nested)"),
        ("GSE17536", "DFS", "clinical", "GSE17536 · DFS (nested)"),
        ("GSE39582", "OS", "clinical", "GSE39582 · OS"),
        ("GSE39582", "RFS", "extended", "GSE39582 · RFS (+MMR)"),
        ("TCGA", "OS", "clinical", "TCGA-COAD/READ · OS"),
        ("IMvigor210", "OS", "clinical", "IMvigor210 · OS"),
    ]
    ep_colors = {"OS": N_SLATE, "DFS": N_SAGE, "RFS": N_TERRA}
    y_lbls = []
    for i, (co, ep, mod, lbl) in enumerate(picks):
        sub = cox[(cox["cohort"] == co) & (cox["endpoint"] == ep) & (cox["model"] == mod)]
        if not len(sub):
            continue
        r = sub.iloc[0]
        if i % 2 == 1:
            axA.axhspan(i - 0.45, i + 0.45, color=N_GREY_BG, zorder=0)
        col = ep_colors[ep]
        axA.plot([r["lo"], r["hi"]], [i, i], color=col, lw=1.6, zorder=3)
        axA.scatter([r["HR"]], [i], s=38, color=col, edgecolor="white", lw=0.7, zorder=4)
        p_txt = f"P={r['p']:.3f}" if r["p"] >= 0.001 else f"P={r['p']:.1e}"
        axA.text(2.65, i, f"{r['HR']:.2f} ({r['lo']:.2f}–{r['hi']:.2f})  {p_txt}", va="center", ha="left",
                 fontsize=6.5, color=N_BORDEAUX if r["p"] < 0.05 else "#444850",
                 fontweight="bold" if r["p"] < 0.01 else "normal")
        y_lbls.append(lbl)
    axA.set_xscale("log")
    axA.set_yticks(range(len(y_lbls)))
    axA.set_yticklabels(y_lbls, fontsize=7.2)
    axA.set_ylim(-0.6, len(y_lbls) + 0.45)
    axA.invert_yaxis()
    axA.set_xlim(0.75, 9.5)
    axA.set_xticks([0.8, 1.0, 1.5, 2.0])
    axA.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    axA.set_xlabel("Adjusted HR per SD (log scale, 95% CI)")
    axA.set_title("Multivariable Cox survival across cohorts", loc="left", pad=6)
    axA.legend(handles=[Line2D([0], [0], marker="o", color=N_SLATE, ms=5, label="OS"),
                        Line2D([0], [0], marker="o", color=N_SAGE, ms=5, label="DFS"),
                        Line2D([0], [0], marker="o", color=N_TERRA, ms=5, label="RFS")],
               loc="lower left", ncol=3, fontsize=6.7)
    tag(axA, "a", dx=-0.34)

    # b & c: Nature-style KM curves with Greenwood 95% CI ribbons & clean borderless risk table
    gsB = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[3.3, 1.05], hspace=0.28)
    axB_km, axB_rk = fig.add_subplot(gsB[0]), fig.add_subplot(gsB[1])
    draw_nature_km(axB_km, axB_rk, g17538, "secondary_time", "secondary_event", "GSE17538 disease-free survival", "Time (months)")
    tag(axB_km, "b", dx=-0.18)

    gsC = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 2], height_ratios=[3.3, 1.05], hspace=0.28)
    axC_km, axC_rk = fig.add_subplot(gsC[0]), fig.add_subplot(gsC[1])
    draw_nature_km(axC_km, axC_rk, g39582, "OS", "death", "GSE39582 overall survival", "Time (months)")
    tag(axC_km, "c", dx=-0.18)

    # d: CPTAC RNA vs Mass-Spec Protein Scatter (NatGenet 2025 Fig. 3d crimson dots + blue fit + soft marginal KDE)
    gsD = gridspec.GridSpecFromSubplotSpec(4, 4, subplot_spec=gs[1, 0], hspace=0.05, wspace=0.05)
    axD_m = fig.add_subplot(gsD[1:, :3])
    axD_t = fig.add_subplot(gsD[0, :3], sharex=axD_m)
    axD_r = fig.add_subplot(gsD[1:, 3], sharey=axD_m)
    open_axes(axD_m, grid_axis="both")
    xr, ym = cptac["MST_rna"].values, cptac["MST_ms"].values
    mk = np.isfinite(xr) & np.isfinite(ym)
    xr, ym = xr[mk], ym[mk]
    axD_m.scatter(xr, ym, s=20, color=N_BORDEAUX, alpha=0.72, edgecolor="white", lw=0.3, zorder=3)
    slp, icp = np.polyfit(xr, ym, 1)
    xs = np.linspace(xr.min(), xr.max(), 100)
    ys = slp * xs + icp
    se = np.sqrt(np.sum((ym - (slp * xr + icp)) ** 2) / (len(xr) - 2))
    ci = 1.96 * se * np.sqrt(1 / len(xr) + (xs - xr.mean()) ** 2 / np.sum((xr - xr.mean()) ** 2))
    axD_m.fill_between(xs, ys - ci, ys + ci, color=N_SLATE, alpha=0.18, zorder=2)
    axD_m.plot(xs, ys, color=N_SLATE, lw=1.6, zorder=4)
    rho_v, p_v = stats.spearmanr(xr, ym)
    axD_m.text(0.05, 0.92, f"ρ = {rho_v:.3f}\nP = {p_v:.1e}\nn = {len(xr)}",
               transform=axD_m.transAxes, va="top", fontsize=7.1, color=N_INK)
    axD_m.set_xlabel("CPTAC bulk RNA MST score")
    axD_m.set_ylabel("CPTAC MS protein MST score")
    for ax_k, vals, horiz in [(axD_t, xr, False), (axD_r, ym, True)]:
        kde = stats.gaussian_kde(vals)
        gv = np.linspace(vals.min() - 0.3, vals.max() + 0.3, 120)
        dv = kde(gv)
        if not horiz:
            ax_k.fill_between(gv, 0, dv, color=N_SLATE_LT, alpha=0.55)
            ax_k.plot(gv, dv, color=N_SLATE, lw=0.8)
            ax_k.set_title("CPTAC-COAD RNA–protein concordance", loc="left", fontsize=8.4, pad=3)
        else:
            ax_k.fill_betweenx(gv, 0, dv, color=N_SLATE_LT, alpha=0.55)
            ax_k.plot(dv, gv, color=N_SLATE, lw=0.8)
        ax_k.axis("off")
    tag(axD_t, "d", dx=-0.28, dy=1.22)

    # e: Horizontal Lollipop Chart (scMagnify NatComm 2026 Fig. 3e style!)
    axE = fig.add_subplot(gs[1, 1])
    open_axes(axE, grid_axis="x")
    sub_c = cptac_c[cptac_c["feature"].isin(["FAP", "POSTN", "COL1A1", "ACTA2", "DAB2", "CD163", "C1QC", "CD8A"])].sort_values("rho")
    l_cols = [N_SAGE if f in ("FAP", "POSTN", "COL1A1", "ACTA2") else (N_SLATE if f == "CD8A" else N_SAND) for f in sub_c["feature"]]
    for idx_b, ((_, r), col) in enumerate(zip(sub_c.iterrows(), l_cols)):
        axE.plot([0, r["rho"]], [idx_b, idx_b], color=col, lw=2.0, alpha=0.85, zorder=2)
        axE.scatter([r["rho"]], [idx_b], s=48, color=col, edgecolor="white", lw=0.75, zorder=4)
        axE.text(r["rho"] + 0.035, idx_b, f"{r['rho']:.2f}", va="center", ha="left", fontsize=7.0, color=N_INK)
    axE.set_yticks(range(len(sub_c)))
    axE.set_yticklabels(sub_c["feature"].values, fontsize=7.6)
    axE.set_xlim(0, 0.96)
    axE.set_xlabel("RNA–MS protein Spearman ρ")
    axE.set_title("Individual marker concordance", loc="left", pad=6)
    axE.legend(handles=[Line2D([0], [0], marker="o", color=N_SAGE, ms=5, label="CAF"),
                        Line2D([0], [0], marker="o", color=N_SAND, ms=5, label="TAM"),
                        Line2D([0], [0], marker="o", color=N_SLATE, ms=5, label="CD8A")],
               loc="lower right", fontsize=6.8)
    tag(axE, "e", dx=-0.20)

    # f: IMvigor210 Raincloud / Half-violin + IQR (open spines, Morandi palette)
    axF = fig.add_subplot(gs[1, 2])
    open_axes(axF, grid_axis="y")
    imv_sub = imv[imv["immune"].isin(["desert", "excluded", "inflamed"])][["immune", "MST"]].dropna()
    order_im = ["desert", "excluded", "inflamed"]
    cols_im = [N_PLUM, N_TERRA, N_SLATE]
    rng = np.random.default_rng(7)
    vals_list = [imv_sub[imv_sub["immune"] == k]["MST"].values for k in order_im]
    for i, (k, vals, col) in enumerate(zip(order_im, vals_list, cols_im)):
        kde = stats.gaussian_kde(vals)
        yg = np.linspace(vals.min(), vals.max(), 120)
        dg = kde(yg)
        dg = dg / dg.max() * 0.34
        axF.fill_betweenx(yg, i, i + dg, color=col, alpha=0.35, zorder=2)
        axF.plot(i + dg, yg, color=col, lw=0.85, zorder=3)
        axF.scatter(i - rng.uniform(0.05, 0.22, len(vals)), vals, s=9, color=col, alpha=0.55, edgecolors="none", zorder=2)
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        axF.plot([i, i], [np.percentile(vals, 5), np.percentile(vals, 95)], color="#333740", lw=0.85, zorder=3)
        axF.plot([i, i], [q25, q75], color=col, lw=4.8, solid_capstyle="butt", zorder=4)
        axF.scatter([i], [q50], s=14, color="white", edgecolor="#22252A", lw=0.8, zorder=5)
    kw_p = stats.kruskal(*vals_list).pvalue
    mw_p = stats.mannwhitneyu(vals_list[1], vals_list[2]).pvalue
    y_br = max(vals_list[1].max(), vals_list[2].max()) + 0.18
    axF.plot([1, 1, 2, 2], [y_br - 0.12, y_br, y_br, y_br - 0.12], color="#444850", lw=0.75)
    axF.text(1.5, y_br + 0.06, f"P = {mw_p:.3f}", ha="center", va="bottom", fontsize=7.0, color=N_BORDEAUX, fontweight="bold")
    axF.text(0.04, 0.96, f"Kruskal–Wallis P = {kw_p:.2e}", transform=axF.transAxes, ha="left", va="top", fontsize=7.1, color=N_INK)
    axF.set_xticks([0, 1, 2])
    axF.set_xticklabels([f"Desert\n(n = {len(vals_list[0])})", f"Excluded\n(n = {len(vals_list[1])})", f"Inflamed\n(n = {len(vals_list[2])})"], fontsize=7.3)
    axF.set_ylim(imv_sub["MST"].min() - 0.35, y_br + 0.95)
    axF.set_ylabel("Bulk MST niche score")
    axF.set_title("IMvigor210 immune phenotype", loc="left", pad=6)
    tag(axF, "f", dx=-0.20)

    save_dual(fig, OUT / "03_Bulk_CPTAC")


# =============================================================================
# FIGURE 4 — Multi-Center Clinical WSI Audit & Architecture (Nature 2026 style)
# =============================================================================
def build_fig4():
    tcga_m = pd.read_csv(ROOT / "05_gpu_pipeline/manifests/TCGA.tsv", sep="\t")

    fig = plt.figure(figsize=(12.2, 8.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.34)

    # a: Clean borderless horizontal nested attrition bars
    axA = fig.add_subplot(gs[0, 0])
    open_axes(axA, grid_axis="x")
    cohs = ["MISSONI", "BRAF", "VALENTINO", "CPTAC", "TCGA"]
    all_pts = [90, 165, 176, 178, 616]
    paired_pts = [59, 141, 174, 97, 584]
    prim_pts = [50, 125, 0, 97, 253]
    y = np.arange(len(cohs))
    axA.barh(y, all_pts, height=0.62, color="#DCE1E8", label="Total WSI patients", zorder=2)
    axA.barh(y, paired_pts, height=0.44, color=N_SLATE_LT, label="Outcome / MS matched", zorder=3)
    axA.barh(y, prim_pts, height=0.26, color=N_TERRA, label="Holdout / primary candidate", zorder=4)
    for i in range(len(cohs)):
        axA.text(all_pts[i] + 10, i, f"{all_pts[i]} → {paired_pts[i]} → {prim_pts[i]}", va="center", ha="left",
                 fontsize=7.0, color=N_INK)
    axA.set_yticks(y)
    axA.set_yticklabels(cohs, fontsize=7.8, fontweight="bold")
    axA.set_xlim(0, 770)
    axA.set_xlabel("Patients (total → matched → holdout / primary)")
    axA.set_title("Multi-center WSI cohort attrition", loc="left", pad=6)
    axA.legend(loc="lower right", fontsize=6.9)
    tag(axA, "a", dx=-0.20)

    # b: TCGA Source-Site Fold Allocation (subtle Morandi highlight on Fold 0 Held-out)
    axB = fig.add_subplot(gs[0, 1])
    open_axes(axB, grid_axis="y")
    tcga_pt = tcga_m.drop_duplicates("patient")
    fold_counts = tcga_pt.groupby("site_fold").size().sort_index()
    site_counts = tcga_pt.groupby("site_fold")["site"].nunique().sort_index()
    f_cols = [N_TERRA if str(f) == "0" else N_SLATE_LT for f in fold_counts.index]
    axB.bar(range(len(fold_counts)), fold_counts.values, color=f_cols, width=0.56, zorder=3)
    for idx_f, (cnt, ns) in enumerate(zip(fold_counts.values, site_counts.values)):
        u = "site" if ns == 1 else "sites"
        axB.text(idx_f, cnt + 6, f"{cnt}\n({ns} {u})", ha="center", va="bottom", fontsize=7.0,
                 fontweight="bold" if idx_f == 0 else "normal",
                 color=N_BORDEAUX if idx_f == 0 else N_INK)
    axB.set_xticks(range(len(fold_counts)))
    axB.set_xticklabels([f"Fold {f}\n({'Held-out' if str(f)=='0' else 'Dev'})" for f in fold_counts.index], fontsize=7.4)
    axB.set_ylim(0, 310)
    axB.set_ylabel("Patients")
    axB.set_title("TCGA-COAD/READ source-site stratified folds", loc="left", pad=6)
    tag(axB, "b", dx=-0.16)

    # c: Cross-scanner physical resolution & slide scale bubble chart
    axC = fig.add_subplot(gs[1, 0])
    open_axes(axC, grid_axis="both")
    plat_specs = [
        ("Orion (train)", 0.325, 41, N_SAGE, (0.015, 36), "left"),
        ("MISSONI (ICI)", 0.11, 115, N_TERRA, (0.018, 8), "left"),
        ("BRAF (1st-line)", 0.11, 234, N_SAND, (0.018, 12), "left"),
        ("CPTAC (MS)", 0.25, 369, N_PLUM, (0.018, 10), "left"),
        ("TCGA (multi-site)", 0.25, 624, N_SLATE, (0.022, 0), "left"),
        ("VALENTINO (RCT)", 0.44, 178, N_SLATE_LT, (-0.018, 38), "right"),
    ]
    for nm, mpp, nsl, col, (dx, dy), ha in plat_specs:
        axC.scatter([mpp], [nsl], s=max(75, nsl * 0.65), color=col, edgecolor="white", lw=1.1, alpha=0.90, zorder=4)
        axC.text(mpp + dx, nsl + dy, f"{nm}\n({nsl} slides, {mpp} µm/px)", ha=ha, va="center", fontsize=6.9, color=N_INK)
    axC.set_xlim(0.06, 0.50)
    axC.set_ylim(0, 730)
    axC.set_xlabel("Native physical resolution (µm / pixel)")
    axC.set_ylabel("Total slides in manifest")
    axC.set_title("Cross-scanner resolution & cohort scale", loc="left", pad=6)
    tag(axC, "c", dx=-0.18)

    # d: White-bordered muted Nature readiness heatmap (scMagnify NatComm 2026 Fig. 2e style!)
    axD = fig.add_subplot(gs[1, 1])
    mat_ready = np.array(
        [
            [1.00, 1.00, 0.41, 0.95, 1.00],
            [1.00, 0.54, 0.54, 0.00, 0.54],
            [1.00, 0.66, 0.56, 0.66, 0.00],
            [1.00, 0.85, 0.76, 0.86, 0.00],
            [1.00, 0.99, 0.00, 0.99, 0.00],
        ]
    )
    txt_ready = [
        ["616/616", "584/616", "253 (F0)", "584 OS", "Ready"],
        ["178/178", "97/178", "97 MS-ID", "0 verified", "ID only"],
        ["90/90", "59/90", "50/90", "59 OS", "Hold"],
        ["165/165", "141/165", "125/165", "142 OS", "Hold"],
        ["176/176", "174/176", "0/176", "175 OS", "Hold"],
    ]
    cmap_nat = mpl.colors.LinearSegmentedColormap.from_list("nat_warm", ["#F3F5F7", "#F2DEC4", "#E2A679", "#C85A3A"])
    im = axD.imshow(mat_ready, cmap=cmap_nat, vmin=0.0, vmax=1.0, aspect="auto")
    # Crisp white cell separators like scMagnify Fig. 2e/f!
    axD.set_xticks(np.arange(-0.5, 5, 1), minor=True)
    axD.set_yticks(np.arange(-0.5, 5, 1), minor=True)
    axD.grid(which="minor", color="white", linestyle="-", linewidth=2.2)
    axD.tick_params(which="minor", length=0)
    for sp in axD.spines.values():
        sp.set_visible(False)
    for r_i in range(5):
        for c_i in range(5):
            val = mat_ready[r_i, c_i]
            axD.text(c_i, r_i, txt_ready[r_i][c_i], ha="center", va="center",
                     fontsize=7.0, fontweight="bold" if val >= 0.8 else "normal",
                     color="white" if val > 0.78 else N_INK)
    axD.set_xticks(range(5))
    axD.set_xticklabels(["WSI\nmanifest", "Clinical\npaired", "Primary /\nHoldout", "OS /\nTissue", "PFS\nlocked"], fontsize=7.2)
    axD.set_yticks(range(5))
    axD.set_yticklabels(["TCGA", "CPTAC", "MISSONI", "BRAF", "VALENTINO"], fontsize=7.7, fontweight="bold")
    axD.tick_params(axis="both", length=0)
    cbar = fig.colorbar(im, ax=axD, fraction=0.042, pad=0.03, shrink=0.82)
    cbar.outline.set_linewidth(0.5)
    cbar.set_label("Completeness", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)
    axD.set_title("Endpoint & metadata readiness audit", loc="left", pad=6)
    tag(axD, "d", dx=-0.20)

    save_dual(fig, OUT / "04_Clinical_audit")


def main():
    setup_nature_rc()
    build_fig1()
    print("OK 01_Gate1 (Nature 2026 style)")
    build_fig2()
    print("OK 02_RNA_spatial (Nature 2026 style)")
    build_fig3()
    print("OK 03_Bulk_CPTAC (Nature 2026 style)")
    build_fig4()
    print("OK 04_Clinical_audit (Nature 2026 style)")


if __name__ == "__main__":
    main()
