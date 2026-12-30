#!/usr/bin/env python3
"""Generate publication-grade vector figures (PDF, SVG, PNG) for the spin-liquid lower-bounds paper.

All numerical values match commit 137b9dc042ff805a7530c320ee2c4d09bb9526d7,
spin_liquid_gpu/wave2/bitexact_cholesky_report.json,
spin_liquid_gpu/wave2/wave2_polished_report.json, and SIGNOFF_AUDIT_137B9DC.md bit-for-bit.
Cluster lattice coordinates are imported directly from spin_liquid_gpu/lattices.py.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, ConnectionPatch
from matplotlib.gridspec import GridSpec
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from spin_liquid_gpu.lattices import (
    kagome_dist2_4x,
    kagome_pos,
    make_kagome_doublestar19,
    make_kagome_star12,
    make_kagome_star24_d6,
    make_square_diamond18,
    make_square_octagon21,
    square_dist2,
    square_pos,
)

OUT_DIR = Path(__file__).resolve().parent / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Consistent publication styling (clean serif/sans hybrid, crisp vector output)
mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "stix",
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#2c3e50",
    "axes.labelcolor": "#1a252f",
    "xtick.color": "#2c3e50",
    "ytick.color": "#2c3e50",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# Colorblind-safe Okabe-Ito / SciPost-inspired palette
C_LIT = "#5b6c7d"       # muted slate for historical literature
C_DEC26 = "#2980b9"     # medium blue for Dec 2026 wave
C_TIERA = "#0f766e"     # deep teal for Tier A (Pure Lean)
C_TIERA_PLUS = "#c0392b"  # crimson for Tier A+ (Bit-Exact __int128)
C_TIERB = "#d97706"     # rich amber-gold for Tier B (All-Irrep Lanczos)
C_DMRG = "#16a34a"      # emerald green for DMRG/iPESS band
C_QMB = "#7c3aed"       # violet for finite-size QMBCertify
C_NAVY = "#1e3a5f"
C_LIGHT_BG = "#f8fafc"
C_GRID = "#e2e8f0"


def save_all(fig: plt.Figure, stem: str) -> None:
    for ext in ("pdf", "svg", "png"):
        path = OUT_DIR / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.06}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(path, **kwargs)
    print(f"Saved {stem}.{{pdf,svg,png}}")


# =============================================================================
# FIGURE 1: 75-Year / 21-Year 2D Spin-1/2 Kagome KHAF Lower-Bound Timeline
# =============================================================================
def make_fig1() -> None:
    entries = [
        ("Anderson\n(1951)", -0.500000, C_LIT, "o", "lit", "$-1/2$"),
        ("12-site Star\n(1-param)", -0.471758, C_LIT, "o", "lit", "$-0.471758$"),
        ("Ours: Tier A\nLean 4 (12-site)", -929 / 2000, C_TIERA, "s", "ours", "$-929/2000$"),
        ("Misguich–Bernu\n(2005, 24-site)", -0.454976, C_LIT, "o", "lit", "$-0.454976$"),
        ("Marchesi\n(Dec 2026, $n=21$)", -0.452432292647, C_DEC26, "D", "dec26", "$-0.452432$"),
        ("Avon Labs\n(Dec 2026, $n=19$)", -7588503 / 16777216, C_DEC26, "D", "dec26", "$-0.452310$"),
        ("Bright Burrow\n(Dec 2026, $n=19$)", -11297 / 25000, C_DEC26, "D", "dec26", "$-11297/25000$"),
        ("Ours: Tier A+\nBit-Exact 19+12", -847 / 1875, C_TIERA_PLUS, "*", "ours_star", "$-847/1875$"),
        ("Ours: Tier B\n24-site $D_6$", -9023 / 20000, C_TIERB, "P", "ours_b", "$-9023/20000$"),
    ]

    fig, ax = plt.subplots(figsize=(10.4, 5.2))

    xs = np.arange(len(entries))
    ys = np.array([e[1] for e in entries])

    # DMRG / iPESS reference band: -0.43865 +/- 0.0002
    ax.axhspan(-0.43865 - 0.0002, -0.43865 + 0.0002, color=C_DMRG, alpha=0.22, zorder=1)
    ax.axhline(-0.43865, color=C_DMRG, linestyle="--", linewidth=1.2, zorder=2)
    ax.text(
        0.12, -0.4372,
        r"DMRG / iPESS estimate ($N \to \infty$): $e_0/J = -0.43865 \pm 0.0002$",
        fontsize=8.8, color="#15803d", fontweight="bold", va="bottom",
    )

    # Subtle grid
    ax.yaxis.grid(True, linestyle=":", color=C_GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)

    # Step progression line
    ax.plot(xs, ys, color="#94a3b8", linewidth=1.35, linestyle="-", zorder=2, alpha=0.8)

    # Plot each point with distinct marker
    for i, (label, val, col, mk, kind, frac_str) in enumerate(entries):
        ms = 12.5 if mk == "*" else (9.0 if kind.startswith("ours") else 7.2)
        ec = "#1a252f" if kind.startswith("ours") else "white"
        ew = 0.85 if kind.startswith("ours") else 0.7
        ax.plot(i, val, marker=mk, markersize=ms, color=col,
                markeredgecolor=ec, markeredgewidth=ew, zorder=5)

    # Direct clean labels on the left 4 points (avoiding inset zone)
    ax.annotate(
        "$-0.500000$\n($-1/2$)", xy=(0, ys[0]), xytext=(0.42, -0.4988),
        fontsize=8.0, color=C_LIT, fontweight="normal", va="center",
        arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.8),
    )
    ax.annotate(
        "$-0.471758$", xy=(1, ys[1]), xytext=(1.32, -0.4765),
        fontsize=8.0, color=C_LIT,
        arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.8),
    )
    ax.annotate(
        "$-929/2000$\n($-0.464500$)", xy=(2, ys[2]), xytext=(2.55, -0.4725),
        fontsize=8.0, color=C_TIERA, fontweight="bold", ha="center",
        arrowprops=dict(arrowstyle="->", color=C_TIERA, lw=0.85),
    )
    ax.annotate(
        "$-0.454976$\n(stood 21 yr)", xy=(3, ys[3]), xytext=(3.85, -0.4448),
        fontsize=8.0, color=C_LIT, ha="center",
        arrowprops=dict(arrowstyle="->", color="#94a3b8", lw=0.85),
    )

    # Highlight zoom region on main axes: x in [2.70, 8.35], y in [-0.4555, -0.4505]
    zoom_rect = mpatches.Rectangle(
        (2.70, -0.4555), 5.65, 0.0050,
        linewidth=1.1, edgecolor=C_NAVY, facecolor="#eff6ff",
        alpha=0.55, linestyle="--", zorder=2,
    )
    ax.add_patch(zoom_rect)

    # Legend in spacious upper-left region (below DMRG band, above Anderson/12-site points)
    legend_handles = [
        mpl.lines.Line2D([], [], color=C_LIT, marker="o", ls="none", ms=6.5, label="Historical literature (1951–2005)"),
        mpl.lines.Line2D([], [], color=C_DEC26, marker="D", ls="none", ms=6.5, label="Dec 2026 wave (Marchesi, Avon, Bright Burrow)"),
        mpl.lines.Line2D([], [], color=C_TIERA, marker="s", ls="none", ms=7.2, mec="#1a252f", label="Ours: Tier A (Pure Lean 4 kernel)"),
        mpl.lines.Line2D([], [], color=C_TIERA_PLUS, marker="*", ls="none", ms=10.5, mec="#1a252f", label="Ours: Tier A+ (Bit-exact $\\mathtt{\\_\\_int128}$ Cholesky, $\\delta=0$)"),
        mpl.lines.Line2D([], [], color=C_TIERB, marker="P", ls="none", ms=7.8, mec="#1a252f", label="Ours: Tier B (Lean $Cx=b$ + $<8\\times10^{-15}$ Lanczos)"),
    ]
    ax.legend(
        handles=legend_handles, loc="upper left", bbox_to_anchor=(0.008, 0.895),
        fontsize=7.1, frameon=True, facecolor="white", edgecolor="#cbd5e1",
        framealpha=0.96, handletextpad=0.35, labelspacing=0.30, borderpad=0.45,
    )

    ax.set_xticks(xs)
    ax.set_xticklabels([e[0] for e in entries], fontsize=7.6, rotation=16, ha="right")
    ax.set_xlim(-0.45, 8.55)
    ax.set_ylim(-0.5045, -0.4342)
    ax.set_ylabel(r"Certified Lower Bound $e_{\mathrm{LB}} / J$ ($N \to \infty$)", fontsize=10.0, fontweight="bold")
    ax.set_title(
        r"2D Spin-$1/2$ Kagome Heisenberg Antiferromagnet: 75-Year Certified Lower-Bound Progression",
        fontsize=11.0, fontweight="bold", pad=9, color="#0f172a",
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ---- Zoomed Inset on Dec 2026 Record Region [-0.4555, -0.4505] ----
    axins = ax.inset_axes([0.445, 0.135, 0.540, 0.455])
    axins.set_facecolor("#fbfdff")
    sub_idx = [3, 4, 5, 6, 7, 8]
    sub_x = np.arange(len(sub_idx))
    sub_y = np.array([entries[k][1] for k in sub_idx])

    axins.yaxis.grid(True, linestyle=":", color="#dbeafe", linewidth=0.8, zorder=0)
    axins.plot(sub_x, sub_y, color="#94a3b8", linewidth=1.25, zorder=2)

    # Reference dashed line at Bright Burrow record -0.451880
    bb_val = -11297 / 25000
    axins.axhline(bb_val, color=C_DEC26, linestyle=":", linewidth=1.0, alpha=0.8, zorder=2)

    for j, k in enumerate(sub_idx):
        _, val, col, mk, kind, _ = entries[k]
        ms = 12.5 if mk == "*" else (8.6 if kind.startswith("ours") else 6.8)
        ec = "#1a252f" if kind.startswith("ours") else "white"
        axins.plot(j, val, marker=mk, markersize=ms, color=col,
                   markeredgecolor=ec, markeredgewidth=0.85, zorder=5)

    # Crisp non-overlapping annotations inside inset
    axins.annotate(
        "Misguich–Bernu\n$-0.454976$", xy=(0, sub_y[0]), xytext=(0.45, -0.45495),
        fontsize=6.9, color=C_LIT, va="center", ha="left", linespacing=1.28,
        arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7),
    )
    axins.annotate(
        "Marchesi ($n=21$)\n$-0.452432$", xy=(1, sub_y[1]), xytext=(0.48, -0.45172),
        fontsize=6.9, color=C_DEC26, ha="center", va="bottom", linespacing=1.35,
        arrowprops=dict(arrowstyle="->", color=C_DEC26, lw=0.75),
    )
    axins.annotate(
        "Avon ($n=19$)\n$-0.452310$", xy=(2, sub_y[2]), xytext=(1.70, -0.45355),
        fontsize=6.9, color=C_DEC26, ha="center", va="top", linespacing=1.28,
        arrowprops=dict(arrowstyle="->", color=C_DEC26, lw=0.75),
    )
    axins.annotate(
        "Bright Burrow\n$-11297/25000$\n($-0.451880$)", xy=(3, sub_y[3]), xytext=(2.95, -0.45430),
        fontsize=6.9, color=C_DEC26, fontweight="bold", ha="center", va="center", linespacing=1.22,
        arrowprops=dict(arrowstyle="->", color=C_DEC26, lw=0.8),
    )
    axins.annotate(
        "Tier A+ (Bit-Exact)\n$-847/1875 = -0.451733$\n($+11/75000\\,J$)",
        xy=(4, sub_y[4]), xytext=(2.25, -0.45120),
        fontsize=7.0, color=C_TIERA_PLUS, fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.20", fc="#fff5f5", ec=C_TIERA_PLUS, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TIERA_PLUS, lw=0.95, connectionstyle="arc3,rad=-0.10"),
    )
    axins.annotate(
        "Tier B (24-site $D_6$)\n$-9023/20000 = -0.451150$\n($+0.000730\\,J$)",
        xy=(5, sub_y[5]), xytext=(4.35, -0.45345),
        fontsize=7.0, color="#b45309", fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.20", fc="#fffbeb", ec=C_TIERB, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TIERB, lw=0.95, connectionstyle="arc3,rad=0.14"),
    )

    axins.set_xlim(-0.35, 5.45)
    axins.set_ylim(-0.4555, -0.4505)
    axins.set_xticks(sub_x)
    axins.set_xticklabels(["M–B\n2005", "Marchesi", "Avon", "Bright\nBurrow", "Tier A+\n19+12", "Tier B\n24 $D_6$"], fontsize=6.7)
    axins.tick_params(axis="y", labelsize=7.2)
    axins.set_title("Zoom: 2005–Dec 2026 Cluster-Bound Region [$\\mathbf{-0.4555, -0.4505}$]", fontsize=7.8, fontweight="bold", color=C_NAVY, pad=4)
    for sp in axins.spines.values():
        sp.set_edgecolor(C_NAVY)
        sp.set_linewidth(1.0)

    # Connector lines from zoom rectangle to inset
    con1 = ConnectionPatch(xyA=(2.70, -0.4555), coordsA=ax.transData,
                           xyB=(0.0, 1.0), coordsB=axins.transAxes,
                           color=C_NAVY, lw=0.8, ls="--", alpha=0.65)
    con2 = ConnectionPatch(xyA=(8.35, -0.4555), coordsA=ax.transData,
                           xyB=(1.0, 1.0), coordsB=axins.transAxes,
                           color=C_NAVY, lw=0.8, ls="--", alpha=0.65)
    fig.add_artist(con1)
    fig.add_artist(con2)

    save_all(fig, "fig1_kagome_timeline")
    plt.close(fig)


# =============================================================================
# FIGURE 2: (a) Square J1-J2 Ladder + (b) 4 Exact Cluster Lattice Drawings
# =============================================================================
def _draw_cluster_kagome(ax: plt.Axes, sites, title: str, subtitle: str, highlight_sites=None,
                         sym_lines: str = "D6") -> None:
    pos = [kagome_pos(s) for s in sites]
    xs = np.array([p[0] for p in pos])
    ys = np.array([p[1] for p in pos])
    cx, cy = xs.mean(), ys.mean()
    xs -= cx
    ys -= cy

    # Draw NN bonds
    n = len(sites)
    hset = set(highlight_sites) if highlight_sites is not None else set()
    for i in range(n):
        for j in range(i + 1, n):
            if kagome_dist2_4x(sites[i], sites[j]) == 4:
                both_hi = (sites[i] in hset and sites[j] in hset)
                col = C_TIERA if both_hi else "#475569"
                lw = 1.65 if both_hi else 1.15
                ax.plot([xs[i], xs[j]], [ys[i], ys[j]], color=col, lw=lw, zorder=2)

    # Subtle symmetry axes
    r_max = max(np.hypot(xs, ys)) * 1.12
    if sym_lines == "D2":
        ax.plot([-r_max, r_max], [0, 0], color="#cbd5e1", ls="--", lw=0.75, zorder=1)
        ax.plot([0, 0], [-r_max * 0.82, r_max * 0.82], color="#cbd5e1", ls="--", lw=0.75, zorder=1)
    elif sym_lines == "D6":
        for deg in (0, 60, 120):
            rad = math.radians(deg)
            ax.plot([-r_max * math.cos(rad), r_max * math.cos(rad)],
                    [-r_max * math.sin(rad), r_max * math.sin(rad)],
                    color="#cbd5e1", ls="--", lw=0.7, zorder=1)

    # Draw sites
    for i, s in enumerate(sites):
        in_hi = s in hset
        fc = C_TIERA if in_hi else (C_TIERA_PLUS if highlight_sites is not None else C_NAVY)
        sz = 38 if in_hi else 34
        ax.scatter(xs[i], ys[i], s=sz, facecolor=fc, edgecolor="white", linewidth=0.75, zorder=4)

    ax.set_aspect("equal")
    pad = 0.65
    ax.set_xlim(xs.min() - pad, xs.max() + pad)
    ax.set_ylim(ys.min() - pad, ys.max() + pad)
    ax.axis("off")
    ax.set_title(title, fontsize=8.4, fontweight="bold", color="#0f172a", pad=3)
    ax.text(0.5, -0.06, subtitle, transform=ax.transAxes, ha="center", va="top",
            fontsize=7.1, color="#475569")


def _draw_cluster_square(ax: plt.Axes, sites, title: str, subtitle: str, accent: str) -> None:
    pos = [square_pos(s) for s in sites]
    xs = np.array([p[0] for p in pos])
    ys = np.array([p[1] for p in pos])
    cx, cy = xs.mean(), ys.mean()
    xs -= cx
    ys -= cy

    n = len(sites)
    # J2 diagonal bonds (dist2 == 2) subtle dashed
    for i in range(n):
        for j in range(i + 1, n):
            d2 = square_dist2(sites[i], sites[j])
            if d2 == 2:
                ax.plot([xs[i], xs[j]], [ys[i], ys[j]], color="#94a3b8", lw=0.65, ls=":", zorder=1)
            elif d2 == 1:
                ax.plot([xs[i], xs[j]], [ys[i], ys[j]], color="#334155", lw=1.35, zorder=2)

    ax.scatter(xs, ys, s=38, facecolor=accent, edgecolor="white", linewidth=0.8, zorder=4)

    ax.set_aspect("equal")
    pad = 0.65
    ax.set_xlim(xs.min() - pad, xs.max() + pad)
    ax.set_ylim(ys.min() - pad, ys.max() + pad)
    ax.axis("off")
    ax.set_title(title, fontsize=8.4, fontweight="bold", color="#0f172a", pad=3)
    ax.text(0.5, -0.06, subtitle, transform=ax.transAxes, ha="center", va="top",
            fontsize=7.1, color="#475569")


def make_fig2() -> None:
    fig = plt.figure(figsize=(11.4, 5.2))
    gs_outer = GridSpec(1, 2, figure=fig, width_ratios=[1.12, 1.0], wspace=0.18)

    # ---- Panel (a): Broken-axis Square J1-J2 Ladder ----
    gs_left = gs_outer[0].subgridspec(2, 1, height_ratios=[4.2, 1.0], hspace=0.08)
    ax_top = fig.add_subplot(gs_left[0])
    ax_bot = fig.add_subplot(gs_left[1], sharex=ax_top)

    sq_entries = [
        ("Anderson\n$2\\times 2$", -0.750000, C_LIT, "o", "lit"),
        ("$3\\times 3$\n1-param", -0.548588, C_LIT, "o", "lit"),
        ("Ours: Tier A\nLean 4 ($3\\times 4$)", -1069 / 2000, C_TIERA, "s", "ours"),
        ("Ours: Tier A+\nBit-Exact 18", -1277 / 2500, C_TIERA_PLUS, "*", "ours_star"),
        ("Ours: Tier B\n21-site $D_4$", -5087 / 10000, C_TIERB, "P", "ours_b"),
    ]
    xs = np.arange(len(sq_entries))
    ys = np.array([e[1] for e in sq_entries])

    # Top axis: [-0.556, -0.491]
    ax_top.yaxis.grid(True, linestyle=":", color=C_GRID, linewidth=0.8, zorder=0)
    ax_bot.yaxis.grid(True, linestyle=":", color=C_GRID, linewidth=0.8, zorder=0)

    # DMRG/NQS thermodynamic estimate band around -0.4968
    ax_top.axhspan(-0.4968 - 0.0005, -0.4968 + 0.0005, color=C_DMRG, alpha=0.22, zorder=1)
    ax_top.axhline(-0.4968, color=C_DMRG, ls="--", lw=1.15, zorder=2)
    ax_top.text(0.05, -0.4955, r"DMRG / NQS ($N\to\infty$): $-0.4968\,J_1$",
                fontsize=8.0, color="#15803d", fontweight="bold", va="bottom")

    # Finite 10x10 QMBCertify reference line (-0.5108)
    ax_top.axhline(-0.5108, color=C_QMB, ls="-.", lw=1.05, alpha=0.85, zorder=2)
    ax_top.plot(3.0, -0.5108, marker="D", ms=6.8, mfc="none", mec=C_QMB, mew=1.35, zorder=4)
    ax_top.text(0.05, -0.5094, r"QMBCertify (finite $10\times 10$ PBC, float): $-0.5108\,J_1$",
                fontsize=7.6, color=C_QMB, fontweight="normal", va="bottom")

    # 4x4 PBC theoretical ceiling (-0.528620)
    ax_top.axhline(-0.528620, color="#94a3b8", ls=":", lw=1.0, zorder=2)
    ax_top.text(0.05, -0.5276, r"$4\times 4$ PBC ceiling: $-0.52862\,J_1$",
                fontsize=7.3, color="#64748b", style="italic", va="bottom")

    # Connect progression on top axis (indices 1..4) and stub from 0->1
    ax_top.plot(xs[1:], ys[1:], color="#94a3b8", lw=1.3, zorder=2)
    ax_top.plot([0, 1], [-0.562, ys[1]], color="#cbd5e1", lw=1.0, ls="--", zorder=2)
    ax_bot.plot([0, 1], [ys[0], -0.720], color="#cbd5e1", lw=1.0, ls="--", zorder=2)

    for i, (lbl, val, col, mk, kind) in enumerate(sq_entries):
        ms = 12.5 if mk == "*" else (8.8 if kind.startswith("ours") else 7.2)
        ec = "#1a252f" if kind.startswith("ours") else "white"
        target_ax = ax_bot if i == 0 else ax_top
        target_ax.plot(i, val, marker=mk, ms=ms, color=col, mec=ec, mew=0.85, zorder=5)

    # Annotations on Panel (a)
    ax_bot.text(0.18, -0.7500, "$-3/4 = -0.7500$", fontsize=8.0, color=C_LIT, va="center", fontweight="normal")
    ax_top.annotate("$-0.548588$", xy=(1, ys[1]), xytext=(1.15, -0.5515),
                    fontsize=7.9, color=C_LIT, va="top")
    ax_top.annotate("$-1069/2000$\n($-0.534500$)", xy=(2, ys[2]), xytext=(2.05, -0.5435),
                    fontsize=7.8, color=C_TIERA, fontweight="bold", ha="center",
                    arrowprops=dict(arrowstyle="->", color=C_TIERA, lw=0.8))
    ax_top.annotate(
        "Tier A+ (Bit-Exact)\n$-1277/2500$\n($-0.510800$)",
        xy=(3, ys[3]), xytext=(2.95, -0.5228),
        fontsize=7.5, color=C_TIERA_PLUS, fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.2", fc="#fff5f5", ec=C_TIERA_PLUS, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TIERA_PLUS, lw=0.9),
    )
    ax_top.annotate(
        "Tier B (21 $D_4$)\n$-5087/10000$\n($-0.508700$)\n$+0.0021\\,J_1$",
        xy=(4, ys[4]), xytext=(3.95, -0.5380),
        fontsize=7.4, color="#b45309", fontweight="bold", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.2", fc="#fffbeb", ec=C_TIERB, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=C_TIERB, lw=0.9),
    )

    ax_top.set_ylim(-0.5575, -0.4910)
    ax_bot.set_ylim(-0.764, -0.736)
    ax_bot.set_yticks([-0.750])
    ax_top.set_xlim(-0.45, 4.55)
    ax_bot.set_xticks(xs)
    ax_bot.set_xticklabels([e[0] for e in sq_entries], fontsize=7.8)
    plt.setp(ax_top.get_xticklabels(), visible=False)
    ax_top.tick_params(axis="x", length=0)

    ax_top.spines["bottom"].set_visible(False)
    ax_top.spines["top"].set_visible(False)
    ax_top.spines["right"].set_visible(False)
    ax_bot.spines["top"].set_visible(False)
    ax_bot.spines["right"].set_visible(False)

    # Diagonal break marks
    d_brk = 0.014
    kw = dict(transform=ax_top.transAxes, color="#334155", clip_on=False, lw=1.0)
    ax_top.plot((-d_brk, +d_brk), (-d_brk, +d_brk), **kw)
    kw.update(transform=ax_bot.transAxes)
    ax_bot.plot((-d_brk, +d_brk), (1 - 4.0 * d_brk, 1 + 4.0 * d_brk), **kw)

    ax_top.set_ylabel(r"Lower Bound $e_{\mathrm{LB}} / J_1$ ($N\to\infty$)", fontsize=9.6, fontweight="bold")
    ax_top.set_title(r"(a) Square $J_1$–$J_2$ ($J_2/J_1 = 0.5$) Bound Ladder",
                     fontsize=10.2, fontweight="bold", color="#0f172a", pad=7)

    # ---- Panel (b): 2x2 Exact Cluster Geometry Sub-Grid ----
    gs_right = gs_outer[1].subgridspec(2, 2, wspace=0.14, hspace=0.30)

    cl_k19 = make_kagome_doublestar19()
    cl_k12 = make_kagome_star12()
    cl_k24 = make_kagome_star24_d6()
    cl_s18 = make_square_diamond18()
    cl_s21 = make_square_octagon21()

    ax_c1 = fig.add_subplot(gs_right[0, 0])
    _draw_cluster_kagome(
        ax_c1, cl_k19.sites,
        "Kagome 19 ($D_2$) + 12 ($D_6$)",
        r"Tier A+: $-847/1875\,J$ (teal: 12-site Star)",
        highlight_sites=cl_k12.sites, sym_lines="D2",
    )

    ax_c2 = fig.add_subplot(gs_right[0, 1])
    _draw_cluster_kagome(
        ax_c2, cl_k24.sites,
        "Kagome 24-site Ext. Star ($D_6$)",
        r"Tier B: $-9023/20000\,J$ (12 core + 12 outer)",
        highlight_sites=cl_k12.sites, sym_lines="D6",
    )

    ax_c3 = fig.add_subplot(gs_right[1, 0])
    _draw_cluster_square(
        ax_c3, cl_s18.sites,
        "Square 18-site Diamond ($D_2$)",
        r"Tier A+: $-1277/2500\,J_1$ (solid $J_1$, dotted $J_2$)",
        accent=C_TIERA_PLUS,
    )

    ax_c4 = fig.add_subplot(gs_right[1, 1])
    _draw_cluster_square(
        ax_c4, cl_s21.sites,
        "Square 21-site Octagon ($D_4$)",
        r"Tier B: $-5087/10000\,J_1$ ($5\times 5$ minus 4 corners)",
        accent=C_TIERB,
    )

    # Panel (b) super-header
    fig.text(0.735, 0.945, "(b) Certified Finite Cluster Geometries",
             ha="center", va="bottom", fontsize=10.2, fontweight="bold", color="#0f172a")

    save_all(fig, "fig2_square_j1j2_and_clusters")
    plt.close(fig)


# =============================================================================
# FIGURE 3: 3-Tier Verification Architecture & Transparent TCB Schematic
# =============================================================================
def _box(ax, x, y, w, h, title, body, fc, ec, title_fc=None, title_color="white",
         title_fs=8.5, body_fs=7.2, hdr_h=0.056):
    patch = FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.014",
        facecolor=fc, edgecolor=ec, linewidth=1.25, zorder=3,
    )
    ax.add_patch(patch)
    if title_fc is not None:
        hdr = FancyBboxPatch(
            (x, y + h - hdr_h), w, hdr_h,
            boxstyle="round,pad=0.006,rounding_size=0.014",
            facecolor=title_fc, edgecolor=ec, linewidth=1.0, zorder=4,
        )
        ax.add_patch(hdr)
        ax.text(x + w / 2, y + h - hdr_h / 2, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=title_color, zorder=5)
        ax.text(x + w / 2, y + (h - hdr_h) / 2 - 0.003, body, ha="center", va="center",
                fontsize=body_fs, color="#1e293b", linespacing=1.34, zorder=5)
    else:
        ax.text(x + w / 2, y + h * 0.68, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=ec, zorder=5)
        ax.text(x + w / 2, y + h * 0.30, body, ha="center", va="center",
                fontsize=body_fs, color="#1e293b", linespacing=1.3, zorder=5)


def _arrow(ax, x0, y0, x1, y1, color="#334155"):
    arr = FancyArrowPatch(
        (x0, y0), (x1, y1),
        arrowstyle="-|>,head_length=5.8,head_width=3.5",
        color=color, linewidth=1.35, zorder=6,
    )
    ax.add_patch(arr)


def make_fig3() -> None:
    fig, ax = plt.subplots(figsize=(11.6, 6.0))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Top title banner
    ax.text(
        0.5, 0.985,
        "Three-Tier Machine-Verified & Bit-Exact Certification Pipeline (Release v1.0.1)",
        ha="center", va="top", fontsize=11.2, fontweight="bold", color="#0f172a",
    )

    # ---- Row 1 (Top): Stage 1 & Stage 2 ----
    _box(
        ax, 0.018, 0.685, 0.448, 0.245,
        "Stage 1: Exact $\\mathbb{Q}$ Zero-Sum Tiling & Lean 4 Kernel Proof",
        "• Construct $H_\\alpha(\\hat{x})$ with 2-, 4-, and 6-body $SU(2)$-invariant counterterms\n"
        "• Exact $\\mathbb{Q}$-RREF projection $\\hat{x} = x_0 + N\\hat{z} \\Rightarrow C\\hat{x} = b$ (0 defect)\n"
        "• Verified in Lean 4.36.0 (by decide; 0 sorry, 0 custom axiom, 0 native_decide)\n"
        "• TilingZeroSum & SpinAlgebra: $e_0 \\geq \\frac{1}{m_{\\mathrm{uc}}}\\sum_\\alpha w_\\alpha \\mu_\\alpha$",
        fc="#f0f9ff", ec=C_NAVY, title_fc=C_NAVY, title_fs=8.5, body_fs=7.3, hdr_h=0.052,
    )

    _arrow(ax, 0.476, 0.805, 0.524, 0.805, color=C_NAVY)

    _box(
        ax, 0.534, 0.685, 0.448, 0.245,
        "Stage 2: Zero-Float $S^z \\times D_m$ Diagonal-Gram Reduction",
        "• $SU(2)$ invariance $\\Rightarrow \\lambda_{\\min}(H|_{2^n}) = \\lambda_{\\min}(H|_{S^z = M_0})$ (complete)\n"
        "• Abelian $D_2$ characters on $S^z = M_0$: $G_{ab} = |O_a|\\delta_{ab}$ with $|O_a|\\in\\{1,2,4\\}$\n"
        "• Strictly diagonal $G \\succeq I$ eliminates Rumer Gram ill-conditioning\n"
        "• Exact uniform integer clearing $Q_0 \\Rightarrow A_{\\mathrm{int}} = A_{\\mathrm{int}}^\\top \\in \\mathbb{Z}^{d\\times d}$ (0 floats)",
        fc="#f0fdf4", ec="#0f766e", title_fc="#0f766e", title_fs=8.5, body_fs=7.3, hdr_h=0.052,
    )

    # Branch bus down to 3 Tiers
    ax.plot([0.758, 0.758], [0.676, 0.642], color="#475569", lw=1.25, zorder=5)
    ax.plot([0.168, 0.832], [0.642, 0.642], color="#475569", lw=1.25, zorder=5)
    for x_dst, col in [(0.168, C_TIERA), (0.500, C_TIERA_PLUS), (0.832, C_TIERB)]:
        _arrow(ax, x_dst, 0.642, x_dst, 0.602, color=col)

    # ---- Row 2 (Middle): The Three Certification Tiers ----
    _box(
        ax, 0.018, 0.265, 0.300, 0.325,
        "Tier A: Pure Lean 4 Kernel",
        "• 12-site clusters (36 / 25 Rumer blocks)\n"
        "• Every block PSD checked by decide\n"
        "  via posSemidef_of_checkIntCholeskyRows\n"
        "• Strict $\\delta = 0$ (min margin = 524,400)\n"
        "• Kagome 12 $D_6$: $\\mathbf{-929/2000\\,J}$\n"
        "• Square $3\\times 4$ $D_2$: $\\mathbf{-1069/2000\\,J_1}$\n"
        "• TCB: Lean 4 kernel + Py lattice bridge",
        fc="#f0fdfa", ec=C_TIERA, title_fc=C_TIERA, title_fs=8.4, body_fs=7.15, hdr_h=0.050,
    )

    _box(
        ax, 0.350, 0.265, 0.300, 0.325,
        "Tier A+: Bit-Exact int128 Cholesky",
        "• $S\\,A_{\\mathrm{int}} - L_{\\mathrm{int}}L_{\\mathrm{int}}^\\top = E$ (0 float ops)\n"
        "• Strict $\\delta = 0$, 35–47 bits headroom\n"
        "• Kagome 19+12 ($d\\leq 23{,}224$ + 36 blks):\n"
        "  $\\mathbf{-847/1875 = -0.451733\\,J}$ ($+11/75000$ vs. BB)\n"
        "• Square 18 $D_2$ ($d\\leq 12{,}300$, 4 blks):\n"
        "  $\\mathbf{-1277/2500 = -0.510800\\,J_1}$\n"
        "• TCB: Lean ($Cx=b$) + int128 + Py int",
        fc="#fef2f2", ec=C_TIERA_PLUS, title_fc=C_TIERA_PLUS, title_fs=8.4, body_fs=7.15, hdr_h=0.050,
    )

    _box(
        ax, 0.682, 0.265, 0.300, 0.325,
        "Tier B: All-Irrep Full-$S^z$ Lanczos",
        "• 0-axiom Lean 4 $Cx=b$ + tiling theorem\n"
        "• Full-$S^z$ Thick-Restart Lanczos across\n"
        "  ALL point-group irreps + 3 seeds\n"
        "• Kagome 24 $D_6$ (dim = 2,704,156):\n"
        "  $\\mathbf{-9023/20000\\,J}$ (res$_0 \\leq 7.73\\times 10^{-15}$)\n"
        "• Square 21 $D_4$ (dim = 352,716):\n"
        "  $\\mathbf{-5087/10000\\,J_1}$ (res$_0 \\leq 2.96\\times 10^{-15}$)\n"
        "• TCB: Lean ($Cx=b$) + Krylov ($>10^9\\times$ buffer)",
        fc="#fffbeb", ec=C_TIERB, title_fc="#b45309", title_fs=8.4, body_fs=7.15, hdr_h=0.050,
    )

    # Arrows down to Row 3 (Independent Adversarial Audit & Reproducibility Gate)
    for x_src in (0.168, 0.500, 0.832):
        _arrow(ax, x_src, 0.256, x_src, 0.205, color="#334155")

    # ---- Row 3 (Bottom): Independent CPU Audit & Sign-Off ----
    _box(
        ax, 0.018, 0.018, 0.964, 0.175,
        "Stage 3: Independent CPU-Only Adversarial Audit & Sign-Off (Release v1.0.1, Audit 137b9dc: UNCONDITIONAL GO)",
        "• Fresh isolated lake build MaxwellLean (18,551 jobs, 0 errors) & #print axioms on 39 top-level theorems (100 total; 0 sorryAx / 0 ofReduceBool)\n"
        "• Independent exact-Fraction periodic-torus tiling verification ($L = 6, 8, 12$: 0 counterterm defect) & full $2^{12}$ exact diagonalization of 12-site partner\n"
        "• CPU re-assembly of all 8 Tier A+ A_int blocks + SHA-256 bit-exact match of all 8 L_int.npy (21 GB) + 563,992 pure-Python Fraction entries + exact int row checks",
        fc="#f8fafc", ec="#334155", title_fc="#1e293b", title_fs=8.2, body_fs=7.05, hdr_h=0.048,
    )

    save_all(fig, "fig3_verification_pipeline")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("All 3 publication figures generated successfully.")
