#!/usr/bin/env python3
"""data/*.csv -> figs/fig*.png  (python3 scripts/make_figures.py)"""
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FIGS = os.path.join(ROOT, "data"), os.path.join(ROOT, "figs")

# Nature Publishing Group palette (ggsci "npg")
NAVY, RED, GREEN, CYAN, SALMON, LAV, TAUPE = "#3C5488", "#E64B35", "#00A087", "#4DBBD5", "#F39B7F", "#8491B4", "#B09C85"
INK, MUTED, GRID = "#222222", "#666666", "#E5E5E5"
COND = {"VLA-only": NAVY, "VLA+formula": RED}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#999999", "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlesize": 10,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 200,
    "savefig.bbox": "tight", "figure.facecolor": "white", "axes.facecolor": "white",
})


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def wilson(k, n, z=1.959964):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def clean(ax, grid="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)


def fig1():
    R = rows("results_by_condition.csv")
    P = {r["outcome"]: int(r["pairs"]) for r in rows("paired_outcome.csv")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.2), gridspec_kw={"width_ratios": [1, 1.6], "wspace": 0.25})
    for x, r in enumerate(R):
        k, n = int(r["success"]), int(r["trials"])
        lo, hi = wilson(k, n)
        a.bar(x, k / n * 100, width=0.55, color=COND[r["condition"]], edgecolor="white", linewidth=1)
        a.errorbar(x, k / n * 100, yerr=[[k / n * 100 - lo * 100], [hi * 100 - k / n * 100]], color=INK, capsize=4, linewidth=1)
        a.text(x, hi * 100 + 3, f"{k}/{n}\n{k / n:.0%}", ha="center", va="bottom", color=INK, fontsize=9)
    a.set_xticks(range(len(R)), [r["condition"] for r in R])
    a.set_ylim(0, 80)
    a.set_ylabel("Success rate (%)")
    a.set_title("a  Task success")
    clean(a)
    order = [("both_success", "both succeed", GREEN), ("vla_only_success", "only VLA-only", NAVY),
             ("formula_only_success", "only VLA+formula", RED), ("both_fail", "both fail", TAUPE)]
    left = 0
    for key, lab, col in order:
        v = P[key]
        b.barh(0, v, left=left, color=col, edgecolor="white", linewidth=1.2, height=0.5, label=f"{lab} ({v})")
        b.text(left + v / 2, 0, str(v), ha="center", va="center", color="white", fontsize=10, fontweight="bold")
        left += v
    b.set_xlim(0, 50)
    b.set_ylim(-0.6, 0.6)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, fontsize=8, handlelength=1.2)
    b.text(50, 0.42, "exact McNemar p = 0.052\nFisher (unpaired) p = 0.033", ha="right", va="bottom", fontsize=8, color=MUTED)
    b.set_yticks([])
    b.set_xlabel("Pairs (same layout, same red well)")
    b.set_title("b  Paired outcome (50 pairs)")
    clean(b, grid="x")
    b.spines["left"].set_visible(False)
    fig.savefig(os.path.join(FIGS, "fig1_success.png"))
    plt.close(fig)


def fig2():
    R = rows("results_by_layout.csv")
    x = np.arange(len(R))
    fig, ax = plt.subplots(figsize=(8.2, 2.9))
    w = 0.38
    for off, key, lab in ((-w / 2, "vla_success", "VLA-only"), (w / 2, "formula_success", "VLA+formula")):
        v = [int(r[key]) for r in R]
        ax.bar(x + off, v, width=w, color=COND[lab], label=lab, edgecolor="white", linewidth=0.8)
        for xi, vi in zip(x + off, v):
            ax.text(xi, vi + 0.08, str(vi), ha="center", va="bottom", fontsize=7.5, color=INK)
    ax.set_xticks(x, [f"{r['layout']}{'*' if r['note'] else ''}\n{r['red_well']} · {r['order_left_to_right']}" for r in R], fontsize=8)
    ax.set_ylim(0, 5.6)
    ax.set_yticks(range(6))
    ax.set_ylabel("Successes (of 5)")
    ax.set_title("Success by layout (run order; label = red well · left-to-right order)")
    ax.legend(loc="upper left", ncol=2, fontsize=8)
    ax.text(1.0, -0.30, "* T11 and T12 replace T05 and T06 (plate occluded in the third-person view)", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.5, color=MUTED)
    clean(ax)
    fig.savefig(os.path.join(FIGS, "fig2_layouts.png"))
    plt.close(fig)


def fig3():
    R = rows("results_by_condition.csv")
    cats = [("water_in_red_well", "red well", GREEN), ("neighbor_well", "neighbor well", CYAN),
            ("wall_or_plate", "well wall / plate top", SALMON), ("off_plate", "off plate", LAV), ("no_drop", "no drop", TAUPE)]
    fig, ax = plt.subplots(figsize=(8.2, 2.1))
    for y, r in enumerate(R):
        left = 0
        for key, lab, col in cats:
            v = int(r[key])
            if v:
                ax.barh(y, v, left=left, color=col, edgecolor="white", linewidth=1.2, height=0.55, label=lab if y == 0 else None)
                if v >= 2:
                    ax.text(left + v / 2, y, str(v), ha="center", va="center", color="white", fontsize=9, fontweight="bold")
            left += v
    ax.set_yticks(range(len(R)), [r["condition"] for r in R])
    ax.invert_yaxis()
    ax.set_xlim(0, 50)
    ax.set_xlabel("Trials (n = 50 per condition)")
    ax.set_title("Where the water landed")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=5, fontsize=8, handlelength=1.2)
    clean(ax, grid="x")
    fig.savefig(os.path.join(FIGS, "fig3_drop_location.png"))
    plt.close(fig)


def fig4():
    S = rows("seam_samples.csv")
    A = rows("accel_samples.csv")
    gap = np.array([float(r["plan_gap_mm"]) for r in S])
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.0, 3.2), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.35})
    bins = np.arange(0, 62, 2)
    a.hist(np.clip(gap, 0, 60), bins=bins, color=NAVY, edgecolor="white", linewidth=0.6)
    med = np.median(gap)
    a.axvline(med, color=RED, linewidth=1.2)
    a.text(med + 1, a.get_ylim()[1] * 0.9, f"median {med:.1f} mm", color=RED, fontsize=8)
    a.set_xlabel("New vs previous chunk, same time step (mm; last bin = 60+)")
    a.set_ylabel("Chunk switches")
    a.set_title(f"a  Gap at chunk switches (n = {len(gap)})")
    clean(a)
    within = np.array([float(r["second_diff_mm"]) for r in A if r["where"] == "within"])
    seam = np.array([float(r["second_diff_mm"]) for r in A if r["where"] == "seam"])
    bp = b.boxplot([within, seam], widths=0.5, showfliers=False, patch_artist=True, medianprops={"color": INK, "linewidth": 1.2})
    for p, c in zip(bp["boxes"], (LAV, RED)):
        p.set_facecolor(c)
        p.set_edgecolor(INK)
        p.set_linewidth(0.6)
    b.set_xticks([1, 2], ["inside a chunk", "at a switch"])
    b.set_ylabel("|2nd difference| per 0.1 s (mm)")
    b.set_title(f"b  Command accel. (median {np.median(seam) / np.median(within):.1f}x)")
    clean(b)
    fig.savefig(os.path.join(FIGS, "fig4_chunk_switch.png"))
    plt.close(fig)


def plate_poly(x, y, deg, hx=63.9, hy=42.7):
    t = math.radians(deg)
    c, s = math.cos(t), math.sin(t)
    pts = [(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)]
    return [(x + c * u - s * v, y + s * u + c * v) for u, v in pts]


def fig5():
    L = rows("layouts_plan.csv")
    fig, axs = plt.subplots(2, 5, figsize=(10.5, 3.3), sharex=True, sharey=True, gridspec_kw={"hspace": 0.45, "wspace": 0.12})
    for ax, r in zip(axs.flat, L):
        used = r["used"] == "yes"
        a = 1.0 if used else 0.45
        ax.add_patch(Polygon(plate_poly(float(r["plate_x"]), float(r["plate_y"]), float(r["plate_deg"])), closed=True,
                             facecolor="#DDE6F0", edgecolor=NAVY, linewidth=0.9, alpha=a, hatch=None if used else "///"))
        ax.add_patch(Circle((float(r["beaker_x"]), float(r["beaker_y"])), 45.3, facecolor="#FCE3B0", edgecolor="#C9A227", linewidth=0.8, alpha=a))
        ax.add_patch(Circle((float(r["stand_x"]), float(r["stand_y"])), 22, facecolor="#D9D9D9", edgecolor=INK, linewidth=0.8, alpha=a))
        ax.text(float(r["plate_x"]), float(r["plate_y"]), r["red_well"], ha="center", va="center", fontsize=8, color=RED, fontweight="bold", alpha=a)
        ax.set_title(r["layout"] + ("" if used else "  (replaced)"), fontsize=9, loc="left", color=INK if used else MUTED)
        ax.set_xlim(-260, 330)
        ax.set_ylim(410, 700)
        ax.set_aspect("equal")
        ax.tick_params(labelsize=7)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    for ax in axs[1]:
        ax.set_xlabel("x (mm)", fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel("y (mm)", fontsize=8)
    fig.suptitle("Evaluation layouts, top view (robot base frame; +y away from robot, third-person camera on the +y side)",
                 x=0.01, ha="left", fontsize=9.5, fontweight="bold")
    h = [Polygon([(0, 0)], facecolor="#DDE6F0", edgecolor=NAVY, label="24-well plate (red well label)"),
         Circle((0, 0), 1, facecolor="#D9D9D9", edgecolor=INK, label="stand (grasp point)"),
         Circle((0, 0), 1, facecolor="#FCE3B0", edgecolor="#C9A227", label="beaker")]
    fig.legend(handles=h, loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.10))
    fig.savefig(os.path.join(FIGS, "fig5_layouts_map.png"))
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIGS, exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5):
        f()
    print("figs:", sorted(os.listdir(FIGS)))
