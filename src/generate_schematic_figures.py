"""
Generate ALL 6 publication-grade vector figures (Figs 1-6) directly inside
CAND2_COSE完整投稿稿件_R1/figures/ using one unified color palette, IEC KiB/MiB
units, and verified JSON data from:
  - CAND2_COSE四素数原型与评测_R1/data/bench_omega1024.json (read-only)
  - CAND2_COSE四素数原型与评测_R1/data/bench_omega2048.json (read-only)
  - CAND2_COSE完整投稿稿件_R1/data/bench_planb_supp.json
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle, Arc

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
BENCH_DATA = ROOT / "data"
if not (BENCH_DATA / "bench_omega1024.json").exists():
    BENCH_DATA = ROOT.parent / "CAND2_COSE四素数原型与评测_R1" / "data"
SUPP_DATA  = ROOT / "data" / "bench_planb_supp.json"
REV3_DATA  = ROOT / "data" / "bench_rev3_trials.json"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "dejavusans",
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Unified cohesive palette across all 6 manuscript figures
NAVY   = "#2C3E50"   # Charcoal-slate text/frame
BLUE   = "#1F618D"   # B1-P primary cerulean blue
TEAL   = "#117A65"   # Variant-R / statistical transitions pine-teal
RED    = "#C0392B"   # LWW baseline / attack warning crimson
AMBER  = "#D68910"   # Real user PKs / 3070-bit highlight amber
SLATE  = "#5D6D7E"   # Neutral slate
SKY    = "#2E86C1"   # Secondary sky blue
BG_BLU = "#EBF5FB"
BG_RED = "#FDEDEC"
BG_AMB = "#E8F6F3"
BG_GRY = "#F8F9F9"


def rbox(ax, x, y, w, h, fc="#FFFFFF", ec=NAVY, lw=1.2, r=0.14, ls="-", zorder=2):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.02,rounding_size={r}",
                       facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder)
    ax.add_patch(p)
    return p


def arrow(ax, p1, p2, color=NAVY, lw=1.35, ls="-", rad=0.0, ms=10, zorder=5):
    a = FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=ms,
                        color=color, linewidth=lw, linestyle=ls,
                        connectionstyle=f"arc3,rad={rad}", zorder=zorder)
    ax.add_patch(a)
    return a


def step_badge(ax, x, y, num, fc=NAVY, zorder=7):
    c = Circle((x, y), 0.17, facecolor=fc, edgecolor="white", linewidth=0.9, zorder=zorder)
    ax.add_patch(c)
    ax.text(x, y - 0.01, str(num), ha="center", va="center", color="white",
            fontsize=7.2, fontweight="bold", zorder=zorder + 1)


def draw_server_icon(ax, cx, cy, color=BLUE, zorder=4):
    for dy in (0.14, 0.0, -0.14):
        ax.add_patch(Rectangle((cx - 0.22, cy + dy - 0.055), 0.44, 0.11,
                               facecolor="white", edgecolor=color, lw=1.0, zorder=zorder))
        ax.add_patch(Circle((cx + 0.14, cy + dy), 0.022, facecolor=color, edgecolor="none", zorder=zorder + 1))
        ax.plot([cx - 0.16, cx + 0.04], [cy + dy, cy + dy], color=color, lw=0.9, zorder=zorder + 1)


def draw_table_icon(ax, cx, cy, color=NAVY, zorder=4):
    ax.add_patch(Rectangle((cx - 0.24, cy - 0.17), 0.48, 0.34, facecolor="white", edgecolor=color, lw=1.0, zorder=zorder))
    ax.add_patch(Rectangle((cx - 0.24, cy + 0.07), 0.48, 0.10, facecolor=color, edgecolor=color, lw=0.8, zorder=zorder))
    for gx in (-0.08, 0.08):
        ax.plot([cx + gx, cx + gx], [cy - 0.17, cy + 0.07], color=color, lw=0.7, zorder=zorder + 1)
    ax.plot([cx - 0.24, cx + 0.24], [cy - 0.05, cy - 0.05], color=color, lw=0.7, zorder=zorder + 1)


def draw_user_icon(ax, cx, cy, color=BLUE, zorder=4):
    ax.add_patch(Circle((cx, cy + 0.11), 0.095, facecolor="white", edgecolor=color, lw=1.1, zorder=zorder))
    ax.add_patch(Arc((cx, cy - 0.18), 0.36, 0.34, theta1=0, theta2=180,
                     edgecolor=color, lw=1.2, zorder=zorder))


def draw_padlock(ax, cx, cy, locked=True, color=BLUE, scale=1.0, zorder=6):
    w, h = 0.28 * scale, 0.22 * scale
    ax.add_patch(FancyBboxPatch((cx - w/2, cy - h/2 - 0.04*scale), w, h,
                                boxstyle="round,pad=0.01,rounding_size=0.04",
                                facecolor=color, edgecolor="white", lw=0.8, zorder=zorder))
    if locked:
        ax.add_patch(Arc((cx, cy + h/2 - 0.04*scale), 0.18*scale, 0.22*scale,
                         theta1=0, theta2=180, edgecolor=color, lw=1.7*scale, zorder=zorder - 1))
    else:
        ax.add_patch(Arc((cx + 0.09*scale, cy + h/2 + 0.02*scale), 0.18*scale, 0.22*scale,
                         theta1=15, theta2=185, edgecolor=color, lw=1.7*scale, zorder=zorder - 1))
    ax.add_patch(Circle((cx, cy - 0.04*scale), 0.032*scale, facecolor="white", edgecolor="none", zorder=zorder + 1))


def make_fig1_architecture():
    fig, ax = plt.subplots(figsize=(11.6, 5.15))
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 5.15)
    ax.axis("off")

    rbox(ax, 0.12, 0.12, 6.45, 4.90, fc="#FFFFFF", ec="#D5D8DC", lw=0.95, r=0.10, zorder=0)
    ax.text(0.32, 4.78, "(a) Two-Authority B1-P System Workflow", fontsize=9.6,
            fontweight="bold", color=NAVY, va="center")

    rbox(ax, 6.78, 0.12, 4.70, 4.90, fc="#FFFFFF", ec="#D5D8DC", lw=0.95, r=0.10, zorder=0)
    ax.text(6.98, 4.78, "(b) Outer-Layer Key Compression Boundary", fontsize=9.6,
            fontweight="bold", color=NAVY, va="center")

    # 1. Top Setup / Shared Table
    rbox(ax, 1.00, 3.72, 4.70, 0.80, fc=BG_BLU, ec=NAVY, lw=1.35, r=0.12)
    draw_table_icon(ax, 1.44, 4.12, color=NAVY)
    ax.text(1.82, 4.26, "One-Time Setup  (4-Prime Group $\\Omega$)", fontsize=8.4,
            fontweight="bold", color=NAVY, va="center")
    ax.text(1.82, 3.94, "Compressed $\\mathrm{gpp}$: $(4n{+}2|\\mathcal{E}|)G$  vs. LWW $(2n^2{+}2n)G$",
            fontsize=7.6, color=SLATE, va="center")

    # 2. Authorities a and b
    rbox(ax, 0.35, 1.85, 2.05, 1.12, fc="white", ec=BLUE, lw=1.3, r=0.12)
    draw_server_icon(ax, 0.72, 2.42, color=BLUE)
    ax.text(1.06, 2.66, "Authority $a$", fontsize=8.5, fontweight="bold", color=BLUE, va="center")
    ax.text(1.06, 2.36, "Indep. Roster", fontsize=7.4, color=SLATE, va="center")
    ax.text(1.06, 2.08, "$\\mathrm{mpk}_a$ ($2G$)", fontsize=7.6, fontweight="bold", color=NAVY, va="center")

    rbox(ax, 4.30, 1.85, 2.05, 1.12, fc="white", ec=BLUE, lw=1.3, r=0.12)
    draw_server_icon(ax, 4.67, 2.42, color=BLUE)
    ax.text(5.01, 2.66, "Authority $b$", fontsize=8.5, fontweight="bold", color=BLUE, va="center")
    ax.text(5.01, 2.36, "Indep. Roster", fontsize=7.4, color=SLATE, va="center")
    ax.text(5.01, 2.08, "$\\mathrm{mpk}_b$ ($2G$)", fontsize=7.6, fontweight="bold", color=NAVY, va="center")

    ax.plot([2.52, 4.18], [2.78, 2.78], color="#CBD5E1", lw=1.0, ls=":", zorder=2)
    ax.text(3.35, 2.91, "No joint registry", fontsize=6.9, color="#64748B", ha="center", style="italic")

    # 3. Sender
    rbox(ax, 2.62, 1.65, 1.46, 0.92, fc=BG_GRY, ec=NAVY, lw=1.25, r=0.12)
    ax.text(3.35, 2.34, "Sender", fontsize=8.5, fontweight="bold", color=NAVY, ha="center", va="center")
    ax.text(3.35, 2.06, "$\\mathsf{Encrypt}(\\mu)$", fontsize=7.6, color=NAVY, ha="center", va="center")
    ax.text(3.35, 1.82, "$\\mathrm{CT}: 5G{+}G_T$", fontsize=7.4, color=SLATE, ha="center", va="center")

    # 4. User / Decryptor (updated to 3-Pairing full-batched Decrypt!)
    rbox(ax, 1.45, 0.34, 3.80, 0.88, fc=BG_BLU, ec=BLUE, lw=1.35, r=0.12)
    draw_user_icon(ax, 1.85, 0.78, color=BLUE)
    ax.text(2.22, 0.96, "User / Decryptor  ($x_{i,a} = x_{i,b}$)", fontsize=8.4,
            fontweight="bold", color=NAVY, va="center")
    ax.text(2.22, 0.62, "Local $r_{i,a}, r_{i,b} \\in \\mathbb{Z}_\\Omega$  $\\rightarrow$  3-Pairing $\\mathsf{Decrypt} \\to \\mu$",
            fontsize=7.5, color=SLATE, va="center")

    # Arrows
    arrow(ax, (2.35, 3.70), (1.35, 3.00), color=NAVY, lw=1.25)
    arrow(ax, (4.35, 3.70), (5.35, 3.00), color=NAVY, lw=1.25)
    step_badge(ax, 3.35, 3.50, 1, fc=NAVY)
    ax.text(1.52, 3.40, "$\\mathrm{gpp}$", fontsize=7.5, color=NAVY, fontweight="bold")
    ax.text(4.92, 3.40, "$\\mathrm{gpp}$", fontsize=7.5, color=NAVY, fontweight="bold")

    arrow(ax, (1.60, 1.24), (0.95, 1.82), color=SLATE, lw=1.25)
    arrow(ax, (5.10, 1.24), (5.75, 1.82), color=SLATE, lw=1.25)
    step_badge(ax, 0.75, 1.46, 2, fc=SLATE)
    ax.text(0.95, 1.42, "$\\mathrm{pk}_a$", fontsize=7.5, color=SLATE, fontweight="bold")
    ax.text(5.58, 1.42, "$\\mathrm{pk}_b$", fontsize=7.5, color=SLATE, fontweight="bold")

    arrow(ax, (1.70, 1.82), (2.25, 1.24), color=BLUE, lw=1.25)
    arrow(ax, (5.00, 1.82), (4.45, 1.24), color=BLUE, lw=1.25)
    step_badge(ax, 2.26, 1.56, 3, fc=BLUE)
    ax.text(1.42, 1.55, "$\\mathrm{hlp}_a$", fontsize=7.4, color=BLUE, fontweight="bold")
    ax.text(4.84, 1.55, "$\\mathrm{hlp}_b$", fontsize=7.4, color=BLUE, fontweight="bold")

    arrow(ax, (2.42, 2.15), (2.60, 2.15), color=NAVY, lw=1.25)
    arrow(ax, (4.28, 2.15), (4.10, 2.15), color=NAVY, lw=1.25)

    arrow(ax, (3.35, 1.63), (3.35, 1.24), color=NAVY, lw=1.45)
    step_badge(ax, 3.07, 1.44, 4, fc=NAVY)
    ax.text(3.48, 1.44, "$\\mathrm{CT}$", fontsize=7.6, color=NAVY, fontweight="bold", va="center")

    # ================= PANEL (b): COMPRESSION BOUNDARY =================
    rbox(ax, 6.96, 2.52, 4.34, 2.02, fc=BG_BLU, ec=BLUE, lw=1.3, r=0.12)
    ax.text(7.14, 4.34, "SAFE: Cross-Layer Reuse ($C_1$, Thm. 3)", fontsize=8.3,
            fontweight="bold", color=NAVY, va="center")

    gx0, gy0 = 7.72, 3.04
    cw, ch = 0.56, 0.32
    layer_lbls = ["Layer 2", "Layer 1", "Layer 0"]
    slot_lbls  = ["1", "2", "$i$", "4", "$N$"]
    for r_idx, l_lbl in enumerate(layer_lbls):
        yy = gy0 + r_idx * (ch + 0.05)
        ax.text(gx0 - 0.08, yy + ch/2, l_lbl, ha="right", va="center", fontsize=7.1, color=SLATE)
        for c_idx in range(5):
            xx = gx0 + c_idx * (cw + 0.04)
            if c_idx == 2:
                ax.add_patch(Rectangle((xx, yy), cw, ch, facecolor="#D6E4F0",
                                       edgecolor=BLUE, lw=1.2, zorder=3))
                draw_padlock(ax, xx + cw/2, yy + ch/2, locked=True, color=NAVY, scale=0.62, zorder=5)
            else:
                ax.add_patch(Rectangle((xx, yy), cw, ch, facecolor="white",
                                       edgecolor="#CBD5E1", lw=0.8, zorder=3))
                ax.text(xx + cw/2, yy + ch/2, f"$A_{{{c_idx+1 if c_idx<4 else 'N'}}}^{{r_i}}$",
                        ha="center", va="center", fontsize=6.7, color=SLATE, zorder=4)
    for c_idx, s_lbl in enumerate(slot_lbls):
        xx = gx0 + c_idx * (cw + 0.04) + cw/2
        ax.text(xx, gy0 - 0.14, s_lbl, ha="center", va="center", fontsize=7.2,
                fontweight="bold" if c_idx == 2 else "normal",
                color=NAVY if c_idx == 2 else SLATE)
    arrow(ax, (10.78, 3.96), (10.78, 3.16), color=BLUE, lw=1.3)
    ax.text(10.86, 3.56, "Same\n$r_i$", fontsize=7.2, fontweight="bold", color=NAVY, va="center")
    ax.text(9.13, 2.68, "Bundle size: $h w_x N \\to w_x N$   |   Diagonal $A_i^{r_i}$ stays omitted",
            fontsize=7.3, fontweight="bold", color=NAVY, ha="center", va="center")

    # Bottom Subpanel: BROKEN Cross-Slot Linear Compression (Prop. 3!)
    rbox(ax, 6.96, 0.30, 4.34, 2.02, fc=BG_RED, ec=RED, lw=1.3, r=0.12)
    ax.text(7.14, 2.12, "BROKEN: Public Affine Bundle (Prop. 3)", fontsize=8.3,
            fontweight="bold", color=RED, va="center")

    by = 0.94
    bx0 = 7.22
    bw_c, bh_c = 0.64, 0.44
    for idx_c, lbl in enumerate(["$E_{i,a}$", "$E_{i,b}$"]):
        xx = bx0 + idx_c * (bw_c + 0.08)
        ax.add_patch(Rectangle((xx, by), bw_c, bh_c, facecolor="white", edgecolor=RED, lw=1.15, zorder=3))
        ax.text(xx + bw_c/2, by + bh_c/2, lbl, ha="center", va="center",
                fontsize=7.8, fontweight="bold", color=RED, zorder=4)
    xm_box = bx0 + 2 * (bw_c + 0.08) + 0.14
    ax.add_patch(Rectangle((xm_box, by), 0.76, bh_c, facecolor="#FEE2E2",
                           edgecolor=RED, lw=1.4, ls="--", zorder=3))
    draw_padlock(ax, xm_box + 0.38, by + bh_c/2, locked=False, color=RED, scale=0.72, zorder=5)

    x_a = bx0 + bw_c/2
    x_b = bx0 + (bw_c + 0.08) + bw_c/2
    x_m = xm_box + 0.38
    arrow(ax, (x_a, by + bh_c + 0.02), (x_m - 0.10, by + bh_c + 0.03), color=RED, lw=1.25, rad=-0.28, ms=8)
    arrow(ax, (x_b, by + bh_c + 0.02), (x_m - 0.02, by + bh_c + 0.03), color=RED, lw=1.25, rad=-0.22, ms=8)
    ax.text((x_a + x_m)/2, by + bh_c + 0.38, "$E_{i,a}^{\\lambda_a} E_{i,b}^{\\lambda_b} = A_i^{r_i}$",
            fontsize=7.8, fontweight="bold", color=RED, ha="center", va="center")

    arrow(ax, (xm_box + 0.78, by + bh_c/2), (10.40, by + bh_c/2), color=RED, lw=1.4, ms=9)
    ax.text(9.97, by + bh_c/2 + 0.16, "3-Pair.", fontsize=7.0, color=RED, ha="center", fontweight="bold")
    rbox(ax, 10.44, by + 0.03, 0.64, bh_c - 0.06, fc=RED, ec=RED, lw=1.0, r=0.09)
    ax.text(10.76, by + bh_c/2, "$\\mu$", ha="center", va="center", fontsize=9.5,
            fontweight="bold", color="white", zorder=5)

    ax.text(9.13, 0.54, "Zero Corruptions  |  Public Affine Span  |  Adv $= 1$",
            fontsize=7.3, fontweight="bold", color=RED, ha="center", va="center")

    out = FIG_DIR / "fig_arch_two_authority"
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}.pdf")


def make_fig2_hybrid_chain():
    fig, ax = plt.subplots(figsize=(11.6, 3.25))
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 3.25)
    ax.axis("off")

    rbox(ax, 2.52, 0.26, 6.56, 2.74, fc="#F8F9F9", ec="#AEB6BF", lw=1.0, r=0.10, ls="--", zorder=0)
    ax.text(5.80, 2.83, "Per-Slot Hybrid Loop ($i = 1, \\ldots, n$): Progressively Mask $B_1, \\ldots, B_n$ in $G_2$",
            ha="center", va="center", fontsize=8.4, fontweight="bold", color=NAVY)

    y_node = 2.15
    nw, nh = 0.72, 0.46
    nodes = [
        (0.55, "$\\mathsf{Real}_\\nu$", "white",  NAVY),
        (1.75, "$\\mathcal{G}_0$",       BG_BLU,   BLUE),
        (3.05, "$\\mathcal{G}_{i-1}$",   "white",  NAVY),
        (4.15, "$\\mathcal{T}_i$",       BG_AMB,   TEAL),
        (5.25, "$\\mathcal{A}_i$",       BG_BLU,   BLUE),
        (6.35, "$\\mathcal{B}_i$",       "#D4E6F1", BLUE),
        (7.45, "$\\mathcal{T}'_i$",      BG_AMB,   TEAL),
        (8.55, "$\\mathcal{G}_i$",       "white",  NAVY),
        (9.85, "$\\mathcal{G}_n$",       BG_BLU,   BLUE),
        (11.05, "$\\mathsf{Rand}_\\nu$", "#EAEDED", NAVY),
    ]

    for cx, lbl, fc, ec in nodes:
        rbox(ax, cx - nw/2, y_node - nh/2, nw, nh, fc=fc, ec=ec, lw=1.2, r=0.10, zorder=3)
        ax.text(cx, y_node, lbl, ha="center", va="center", fontsize=8.8, fontweight="bold", color=ec, zorder=4)

    edges = [
        (0, 1, "S-a",          BLUE, "-"),
        (2, 3, "Ker.",         TEAL, "--"),
        (3, 4, "S-pf",         BLUE, "-"),
        (4, 5, "$\\beta$-Mix", TEAL, "--"),
        (5, 6, "S-pf",         BLUE, "-"),
        (6, 7, "Ker.",         TEAL, "--"),
        (8, 9, "S-e",          BLUE, "-"),
    ]
    for i1, i2, lbl, col, ls in edges:
        x1 = nodes[i1][0] + nw/2 + 0.03
        x2 = nodes[i2][0] - nw/2 - 0.03
        arrow(ax, (x1, y_node), (x2, y_node), color=col, lw=1.45, ls=ls, ms=9)
        ax.text((x1 + x2)/2, y_node + 0.34, lbl, ha="center", va="center",
                fontsize=7.6, fontweight="bold", color=col)

    ax.text(2.33, y_node, "$\\cdots$", ha="center", va="center", fontsize=12, color=SLATE)
    ax.text(9.27, y_node, "$\\cdots$", ha="center", va="center", fontsize=12, color=SLATE)

    row_labels = ["SF $A_i$ ($\\xi$)", "Mask $B$ ($J$)", "CT Type ($m$)"]
    state_grid = [
        ["$0$", "$0$", "$1$", "$1$", "$0$", "$0$"],
        ["$[i{-}1]$", "$[i{-}1]$", "$[i{-}1]$", "$[i]$", "$[i]$", "$[i]$"],
        ["$g$", "$t$", "$t$", "$t$", "$t$", "$g$"],
    ]
    state_colors = [
        ["#FFFFFF", "#FFFFFF", BG_BLU, BG_BLU, "#FFFFFF", "#FFFFFF"],
        ["#FFFFFF", "#FFFFFF", "#FFFFFF", "#D4E6F1", "#D4E6F1", "#D4E6F1"],
        ["#FFFFFF", BG_AMB, BG_AMB, BG_AMB, BG_AMB, "#FFFFFF"],
    ]
    row_ys = [1.32, 0.94, 0.56]
    cell_w, cell_h = 0.78, 0.30

    for r_i, (ry, rlbl) in enumerate(zip(row_ys, row_labels)):
        ax.text(2.40, ry, rlbl, ha="right", va="center", fontsize=7.6, fontweight="bold", color=NAVY)
        for c_i in range(6):
            cx = nodes[c_i + 2][0]
            fc = state_colors[r_i][c_i]
            ec = BLUE if fc in (BG_BLU, "#D4E6F1") else (TEAL if fc == BG_AMB else "#D5D8DC")
            rbox(ax, cx - cell_w/2, ry - cell_h/2, cell_w, cell_h, fc=fc, ec=ec, lw=0.9, r=0.06, zorder=2)
            ax.text(cx, ry, state_grid[r_i][c_i], ha="center", va="center", fontsize=7.7,
                    fontweight="bold" if fc != "#FFFFFF" else "normal",
                    color=BLUE if fc in (BG_BLU, "#D4E6F1") else (TEAL if fc == BG_AMB else SLATE), zorder=3)

    ax.plot([0.35, 0.78], [0.10, 0.10], color=BLUE, lw=1.6, ls="-")
    ax.text(0.86, 0.10, "Computational reduction (S-a, whole-table CRT S-pf, S-e)",
            va="center", fontsize=7.4, color=BLUE)
    ax.plot([5.85, 6.28], [0.10, 0.10], color=TEAL, lw=1.6, ls="--")
    ax.text(6.36, 0.10, "Statistical transition (conditional kernel / fixed-$\\beta$ mixing)",
            va="center", fontsize=7.4, color=TEAL)

    out = FIG_DIR / "fig_hybrid_chain"
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}.pdf")


def regenerate_benchmark_figs():
    d1024 = json.loads((BENCH_DATA / "bench_omega1024.json").read_text(encoding="utf-8"))
    d2048 = json.loads((BENCH_DATA / "bench_omega2048.json").read_text(encoding="utf-8"))
    dsupp = json.loads(SUPP_DATA.read_text(encoding="utf-8"))

    # --- Fig 1 (Manuscript Fig 3): Setup & Table Scaling (KiB) ---
    c1 = d1024["core_benchmarks"]
    ns = [r["n"] for r in c1]
    bGc = d1024["group"]["bytes_G_comp"]
    bGu = d1024["group"]["bytes_G_uncomp"]
    lww_kc = [r["table_elems"]["LWW"] * bGc / 1024.0 for r in c1]
    b1p_kc = [r["table_elems"]["B1P"] * bGc / 1024.0 for r in c1]
    lww_ku = [r["table_elems"]["LWW"] * bGu / 1024.0 for r in c1]
    b1p_ku = [r["table_elems"]["B1P"] * bGu / 1024.0 for r in c1]
    lww_s  = [r["setup_ms"]["LWW_mean"] / 1000.0 for r in c1]
    lww_sd = [r["setup_ms"]["LWW_std"]  / 1000.0 for r in c1]
    b1p_s  = [r["setup_ms"]["B1P_mean"] / 1000.0 for r in c1]
    b1p_sd = [r["setup_ms"]["B1P_std"]  / 1000.0 for r in c1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.05))
    ax1.plot(ns, lww_ku, "o--", color=RED, alpha=0.50, lw=1.4, ms=4.8,
             label=f"LWW ($P=2$), uncomp. ({bGu} B/$G$)")
    ax1.plot(ns, b1p_ku, "s--", color=BLUE, alpha=0.50, lw=1.4, ms=4.8,
             label=f"B1-P, uncomp. ({bGu} B/$G$)")
    ax1.plot(ns, lww_kc, "o-", color=RED, lw=2.1, ms=5.8,
             label=f"LWW ($P=2$), comp. ({bGc} B/$G$)")
    ax1.plot(ns, b1p_kc, "s-", color=BLUE, lw=2.1, ms=5.8,
             label=f"B1-P, comp. ({bGc} B/$G$)")
    pct = 100.0 * (1.0 - b1p_kc[-1] / lww_kc[-1])
    ax1.annotate(f"-{pct:.1f}%\n({b1p_kc[-1]:.1f} vs {lww_kc[-1]:.1f} KiB)",
                 xy=(ns[-1], b1p_kc[-1]), xytext=(ns[-1]*0.43, lww_kc[-1]*0.72),
                 arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2),
                 fontsize=8.1, color=BLUE, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=BLUE, alpha=0.95))
    ax1.set_title("(a) Main Public Table Size ($\\Omega=1024$-bit Type A1)")
    ax1.set_xlabel("Fixed Capacity per Authority ($n$)")
    ax1.set_ylabel("Serialized Main Table Size (KiB)")
    ax1.set_xticks(ns)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93)

    ax2.errorbar(ns, lww_s, yerr=lww_sd, fmt="o-", color=RED, lw=2.1, ms=5.8, capsize=3,
                 label="LWW ($P=2$) Setup ($2n^2+2n$ entries)")
    ax2.errorbar(ns, b1p_s, yerr=b1p_sd, fmt="s-", color=BLUE, lw=2.1, ms=5.8, capsize=3,
                 label="B1-P Setup ($4n+2e_D$ entries)")
    spd = lww_s[-1] / b1p_s[-1]
    ax2.annotate(f"{spd:.2f}$\\times$ faster\n({b1p_s[-1]:.2f}s vs {lww_s[-1]:.2f}s)",
                 xy=(ns[-1], b1p_s[-1]), xytext=(ns[-1]*0.50, lww_s[-1]*0.50),
                 arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2),
                 fontsize=8.1, color=BLUE, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=BLUE, alpha=0.95))
    ax2.set_title("(b) Measured Setup Time ($\\Omega=1024$-bit Type A1)")
    ax2.set_xlabel("Fixed Capacity per Authority ($n$)")
    ax2.set_ylabel("Wall-Clock Setup Time (s)")
    ax2.set_xticks(ns)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.93)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_setup_table_scaling.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig1_setup_table_scaling.png", dpi=240, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 2 (Manuscript Fig 4): Upgraded Plan B Endpoint (Raw/PP-Enc, 5p/3p Dec) + Agg ---
    ep = dsupp["suite_1024"]["endpoints"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1))
    ops = ["Raw\nEncrypt", "PP-Encrypt\n(Fixed Bases)", "Decrypt\n(5-Pairing)", "Decrypt\n(3-Pair. Batch)"]
    x = np.arange(len(ops))
    bw = 0.25

    v_lww = [ep["enc_raw_ms"]["LWW_mean"], ep["enc_pp_ms"]["LWW_mean"], ep["dec5_ms"]["LWW_mean"], ep["dec3_vs_4_ms"]["LWW_3p_mean"]]
    e_lww = [ep["enc_raw_ms"]["LWW_std"],  ep["enc_pp_ms"]["LWW_std"],  ep["dec5_ms"]["LWW_std"],  ep["dec3_vs_4_ms"]["LWW_3p_std"]]
    v_b1p = [ep["enc_raw_ms"]["B1P_mean"], ep["enc_pp_ms"]["B1P_mean"], ep["dec5_ms"]["B1P_mean"], ep["dec3_vs_4_ms"]["B1P_3p_mean"]]
    e_b1p = [ep["enc_raw_ms"]["B1P_std"],  ep["enc_pp_ms"]["B1P_std"],  ep["dec5_ms"]["B1P_std"],  ep["dec3_vs_4_ms"]["B1P_3p_std"]]

    # Variant-R bars on groups 0, 1, 3 (in group 2, Variant-R is 7-pairing, noted cleanly without mixing runs)
    b1 = ax1.bar(x - bw, v_lww, bw, yerr=e_lww, capsize=2.4, color=RED,  label="LWW ($P=2$): 5G+$G_T$, 3p batch")
    b2 = ax1.bar(x,      v_b1p, bw, yerr=e_b1p, capsize=2.4, color=BLUE, label="B1-P (Ours): 5G+$G_T$, 3p batch")

    x_vr = np.array([0, 1, 3])
    v_vr = [ep["enc_raw_ms"]["VarR_mean"], ep["enc_pp_ms"]["VarR_mean"], ep["dec3_vs_4_ms"]["VarR_4p_mean"]]
    e_vr = [ep["enc_raw_ms"]["VarR_std"],  ep["enc_pp_ms"]["VarR_std"],  ep["dec3_vs_4_ms"]["VarR_4p_std"]]
    b3 = ax1.bar(x_vr + bw, v_vr, bw, yerr=e_vr, capsize=2.4, color=TEAL, label="Variant-R: 7G+$G_T$, 3p* active")

    for idx_s, (bars, errs) in enumerate(((b1, e_lww), (b2, e_b1p), (b3, e_vr))):
        for bar, err in zip(bars, errs):
            h = bar.get_height()
            dx = -0.025 if idx_s == 0 else (0.025 if idx_s == 1 else 0.0)
            ax1.text(bar.get_x() + bar.get_width()/2.0 + dx, h + err + 3.4, f"{h:.1f}",
                     ha="center", va="bottom", fontsize=6.5)

    ax1.set_xticks(x)
    ax1.set_xticklabels(ops, fontsize=8.0)
    ax1.set_ylabel("Latency (ms, 10-trial mean $\\pm 1\\sigma$)")
    ax1.set_ylim(0, max(v_vr) * 1.34)
    ax1.set_title("(a) Batched & Precomputed Endpoint Latency ($\\Omega=1024$-bit)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.4)

    kg_b1p = [r["keygen_ms"]["B1P_mean"] for r in c1]
    ag_b1p = [r["aggregate_ms"]["B1P_mean"] for r in c1]
    ag_lww = [r["aggregate_ms"]["LWW_mean"] for r in c1]
    ag_var = [r["aggregate_ms"]["VariantR_mean"] for r in c1]
    ax2.plot(ns, ag_lww, "o-", color=RED, lw=2.0, ms=5.4, label="LWW ($P=2$) Full Aggregate")
    ax2.plot(ns, ag_b1p, "s--", color=BLUE, lw=2.0, ms=5.4, label="B1-P Full Aggregate (bsearch $\\mathcal{E}$)")
    ax2.plot(ns, ag_var, "^:", color=TEAL, lw=1.7, ms=5.4, label="Variant-R Full Aggregate")
    ax2.plot(ns, kg_b1p, "d-", color=SLATE, lw=1.8, ms=5.4, label="B1-P / LWW KeyGen ($n$ exp.)")
    ax2.set_yscale("log")
    ax2.set_xticks(ns)
    ax2.set_xlabel("Fixed Capacity per Authority ($n$)")
    ax2.set_ylabel("Wall-Clock Time (ms, log scale)")
    ax2.set_title("(b) KeyGen & Full-Row Aggregate Scaling ($\\Omega=1024$-bit)")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_endpoint_and_agg_latency.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig2_endpoint_and_agg_latency.png", dpi=240, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 3 (Manuscript Fig 5): Outer-Layer Breakdown (MiB) ---
    o = d1024["outer_L4_N121"]
    bG = d1024["group"]["bytes_G_comp"]
    bT = d1024["group"]["bytes_GT"]
    N, h, L, w, eD = o["N"], o["h"], o["L"], o["w"], o["e_D"]

    schemes = [
        "$C_{\\mathrm{reuse}}$\n(B1-P + Rand.\nDummy + $h$-Indep.)",
        "$C_0$\n(B1-P + Zero\nDummy + $h$-Indep.)",
        "$C_1$ (Ours)\n(B1-P + Zero\nDummy + Reuse)",
        "LWW-LP\n(LWW + Zero\nDummy + Reuse)",
    ]
    main_table_elems = [4*N + 2*eD, 4*N + 2*eD, 4*N + 2*eD, 2*N*N + 2*N]
    dummy_elems      = [2*N*N,      0,          0,          0]
    real_pk_elems    = [2*L*h*w*N,  2*L*h*w*N,  2*L*w*N,    2*L*w*N]
    other_kib = [
        ((28 + 45) * bG + 9 * bT) / 1024.0,
        ((2*(N+1) + 28 + 45) * bG + 9 * bT) / 1024.0,
        ((2*(N+1) + 28 + 45) * bG + 9 * bT) / 1024.0,
        ((2*(N+1) + 28 + 45) * bG + 9 * bT) / 1024.0,
    ]
    t_mib = np.array(main_table_elems) * bG / (1024.0 * 1024.0)
    d_mib = np.array(dummy_elems) * bG / (1024.0 * 1024.0)
    r_mib = np.array(real_pk_elems) * bG / (1024.0 * 1024.0)
    o_mib = np.array(other_kib) / 1024.0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.2))
    x = np.arange(len(schemes))
    bw = 0.54
    ax1.bar(x, t_mib, bw, color=BLUE,  label="Main Public Table")
    ax1.bar(x, d_mib, bw, bottom=t_mib, color=RED,   label="Dummy Public Keys ($2N^2G$)")
    ax1.bar(x, r_mib, bw, bottom=t_mib + d_mib, color=AMBER, label="All Registered Real User PKs")
    ax1.bar(x, o_mib, bw, bottom=t_mib + d_mib + r_mib, color=SLATE, label="Default Cache + Hist. mpk + 9 CTs")
    totals = t_mib + d_mib + r_mib + o_mib
    for i, tot in enumerate(totals):
        ax1.text(i, tot + max(totals) * 0.02, f"{tot:.2f} MiB", ha="center", va="bottom", fontsize=8.1, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(schemes, fontsize=7.8)
    ax1.set_ylabel("Selected Serialized Public Material (MiB)")
    ax1.set_ylim(0, max(totals) * 1.20)
    ax1.set_title("(a) Outer-Layer Selected Payload Breakdown ($L=4, N=121$)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    cats = ["Setup\n(LWW vs B1-P)", "KeyGenBundle\n($C_0$ vs $C_1$)", "Default Cache\n(1 Auth.)", "Incr. Block-4\nAggregate"]
    x2 = np.arange(len(cats))
    bw2 = 0.34
    if REV3_DATA.exists():
        drev = json.loads(REV3_DATA.read_text(encoding="utf-8"))["suite_1024_outer_n121"]
        base_s = [drev["LWW_setup_mean_ms"] / 1000.0, drev["C0_keygen_mean_ms"] / 1000.0, 0.0, 0.0]
        base_e = [drev["LWW_setup_std_ms"]  / 1000.0, drev["C0_keygen_std_ms"]  / 1000.0, 0.0, 0.0]
        opt_s  = [drev["B1P_setup_mean_ms"] / 1000.0, drev["C1_keygen_mean_ms"] / 1000.0,
                  o["default_cache_per_auth_ms"] / 1000.0, o["rb02_block4_agg_ms"] / 1000.0]
        opt_e  = [drev["B1P_setup_std_ms"]  / 1000.0, drev["C1_keygen_std_ms"]  / 1000.0, 0.0, 0.0]
    else:
        base_s = [o["lww_setup_ms"] / 1000.0, o["c0_keygen_bundle_ms"] / 1000.0, 0.0, 0.0]
        base_e = [0.0, 0.0, 0.0, 0.0]
        opt_s  = [o["b1p_setup_ms"] / 1000.0, o["c1_keygen_bundle_ms"] / 1000.0,
                  o["default_cache_per_auth_ms"] / 1000.0, o["rb02_block4_agg_ms"] / 1000.0]
        opt_e  = [0.0, 0.0, 0.0, 0.0]
    ax2.bar(0 - bw2/2, base_s[0], bw2, yerr=base_e[0], capsize=2.5, color=RED,  label="Baseline (LWW Setup / $C_0$ KeyGen)")
    ax2.bar(0 + bw2/2, opt_s[0],  bw2, yerr=opt_e[0],  capsize=2.5, color=BLUE, label="Optimized (B1-P Setup / $C_1$ KeyGen)")
    ax2.bar(1 - bw2/2, base_s[1], bw2, yerr=base_e[1], capsize=2.5, color=RED)
    ax2.bar(1 + bw2/2, opt_s[1],  bw2, yerr=opt_e[1],  capsize=2.5, color=BLUE)
    ax2.bar(2,         opt_s[2],  bw2, color=TEAL, label="$C_1$ Registration Components")
    ax2.bar(3,         opt_s[3],  bw2, color=TEAL)
    ymax2 = max(base_s + opt_s)
    for xp, yp, txt in [
        (0 - bw2/2, base_s[0], f"{base_s[0]:.1f}s"), (0 + bw2/2, opt_s[0], f"{opt_s[0]:.1f}s"),
        (1 - bw2/2, base_s[1], f"{base_s[1]:.1f}s"), (1 + bw2/2, opt_s[1], f"{opt_s[1]:.1f}s"),
        (2, opt_s[2], f"{opt_s[2]:.2f}s"), (3, opt_s[3], f"{opt_s[3]:.2f}s"),
    ]:
        ax2.text(xp, yp + ymax2 * 0.02, txt, ha="center", va="bottom", fontsize=7.6)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(cats, fontsize=8.0)
    ax2.set_ylabel("Measured Wall-Clock Time (s)")
    ax2.set_ylim(0, ymax2 * 1.18)
    ax2.set_title("(b) Outer-Layer Timings (Pinned Setup / KeyGen)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_outer_full_material_breakdown.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig3_outer_full_material_breakdown.png", dpi=240, bbox_inches="tight")
    plt.close(fig)

    # --- Fig 4 (Manuscript Fig 6): Net Savings (3 Suites, KiB) & Break-Even (MiB, Messages) ---
    ns_arr  = np.array([r["n"] for r in c1])
    delta_P = np.array([r["table_elems"]["LWW"] - r["table_elems"]["B1P"] for r in c1])
    bG1 = d1024["group"]["bytes_G_comp"]
    bG2 = d2048["group"]["bytes_G_comp"]
    bG3 = dsupp["suite_3072"]["bytes_G_comp"]
    bT1 = d1024["group"]["bytes_GT"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.1))
    d_desc = 8
    ax1.axhline(0.0, color="black", ls="-", lw=1.0)
    ax1.plot(ns_arr, np.zeros_like(ns_arr, dtype=float), "x:", color=SLATE, lw=1.5,
             label="$c_{\\mathrm{tbl}}=0$ (Warm cache: 0 table gain)")
    ax1.plot(ns_arr, (1 * delta_P * bG1 - 1 * d_desc) / 1024.0, "o-", color=SKY, lw=1.7,
             label="$c_{\\mathrm{tbl}}=1$ ($\\Omega=1024$-bit, 131 B/$G$)")
    ax1.plot(ns_arr, (2 * delta_P * bG1 - 2 * d_desc) / 1024.0, "s-", color=BLUE, lw=2.0,
             label="$c_{\\mathrm{tbl}}=2$ ($\\Omega=1024$-bit, 131 B/$G$)")
    ax1.plot(ns_arr, (2 * delta_P * bG2 - 2 * d_desc) / 1024.0, "^--", color=TEAL, lw=2.0,
             label="$c_{\\mathrm{tbl}}=2$ ($\\Omega=2047$-bit, 259 B/$G$)")
    ax1.plot(ns_arr, (2 * delta_P * bG3 - 2 * d_desc) / 1024.0, "D-.", color=RED, lw=2.0,
             label="$c_{\\mathrm{tbl}}=2$ ($\\Omega=3070$-bit, 387 B/$G$)")
    ax1.set_xticks(ns_arr)
    ax1.set_xlabel("Fixed Capacity per Authority ($n$)")
    ax1.set_ylabel("Net Storage / Cold-Dist. Savings $\\Delta_{LB}$ (KiB)")
    ax1.set_title("(a) Core Conditional Net Savings ($\\Delta\\Xi=0$, 3 Suites)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.2)

    P_A = 2 * N + 2 * h * N * N
    P_C = 4 * N + 2 * eD
    delta_ct_bytes    = 32 * bG1 + 8 * bT1
    delta_pruned_33   = 11 * bG1 + 3 * bT1
    bundle_save_bytes = (h - 1) * N * (2 * L * w) * bG1
    table_save_bytes  = (P_A - P_C) * bG1
    m_msgs = np.linspace(0, 12000, 181)
    net_pruned33_mib = (2 * table_save_bytes + 1 * bundle_save_bytes - m_msgs * delta_pruned_33) / (1024.0 * 1024.0)
    net_cold_mib     = (2 * table_save_bytes + 1 * bundle_save_bytes - m_msgs * delta_ct_bytes) / (1024.0 * 1024.0)
    net_tab_mib      = (2 * table_save_bytes - m_msgs * delta_ct_bytes) / (1024.0 * 1024.0)
    net_warm_mib     = (-m_msgs * delta_ct_bytes) / (1024.0 * 1024.0)

    ax2.axhline(0.0, color="black", ls="-", lw=1.0)
    ax2.plot(m_msgs, net_pruned33_mib, "-.", color=AMBER, lw=2.1, label="Snapshot (3,3) Pruned/Unpruned, Cold ($t=4$)")
    ax2.plot(m_msgs, net_cold_mib, "-",  color=BLUE, lw=2.0, label="Unpruned (4,4) Cold ($c_{\\mathrm{tbl},T}=2, d_T=1$)")
    ax2.plot(m_msgs, net_tab_mib,  "--", color=TEAL, lw=1.8, label="Unpruned (4,4) Table-Only ($c_{\\mathrm{tbl},T}=2, d_T=0$)")
    ax2.plot(m_msgs, net_warm_mib, ":",  color=RED,  lw=1.9, label="Unpruned (4,4) Warm Cache ($c_{\\mathrm{tbl},T}=0, d_T=0$)")
    be_cold   = (2 * table_save_bytes + bundle_save_bytes) / delta_ct_bytes
    be_tab    = (2 * table_save_bytes) / delta_ct_bytes
    be_prune  = (2 * table_save_bytes + bundle_save_bytes) / delta_pruned_33
    ax2.plot([be_tab], [0], "o", color=TEAL, ms=5.5, zorder=5)
    ax2.plot([be_cold], [0], "s", color=BLUE, ms=5.5, zorder=5)
    ax2.plot([be_prune], [0], "D", color=AMBER, ms=5.8, zorder=5)
    ax2.annotate(f"Unpruned (4,4):\n{int(be_cold):,} / {int(be_tab):,}", xy=(be_cold, 0), xytext=(4800, -14.0),
                 arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.15), fontsize=7.4, color=BLUE, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=BLUE, alpha=0.93))
    ax2.annotate(f"Worst-case (3,3):\n{int(be_prune):,} msgs", xy=(be_prune, 0), xytext=(7600, 10.5),
                 arrowprops=dict(arrowstyle="->", color=AMBER, lw=1.15), fontsize=7.4, color="#9A6300", fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=AMBER, alpha=0.93))
    ax2.set_ylim(-38, 28)
    ax2.set_xlabel("Application Messages in Transmission Window ($M_{\\mathrm{msg}}$)")
    ax2.set_ylabel("Net Bandwidth Gain vs. LWW Cons. 6.4 (MiB)")
    ax2.set_title("(b) Outer-Layer Bandwidth Tradeoff ($L=4, N=121$)")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=6.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_net_savings_boundary.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig4_net_savings_boundary.png", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Regenerated ALL 4 benchmark figures in", FIG_DIR)


if __name__ == "__main__":
    make_fig1_architecture()
    make_fig2_hybrid_chain()
    regenerate_benchmark_figs()
