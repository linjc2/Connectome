"""Recreate Fig. 5 of Kovacs et al. 2020 (the network of significant innexin rules) from our Cook and Varshney runs,
and draw the same kind of figure for the two Witvliet et al. 2021 adults.

Usage (from the repository root): python src/plot_fig5.py

Cook (results/figures/fig5_rule_network.png): boxes are innexins; a line or loop is a positive rule with z >= 2 in Cook
(alpha 0.215), labeled with its weight O and drawn thicker for larger weights. Dark blue: also significant in Varshney
(alpha 0.12; z >= 1.95, because the SI prints 1.96 as 2.0 and the paper counts it); light blue: Cook only. * marks the
five rules the paper lists as supported by earlier experiments. Box positions follow the paper's layout; which links
exist, their colors and weights come from our data.

Witvliet (results/figures/fig5_rule_network_witvliet.png): alpha 0.215 as for Cook, so weights are comparable. A rule
is drawn if z >= 2 in at least one adult and at least one gap junction exists where it applies. Dark blue: significant in
both adults; light blue: in one. The number is its weight (average over the adults where it is significant); a bold
number marks a rule that is also in Cook's Fig. 5. Boxes are grouped by connected rules, as in the paper.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path
from plot_si_figures import GENES, INK, MUTED
from scm import load

DARK, LIGHT = "#1f4fe0", "#33c3ef"
# Box centres (y grows downward), read off the paper's Fig. 5. unc-7 has no rule in Cook and is not drawn.
COOK_POS = {"inx-9": (435, 77), "inx-17": (617, 253), "inx-13": (812, 255), "inx-8": (1020, 257),
            "inx-12": (1243, 257), "che-7": (408, 479), "inx-2": (413, 646), "inx-10": (545, 756),
            "inx-3": (658, 648), "inx-5": (410, 860), "inx-11": (662, 860), "inx-6": (845, 650), "inx-18": (842, 860),
            "inx-1": (1038, 860), "inx-7": (1038, 648), "unc-9": (1221, 650), "inx-19": (1221, 860)}
COOK_LOOPS = {"inx-9": "left"}  # every other loop sits on top of its box
# Witvliet layout: the inx-8 group on top, the inx-1 group bottom left, pairs and single loops on the right
WITV_POS = {"inx-17": (330, 300), "inx-8": (600, 300), "inx-13": (870, 300), "inx-12": (1140, 300),
            "inx-6": (470, 540), "inx-7": (730, 540), "inx-18": (230, 860), "inx-1": (470, 860),
            "inx-11": (700, 760), "inx-5": (700, 980), "inx-9": (960, 680), "unc-9": (1200, 680),
            "inx-2": (960, 900), "che-7": (1200, 900), "inx-19": (960, 1120), "inx-3": (1200, 1120),
            "inx-10": (1420, 680), "unc-7": (1420, 900)}
WITV_LOOPS = {"inx-6": "left", "inx-7": "right", "inx-18": "left"}
# Rules the paper reports as found in earlier experiments (main text, refs 46, 50)
KNOWN = {("inx-19", "inx-19"), ("unc-9", "unc-9"), ("inx-10", "inx-11"), ("inx-3", "inx-3"), ("inx-6", "inx-6")}
HALF = 40  # half the box size


def width(w):
    return 2 + 12 * w


def label(ax, xy, w, bold):
    ax.text(*xy, f"{w:.2f}", ha="center", va="center", fontsize=11, color=INK if bold else MUTED,
            fontweight="bold" if bold else "normal", zorder=3)


def loop(ax, pos, g, w, col, star, side="top", bold=False):
    """A teardrop loop leaving the box on one side (top, left or right)."""
    u = np.array({"top": (0, -1), "left": (-1, 0), "right": (1, 0)}[side], float)
    v = np.array([-u[1], u[0]])
    c = np.array(pos[g], float) + HALF * u  # middle of the box edge
    base_a, base_b, tip = c - 12 * v, c + 12 * v, c + 95 * u
    verts = [base_a, base_a + 40 * u - 10 * v, tip + 10 * u - 70 * v, tip,
             tip + 10 * u + 70 * v, base_b + 40 * u + 10 * v, base_b]
    path = Path(verts, [Path.MOVETO] + [Path.CURVE4] * 6)
    ax.add_patch(PathPatch(path, fill=False, edgecolor=col, linewidth=width(w), capstyle="round", zorder=1))
    label(ax, tip - 38 * u, w, bold)
    if star:
        x, y = pos[g]
        sx, sy = (x + 48, y - HALF - 82) if side == "top" else (tip[0], tip[1] - 62)  # side loops: above the tip
        ax.text(sx, sy, "*", fontsize=22, ha="center", va="center", color=INK, fontweight="bold")


def crosses_box(pos, pts, ends):
    """True if any point of the path falls inside a box other than its two ends (with a small margin)."""
    for g, (x, y) in pos.items():
        if g in ends:
            continue
        if np.any((np.abs(pts[:, 0] - x) < HALF + 8) & (np.abs(pts[:, 1] - y) < HALF + 8)):
            return True
    return False


def link(ax, pos, a, b, w, col, star, bold=False):
    p0, p2 = np.array(pos[a], float), np.array(pos[b], float)
    d = p2 - p0
    n = np.array([-d[1], d[0]]) / np.hypot(*d)
    if n[1] > 0:  # put labels above the line, as in the paper
        n = -n
    t = np.linspace(0, 1, 80)[:, None]
    mid = (p0 + p2) / 2
    ctrl = mid
    for bend in [0, 90, -90, 160, -160, 240, -240]:  # straight if possible, else the gentlest curve that avoids boxes
        c = mid + bend * n
        if not crosses_box(pos, (1 - t) ** 2 * p0 + 2 * (1 - t) * t * c + t ** 2 * p2, (a, b)):
            ctrl = c
            break
    if np.allclose(ctrl, mid):
        ax.plot(*zip(p0, p2), color=col, linewidth=width(w), solid_capstyle="butt", zorder=1)
    else:
        path = Path([p0, ctrl, p2], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
        ax.add_patch(PathPatch(path, fill=False, edgecolor=col, linewidth=width(w), capstyle="butt", zorder=1))
        mid = 0.25 * p0 + 0.5 * ctrl + 0.25 * p2
        n = (ctrl - (p0 + p2) / 2) / np.hypot(*(ctrl - (p0 + p2) / 2))  # label on the outside of the curve
    label(ax, mid + 26 * n, w, bold)
    if star:
        ax.text(p2[0] + 26, p2[1] - HALF - 22, "*", fontsize=22, ha="center", va="center", color=INK,
                fontweight="bold")


def boxes(ax, pos):
    for g, (x, y) in pos.items():
        ax.add_patch(FancyBboxPatch((x - HALF, y - HALF), 2 * HALF, 2 * HALF, boxstyle="square,pad=0",
                                    facecolor="white", edgecolor=INK, linewidth=1.8, zorder=2))
        ax.text(x, y, g, ha="center", va="center", fontsize=9.5, color=INK, zorder=3)


def draw(ax, pos, loops, rules):
    """rules: (gene a, gene b, weight, color, bold)."""
    for a, b, w, col, bold in rules:
        star = (a, b) in KNOWN or (b, a) in KNOWN
        if a == b:
            loop(ax, pos, a, w, col, star, loops.get(a, "top"), bold)
        else:
            # draw from the box on the left/top so the star lands at the far end, as in the paper
            a, b = sorted((a, b), key=lambda g: (pos[g][0], pos[g][1]))
            link(ax, pos, a, b, w, col, star, bold)
    boxes(ax, pos)


def finish(ax, path, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.figure.tight_layout()
    ax.figure.savefig(path, dpi=150)
    plt.close(ax.figure)


def cook():
    O = load("results/authors_inputs/rule_matrix_0.2150.csv")
    Zc = np.nan_to_num(load("results/authors_inputs/zscores_0.2150.csv"))
    Zv = np.nan_to_num(load("results/varshney/zscores_0.1200.csv"))
    rules = [(GENES[i], GENES[j], O[i, j], DARK if Zv[i, j] >= 1.95 else LIGHT, False)
             for i in range(18) for j in range(i, 18) if Zc[i, j] >= 2]
    fig, ax = plt.subplots(figsize=(11, 6.6))
    draw(ax, COOK_POS, COOK_LOOPS, rules)
    ax.plot([], [], color=DARK, linewidth=5, label="significant in Cook and Varshney")
    ax.plot([], [], color=LIGHT, linewidth=5, label="significant in Cook only")
    ax.plot([], [], " ", label="* found in earlier experiments")
    ax.legend(loc="upper left", bbox_to_anchor=(0.57, 0.56), frameon=False, fontsize=10, labelcolor=INK)
    ax.set_title(f"Fig. 5 recreated: the {len(rules)} positive innexin rules with z ≥ 2 (our Cook and Varshney runs)",
                 fontsize=12, color=INK, loc="left")
    finish(ax, "results/figures/fig5_rule_network.png", (230, 1330), (930, -40))
    print(f"Cook: {len(rules)} rules drawn")


def witvliet():
    X = load("data/reference_authors/INXExpressionJustContact.csv", int)
    C = load("data/reference_authors/ContactSubgraphMatrix.csv", int)
    in_cook = np.nan_to_num(load("results/authors_inputs/zscores_0.2150.csv")) >= 2
    sig, Os = [], []
    for k in (1, 2):
        Z = np.nan_to_num(load(f"results/witvliet_adult{k}/zscores_0.2150.csv"))
        B = load(f"data/processed/B_witvliet_adult{k}.csv", int)
        S = np.zeros((18, 18), bool)
        for i in range(18):
            for j in range(i, 18):
                applies = np.outer(X[:, i], X[:, j]) | np.outer(X[:, j], X[:, i])
                S[i, j] = Z[i, j] >= 2 and (B * C * applies).sum() > 0  # skip rules with no gap junction behind them
        sig.append(S)
        Os.append(load(f"results/witvliet_adult{k}/rule_matrix_0.2150.csv"))
    rules = []
    for i in range(18):
        for j in range(i, 18):
            hits = [k for k in (0, 1) if sig[k][i, j]]
            if hits:
                rules.append((GENES[i], GENES[j], np.mean([Os[k][i, j] for k in hits]),
                              DARK if len(hits) == 2 else LIGHT, in_cook[i, j]))
    n_both = sum(r[3] == DARK for r in rules)
    fig, ax = plt.subplots(figsize=(11.5, 8.4))
    draw(ax, WITV_POS, WITV_LOOPS, rules)
    ax.plot([], [], color=DARK, linewidth=5, label="significant in both Witvliet adults")
    ax.plot([], [], color=LIGHT, linewidth=5, label="significant in one adult")
    ax.plot([], [], " ", label="bold number: also in Cook's Fig. 5")
    ax.plot([], [], " ", label="* found in earlier experiments")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=10, labelcolor=INK)
    ax.set_title(f"Fig. 5 for the Witvliet et al. 2021 adults: {len(rules)} positive rules with z ≥ 2 "
                 f"(α = 0.215; {n_both} in both adults)", fontsize=12, color=INK, loc="left")
    finish(ax, "results/figures/fig5_rule_network_witvliet.png", (60, 1520), (1200, 60))
    print(f"Witvliet: {len(rules)} rules drawn, {n_both} in both adults")


if __name__ == "__main__":
    cook()
    witvliet()
