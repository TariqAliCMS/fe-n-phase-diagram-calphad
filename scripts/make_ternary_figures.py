import os, sys, warnings
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from fe_n_c import PHASES, BY_LABEL, section, equilibrium

warnings.filterwarnings("ignore")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FIG, RES = os.path.join(ROOT, "figures"), os.path.join(ROOT, "results")
plt.rcParams.update({"font.size": 19, "axes.linewidth": 1.4, "font.family": "DejaVu Sans"})
FILL = {"α": "#c6dbef", "γ": "#c7e9c0", "γ′": "#fcbba1", "ε": "#dadaeb", "θ": "#fdd0a2"}


def site(p, xN, xC):
    f = p.a / (p.c * (1 - xN - xC))
    return xN * f, xC * f


def guess(labels, T):
    pts, lab, simp = section(T)
    acc = {l: [] for l in labels}
    for s in simp:
        ph = [PHASES[k].label for k in lab[s]]
        if len(set(ph)) == 3 and set(ph) <= set(labels):
            for k in s:
                acc[PHASES[lab[k]].label].append(pts[k, :2])
    z = []
    for l in labels:
        yN, yC = site(BY_LABEL[l], *np.mean(acc[l], axis=0))
        z += [yC] if l == "θ" else [yN, yC]
    return z + [T]


REACTIONS = [("U1", "γ + θ ⇌ α + ε", ("γ", "θ", "α", "ε"), 872, 873, "868–873"),
             ("E1", "γ ⇌ α + γ′ + ε", ("γ", "α", "γ′", "ε"), 858, 857, "853–863"),
             ("U2", "α + ε ⇌ γ′ + θ", ("α", "ε", "γ′", "θ"), 840, 839, "840–844")]
with open(os.path.join(RES, "ternary_invariant_reactions.csv"), "w") as f:
    f.write("reaction,equilibrium,T_this_code_K,T_paper_K,T_experiment_K,phase_compositions_at_pct\n")
    for key, name, labels, T0, paper, exp in REACTIONS:
        comp, T, res = equilibrium(labels, guess=guess(labels, T0))
        txt = "; ".join(f"{l} N {100*c[0]:.2f} C {100*c[1]:.2f}" for l, c in zip(labels, comp))
        print(f"{key} {name:16s} T = {T:6.1f} K   paper {paper} K   experiment {exp} K   residual {res:.0e}")
        f.write(f"{key},{name},{T:.1f},{paper},{exp},{txt}\n")


def draw(ax, T):
    pts, lab, simp = section(T)
    xy = 100 * pts[:, :2]
    kinds = {1: [], 2: [], 3: []}
    for s in simp:
        ph = tuple(sorted({PHASES[k].label for k in lab[s]}))
        kinds[len(ph)].append((s, ph))
    for s, ph in kinds[1]:
        ax.add_collection(PolyCollection([xy[s]], facecolors=FILL[ph[0]], edgecolors=FILL[ph[0]], linewidths=0.3))
    for s, ph in kinds[3]:
        ax.add_collection(PolyCollection([xy[s]], facecolors="#bdbdbd", edgecolors="black", linewidths=1.6, zorder=3))
    ties = []
    for s, ph in kinds[2]:
        for i in range(3):
            a, b = s[i], s[(i + 1) % 3]
            if lab[a] != lab[b]:
                ties.append([xy[a], xy[b]])
    ties = [t for t in ties if min(t[0][1], t[1][1]) < 12][::max(1, len(ties) // 400)]
    ax.add_collection(LineCollection(ties, colors="#777777", linewidths=0.6, zorder=2))
    centres = {}
    for k in (1, 3):
        for s, ph in kinds[k]:
            centres.setdefault(ph, []).append(xy[s].mean(0))
    return centres


LABELS = {
    853: [("α + ε + θ", (5.5, 8.5), True), ("α + γ′ + ε", (11, 1.9), True), ("ε", (24, 5), False), ("γ′", (19.3, 1.6), False)],
    893: [("α + γ + θ", (2.3, 6.5), True), ("γ + ε + θ", (8.5, 8.5), True), ("γ + γ′ + ε", (14, 0.9), True),
          ("γ", (8.6, 1.6), False), ("ε", (23, 6), False), ("γ′", (19.3, 1.6), False)],
}
fig, axs = plt.subplots(1, 2, figsize=(17, 7.2), sharey=True)
for ax, T in zip(axs, (853, 893)):
    draw(ax, T)
    for txt, xy, small in LABELS[T]:
        ax.text(*xy, txt, ha="center", va="center", fontsize=15 if small else 20, zorder=6,
                bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.5) if small else None)
    ax.text(0.6, 0.6, "α", fontsize=19, zorder=5)
    ax.set_xlim(0, 30); ax.set_ylim(0, 12)
    ax.text(1.0, 11.2, "↑ θ (Fe₃C) at 25 at.% C", fontsize=15, zorder=6)
    ax.set_xlabel("N (at.%)"); ax.set_title(f"{T} K ({T - 273} °C)", fontsize=21)
axs[0].set_ylabel("C (at.%)")
fig.suptitle("Fe–N–C isothermal sections (nitrocarburising temperatures)", fontsize=22)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(os.path.join(FIG, "fe_n_c_isothermal_sections.png"), dpi=130, facecolor="white")
