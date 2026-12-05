import os, sys, warnings
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from fe_n_c import ALPHA, GAMMA, GAMMA_P, EPSILON, CEMENTITE

warnings.filterwarnings("ignore")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FIG = os.path.join(ROOT, "figures")
plt.rcParams.update({"font.size": 18, "font.family": "DejaVu Sans"})
T = 853.0
COLORS = {"α": "#1f77b4", "γ": "#2ca02c", "γ′": "#d62728", "ε": "#9467bd", "θ": "#ff7f0e"}
NAMES = {"α": "α ferrite", "γ": "γ austenite", "γ′": "γ′-Fe₄N", "ε": "ε-Fe₂₋₃(N,C)", "θ": "θ-Fe₃C"}


def gibbs_at(p, xN, xC):
    s = 1 - xN - xC
    yN, yC = p.a * xN / (p.c * s), p.a * xC / (p.c * s)
    ok = (yN >= 0) & (yC >= 0) & (yN + yC <= 1)
    G = np.full(np.shape(xN), np.nan)
    G[ok] = p.gm(yN[ok], yC[ok], T)
    return G


from fe_n_c import equilibrium, BY_LABEL
TRI = ("α", "γ′", "ε")
comp, _, res = equilibrium(TRI, T=T, guess=[0.0008, 0.00004, 0.92, 0.04, 0.36, 0.15])
yN, yC = BY_LABEL["α"].a * comp[0][0] / (BY_LABEL["α"].c * (1 - sum(comp[0]))), BY_LABEL["α"].a * comp[0][1] / (BY_LABEL["α"].c * (1 - sum(comp[0])))
MU = BY_LABEL["α"].potentials(yN, yC, T)
print("α + γ′ + ε at", T, "K, residual", f"{res:.0e}", [(l, round(100 * c[0], 2), round(100 * c[1], 2)) for l, c in zip(TRI, comp)])


def plane(xN, xC):
    return MU[0] * (1 - xN - xC) + MU[1] * xN + MU[2] * xC


ZLO, ZHI = -0.08, 1.2
COLORS = {"α": "#0072B2", "γ": "#009E73", "γ′": "#D55E00", "ε": "#CC79A7"}
SHORT = {"α": "α", "γ": "γ", "γ′": "γ′", "ε": "ε"}
plt.rcParams.update({"font.size": 26, "axes.linewidth": 2.2, "xtick.major.width": 2.2, "ytick.major.width": 2.2,
                     "xtick.major.size": 8, "ytick.major.size": 8})
LABELS = {
    "α": {"α": (5.0, 1.0), "γ": (9.0, 0.19), "ε": (24.6, 0.55), "γ′": (21.6, 0.16)},
    "γ′": {"α": (4.0, 1.0), "γ": (8.3, 0.13), "ε": (24.0, 0.55), "γ′": (21.3, 0.12)},
    "ε": {"γ": (6.1, 0.45), "γ′": (17.4, 0.38), "ε": (19.4, 0.12)},
}
xN = np.concatenate([np.geomspace(1e-7, 0.02, 400), np.linspace(0.02, 0.30, 2000)[1:]])
fig, axs = plt.subplots(1, 3, figsize=(21, 7.4), sharey=True)
for ax, (l, c) in zip(axs, zip(TRI, comp)):
    XC1 = np.full_like(xN, c[1])
    ax.axhspan(ZLO, 0, color="#f0f0f0", zorder=0)
    ax.axhline(0, color="black", lw=2.0, zorder=1)
    for p in (ALPHA, GAMMA, GAMMA_P, EPSILON):
        G = (gibbs_at(p, xN, XC1) - plane(xN, XC1)) / 1000
        G[G > ZHI] = np.nan
        main = p.label == l
        ax.plot(100 * xN, G, color=COLORS[p.label], lw=7 if main else 4, alpha=1 if main else 0.75, zorder=3 if main else 2,
                solid_capstyle="round")
        if p.label not in LABELS[l]:
            continue
        x0, y0 = LABELS[l][p.label]
        ax.text(x0, y0, SHORT[p.label], color=COLORS[p.label], fontsize=34, fontweight="bold", ha="center", va="center", zorder=4)
    ax.plot(100 * c[0], 0, "o", ms=20, mfc="white", mec="black", mew=3.2, zorder=5)
    ax.set_xlim(0, 30); ax.set_ylim(ZLO, ZHI)
    ax.set_xlabel("N (at.%)", fontsize=30)
    ax.set_title(f"{100*c[1]:.2f} at.% C", fontsize=30, fontweight="bold", pad=12)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axs[0].set_ylabel("ΔG  (kJ/mol)", fontsize=30)
fig.suptitle("Fe–N–C at 853 K: Gibbs energy above the α + γ′ + ε tangent plane", fontsize=30, y=0.985)
fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=3.0)
fig.savefig(os.path.join(FIG, "fe_n_c_gibbs_fixed_carbon.png"), dpi=200, facecolor="white")
print("done")
