import os, sys, warnings
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from fe_n import ALPHA, GAMMA, GAMMA_P, EPSILON, PHASES, equilibria, three_phase, congruent, two_phase

warnings.filterwarnings("ignore")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FIG, RES = os.path.join(ROOT, "figures"), os.path.join(ROOT, "results")
plt.rcParams.update({"font.size": 19, "axes.linewidth": 1.4, "font.family": "DejaVu Sans"})
COLORS = {"α": "#1f77b4", "γ": "#2ca02c", "γ′": "#d62728", "ε": "#9467bd"}

inv = {}
a, g, gp, T = three_phase(ALPHA, GAMMA, GAMMA_P, [0.004, 0.09, 0.192, 865]); inv["γ → α + γ′"] = (T, {"α": a, "γ": g, "γ′": gp})
g, gp, e, T = three_phase(GAMMA, GAMMA_P, EPSILON, [0.097, 0.191, 0.163, 923]); inv["ε → γ + γ′"] = (T, {"γ": g, "γ′": gp, "ε": e})
x, T = congruent(GAMMA_P, EPSILON, [0.196, 964]); inv["ε ⇌ γ′"] = (T, {"γ′": x, "ε": x})
PAPER = {"γ → α + γ′": (865, {"α": 0.39, "γ": 9.0, "γ′": 19.2}),
         "ε → γ + γ′": (923, {"γ": 9.7, "γ′": 19.1, "ε": 16.3}),
         "ε ⇌ γ′": (964, {"γ′": 19.6, "ε": 19.6})}
EXPERIMENT = {"γ → α + γ′": (865, {"α": 0.40, "γ": 8.8, "γ′": 19.3}),
              "ε → γ + γ′": (923, {"γ": 10.3, "γ′": 19.3, "ε": 15.9}),
              "ε ⇌ γ′": (953, {"γ′": 19.5, "ε": 19.5})}
with open(os.path.join(RES, "invariant_reactions.csv"), "w") as f:
    f.write("reaction,phase,T_this_code_K,x_this_code_at_pct,T_paper_K,x_paper_at_pct,T_experiment_K,x_experiment_at_pct\n")
    for k, (T, xs) in inv.items():
        print(f"{k:12s} T = {T:7.2f} K   " + "   ".join(f"{p} {100*v:6.2f}" for p, v in xs.items()))
        for p, v in xs.items():
            f.write(f"{k},{p},{T:.2f},{100*v:.3f},{PAPER[k][0]},{PAPER[k][1][p]},{EXPERIMENT[k][0]},{EXPERIMENT[k][1][p]}\n")

temps = np.arange(600, 1201, 2.0)
rows = []
for T in temps:
    for l1, l2, x1, x2 in equilibria(T):
        if x2 - x1 > 1e-6:
            rows.append((T, l1, l2, x1, x2))
with open(os.path.join(RES, "phase_boundaries.csv"), "w") as f:
    f.write("T_K,phase_1,phase_2,x_N_phase_1_at_pct,x_N_phase_2_at_pct\n")
    for T, l1, l2, x1, x2 in rows:
        f.write(f"{T:.0f},{l1},{l2},{100*x1:.4f},{100*x2:.4f}\n")

def series(l1, l2):
    d = np.array([(T, 100 * x1, 100 * x2) for T, a, b, x1, x2 in rows if (a, b) == (l1, l2)])
    return d if len(d) else np.zeros((0, 3))

PAIRS = [("α", "γ"), ("α", "γ′"), ("γ", "γ′"), ("γ", "ε"), ("γ′", "ε"), ("ε", "γ′")]

def draw(ax, xlim):
    for l1, l2 in PAIRS:
        d = series(l1, l2)
        if len(d) == 0:
            continue
        for col in (1, 2):
            brk = np.where(np.diff(d[:, 0]) > 3)[0] + 1
            for seg in np.split(np.arange(len(d)), brk):
                ax.plot(d[seg, col], d[seg, 0], color="black", lw=2.2)
    for k, (T, xs) in inv.items():
        if k != "ε ⇌ γ′":
            v = [100 * x for x in xs.values()]
            ax.plot([min(v), max(v)], [T, T], color="black", lw=2.2)
    T, xs = inv["ε ⇌ γ′"]
    ax.plot(100 * xs["γ′"], T, "o", ms=7, color="black")
    for k, (T, xs) in EXPERIMENT.items():
        for p, v in xs.items():
            if xlim[0] <= v <= xlim[1]:
                ax.plot(v, T, "D", ms=10, mfc="#e6550d", mec="black", mew=1.0, zorder=5)
    ax.set_xlim(*xlim); ax.set_ylim(600, 1200)

fig, (a0, a1) = plt.subplots(1, 2, figsize=(14, 8.4), gridspec_kw={"width_ratios": [1, 2.6], "wspace": 0.08})
draw(a0, (0, 0.6)); draw(a1, (0, 30))
a1.set_yticklabels([])
a0.set_ylabel("temperature (K)"); a0.set_xlabel("N (at.%)"); a1.set_xlabel("N (at.%)")
a0.set_xticks([0, 0.2, 0.4, 0.6])
for ax, txt, xy in ((a0, "α", (0.12, 760)), (a0, "α + γ′", (0.42, 680)), (a0, "α + γ", (0.32, 1060)),
                    (a1, "γ", (4.5, 1150)), (a1, "α + γ′", (8, 720)), (a1, "γ + γ′", (14, 885)),
                    (a1, "γ + ε", (11.5, 1060)), (a1, "γ′", (19.6, 640)), (a1, "γ′ + ε", (22.3, 720)), (a1, "ε", (27.5, 950))):
    ax.text(*xy, txt, fontsize=20, ha="center", va="center")
a1.annotate(f"{inv['γ → α + γ′'][0]:.0f} K", (2, inv["γ → α + γ′"][0]), xytext=(2, inv["γ → α + γ′"][0] + 18), fontsize=16)
a1.annotate(f"{inv['ε → γ + γ′'][0]:.0f} K", (12, inv["ε → γ + γ′"][0]), xytext=(11.2, inv["ε → γ + γ′"][0] + 12), fontsize=16)
a1.annotate(f"{inv['ε ⇌ γ′'][0]:.0f} K", (19.6, inv["ε ⇌ γ′"][0]), xytext=(20.6, inv["ε ⇌ γ′"][0] + 14), fontsize=16)
a1.plot([], [], color="black", lw=2.2, label="this code")
a1.plot([], [], "D", ms=10, mfc="#e6550d", mec="black", label="experiment")
a1.legend(loc="upper right", frameon=False, fontsize=17)
fig.suptitle("Fe–N phase diagram (metastable, no N₂ gas)", fontsize=22, y=0.97)
fig.savefig(os.path.join(FIG, "fe_n_phase_diagram.png"), dpi=130, bbox_inches="tight", facecolor="white")
plt.close(fig)

T = 813.0
x = {p.label: np.linspace(1e-6, p.xmax - 1e-6, 3000) for p in PHASES}
x["α"] = np.concatenate([np.geomspace(1e-7, 0.02, 800), np.linspace(0.02, 0.1, 400)[1:]])
x["γ"] = np.linspace(1e-4, 0.2, 2000)
x["γ′"] = np.linspace(0.12, 0.2 - 1e-7, 2000)
x["ε"] = np.linspace(0.1, 1 / 3 - 1e-7, 2000)
G = {p.label: p.gibbs(x[p.label], T) for p in PHASES}
g0, g1 = ALPHA.gibbs(1e-7, T), EPSILON.gibbs(0.3, T)
ref = lambda xx: g0 + (g1 - g0) * xx / 0.3
fig, ax = plt.subplots(figsize=(9.5, 7.2))
names = {"α": "α-Fe (ferrite)", "γ": "γ-Fe (austenite)", "γ′": "γ′-Fe₄N", "ε": "ε-Fe₃N"}
for p in PHASES:
    l = p.label
    ax.plot(100 * x[l], (G[l] - ref(x[l])) / 1000, color=COLORS[l], lw=3, label=names[l])
for p1, p2, gs in ((ALPHA, GAMMA_P, [0.003, 0.194]), (GAMMA_P, EPSILON, [0.199, 0.249])):
    s = two_phase(p1, p2, T, gs)
    xa, xb = s
    xx = np.array([xa, xb])
    gg = np.array([p1.gibbs(xa, T), p2.gibbs(xb, T)])
    ax.plot(100 * xx, (gg - ref(xx)) / 1000, "k--", lw=1.8)
    ax.plot(100 * xx, (gg - ref(xx)) / 1000, "ko", ms=7)
ax.set_xlim(0, 30); ax.set_ylim(-2.0, 1.6)
ax.set_xlabel("N (at.%)"); ax.set_ylabel("G − reference line (kJ/mol)")
ax.set_title("Gibbs energies at 813 K (540 °C), nitriding", fontsize=19)
ax.legend(frameon=False, fontsize=16, loc="upper left")
ax.text(1, -1.85, "- - -  common tangents", fontsize=15)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "gibbs_energy_813K.png"), dpi=140, facecolor="white")
