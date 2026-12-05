import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from fe_n_c import PHASES, BY_LABEL, section, equilibrium

warnings.filterwarnings("ignore")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")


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
