import os, sys, shutil, subprocess, tempfile, warnings
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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


xs = np.concatenate([np.geomspace(1e-6, 0.02, 30), np.linspace(0.02, 0.30, 110)[1:]])
cs = np.linspace(1e-6, 0.12, 61)
XN, XC = np.meshgrid(xs, cs)
SURF = {}
for p, lim in ((ALPHA, (0.3, 0.12)), (GAMMA, (0.2, 0.12)), (GAMMA_P, (0.3, 0.12)), (EPSILON, (0.3, 0.12))):
    G = (gibbs_at(p, XN, XC) - plane(XN, XC)) / 1000
    SURF[p.label] = G
low = np.nanmin(np.array(list(SURF.values())), axis=0)
ZLO, ZHI = -0.1, 1.5
for (p, lim) in ((ALPHA, (0.3, 0.12)), (GAMMA, (0.2, 0.12)), (GAMMA_P, (0.3, 0.12)), (EPSILON, (0.3, 0.12))):
    G = SURF[p.label]
    G[(XN > lim[0]) | (XC > lim[1]) | (G > ZHI)] = np.nan


def draw3d(ax, azim):
    for l, G in SURF.items():
        ax.plot_surface(100 * XN, 100 * XC, G, color=COLORS[l], alpha=0.5, linewidth=0, antialiased=True, shade=True)
    tri = np.array([[100 * c[0], 100 * c[1], 0.0] for c in comp] + [[100 * comp[0][0], 100 * comp[0][1], 0.0]])
    ax.plot(tri[:, 0], tri[:, 1], tri[:, 2], color="black", lw=2.5, zorder=10)
    ax.scatter(tri[:3, 0], tri[:3, 1], tri[:3, 2], color="black", s=60, depthshade=False, zorder=11)
    ax.set_xlabel("N (at.%)", labelpad=14); ax.set_ylabel("C (at.%)", labelpad=14); ax.set_zlabel("G − tangent plane (kJ/mol)", labelpad=14)
    ax.set_xlim(0, 30); ax.set_ylim(0, 12); ax.set_zlim(0, ZHI)
    ax.view_init(elev=24, azim=azim)
    ax.legend(handles=[Line2D([], [], color=COLORS[l], lw=8, alpha=0.7, label=NAMES[l]) for l in SURF],
              loc="upper left", frameon=False, fontsize=15, bbox_to_anchor=(0.0, 0.95))


fig = plt.figure(figsize=(11, 8.5))
ax = fig.add_subplot(projection="3d")
draw3d(ax, -60)
ax.set_title(f"Gibbs energy surfaces of Fe–N–C at {T:.0f} K", fontsize=20, pad=0)
fig.savefig(os.path.join(FIG, "fe_n_c_gibbs_surfaces.png"), dpi=130, bbox_inches="tight", facecolor="white")
plt.close(fig)

tmp = tempfile.mkdtemp()
for k, az in enumerate(np.linspace(-60, 300, 72, endpoint=False)):
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(projection="3d")
    draw3d(ax, az)
    ax.set_title(f"Gibbs energy surfaces, Fe–N–C, {T:.0f} K", fontsize=20, pad=0)
    fig.savefig(os.path.join(tmp, f"f{k:03d}.png"), dpi=90, facecolor="white"); plt.close(fig)
subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-framerate", "6", "-i", os.path.join(tmp, "f%03d.png"), "-vf",
                "scale=800:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=256[p];[b][p]paletteuse=dither=sierra2_4a",
                os.path.join(FIG, "fe_n_c_gibbs_surfaces.gif")], check=True)
shutil.rmtree(tmp)

fig, axs = plt.subplots(1, 3, figsize=(18, 6.6), sharey=True)
xN = np.concatenate([np.geomspace(1e-7, 0.02, 300), np.linspace(0.02, 0.30, 1400)[1:]])
for ax, (l, c) in zip(axs, zip(TRI, comp)):
    XC1 = np.full_like(xN, c[1])
    for p in (ALPHA, GAMMA, GAMMA_P, EPSILON):
        G = (gibbs_at(p, xN, XC1) - plane(xN, XC1)) / 1000
        G[G > ZHI] = np.nan
        ax.plot(100 * xN, G, color=COLORS[p.label], lw=3, label=NAMES[p.label])
    ax.plot(100 * c[0], 0, "o", color="black", ms=11, zorder=5)
    ax.axhline(0, color="black", lw=1.2, ls="--", zorder=0)
    ax.set_xlim(0, 30); ax.set_ylim(ZLO, ZHI)
    ax.set_xlabel("N (at.%)"); ax.set_title(f"C = {100*c[1]:.2f} at.%: {NAMES[l]} touches", fontsize=18)
axs[0].set_ylabel("G − tangent plane (kJ/mol)")
fig.legend(handles=axs[0].get_lines()[:4], loc="upper center", ncol=4, frameon=False, fontsize=17, bbox_to_anchor=(0.5, 0.93))
fig.suptitle(f"Gibbs energies at {T:.0f} K, measured from the α + γ′ + ε tangent plane", fontsize=21)
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(os.path.join(FIG, "fe_n_c_gibbs_fixed_carbon.png"), dpi=130, facecolor="white")
print("done")
