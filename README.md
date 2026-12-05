# Fe–N and Fe–N–C Phase Diagrams from Scratch (CALPHAD)

![method](https://img.shields.io/badge/method-CALPHAD-blue)
![validated](https://img.shields.io/badge/6%20invariant%20reactions-within%200.5%20K-success)
![python](https://img.shields.io/badge/code-Python-orange)

Nitriding hardens steel by diffusing nitrogen into iron. Which phases form at the surface
(ferrite, γ′-Fe₄N or ε-Fe₃N) is set by the Fe–N phase diagram. This repository computes that
diagram with the CALPHAD method, in about 150 lines of Python and without commercial
software: Gibbs energy models for each phase, chemical potentials, common
tangents and a convex-hull search for the stable phases.

The model reproduces the three invariant reactions of the published assessment to within
**0.5 K** and **0.06 at.% N**. It is then extended to the ternary **Fe–N–C** system used in
nitrocarburising, where it reproduces the three four-phase reactions to within **0.5 K** and
shows the Gibbs energy surfaces that decide which phases form.

<p align="center"><img src="figures/fe_n_phase_diagram.png" width="95%"></p>
<p align="center"><em>Metastable Fe–N phase diagram (N₂ gas suppressed, as in nitriding). Left: the nitrogen-poor corner, magnified. Diamonds: experimental invariant points.</em></p>

## Model

Each phase is described by a two-sublattice model, with Fe on the first sublattice and N or
vacancies on the second:

| phase | structure | sublattices | max. N |
|---|---|---|---|
| α-Fe, ferrite | BCC | (Fe)₁(N,Va)₃ | 75 at.% |
| γ-Fe, austenite | FCC | (Fe)₁(N,Va)₁ | 50 at.% |
| γ′-Fe₄N | ordered FCC | (Fe)₄(N,Va)₁ | 20 at.% |
| ε-Fe₃N | HCP | (Fe)₁(N,Va)₀.₅ | 33 at.% |

For a phase (Fe)ₐ(N,Va)꜀ with site fraction y of nitrogen on the second sublattice, the Gibbs
energy per formula unit is

```math
\Large G = y\,G_{\mathrm{Fe:N}} + (1-y)\,G_{\mathrm{Fe:Va}}
+ c\,RT\big[y\ln y + (1-y)\ln(1-y)\big]
+ y(1-y)\sum_k L_k\,(2y-1)^k + G_{\mathrm{mag}}
```

and per mole of atoms it is divided by a + c y. Composition and site fraction are related by

```math
\Large x_{\mathrm{N}} = \frac{c\,y}{a + c\,y}
```

The magnetic contribution of α and γ uses the Hillert–Jarl expression

```math
\Large G_{\mathrm{mag}} = RT \ln(\beta + 1)\, g(T/T_C)
```

Two phases are in equilibrium when the chemical potentials of Fe and N are equal in both,

```math
\Large \mu_{\mathrm{Fe}} = G - x\,\frac{dG}{dx}, \qquad
\mu_{\mathrm{N}} = G + (1-x)\,\frac{dG}{dx}
```

which is the common-tangent construction. Three-phase invariant reactions solve these
conditions in three phases at once, with temperature as the fourth unknown. The stable phases
at each temperature are found from the lower convex hull of all Gibbs energy curves, and every
boundary is then refined by solving the tangent equations.

All parameters, the unary functions (SGTE) and the Fe–N interaction terms, are taken from the
published assessment by Göhring *et al.* (2016).

## Validation

Invariant reactions in the Fe–N system:

| reaction | quantity | this code | Göhring *et al.* (2016) | experiment |
|---|---|---|---|---|
| γ → α + γ′ (eutectoid) | T | **864.6 K** | 865 K | 865 K |
| | N in α | **0.39 at.%** | 0.39 | 0.40 |
| | N in γ | **8.97 at.%** | 9.0 | 8.8 |
| | N in γ′ | **19.18 at.%** | 19.2 | 19.3 |
| ε → γ + γ′ (eutectoid) | T | **922.6 K** | 923 K | 923 K |
| | N in γ | **9.74 at.%** | 9.7 | 10.3 |
| | N in γ′ | **19.11 at.%** | 19.1 | 19.3 |
| | N in ε | **16.36 at.%** | 16.3 | 15.9 |
| ε ⇌ γ′ (congruent) | T | **964.2 K** | 964 K | 953 K |
| | N | **19.58 at.%** | 19.6 | 19.5 |

- The code agrees with the published model to within its quoted precision for every
  temperature and composition.
- Experiment and model agree within 0.6 at.% N and, for the eutectoids, within 1 K.
- The largest difference from experiment is the congruent point, 11 K. This is a property of
  the assessment, not of the implementation.
- As an independent check, the α/γ′ boundary at 813 K is 0.276 at.% N here and 0.274 at.% N
  in Thermo-Calc (TCFE12).

## Nitriding temperatures

<p align="center"><img src="figures/gibbs_energy_813K.png" width="62%"></p>

At 813 K (540 °C) the α and γ′ curves share a common tangent, as do γ′ and ε. They set the
phase sequence at a nitrided surface, from core to surface: **ferrite → γ′-Fe₄N → ε-Fe₃N**.
Austenite is metastable at this temperature.

| T | N in α at the α/γ′ boundary | γ′ range | N in ε at the γ′/ε boundary |
|---|---|---|---|
| 723 K (450 °C) | 0.14 at.% (0.035 wt.%) | 19.74–19.96 at.% | 26.1 at.% |
| 773 K (500 °C) | 0.21 at.% (0.052 wt.%) | 19.59–19.94 at.% | 25.5 at.% |
| 813 K (540 °C) | 0.28 at.% (0.069 wt.%) | 19.43–19.92 at.% | 24.9 at.% |
| 853 K (580 °C) | 0.36 at.% (0.091 wt.%) | 19.24–19.90 at.% | 24.2 at.% |

- Ferrite dissolves very little nitrogen: under 0.1 wt.% over the whole nitriding range.
  This is why nitrides form at the surface so readily.
- γ′-Fe₄N is nearly a line compound, 0.2–0.7 at.% wide, just below its ideal 20 at.%.

## Fe–N–C: nitrocarburising

In nitrocarburising, carbon is added together with nitrogen. Carbon shares the interstitial
sublattice with nitrogen, so every phase becomes (Fe)ₐ(N,C,Va)꜀, and cementite θ-Fe₃C,
(Fe)₃(C,Va)₁, enters. The Gibbs energy gains carbon end-members and C–N, C–Va and N–Va
interaction terms. The chemical potentials follow from the analytical derivatives of G with
respect to the site fractions:

```math
\Large \mu_{\mathrm{N}} = \frac{1}{c}\frac{\partial G}{\partial y_{\mathrm{N}}}, \qquad
\mu_{\mathrm{C}} = \frac{1}{c}\frac{\partial G}{\partial y_{\mathrm{C}}}, \qquad
\mu_{\mathrm{Fe}} = \frac{1}{a}\Big(G - y_{\mathrm{N}}\frac{\partial G}{\partial y_{\mathrm{N}}} - y_{\mathrm{C}}\frac{\partial G}{\partial y_{\mathrm{C}}}\Big)
```

Here the derivatives are taken with the vacancy fraction fixed by
$y_{\mathrm{Va}} = 1 - y_{\mathrm{N}} - y_{\mathrm{C}}$. The stable phases follow from the
lower convex hull of all Gibbs energy surfaces over the (x_N, x_C) plane: phases that touch a
common tangent plane are in equilibrium. Four-phase invariant
reactions are solved directly: equal μ_Fe, μ_N and μ_C in all phases, with temperature as an
unknown.

<p align="center"><img src="figures/fe_n_c_gibbs_surfaces.gif" width="62%"></p>
<p align="center"><em>Gibbs energy surfaces of the four Fe–N–C phases at 853 K, measured from the tangent plane of the α + γ′ + ε equilibrium. The stable phases touch the plane at the corners of the black three-phase triangle; every other composition lies above it.</em></p>

<p align="center"><img src="figures/fe_n_c_gibbs_fixed_carbon.png" width="100%"></p>
<p align="center"><em>Sections through the surfaces at the carbon contents of the three triangle corners. In each panel one phase touches zero (●): ferrite at 0.34 at.% N, γ′ at 18.39 at.% N and ε at 15.13 at.% N.</em></p>

| reaction | this code | Göhring *et al.* (2016) | experiment |
|---|---|---|---|
| U1: γ + θ ⇌ α + ε | **872.6 K** | 873 K | 868–873 K |
| E1: γ ⇌ α + γ′ + ε | **856.8 K** | 857 K | 853–863 K |
| U2: α + ε ⇌ γ′ + θ | **839.5 K** | 839 K | 842 ± 2 K |

- All three four-phase reactions agree with the published model to within 0.5 K. They
  converge with residuals below 10⁻¹⁰ J/mol.
- U1 and E1 fall inside the experimental ranges; U2 is 2.5 K below the measured value, the
  same as in the published model.
- At 853 K (580 °C) ferrite, γ′ and ε coexist, with γ′ at 0.85 at.% C and ε at 4.66 at.% C.
  Carbon dissolves far more readily in ε than in γ′, so adding carbon lowers the ε surface and
  stabilises ε. This is why nitrocarburising gives thick ε compound layers.
- Austenite lies only 0.02 kJ/mol above the tangent plane at 0.85 at.% C: close to stable.
  At 893 K it becomes stable, as in the binary above the 865 K eutectoid.

## Run

```bash
pip install -r requirements.txt
python scripts/make_figures.py
python scripts/make_ternary_figures.py
python scripts/make_free_energy_figures.py
```

The binary diagram takes a few seconds, the ternary invariants about a minute and the
free-energy figures about two minutes. Both scripts
print their invariant reactions and write the figures to `figures/` and the tables to
`results/`.

## Files

| path | contents |
|---|---|
| `src/fe_n.py` | Fe–N: Gibbs energy models, chemical potentials, two- and three-phase equilibria, convex hull |
| `src/fe_n_c.py` | Fe–N–C: ternary sublattice models, analytical chemical potentials, 3D convex hull, four-phase equilibria |
| `scripts/make_figures.py` | Fe–N phase diagram, Gibbs energy curves and tables |
| `scripts/make_ternary_figures.py` | Fe–N–C four-phase invariant reactions |
| `scripts/make_free_energy_figures.py` | Fe–N–C Gibbs energy surfaces (PNG and rotating GIF) and sections at fixed carbon |
| `results/phase_boundaries.csv` | every phase boundary from 600 to 1200 K in 2 K steps |
| `results/invariant_reactions.csv` | Fe–N invariant reactions compared with the assessment and experiment |
| `results/ternary_invariant_reactions.csv` | Fe–N–C four-phase reactions with phase compositions |

## Reference

H. Göhring, O. Fabrichnaya, A. Leineweber, E. J. Mittemeijer, *Thermodynamics of the Fe-N and
Fe-N-C systems: the Fe-N and Fe-N-C phase diagrams revisited*, Metallurgical and Materials
Transactions A **47** (2016) 6173, doi:10.1007/s11661-016-3731-0. The experimental values are those compiled in its
Tables III and IV.

## Author

Tariq Ali, Computational Materials Science Lab, School of Materials Science and Engineering,
Kookmin University, Seoul.
