# Fe–N Phase Diagram from Scratch (CALPHAD)

![method](https://img.shields.io/badge/method-CALPHAD-blue)
![validated](https://img.shields.io/badge/invariant%20reactions-within%200.5%20K-success)
![python](https://img.shields.io/badge/code-Python-orange)

Nitriding hardens steel by diffusing nitrogen into iron. Which phases form at the surface
(ferrite, γ′-Fe₄N or ε-Fe₃N) is set by the Fe–N phase diagram. This repository computes that
diagram with the CALPHAD method, in about 150 lines of Python and without commercial
software: Gibbs energy models for each phase, chemical potentials, common
tangents and a convex-hull search for the stable phases.

The model reproduces the three invariant reactions of the published assessment to within
**0.5 K** and **0.06 at.% N**.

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

## Run

```bash
pip install -r requirements.txt
python scripts/make_figures.py
```

This takes a few seconds. It prints the invariant reactions and writes the figures to
`figures/` and the tables to `results/`.

## Files

| path | contents |
|---|---|
| `src/fe_n.py` | Gibbs energy models, chemical potentials, two- and three-phase equilibria, convex hull |
| `scripts/make_figures.py` | phase diagram, Gibbs energy curves and tables |
| `results/phase_boundaries.csv` | every phase boundary from 600 to 1200 K in 2 K steps |
| `results/invariant_reactions.csv` | invariant reactions compared with the assessment and experiment |

## Reference

H. Göhring, O. Fabrichnaya, A. Leineweber, E. J. Mittemeijer, *Thermodynamics of the Fe-N and
Fe-N-C systems: the Fe-N and Fe-N-C phase diagrams revisited*, Metallurgical and Materials
Transactions A **47** (2016) 6173, doi:10.1007/s11661-016-3731-0. The experimental values are those compiled in its
Table III.

## Author

Tariq Ali, Computational Materials Science Lab, School of Materials Science and Engineering,
Kookmin University, Seoul.
