# Radial Temperature in a Fuel Rod by Finite Elements (Fuel, Gap, Cladding)

A 1-D finite element code for steady radial heat conduction in an infinitely long fuel element
with a gas gap, checked node by node against the exact solution for a prescribed clad surface
temperature and for convective cooling.

> NEM 493 Project III, Hacettepe University, Department of Nuclear Engineering.

## Problem

A uniform volumetric source heats the fuel; the cladding has no source and the gap is a
thermal conductance between the fuel surface and the clad inner surface. Conductivities are
constant in each solid.

| Parameter | Value |
|:--|:--|
| Fuel radius R<sub>f</sub> | 4.096 mm |
| Gap / clad thickness | 0.084 mm / 0.57 mm (R<sub>ci</sub> = 4.180 mm, R<sub>co</sub> = 4.750 mm) |
| k<sub>fuel</sub> / k<sub>clad</sub> | 2.163 / 13.85 W/m-K |
| h<sub>gap</sub> / h<sub>coolant</sub> | 5700 / 34000 W/m²-K |
| q‴ | 847 MW/m³ |
| Case 1 | T(R<sub>co</sub>) = 365.4 °C |
| Case 2 | Convection to a coolant at T<sub>b</sub> = 321.4 °C |

## Method

| Item | Choice |
|:--|:--|
| Weak form | Conduction equation multiplied by 2πr, so every term is a heat rate per unit length (W/m) |
| Elements | Linear, uniform in the fuel and in the cladding; r kept inside the element integrals, which are evaluated exactly |
| Gap | Two-node conductance element, H<sub>gap</sub> = 2πR<sub>f</sub>h<sub>gap</sub> (referred to the fuel surface) |
| Case 1 | Dirichlet node; the boundary heat rate Q<sub>N</sub> is recovered from the last equation |
| Case 2 | 2πR<sub>co</sub>h added to K<sub>NN</sub>, 2πR<sub>co</sub>hT<sub>b</sub> in Q<sub>N</sub> |
| Reference | Exact piecewise solution (parabolic in the fuel, logarithmic in the cladding) |
| Refinement | n<sub>fuel</sub> = 2 to 128 elements, n<sub>clad</sub> = n<sub>fuel</sub>/2 |

## Key Results

| Quantity | Value |
|:--|:--|
| Center-line temperature (exact, Case 1) | 2377.73 °C |
| Drops across fuel / gap / cladding | 1642.43 / 304.33 / 65.58 K |
| Clad surface temperature, Case 2 (exact) | 365.39 °C, 0.0053 K below the Case 1 value |
| Largest nodal error, 4 + 2 elements | 57.33 K (2.41%) at the center line |
| Nodes from the fuel surface outward, 4 + 2 elements | within 0.023 K |
| Center-line error, 128 + 64 elements | 0.114 K |
| Heat leaving through R<sub>co</sub> | 44642.98 W/m = q‴πR<sub>f</sub>² in both cases |

<p align="center">
  <img src="figures/fig_profile.png" width="48%" alt="Exact and finite element temperature profiles">
  <img src="figures/fig_error_r.png" width="48%" alt="Nodal error against radius for four meshes">
</p>

The prescribed 365.4 °C is what this coolant would produce anyway, so the two cases give the
same rod temperatures to within 0.0053 K. Case 2 returns the clad surface temperature exactly,
because the convective term carries the whole source, and the errors at the other nodes are
identical to Case 1.

The error sits almost entirely in the fuel. Summing the element equations shows that fuel
element m overpredicts its own temperature drop by q‴h²/[24k<sub>f</sub>(m − ½)], so the
innermost element carries about 60% of the center-line error on the 4-element mesh. The sum of
these terms grows like ln n, which is why the observed order climbs only from 1.67 to 1.85 and
the error falls as h² ln(1/h). In the cladding the error is second order and three to four
orders of magnitude smaller. The derivation and the full tables are in the
[project report](docs/NEM493_Project3_Report.pdf).

<p align="center">
  <img src="figures/fig_convergence.png" width="55%" alt="Center-line error against fuel element size">
</p>

## Running

```bash
pip install numpy matplotlib
python nem493_p3.py   # matrices, nodal comparison and mesh refinement for both cases
python plot_p3.py     # figures/
```

## Repository Contents

| Path | Description |
|:--|:--|
| `nem493_p3.py` | Finite element and exact solutions for both cases (listed in the report appendix) |
| `plot_p3.py` | Figures used in the report |
| `figures/` | Temperature profile, nodal error and convergence plots |
| `docs/NEM493_Project3_Report.pdf` | Project report |

## Author

**Emre Sakarya**, Nuclear Engineering, Hacettepe University (Student ID: 2230386062).
