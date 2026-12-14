# firn-percolation

Does capillarity matter for meltwater in layered firn? This repository compares the **Richards equation** (capillarity
and gravity) with a **gravity-only** percolation scheme (capillarity neglected, as in many intermediate-complexity firn
models) on three 1D columns of temperate firn.

![Water content at the end of the melt and outflow at 3 m](figures/01_layered_firn.png)

## Set-up

| | |
|---|---|
| Firn | 0 °C (no refreezing), 450 kg/m³, 3 m deep, 1 cm cells |
| Forcing | meltwater input 20 mm/day for 10 days, then 10 days without melt |
| Initial and boundary conditions | pressure head −1 m; free drainage at the base |
| Column A | homogeneous firn, grains 1 mm |
| Column B | fine firn (0.4 mm) down to 1.2 m over coarse firn (2 mm) |
| Column C | firn of 1 mm with a 10 cm ice layer at 1.2 m, conductivity 1e-8 m/s (assumed) |

**Where the constants come from**

- Water retention: van Genuchten with Yamaguchi et al. (2012, Ann. Glaciol. 53(61)):
  α = 4.4e6 (ρ/d)^−0.98 (1/m), n = 1 + 2.7e-3 (ρ/d)^0.61, θr = 0.02, θs = 0.9 × porosity.
- Permeability: Calonne et al. (2012, The Cryosphere 6, 939–951): k = 3.0 r² exp(−0.0130 ρ), with the equivalent
  sphere radius r taken as d/2.
- Saturated conductivity Ks = k ρw g / μ with the viscosity of water at 0 °C (μ = 1.792e-3 Pa s).
- Unsaturated conductivity: Mualem (1976), tortuosity 0.5.
- Ice layer: the relations above are fitted on snow and do not hold for ice, so the layer gets a fixed conductivity of
  1e-8 m/s (about 1 mm/day) and θs = 0.9 × (1 − 870/917).

**Numerics.** Mixed-form Richards equation, modified Picard iteration (Celia et al., 1990, Water Resour. Res. 26),
finite volumes with the arithmetic mean conductivity at cell faces, adaptive time step. Gravity-only: explicit upwind
routing of K(θ), with the flux into a cell limited by its free pore space.

## Results

| Column (Richards / gravity-only) | Breakthrough at 3 m (day) | Stored above 1.2 m at day 10 (mm) | Outflow by day 20 (mm) |
|---|---|---|---|
| A. Homogeneous | 1.5 / 1.5 | 11 / 11 | 197 / 197 |
| B. Fine over coarse | 3.7 / 1.6 | 60 / 18 | 163 / 196 |
| C. Ice layer | none / none | 174 / 192 | 57 / 9 |

- **A.** Both schemes agree within 1 %: coarse firn holds little capillary water.
- **B.** The fine firn holds water until it nearly saturates at the interface (capillary barrier): breakthrough is
  delayed from 1.6 to 3.7 days, and 3.3 times more water is stored above the interface at the end of the melt.
- **C.** Both schemes perch water above the ice layer, but with Richards the leakage is driven by the head of the
  perched water and the suction below: 57 mm cross the layer in 20 days, against 9 mm with unit-gradient routing.

**Checks.** Steady infiltration: the Richards water content at 1.5 m (0.029483) equals the exact value where
K(θ) equals the input. Water balance closed to 0.06 mm out of 200 mm. Halving the cell size moves the breakthrough
time of column B from 3.67 to 3.72 days (1.4 %).

**Limits.** Isothermal, no refreezing or latent heat; 1D, so no lateral or preferential flow; hydraulic relations
fitted on seasonal snow; r = d/2 assumed.

## Run

```bash
pip install -r requirements.txt
python 01_layered_firn.py   # about 7 minutes; writes results/
python 02_figure.py         # writes figures/
pytest -q                   # fast checks, about 15 s
```

| File | Content |
|---|---|
| `firn.py` | hydraulic properties, Richards solver, gravity-only scheme |
| `01_layered_firn.py` | the three columns, both schemes, checks |
| `02_figure.py` | figure |
| `tests/test_firn.py` | parameters, steady infiltration, water balance, capillary barrier |

## References

- Calonne, N., et al. (2012). 3-D image-based numerical computations of snow permeability. *The Cryosphere*, 6, 939–951.
- Celia, M. A., Bouloutas, E. T., & Zarba, R. L. (1990). A general mass-conservative numerical solution for the
  unsaturated flow equation. *Water Resources Research*, 26(7), 1483–1496.
- Mualem, Y. (1976). A new model for predicting the hydraulic conductivity of unsaturated porous media.
  *Water Resources Research*, 12(3), 513–522.
- Yamaguchi, S., et al. (2012). Water retention curve of snow with different grain sizes. *Annals of Glaciology*,
  53(61), 6–12.

Author: Abdoul Latif Intchi Roufai, MIT License.
