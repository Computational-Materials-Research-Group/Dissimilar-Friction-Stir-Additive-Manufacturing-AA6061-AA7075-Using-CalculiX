# Dissimilar Friction Stir Additive Manufacturing (AA6061 / AA7075) Using CalculiX

<p align="center">
  <img src="https://img.shields.io/badge/CalculiX-2.24-blue?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/FSAM-Dissimilar%20Al-orange?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/AA6061%20%2F%20AA7075-Aluminium-silver?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Thermo--Mechanical-Sequential-red?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Mesh%20Convergence-GCI-purple?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Residual%20Stress-Elasto--Plastic-darkgreen?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/ParaView-PVD%20Animation-green?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey?style=for-the-badge"/>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25506873"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25506873-1682D4?style=for-the-badge&logo=zenodo&logoColor=white" alt="DOI"/></a>
</p>

<p align="center">
  A <b>fully scripted, open-source process model</b> of <b>dissimilar
  friction stir additive manufacturing (FSAM)</b>. Four 3 mm plates of
  <b>AA6061-T6</b> and <b>AA7075-T6</b> are stacked and joined by three
  friction stir lap passes. The model computes the <b>moving-tool thermal
  cycles</b>, the <b>reheating of buried interfaces</b>, and the
  <b>residual stress and distortion</b> after clamp release. A <b>four-level
  mesh convergence study</b> (Grid Convergence Index) backs the results.
  The model exports a <b>ParaView animation</b> with the tool visible.
</p>

<img width="3840" height="2160" alt="fsam calculix" src="https://github.com/user-attachments/assets/3f43517e-9c55-47b9-8f4d-220ed4e90525" />


---

## Concept

**Friction stir additive manufacturing** builds a part layer by layer from
plates without melting the metal. Each new plate is placed on the stack and
joined to it by a friction stir lap pass. The rotating tool heats the
material by friction and plastic work to roughly 0.8–0.9 of the solidus.
It then stirs the new plate into the one below.

**Dissimilar builds** alternate two alloys, here precipitation-hardened
AA6061 and AA7075. This gives a layered, functionally graded structure. Each
new pass also reheats every layer below it. The buried interfaces therefore
see several thermal cycles, so the lower layers soften and coarsen more than
the top. Each pass leaves a tensile residual stress in the weld zone,
balanced by compression in the flanks.

This repository is a compact testbed for that problem. One Python module
writes the complete CalculiX model: geometry, mesh, materials, moving heat
source, plate activation and boundary conditions, at any of four mesh
levels. A driver runs the thermal and stress analyses. Post-processing
scripts run the mesh convergence study and build a ParaView animation of the
build, with a moving tool.

| Aspect | Description |
|---|---|
| Process | Friction stir additive manufacturing, 3 lap passes, 4 plates |
| Stack | AA6061 / AA7075 / AA6061 / AA7075, 3 mm plates, 200 × 150 mm |
| Reference process | Venkit et al. 2022, *Materials* 15, 7369 |
| Heat source | Schmidt–Hattel analytical friction model, shoulder flux q ∝ r + pin volume source |
| Plate activation | `*MODEL CHANGE`: plates switched on at their pass |
| Thermal analysis | Transient heat transfer, DC3D8 |
| Stress analysis | Sequentially coupled quasi-static elasto-plastic, C3D8 |
| Symmetry | Half model about the weld centreline |
| Mesh study | 4 levels (L1–L4), refinement ≈ 1.5 per level, GCI (Celik et al. 2008) |
| Solver | CalculiX `ccx` 2.24 (SPOOLES for heat transfer, iterative Cholesky for stress) |
| Output | `.frd` converted to `.vtu` / `.pvd` (results + tool); CSV convergence tables |

---

## Process Sequence

```
  Stage A  MESH        structured hexahedral half model, graded across the weld,
                       4 plates, levels L1 (coarse) to L4 (fine)
  Stage B  PASS 1      plate 2 (AA7075) on plate 1 (AA6061): 1100 rpm, 50 mm/min
                       tool x = 20 -> 180 mm in 4 mm steps, then 900 s cooling
  Stage C  PASS 2      plate 3 (AA6061) switched on, welded: 1200 rpm, 40 mm/min
                       then 900 s cooling
  Stage D  PASS 3      plate 4 (AA7075) switched on, welded: 1100 rpm, 50 mm/min
                       then 900 s cooling
  Stage E  STRESS      nodal temperatures of every thermal step -> static
                       elasto-plastic steps; clamps released in a final step
  Stage F  OUTPUT      GCI tables; .vtu frames + series.pvd + moving tool.pvd
```

---

## Geometry

```
      z (build height)
      |                 tool: shoulder R = 12 mm, pin r = 4 -> 3 mm, 4 mm long
      |                       ___|___
      |                      |_______|   20 kN, 1100-1200 rpm
      |                         \_/      pin reaches 1 mm into the plate below
      |  +-------------------------------------------------+  z = 12  plate 4  AA7075
      |  +-------------------------------------------------+  z =  9  plate 3  AA6061
      |  +-------------------------------------------------+  z =  6  plate 2  AA7075
      |  +-------------------------------------------------+  z =  3  plate 1  AA6061
      |  ###################  steel anvil  ##################  z =  0
      +----------------------------------------------------------- y (across weld)
      -75 mm (clamp)            y = 0 (weld centreline)            +75 mm (clamp)

  Plates:   200 mm (x, welding direction) x 150 mm (y) x 3 mm (z), 4 plates
  Modelled: half model y >= 0, symmetry plane y = 0
  Tool path: x = 20 -> 180 mm along y = 0, one pass per added plate
```

---

## Physics

### Heat transfer (transient)

```
  rho c_p dT/dt = div(k grad T)                    in the active plates
  -k dT/dn = h (T - T_amb)                          on free faces and the anvil face
```

### Friction heat source (Schmidt, Hattel and Wert 2004)

```
  omega   = 2 pi rpm / 60
  tau     = mu p,           p = F / (pi R_s^2)
  Q_sh    = 2/3 pi omega tau (R_s^3 - R_p^3)        shoulder, surface flux q(r) = omega tau r
  Q_pin   = 2/3 pi omega tau (R_p^3 + 3 R_p^2 H_p)  pin, uniform volume source
  Q_model = HEAT_SCALE (Q_sh + Q_pin)               HEAT_SCALE = 0.185 (calibrated)
```

The ideal Coulomb-friction heat (μ = 0.4 over the whole shoulder) gives
peaks of about 2300 °C. It ignores the flow-stress limit on the contact
shear and the heat lost into the tool. `HEAT_SCALE` sets the stir-zone peak
to about 0.9 of the AA7075 solidus. This is a **calibration, not a
prediction**: replace it with measured temperatures or torque where you have
them.

### Elasto-plasticity (sequentially coupled)

```
  div(sigma) = 0,   eps = eps_e + eps_p + alpha(T) (T - 25 degC)
  von Mises yield, sigma_y(T), isotropic hardening (tabulated in *PLASTIC)
```

### Boundary conditions

| Node / face set | Region | Constraint |
|---|---|---|
| `NSYM` | Weld centreline plane y = 0 | u_y = 0 (symmetry) |
| `NBOT` | Bottom face of plate 1 (anvil) | u_z = 0 |
| `NCLAMP` | Outer edge y = 75 mm | u_x = u_y = u_z = 0 during welding, released at the end |
| `NX0` | One corner node | u_x = 0 after release (rigid-body only) |
| Bottom face | Contact with anvil | h = 500 W/m²K, 25 °C |
| Free faces | Top of current plate, sides, ends | h = 15 W/m²K, 25 °C |
| Top plate faces under the shoulder | Friction | surface flux q ∝ r, R_p < r ≤ R_s |
| Elements inside the pin | Friction and plastic work | uniform volume flux |

---

## Material Properties

Approximate temperature-dependent handbook values. These are assumed inputs:
replace them in `fsam_model.py` with your own data for quantitative work.

| Property (25 °C → 500 °C) | AA6061-T6 | AA7075-T6 | Unit |
|---|---|---|---|
| Density | 2700 | 2810 | kg/m³ |
| Conductivity | 167 → 197 | 130 → 170 | W/m K |
| Specific heat | 896 → 1150 | 960 → 1200 | J/kg K |
| Young's modulus | 68.9 → 15 | 71.7 → 25 | GPa |
| Poisson's ratio | 0.33 | 0.33 | n/a |
| Thermal expansion | 23.4 → 28.0 | 23.6 → 28.0 | 10⁻⁶/K |
| Yield stress | 276 → 12 | 503 → 15 | MPa |
| Hardening | 1.25 σ_y + 5 at ε_p = 0.05; 1.4 σ_y + 10 at 0.5 | same | MPa |

---

## Model Parameters

### Process (Venkit et al. 2022)

| Parameter | Symbol | Default | Unit |
|---|---|---|---|
| Plate thickness | `t_plate` | 3 | mm |
| Number of plates | `n_plates` | 4 | n/a |
| Shoulder radius | `R_shoulder` | 12 | mm |
| Pin radius (mean of 4 → 3 mm taper) | `R_pin` | 3.5 | mm |
| Pin length | `H_pin` | 4 | mm |
| Axial force | `F_axial` | 20 | kN |
| Friction coefficient | `mu` | 0.4 | n/a |
| Rotation / traverse, AA7075 on top | `PASSES` | 1100 / 50 | rpm / mm/min |
| Rotation / traverse, AA6061 on top | `PASSES` | 1200 / 40 | rpm / mm/min |
| Tool path | `x_start`, `x_end` | 20 → 180 | mm |

### Thermal

| Parameter | Symbol | Default | Unit |
|---|---|---|---|
| Heat calibration factor | `HEAT_SCALE` | 0.185 | n/a |
| Free-surface convection | `H_FREE` | 15 | W/m²K |
| Anvil contact conductance | `H_ANVIL` | 500 | W/m²K |
| Ambient temperature | `T_AMB` | 25 | °C |
| Cooling between passes | `tcool` | 900 | s |

### Numerical

| Parameter | Location | Default |
|---|---|---|
| Tool advance per step | `--dstep` | 4 mm |
| Thermal increment (initial, min, max) | `*HEAT TRANSFER` | dt/2, dt/5000, dt/2 |
| Stress increment (initial, min, max) | `*STATIC` | 0.25, 1e-5, 0.5 |
| Displacement residual control | `*CONTROLS, FIELD` | 0.02, 0.05 |
| Time-incrementation controls | `*CONTROLS, TIME INCREMENTATION` | 8, 10, 9, 40, 12, 4, , 20 |
| Stress solver | `*STATIC, SOLVER=` | ITERATIVE CHOLESKY |

All parameters are set at the top of `fsam_model.py`.

---

## Derived Design Values (computed from the default inputs)

These follow directly from the parameters above. They are **not**
simulation results.

| Quantity | Value |
|---|---|
| Shoulder contact pressure p = F / πR_s² | 44.2 MPa |
| Contact shear stress τ = μp | 17.7 MPa |
| Ideal heat input, 1100 / 1200 rpm | 8.0 / 8.7 kW |
| Heat input in the model (× 0.185), 1100 / 1200 rpm | 1.48 / 1.61 kW |
| Time per 4 mm tool step, 50 / 40 mm/min | 4.8 / 6.0 s |
| Weld time per pass (160 mm), 50 / 40 mm/min | 192 / 240 s |
| Tool positions per pass | 41 |
| Analysis steps, thermal / stress | 126 / 127 |
| Total process time (3 passes + cooling) | 3339.6 s |
| Build height after 3 passes | 12 mm |

---

## Mesh and Convergence

| Level | Near-weld element (x × y × z) | h = (ΔxΔyΔz)^1/3 | Nodes | Elements |
|---|---|---|---|---|
| L1 | 4 × 2 × 1.5 mm | 2.29 mm | 6,885 | 5,600 |
| L2 | 2.67 × 1.33 × 1 mm | 1.53 mm | 21,736 | 18,900 |
| L3 | 2 × 1 × 0.75 mm | 1.14 mm | 49,793 | 44,800 |
| L4 | 1.33 × 0.67 × 0.5 mm | 0.76 mm | 162,325 | 151,200 |

The mesh is finest within 16 mm of the weld centreline and grows
geometrically towards the clamped edge. Only the mesh changes between
levels: the heat input and tool step are the same on all four.

<img width="900" alt="mesh convergence" src="images/fig_mesh_convergence.png" />

### Thermal model, GCI from L2–L3–L4 (mean over x = 60–140 mm)

| Peak temperature | L2 | L3 | L4 | Extrapolated | GCI (fine) |
|---|---|---|---|---|---|
| Plate 1/2 interface | 467.7 °C | 461.8 °C | 463.4 °C | 463.7 °C | 0.09 % |
| Plate 2/3 interface | 486.9 °C | 475.4 °C | 476.9 °C | 477.0 °C | 0.03 % |
| Plate 3/4 interface | 423.6 °C | 413.6 °C | 414.9 °C | 415.0 °C | 0.03 % |
| Top surface | 349.1 °C | 343.5 °C | 345.0 °C | 345.3 °C | 0.11 % |
| y = 16 mm, z = 6 mm | 318.3 °C | 318.2 °C | 318.4 °C | 318.7 °C | 0.11 % |

### Stress model, GCI from L1–L2–L3 (mean over x = 60–140 mm, centreline)

| Residual quantity | L1 | L2 | L3 | Extrapolated | GCI (fine) |
|---|---|---|---|---|---|
| σ_xx, plate 1 mid-thickness | 100.5 MPa | 80.1 MPa | 74.1 MPa | 68.4 MPa | 9.6 % |
| σ_xx, plate 2 mid-thickness | 158.1 MPa | 132.5 MPa | 129.0 MPa | 127.7 MPa | 1.3 % |
| σ_xx, plate 3 mid-thickness | 107.1 MPa | 104.8 MPa | 110.6 MPa | 112.4 MPa | 1.9 % |
| σ_xx, plate 4 mid-thickness | 159.9 MPa | 170.6 MPa | 166.6 MPa | 163.2 MPa | 2.6 % |
| σ_xx, top surface | 159.1 MPa | 169.6 MPa | 171.4 MPa | 172.3 MPa | 0.6 % |
| Tensile-zone half width, top | 16.9 mm | 17.3 mm | 17.2 mm | 17.2 mm | 0.2 % |
| Max von Mises (x = 60–140 mm) | 268.1 MPa | 271.5 MPa | 273.1 MPa | 277.3 MPa | 1.9 % |
| Max displacement | 0.572 mm | 0.586 mm | 0.588 mm | 0.589 mm | 0.2 % |

* **Converged:** temperatures to < 0.5 % between L3 and L4. Stresses in
  plates 2–4, the tensile-zone width, peak von Mises stress and distortion
  are within 3 % (GCI ≤ 2.6 %).
* **Not fully converged:** the plate 1 (bottom) centreline stress (GCI
  ≈ 10 %). Treat the L3 value as an upper estimate.
* **No L4 stress run:** at about 490k unknowns it would take more than 6 h
  on 2 cores.

---

## Results

Thermal results from mesh L4, stress results from mesh L3.

<img width="900" alt="thermal cycles" src="images/fig_thermal_cycles_peak_section.png" />

### Thermal

| Quantity | Value |
|---|---|
| Peak temperature, plate 1/2 interface | 463.4 °C |
| Peak temperature, plate 2/3 interface (hottest point of the build) | 476.9 °C |
| Peak temperature, plate 3/4 interface | 414.9 °C |
| Peak temperature, final top surface | 345.0 °C |
| Peak at 16 mm from the centreline, z = 6 mm (heat-affected zone) | 318.4 °C |

Each new pass reheats the interfaces below it, consistent with the coarser
grains and lower hardness toward the bottom reported by Venkit et al. (2022).
The hottest point is the AA7075 layer under the AA6061 pass. On L4 it sits
at about the AA7075 solidus, slightly above the 0.9 × solidus target used to
calibrate `HEAT_SCALE` on an earlier mesh.

<img width="900" alt="residual stress" src="images/fig_residual_stress.png" />

### Residual stress (after cooling and clamp release, section x = 100 mm)

| Quantity | Value |
|---|---|
| σ_xx at the centreline, plate 1 / 2 / 3 / 4 mid-thickness | 89 / 145 / 119 / 174 MPa |
| Compressive minimum outside the shoulder (12–25 mm), mid-thickness | −59 to −76 MPa |
| Maximum displacement | 0.59 mm |

### What to look for

| Field | Expected behaviour |
|---|---|
| `Temperature_C` | Hot spot travelling along the centreline, three times; stack grows by 3 mm per pass |
| `PeakTemperature_C` | Basin-shaped region under the tool, deepest at the plate 2/3 interface |
| `S11_longitudinal_MPa` | Tensile band 2 × 17 mm wide along the weld, compressive flanks |
| `vonMises_MPa` | Highest in the weld zone of the last plate and near the clamped edges |
| `PEEQ` | Plastic strain under the shoulder of each pass |
| `Displacement_mm` | Small (< 0.6 mm) bending of the stack after release |

### Known limitation: calibrated heat input

Peak temperatures scale directly with `HEAT_SCALE`, which was set by a
target temperature, not measured. The stress results also depend on the
assumed handbook properties. Calibrate against thermocouples or tool torque
before using absolute values.

---

## Output Files

| File | Description |
|---|---|
| `runs/th_<L>.inp`, `.frd` | Heat-transfer deck and results for level L |
| `runs/mech_<L>.inp`, `.frd` | Stress deck (temperatures written per step) and results |
| `runs/*.sta`, `.cvg`, `.log` | Solver status, convergence history, console output |
| `runs/gci_thermal.csv`, `runs/gci_stress.csv` | Mesh-convergence tables |
| `paraview_*/series.pvd`, `step_XXXX.vtu` | ParaView result frames |
| `paraview_*/tool/tool.pvd`, `tool_XXXX.vtu` | Moving tool geometry, same time axis |

### VTU data fields

| Field | Description |
|---|---|
| `Temperature_C` | Temperature (°C) |
| `PeakTemperature_C` | Running maximum temperature (°C) |
| `Displacement_mm` | Displacement (mm), stress set only |
| `Stress_MPa` | Stress tensor xx, yy, zz, xy, yz, zx (MPa) |
| `S11_longitudinal_MPa`, `S22_transverse_MPa`, `S33_normal_MPa` | Normal stresses (MPa) |
| `vonMises_MPa` | Von Mises stress (MPa) |
| `PEEQ` | Equivalent plastic strain |
| `Plate`, `Alloy` (cell) | Plate number 1–4, alloy 6061 / 7075 |

### CSV columns

```
gci_*.csv : quantity, <levels>, change_fine_vs_medium_pct, observed_order_p,
            richardson_extrapolated, GCI_fine_pct, convergence
```

---

## Repository Structure

```
.
├── fsam_model.py        # Materials, process, mesh levels, heat source, deck writers
├── run_study.py         # Builds the decks and runs ccx for chosen mesh levels
├── frd_reader.py        # Reads CalculiX .frd results and .inp nodes / elements
├── convergence.py       # Convergence metrics and Grid Convergence Index
├── export_paraview.py   # .frd -> .vtu + series.pvd, plus moving tool series
├── paraview_load.py     # ParaView script: results + tool, mirrored, coloured
├── run_all.sh           # Full pipeline: decks, solve, GCI, ParaView export
├── images/              # Figures used in this README
├── requirements.txt
└── README.md            # This file
```

---

## How to Run

### Requirements
* CalculiX `ccx` 2.24 or later: http://www.calculix.de
* Python 3.8+ with numpy, pandas and meshio
* ParaView 5.10 or later: https://www.paraview.org

On Ubuntu or WSL:

```bash
sudo apt install calculix-ccx python3-pip
pip install -r requirements.txt
# or: conda install -c conda-forge calculix numpy pandas meshio
```

### Step 1: Run the full pipeline

```bash
bash run_all.sh              # all levels (L4 thermal takes ~2 h on 2 cores)
QUICK=1 bash run_all.sh      # L1-L3 only
```

Follow solver progress from a second terminal with `tail -f runs/th_L4.sta`.
The step count reaches 126 (thermal) or 127 (stress) when a run is complete.

### Step 2: Or run the stages separately

```bash
python3 run_study.py --thermal L1 L2 L3 L4 --mech L1 L2 L3 --threads 2
python3 convergence.py --thermal L2 L3 L4 --mech L1 L2 L3
python3 export_paraview.py runs/th_L4.inp runs/th_L4.frd paraview_thermal_L4
python3 export_paraview.py runs/mech_L3.inp runs/mech_L3.frd paraview_thermomech_L3
```

`--decks-only` writes the `.inp` files without solving. To run a deck by
hand, give `ccx` the job name without the `.inp` extension (`ccx -i th_L3`).
For multi-threaded solving set `OMP_NUM_THREADS`,
`CCX_NPROC_EQUATION_SOLVER`, `CCX_NPROC_STIFFNESS` and `CCX_NPROC_RESULTS`
(done in `run_all.sh`).

### Approximate run times (2 cores)

| Run | Time |
|---|---|
| Thermal L1 / L2 / L3 / L4 | 1 min / 5 min / 30 min / 2 h |
| Stress L1 / L2 / L3 | 10 min / 75 min / 1.7 h |

---

## Visualisation in ParaView

### Option A: Results with the moving tool (recommended)

```
File > Open > paraview_thermal_L4/series.pvd, Apply
File > Open > paraview_thermal_L4/tool/tool.pvd, Apply
Select series.pvd: colour by Temperature_C, Rescale to Custom Range 25 to 480
Select tool.pvd: Solid Color, grey
Press Play
```

### Option B: One script

```
Edit > Reset Session
View > Python Shell > Run Script > paraview_load.py
Press Play
```

The script loads the results and tool, mirrors the half model (Reflect,
Y Min), sets the colour map and range, and resets the camera. Pass the
folder as an argument for the stress set:
`pvpython paraview_load.py paraview_thermomech_L3`.

### Option C: Inside the stack

```
Filters > Slice, normal X, origin x = 100     mid-length cross-section
Filters > Threshold on Plate (1 to 4)         one layer at a time
Representation > Surface With Edges           show the mesh
Warp By Vector on Displacement_mm, scale 50   distortion (stress set)
```

---

## Key Numerical Insights

### Plates switched on pass by pass
All four plates are meshed from the start. Plates 3 and 4 are removed in the
first step and added back by `*MODEL CHANGE` when their pass begins. A
reactivated element is strain-free, so each new plate starts stress-free on
the deformed stack, as a real plate does.

### Moving heat source by stepping
The tool is moved in discrete 4 mm steps. Each step writes a new `*DFLUX`
set for the elements under the shoulder and inside the pin. The discrete
heat is renormalised to the analytical total at every position, so the net
power does not depend on the mesh.

### Sequential coupling instead of fully coupled
The fully coupled `*COUPLED TEMPERATURE-DISPLACEMENT` analysis converged
very slowly at high temperature. The heat transfer is solved first, and its
nodal temperatures drive matching `*STATIC` steps. Mechanical dissipation
is negligible next to the friction heat, so nothing is lost.

### Temperatures written into the deck
`*TEMPERATURE, FILE=` reads only the nodes in the first geometry block of
the `.frd`. With plate activation that block lacks plates 3 and 4, and
CalculiX silently drops their temperatures. The stress deck therefore
writes every node's temperature in every step.

### Iterative solver for the stress run
CalculiX's iterative Cholesky solver gave the same stresses as SPOOLES and
was about 2× faster on the L3 stress mesh.

### Convergence metrics away from interfaces
Nodal stress exactly on an AA6061 / AA7075 interface averages two
materials, so it does not converge. Mid-thickness values, interpolated in
z, are used instead.

---

## Common Errors and Fixes

| Error / symptom | Cause | Fix |
|---|---|---|
| `ccx: command not found` | CalculiX not installed or not on PATH | `sudo apt install calculix-ccx`, or `--ccx /path/to/ccx` |
| `C3D8T is an unknown element type` | CalculiX has no C3D8T | Use C3D8 (coupled) or DC3D8 (heat transfer) |
| `the PARDISO library is not linked` | Your ccx build has no PARDISO | Use `SOLVER=ITERATIVE CHOLESKY` or SPOOLES |
| `increment size smaller than minimum` | Plasticity at near-solidus temperature | Keep the added hardening and the `*CONTROLS` lines; reduce `--dstep` |
| Peak temperatures of ~2000 °C | `HEAT_SCALE = 1` (ideal friction heat) | Use a calibrated `HEAT_SCALE` (0.185 for the defaults) |
| `more nodes announced ... than in the model` | `*TEMPERATURE, FILE=` with plate activation | Write temperatures into the deck (default in `fsam_model.mech_deck`) |
| `read_frd: damaged block(s) skipped` | `.frd` cut during writing (e.g. interrupted run) | Check the steps you need are present; rerun if the last step is missing |
| `$'\r': command not found` | Windows line endings | `sed -i 's/\r$//' run_all.sh` |
| ParaView shows a plain, uncoloured plate | Colouring is "Solid Color" on frame 0 | Colour by `Temperature_C` and press Play |
| Colours jump every frame | Range rescaled per frame | Rescale to Custom Range (25–480 °C) |
| No tool in the view | Tool is a separate file | Also open `tool/tool.pvd` |
| Tool looks half-buried at the plate edge | Only the half model is shown | Reflect, Plane = Y Min |
| Tool floats above the plate on early frames | Only plates 1–2 exist in pass 1 | Expected; the stack grows by 3 mm per pass |
| Tool out of step with the stress results | Thermal and stress series use different time axes | Pair each series with its own `tool/tool.pvd` |
| Path not found in ParaView on WSL | Windows path used in a Linux ParaView | Use `/mnt/d/...` instead of `D:\...` |

---

## Extending the Model

| Extension | What to change |
|---|---|
| Other alloy pairs (Al/Mg, Al/Cu) | Add materials to `MATERIALS`, edit `PLATE_ALLOY` and `PASSES` |
| More layers | Increase `n_plates`, extend `PASSES` and `PLATE_ALLOY` |
| Measured heat input | Replace `HEAT_SCALE` with a torque-based or thermocouple-calibrated value |
| Temperature-limited contact shear | Make τ depend on local temperature (user subroutine `DFLUX`) |
| Advancing / retreating asymmetry | Mesh the full width and bias the flux to the advancing side |
| Tool forging pressure | Add a `*DLOAD` pressure under the shoulder in the stress steps |
| Interlayer milling / cooling time | Change `tcool`, or remove a surface layer between passes |
| Microhardness prediction | Post-process thermal cycles with a precipitate-dissolution model |
| Process-parameter study | Loop `run_study.py` over rpm, speed and `HEAT_SCALE` |

---

## References

* Venkit, H. and Selvaraj, S. K. (2022). Novel technique for design and manufacture of alternating gradient composite structure of aluminum alloys using solid state additive manufacturing technique. *Materials* 15, 7369. https://doi.org/10.3390/ma15207369
* Schmidt, H., Hattel, J. and Wert, J. (2004). An analytical model for the heat generation in friction stir welding. *Modelling Simul. Mater. Sci. Eng.* 12, 143. https://doi.org/10.1088/0965-0393/12/1/013
* Celik, I. B. et al. (2008). Procedure for estimation and reporting of uncertainty due to discretization in CFD applications. *J. Fluids Eng.* 130, 078001. https://doi.org/10.1115/1.2960953

---

## Citation

Mishra, A. (2026). *Dissimilar Friction Stir Additive Manufacturing
(AA6061 / AA7075) Using CalculiX* [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.25506873

```bibtex
@software{mishra2026fsamcalculix,
  author       = {Mishra, Akshansh},
  title        = {Dissimilar Friction Stir Additive Manufacturing
                  (AA6061 / AA7075) Using CalculiX},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25506873},
  url          = {https://doi.org/10.5281/zenodo.25506873}
}
```

---

## License

<p>
<a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/">
<img alt="Creative Commons Licence" style="border-width:0"
  src="https://i.creativecommons.org/l/by-nc/4.0/88x31.png"/>
</a>
<br/>
This work is licensed under a
<a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/">
Creative Commons Attribution NonCommercial 4.0 International License</a>.
</p>

You are free to:
* **Share**: copy and redistribute in any medium or format
* **Adapt**: remix, transform, and build upon the material

Under the following terms:
* **Attribution**: give appropriate credit and link to this repository
* **NonCommercial**: not for commercial use without permission

Copyright 2026 Akshansh Mishra.
