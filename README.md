# Moth VPP — Ägir Sailing Team

A **velocity prediction program (VPP)** for a hydrofoiling International Moth, written in MATLAB.

For a given true wind speed (TWS) and true wind angle (TWA), the VPP finds the steady sailing state, meaning how fast the boat goes and how it sits in the water, where every force and moment on the boat is in balance. Sweeping over many wind conditions gives a **polar diagram** (boat speed against wind angle), plus figures that show *why* the boat goes that fast: drag of each component, heel and pitch balance, ride height, sailor position and sail trim.

The model is quasi-static: there is no time, no waves and no manoeuvres. It finds one steady state per wind condition.


---

## Contents

1. [Quick start](#quick-start)
2. [Repository layout](#repository-layout)
3. [How the VPP works](#how-the-vpp-works)
4. [The physical models](#the-physical-models)
5. [Coordinate system and units](#coordinate-system-and-units)
6. [Parameters: describing the boat](#parameters-describing-the-boat)
7. [Outputs](#outputs)
8. [Common tasks](#common-tasks)
9. [Checking your changes](#checking-your-changes)
10. [Troubleshooting](#troubleshooting)
11. [Known limitations and open work](#known-limitations-and-open-work)
12. [Where to start reading the code](#where-to-start-reading-the-code)
13. [Contributing](#contributing)
14. [Glossary](#glossary)
15. [References](#references)

---

## Quick start

**Requirements:** MATLAB **R2022a or newer**. No toolboxes are needed.
```bash
git clone https://github.com/agirsailing/vpp_agir.git
```

1. Open MATLAB and run `Main.m` (type `run('path/to/vpp_agir/Main.m')`). You can start from any current folder.
2. The command window prints one line per wind condition, for example:
   ```
   Wind speed: 10 kn (5.14 m/s)
     TWA  60 deg... VS = 15.59 kn (foil)
     TWA  90 deg... VS = 19.62 kn (foil)
     TWA 150 deg... no valid solution (flags 4/1): no equilibrium found (...)
   ```
3. Five kinds of figures open (see [Outputs](#outputs)), and the results are saved to `results/vpp_<date>.mat`.

Change the sweep at the top of `Main.m`:

```matlab
TWS_kn_vec = [4 10 16];   % [kn] true wind speeds. Full sweep: 4:4:24
TWA_vec    = 0:5:180;     % [deg] true wind angles
speed_unit = 'kn';        % 'kn' or 'm/s' for printout and plots
```
---

## Repository layout

```
vpp_agir/
├── Main.m                  ← START HERE: wind sweep → solve → collect → save → plot
├── setup_paths.m           adds the folders below to the MATLAB path
├── README.md               this file
│
├── config/                 EVERYTHING YOU NORMALLY CHANGE
│   ├── get_boat_params.m   all boat dimensions, masses, foil/sail data, tuning values
│   └── get_env_params.m    water and air properties, constants
│
├── solver/                 the equilibrium problem
│   ├── solve_point.m       solves one (TWS, TWA): tries a hull-borne and a foiling start
│   ├── solve_Newton.m      Newton solver with finite-difference Jacobian and line search
│   ├── calc_residuals_Newton.m   THE CORE: computes the 7 equilibrium equations
│   └── get_controls.m      maps the control variable s to sailor position and sail angle
│
├── models/                 one file per physical component
│   ├── calc_sail.m         sail force (apparent wind, lift/drag, flat plate downwind)
│   ├── calc_wings.m        air drag of wingbars, sailor and hull (windage)
│   ├── calc_hull.m         hull resistance and buoyancy (interpolated from a table)
│   ├── calc_main_foil.m    main T-foil: horizontal foil with flap + vertical strut
│   └── calc_rudder_foil.m  rudder vertical and elevator (panel method)
│
├── utils/                  small helpers
│   ├── foil_polar.m        Cl, Cd from a polar table (alpha, Re)
│   ├── foil_polar_flap.m   Cl from the flapped polar grid (alpha, flap, Re)
│   ├── make_polar_grid.m   table → 3D grid for foil_polar_flap
│   ├── cut_wet_sections.m  keeps the part of a foil that is below the waterline
│   ├── line_X_line.m       2D line intersection (used by cut_wet_sections)
│   └── speed_unit_factor.m m/s ↔ knots for printing and plots
│
├── postprocessing/
│   ├── collect_results.m   solved points → matrices [nTWS × nTWA]
│   └── plot_results.m      all figures
│
├── data/                   INPUT DATA read by the VPP
│   ├── foils/
│   │   ├── DATA_NACA2008.csv       polar (alpha, Re, CL, CD, ...) for rudder, elevator and main foil drag
│   │   ├── DATA_main_foil_Cl.csv   E393 lift with flap on a regular grid (alpha, Re, flap, CL)
│   │   └── Eppler_393_Cl_xflr5.csv raw XFLR5 export the grid above was made from
│   └── hull/
│       └── preCalcHull.mat         hull resistance/buoyancy table (made by make_preCalcHull)
│
├── preprocessing/          tools that MAKE the input data (not called during a VPP run,
│   │                       except read_bri, which get_boat_params uses at start-up)
│   ├── foils/xflr5_flap_to_grid.m   XFLR5 flap sweep → DATA_main_foil_Cl.csv
│   └── hull/
│       ├── make_preCalcHull.m       hull scan → preCalcHull.mat
│       ├── HullGeometries/kayak.bri hull scan (Britfair format)
│       ├── read_bri.m               reads a .bri hull scan
│       └── section_hydrostatics.m   wet area, girth and beam of each section (upright, calm water)
```

`results/` is created by `Main.m` and is ignored by git.

---

## How the VPP works

### The idea

A boat sails at constant speed when the forces on it balance: the sail's driving force equals the total drag, the lift of the foils (plus buoyancy) equals the weight, and the heeling and pitching moments cancel. The VPP writes these balances as equations and solves them for the unknown state of the boat.

A Moth has one complication: the **sailor is part of the control system**. They hike out and ease the sail to control heel, and move fore and aft to control pitch. The wand also changes the main foil flap with ride height. These control laws are written as extra equations, so the solver finds the sailor's position and the sail trim together with the boat speed.

### Call structure

```mermaid
flowchart TD
    M[Main.m<br/>loop over TWS, TWA] --> SP[solve_point<br/>hull-borne start + foiling start,<br/>keep the fastest valid one]
    SP --> SN[solve_Newton<br/>Newton iterations]
    SN --> R[calc_residuals_Newton<br/>7 equations]
    R --> GC[get_controls<br/>s → crew y, sail AoA]
    R --> SA[calc_sail]
    R --> WI[calc_wings]
    R --> HU[calc_hull]
    R --> MF[calc_main_foil]
    R --> RU[calc_rudder_foil<br/>vertical + elevator]
    MF --> FP[foil_polar / foil_polar_flap]
    RU --> FP
    M --> CR[collect_results] --> PR[plot_results]
```

### The 7 unknowns (state vector `X`)

| # | Name | Unit | Meaning |
|---|------|------|---------|
| 1 | `VS` | m/s | boat speed |
| 2 | `heave` | m | depth of the main foil below the water surface (+ down). Hull clearance = `main_strut.span − heave` |
| 3 | `heel` | rad | + = starboard down. Upwind with wind from port the boat heels to windward, so heel is negative |
| 4 | `pitch` | rad | + = bow up. Also the angle of attack of the main foil (rigid mount) |
| 5 | `leeway` | rad | drift angle between heading and track |
| 6 | `s` | – | sailor control: 0 → 1 = hiking out from centreline to full hike, 1 → 2 = easing the sail from full power to fully eased |
| 7 | `x_crew` | m | fore-aft position of the sailor on the wingbars |

### The 7 equations (`calc_residuals_Newton.m`)

| # | Equation | Zero when... |
|---|----------|--------------|
| 1 | Surge force | sail drive = hull + foil + rudder + windage drag |
| 2 | Heave force | foil lift + elevator lift + buoyancy + sail vertical force = weight |
| 3 | Heel moment | sail + foils + hull + sailor moments about the boat CG cancel |
| 4 | Pitch moment | same, about the y-axis |
| 5 | Sway | the boat's leeway equals the leeway the main strut needs to produce the required side force (the side force balance is solved inside `calc_main_foil`) |
| 6 | Heel control (`s`) | the sailor hikes/eases until heel = target, **or** the strut is at its maximum lift coefficient, **or** `s` is at a bound |
| 7 | Pitch control (`x_crew`) | the sailor moves until pitch = target, **or** the wand flap is at its depowering limit, **or** the sailor is at the end of the wingbars |

Equations 6 and 7 are written as **complementarity conditions**:

```matlab
R_s = max(s - s_max, min(s - s_min, g_s));     % g_s = 0 is the control goal
```

This is zero in three cases: `s` is strictly between its bounds and `g_s = 0` (the goal is met), or `s = s_min` and `g_s ≥ 0` (the sailor sits on the centreline and the boat still does not heel too much), or `s = s_max` and `g_s ≤ 0` (fully eased and still too much heel). This lets one smooth-ish equation describe "use the control, but only within its range". The goal itself is `g_s = min(g_heel, g_cl)`: whichever limit is reached first (heel target or strut load) decides.

Yaw is **not** solved: the rudder angle is fixed (see `moth.rudder.follows_flow`).

### The solver

* **`solve_Newton`** uses Newton's method with a finite-difference Jacobian (7 extra residual evaluations per iteration), limits the step size per variable, and halves the step until the scaled residual norm decreases (backtracking). The state is clamped to physical limits during the line search. Convergence: every residual below 1 N / 1 N / 1 Nm / 2 Nm / 1e-3 / 1e-3 / 1e-3. Flags: `0` converged, `1` too many iterations, `2` NaN/Inf or singular Jacobian, `4` no step reduces the residual.
* **`solve_point`** solves each wind condition **twice**: from a hull-borne start (taken from the previous TWA, a simple continuation) and from a foiling start. A solution only counts if it converged, the speed is ≥ 1 m/s, leeway ≤ 8°, the hull is not deeper than the hull table, and the mode is consistent (hull-borne must have the hull in the water, foiling must have it clear). The **fastest valid** solution is kept. The heel target fades from its upwind value to zero dead downwind: `target × (cos(TWA)+1)/2`.
* When no solution is found, `solve_point` writes a short reason in `p.note`, which `Main` prints.

---

## The physical models

All forces are computed in **earth-aligned axes** (x forward along the boat, y starboard, z down), and moments are taken **about the boat CG** (boat only, without the sailor). The sailor is a separate weight force at `(x_crew, y_crew, crew.z)`.

### Sail — `models/calc_sail.m`
* Apparent wind from the velocity triangle, then the **effective wind** in the heeled and pitched sail plane (Hansen 2006; Bögle 2010 eq. 34–35).
* The boom stays on the leeward side between `sail.trim_min` (cannot sheet in further) and `sail.trim_max` (90°, shrouds). The sail angle of attack comes from `get_controls(s)`; when the boom hits a limit the actual angle of attack differs from the wanted one.
* **Attached flow:** linear lift curve with lifting-line slope up to `sail.CLmax`; drag = `CD0` + induced drag `CL²/(π e AR)`.
* **Separated flow (wind from aft):** flat plate, `CN = sail.CN90·sin α`. The two models are blended smoothly above the stall angle, so the Newton solver sees no jump.
* The force acts at the centre of effort `(sail.x_CE, sail.z_CE)`.

### Windage — `models/calc_wings.m`
* Cross-flow drag of the wingbars (only the flow component perpendicular to the bars) plus a constant drag area `wings.CdA_body` for sailor, hull and hardware, tuned to Beaver & Zseleczky (2009).

### Hull — `models/calc_hull.m` + `preprocessing/hull/make_preCalcHull.m`
* Resistance, displaced volume and centre of buoyancy are **interpolated from a precomputed table** (`data/hull/preCalcHull.mat`) as a function of speed and hull height `H` (H < 0 = immersed).
* The table is built from the hull scan (`read_bri`, `section_hydrostatics`: each section is cut at the waterline, then area, girth and beam are integrated along the hull) with ITTC-57 friction plus Delft-series residuary resistance (Keuning & Katgert 2008), following Findlay & Turnock (2008).
* Hull side force from slender-body theory (Jones) with its induced drag, computed in `calc_residuals_Newton`.
* The table is kept in memory between calls (`persistent`). After making a new table, type `clear calc_hull`.

### Main foil — `models/calc_main_foil.m`
Horizontal foil (Eppler 393 with flap) and vertical strut.
* **Wand:** flap angle = `wand.flap0 + wand.gain × (heave − wand.depth_target)`, clamped to the flap limits. Deeper foil → more flap → more lift. This is what holds the ride height.
* **Lift:** 2D `Cl` from the flapped XFOIL grid (`DATA_main_foil_Cl.csv`) at α = pitch and the real flap angle, with linear interpolation in α, flap and Re. Then a Prandtl 3D correction and a crude stall cap `main_foil.CLmax`.
* **Drag:** profile drag from the polar table at the equivalent incidence `pitch + flap/k_flap` (see limitations), induced drag, and **wave drag** near the surface (Findlay & Turnock eq. 28–29).
* **Strut:** the side force that balances sail, windage, rudder and hull is supplied by the strut (minus the part from the heeled foil lift). The leeway needed for it follows from lifting-line theory with an effective aspect ratio for a surface-piercing strut (`struts.AR_factor`, `struts.e`). Strut drag = profile + induced + spray drag (`struts.CdSpray`, Beaver & Zseleczky).
* Lift and drag are tilted by **heel only**, not by pitch (they belong to the horizontal flow); the points of application use the full rotation.

### Rudder — `models/calc_rudder_foil.m`
* The vertical and the elevator are each split into panels (`rudder.sections`, `elevator.sections`). Only the wet part is used (cut at the waterline at the rudder, which includes pitch).
* Each panel gets its angle of attack from heel, pitch, leeway, rake and rudder angle; `Cl`, `Cd` from the polar table with a lifting-line correction.
* `rudder.follows_flow = false` (default): the rudder is fixed at 0°, so both struts share the side force (leeway about 0.5–2° while foiling). With `true` only the main strut carries side force and leeway comes out at 4–6°.

---

## Coordinate system and sign conventions

Read this before you change any sign.

### Axes

* **Origin:** top of the transom (stern of the hull, deck level).
* **x forward, y starboard, z DOWN.** The deck is at z = 0, so everything above the deck has a negative z
  (sail centre of effort, sailor CG, boat CG). The hull bottom is at `z = moth.hull.z_bottom` (≈ 0.32 m) and
  the main foil at `z = hull.z_bottom + main_strut.span`.
* Forces and moments are expressed in **earth-aligned axes** (x along the boat's heading, horizontal; z vertical, down).
  Body-fixed points are rotated into these axes with `R_boat2earth = R_pitch * R_heel`.
* **Moments are taken about the boat-only CG** (`moth.mass.r_cg`). The sailor is a separate weight force at
  `(x_crew, y_crew, moth.crew.z)`.
* **Wind from port** is the standard case (TWA > 0). The sailor hikes to port (negative y), heel to windward is
  negative, and leeward drift is negative leeway.

### Signs of the state and related quantities

| Quantity | Positive means | Note |
|---|---|---|
| heave (state 2) | main foil deeper below the free surface (down) | |
| H_hull = main_strut.span - heave | hull bottom ABOVE the water (up) | negative = hull immersed. The only z-up quantity |
| heel (state 3) | starboard down | Mx > 0 heels to starboard. Wind from port: heel to windward is NEGATIVE |
| pitch (state 4) | bow up | My > 0 raises the bow. Also the main foil angle of attack (rigid mount) |
| leeway (state 5) | heading rotated to starboard of the track = drift to PORT | wind from port: leeward drift = NEGATIVE leeway, TWA_eff = TWA - leeway |
| s (state 6) | 0..1 hiking (crew y), 1..2 depowering (sail angle) | see `get_controls.m` |
| x_crew (state 7) | sailor further forward | limited to the wingbars |
| TWA | wind from port | 0 = head to wind, 180 deg = dead downwind |
| main foil flap `delta` (code) | MORE lift | the E393 XFOIL table uses the opposite sign: `table flap = flap_sign*delta`, `flap_sign = -1` |
| sail trim | boom to starboard | always on the leeward side |
| y_crew | sailor to starboard | wind from port: hiking gives NEGATIVE y |

### Rudder waterline

`z_wl` is the waterline in the rudder panel frame (z down from the top of the rudder vertical). A panel point is
wet when `Z > z_wl`. It includes the pitch: bow-up pitch lowers the stern, so the rudder gets deeper.

### Units

SI everywhere inside the code (m, s, kg, N, rad). Knots and degrees only appear at the input in `Main.m` and in
printouts and plots. Put the unit in a comment next to every parameter, and keep it that way.


## Parameters: describing the boat

All boat data is in **`config/get_boat_params.m`**, grouped in sub-structs. Values marked `TUNE` are estimates. The most important ones:

| Group | Parameter | Value | Comment |
|-------|-----------|-------|---------|
| `mass` | `boat`, `sailor` | 55, 75 kg | **Check `boat`:** a class Moth is ~30 kg. The hull table must be remade if this changes |
| `mass` | `x_cg`, `z_cg` | 1.77, −0.30 m | boat-only CG, the reference point for all moments |
| `crew` | `z`, `hike_out` | −0.6, 0.3 m | sailor CG height; how far the CG is outside the wing edge at full hike |
| `hull` | `scan`, `preCalc` | kayak.bri, preCalcHull.mat | hull scan and the table made from it |
| `main_strut` | `span`, `chord` | 1.0, 0.115 m | hull bottom to main foil |
| `main_foil` | `S`, `span`, `x` | 0.138 m², 1.1 m, 1.9 m | area, span, position of the centre of effort |
| `main_foil` | `flap_min/max`, `k_flap` | −10°/15°, 3.0 | flap range; flap degrees per degree of incidence (drag model) |
| `rudder`, `elevator` | spans, chords, `sections` | | rudder geometry for the panel method |
| `sail` | `S`, `b`, `z_CE`, `x_CE` | 8.25 m², 5.1 m, −2.317 m, = x_cg | `x_CE` is a TODO (take from CAD) |
| `sail` | `CLmax`, `alpha_max/min`, `CN90` | 1.5, 23°/0.5°, 1.2 | `TUNE` |
| `wings` | `bar_span`, `CdA_body` | 2.19 m, 0.40 m² | wingbar span sets how far the sailor can hike |
| `wand` | `depth_target`, `gain` | 0.5 m, 0.8 rad/m | target foil depth and wand gearing |
| `control` | `heel_target_foiling`, `pitch_target` | −10°, 0° | what the sailor aims for |
| `control` | `flap_depower_min` | −5° | below this flap the sailor trims bow down (end of the E393 table) |

Water and air properties (Lake Garda, fresh water) are in `config/get_env_params.m`.

---

## Outputs

**Command window:** one line per wind condition with the boat speed and mode (`foil` or `hull`), or the reason why no solution was found.

**Figures** (from `postprocessing/plot_results.m`):

1. **Polar:** boat speed vs TWA, one curve per TWS. The button switches between kn and m/s.
2. **States:** boat speed, foil depth, heel, pitch, leeway, sail angle of attack, hull clearance and boom angle vs TWA.
3. **Force & moment breakdown** (one figure per TWS): surge, heave, heel and pitch contributions of each component. The dashed **"Sum" line must be ≈ 0**. If it is not, the point is not a real equilibrium.
4. **Crew position:** where the sailor sits on the wings (top view), coloured by TWA.
5. **Sail coefficients:** CL and CD vs apparent wind angle.

**Saved file** `results/vpp_<date>.mat` contains `res` (all results as `[nTWS × nTWA]` matrices, NaN where there is no solution; see the help text of `collect_results.m` for every field), together with the `moth` and `env` structs that produced it. To replot an old run:

```matlab
setup_paths; load('results/vpp_2026-12-04_1050.mat'); plot_results(res, moth, env, 'kn')   % from the repository root
```

---

## Common tasks

### Solve and inspect a single point
The fastest way to debug anything:
```matlab
setup_paths();
env = get_env_params();  moth = get_boat_params();
TWS = 10*env.kn2ms;  TWA = deg2rad(90);
Xh0 = [max(TWS*0.5,1.5); moth.main_strut.span + 0.10; 0; 0; deg2rad(-2); 1; moth.crew.x];
p = solve_point(env, moth, TWS, TWA, Xh0);
p.mode, p.X(1)*env.ms2kn     % 'foil', about 19.6 kn
p.FM                         % every force and moment component
[R, FM] = calc_residuals_Newton(p.X, env, moth, TWS, TWA)   % residuals at the solution (≈ 0)
```

### Change a boat parameter
Edit `config/get_boat_params.m`, then run `Main.m`. To try a value without editing the file, change the struct in the command window, e.g. `moth.wand.gain = 1.0;`, and call `solve_point` as above.
**If you change a mass**, remake the hull table (next section). `calc_hull` warns when the table was made for a different mass.

### New hull scan or new mass → remake the hull table
1. Put the `.bri` file in `preprocessing/hull/HullGeometries/` (z up, origin at the stern, x forward, in metres).
2. Set `moth.hull.scan` in `get_boat_params.m`.
3. Run `make_preCalcHull('yourhull.bri', [], true)`. It writes `data/hull/preCalcHull.mat` and prints the draft, the form coefficients and whether they are inside the Delft series range.
4. `clear calc_hull`, then run `Main.m` and check the hull curves in the force breakdown figures.

### New foil polars (main foil with flap)
1. In XFLR5, run a batch analysis of the section for several flap angles and Reynolds numbers, and export Cl vs α (same layout as `data/foils/Eppler_393_Cl_xflr5.csv`).
2. Convert it to a regular grid (paths relative to the repository root):
   ```matlab
   xflr5_flap_to_grid('data/foils/your_export.csv', 'data/foils/DATA_main_foil_Cl.csv')
   ```
   It lists the points where XFOIL did not converge and the end value was held. Check them.
3. **Mind the flap sign:** in the XFOIL table a *negative* flap gives more lift, in the code a *positive* flap does. `main_foil.polar.flap_sign = -1` handles this.

Polars for the rudder and elevator (and for the main foil drag) are plain tables with the columns `alpha, Re, CL, CD` (any XFOIL/XFLR5/JavaFoil export read by `readtable`).

### Add a new force component
1. Write `models/calc_<thing>.m` returning a force `[Fx; Fy; Fz]` in earth-aligned axes and its point of application.
2. Call it in `solver/calc_residuals_Newton.m`, add the force to the right equations and its moment `cross(r, F)` about `moth.mass.r_cg`.
3. Add it to the `FM` breakdown, to `collect_results.m` and to the balance plots in `plot_results.m`. Otherwise the "Sum" lines no longer close.

---

## Checking your changes

There is no separate test suite. After a change:

* Run `Main.m` and look at the **force & moment breakdown** figures: the "Sum" lines must stay at zero, and each component should make physical sense (sign and size).
* For a quick look at one condition, solve a single point and inspect `p.FM` (see [Common tasks](#common-tasks)).
* If your change should not alter the physics (clean-up, refactoring), compare the polar and a few single points with the `dev` branch: they must be identical.

---

## Troubleshooting

| Symptom | Likely cause / what to do |
|---------|---------------------------|
| `no valid solution` at TWA below ~40° or above ~140–150° | Partly physical (see limitations). Upwind and slow, the foil cannot carry the weight before the wand flap hits its limit; the solver stalls on that kink. |
| `too slow to take off: foil needs more flap than the limit` | The boat cannot reach take-off speed in this wind. Expected at low TWS. |
| `solution found but not valid` | The solver converged, but speed < 1 m/s, leeway > 8° or the hull is deeper than the table. Check the state `p.Xh` / `p.Xf`. |
| Warning `calc_hull:mass` / `calc_hull:scan` | The hull table does not match the boat. Run `make_preCalcHull`. |
| Warning `calc_hull:clamped` | The hull went deeper than the table. The table covers 1.25 × the static draft. |
| Changes to `preCalcHull.mat` have no effect | `clear calc_hull` (the table is kept in memory). |
| `Undefined function ...` | Run `setup_paths` first (Main does it for you), or you are using a function that was moved: see the layout above. |
| Results suddenly very different | Compare a single point (see [Common tasks](#common-tasks)) with the `dev` branch: look at which components in `p.FM` changed. Check signs against `CONVENTIONS.md`. |

---

## Known limitations and open work

These are the things a next team can improve, roughly by priority. Details of the analyses behind them are in `CHANGELOG.md`.

**Data**
* **Main foil drag** comes from the NACA table of the rudder (`DATA_NACA2008.csv`) at an equivalent incidence, not from the E393 with flap. That is the warning printed every run. Export E393 polars with CD and save them as `data/foils/DATA_main_foil.csv` (columns `alpha, Re, CL, CD`), or better, add a flapped Cd grid. The foil drag is about 2× lower than Beaver's measurements.
* **Flap range of the E393 table** ends at code flap −5° (least lift). At high speed the wand runs out of depowering flap (from ~14 m/s at 0° pitch). The workaround is `control.flap_depower_min`: the sailor trims bow down. Add polars down to code flap −10°.
* **Reynolds number range** of the table is 390 000–720 000, but the foil sees 0.66–1.6 million; above 720 000 the table is clamped. Add polars at ~1.0e6 and 1.5e6.
* **Boat mass** is 55 kg, while a class Moth is ~30 kg. Check against the real boat.
* **Sail centre of effort** `x_CE` is set at the CG (TODO: from CAD). The sail coefficients `e0`, `CD0`, `CN90` are estimates.
* **Hull resistance:** the hull is outside the Delft series range for LCB/LWL, Cp, LCB/LCF and Cm, so the residuary resistance is an extrapolation. This only matters for hull-borne sailing and take-off.

**Model**
* No solution below ~40° and above ~140–150° TWA for many wind speeds. Downwind, the hull-borne start with the sailor fully hiked is far from equilibrium. A better start or continuation in TWS/TWA would help.
* Not modelled: yaw balance and rudder angle, sail twist and tabulated sail coefficients, free-surface lift loss of the foils, hull clearance with heel/pitch, rudder spray/wave drag, wind gradient, waves, dynamic stability, VMG optimisation of the heel/pitch targets.
* Hard-coded solver limits: hull depth 0.155/0.16 m (tied to the current hull table), leeway ≤ 8°, VS ≥ 1 m/s (`solve_Newton.m`, `solve_point.m`).

---

## Where to start reading the code

Suggested order for a newcomer (each file has a header explaining inputs, outputs and units):

1. `Main.m`: the overall flow (5 minutes).
2. `CONVENTIONS.md`: axes and signs.
3. `config/get_boat_params.m`: what the boat is.
4. `solver/calc_residuals_Newton.m`: **the heart of the VPP.** Read it with the equation table above next to you.
5. `solver/get_controls.m`, `solver/solve_point.m`, `solver/solve_Newton.m`: how the equations are solved.
6. The models in `models/`, starting with `calc_sail.m` and `calc_main_foil.m`.

Background reading: Findlay & Turnock (2008) for the overall VPP approach; Beaver & Zseleczky (2009) for measured drag data; Eggert (2018) and Bögle (2010) for Moth force models and flight mechanics.

---

## Contributing

Members of the Ägir sailing team: work on a separate branch for each feature or fix, then open a pull request into `dev` so the team can review your changes.

### Rules of thumb for this code
* **SI units and radians inside the code.** Write the unit in a comment next to every new parameter: `% [m]`, `% [rad]`.
* **Follow `CONVENTIONS.md`** for every sign. If you find a sign error, fix it and describe it in `CHANGELOG.md`.
* **New parameters go in `get_boat_params.m`**, in the right sub-struct, never as magic numbers inside a model.
* **Before a pull request:** run `Main` and look at the balance figures: the "Sum" lines must stay at zero.
* **Write down what you changed and why** in `CHANGELOG.md` (newest at the top), especially anything that changes the results.

### 1. Clone the repository
You only need to do this once.
```bash
git clone https://github.com/agirsailing/vpp_agir.git
cd vpp_agir
```

### 2. Create a feature branch
Make sure your local `dev` branch is up to date, then create a branch with a short, descriptive name such as `feature/add-drag-model` or `fix/foil-lift-calculation`:
```bash
git switch dev
git pull --ff-only
git switch -c feature/add-drag-model
```

### 3. Make and commit your changes
Review what you changed, stage it and commit with a clear message:
```bash
git status
git diff
git add models/calc_main_foil.m      # or: git add .
git commit -m "Add E393 drag table for the main foil"
```
You can make several commits on the same branch.

### 4. Push your branch
```bash
git push -u origin feature/add-drag-model
```
After the first push, `git push` is enough.

### 5. Open a pull request
On [GitHub](https://github.com/agirsailing/vpp_agir), open a pull request from your branch into `dev`. Describe what you changed and why, how you tested it, and anything reviewers should look at closely. Ask another team member to review before merging. If changes are requested, push them to the same branch and the pull request updates automatically.

---

## Glossary

| Term | Meaning |
|------|---------|
| **VPP** | Velocity prediction program |
| **TWS / TWA** | True wind speed / true wind angle (0° = head to wind, 180° = dead downwind) |
| **AWA / AWS** | Apparent wind angle / speed, as felt on the moving boat |
| **VS** | Boat speed |
| **Heave** | Depth of the main foil below the surface (ride height control variable) |
| **Leeway** | Angle between where the boat points and where it goes |
| **Main foil / T-foil** | The main hydrofoil under the centreboard case: vertical **strut** + horizontal **foil** with **flap** |
| **Elevator** | Horizontal foil at the bottom of the rudder |
| **Wand** | Mechanical ride-height sensor at the bow; it moves the main foil flap |
| **Wingbars / wings** | Frames on both sides of the hull the sailor sits and hikes on |
| **Hiking** | Sailor moving outboard to windward to counter heel |
| **CE / CG / CB** | Centre of effort (sail) / centre of gravity / centre of buoyancy |
| **Re** | Reynolds number, `V·c/ν` |
| **AR** | Aspect ratio, `span²/area` |
| **Polar (foil)** | Table of lift and drag coefficient vs angle of attack |
| **Polar (boat)** | Plot of boat speed vs TWA, the main output of the VPP |
| **Residual** | Out-of-balance value of an equation; zero at the solution |

---

## References

* M. W. Findlay, S. R. Turnock, *Development and use of a Velocity Prediction Program to compare the effects of changes to foil arrangement on a hydro-foiling Moth dinghy*, University of Southampton, 2008. The basis of this VPP's structure and drag model.
* B. Beaver, J. Zseleczky, *Full Scale Measurements on a Hydrofoil International Moth*, 19th Chesapeake Sailing Yacht Symposium, Annapolis, 2009. Measured foil, hull and windage data.
* F. Eggert, *Flight Dynamics and Stability of a Hydrofoiling International Moth with a Dynamic Velocity Prediction Program (DVPP)*, MSc thesis, TU Berlin, 2018.
* C. Bögle, *Evaluation of the Performance of a Hydro-Foiled Moth by Stability and Force Balance Criteria*, MSc thesis, TU Berlin, 2010.
* P. van Hoorn, *High-Performance Sailing Aerodynamics: An investigation of the International Moth Class*, MSc thesis 2021:83, Chalmers University of Technology, 2021.
* R. Cordeiro Ponte, *A Structural and Hydrodynamic Analysis of a 'Moth' Dinghy Hydrofoil*, MSc thesis, Instituto Superior Técnico, Lisbon, 2024.
* Offshore Racing Congress, *ORC VPP Documentation*, 2024.
* H. Hansen, *Enhanced Wind Tunnel Techniques and Aerodynamic Force Models for Yacht Sails*, PhD thesis, University of Auckland, 2006. Effective wind angle.
* J. A. Keuning, M. Katgert, *A bare hull resistance prediction method derived from the results of the Delft Systematic Yacht Hull Series extended to higher speeds*, 2008. Delft residuary resistance.
* S. F. Hoerner, *Fluid-Dynamic Drag* (1965) and *Fluid-Dynamic Lift* (1975). Spray drag, surface-piercing struts.