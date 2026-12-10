# Pneumatic duct transient solver

Pressure drop and transient response of a pneumatic duct driven by a pressure
ramp at its inlet (default 60 → 200 psig at 1200 psig/s), ending in a fixed
orifice sized for a steady flow (default 0.125 lb/min at 200 psig).

The solver integrates 1D compressible flow (mass, momentum, energy) on a
staggered finite-volume grid with RK4:

- Churchill (1977) friction factor, all flow regimes, with roughness
- Wall heat transfer: Nu = 3.66 laminar, Gnielinski turbulent
- Compressible orifice outlet (choked / unchoked), optional end volume
- Analytic isothermal compressible Δp for steady-state comparison

## Article

[Transient Response of Pneumatic Ducts to Fast Pressure Ramps](docs/article.md):
a 3-page write-up of the method, verification, results and discussion.

## Calculation flowchart

<img src="docs/solver_flowchart_diagram.png" alt="Solver flowchart" width="480">

- [Full flowchart sheet (PNG)](docs/solver_flowchart_full.png): the flowchart
  with the governing equations, assumptions, the equations at each step and
  the references.
- [Interactive version (HTML)](docs/solver_flowchart.html): download it and
  open it in a browser; click a box to jump to its equations. GitHub shows
  HTML files as source code only.

## Usage

```bash
pip install -r requirements.txt

# single duct, orifice sized for 0.125 lb/min (default)
python pneumatic_duct_transient.py -d 0.5in -l 5m

# include thermal settling of the compression-heated gas
python pneumatic_duct_transient.py -d 0.5in -l 5m --t-end 3

# closed end, or a fixed orifice diameter instead of a flow
python pneumatic_duct_transient.py -d 0.5in -l 5m --mdot 0
python pneumatic_duct_transient.py -d 1in -l 20ft --orifice 0.25in --volume 0.5L

# diameter x length sweep
python pneumatic_duct_transient.py --sweep -d 6mm 12mm 25mm -l 2m 5m 10m

# three-duct comparison (1/4 in × 36 in, 1/4 in × 8 in, 3/8 in × 2 m)
python compare_ducts.py
```

Lengths accept `mm, cm, m, in, ft`; volumes `m3, L, cc, in3`; flows
`ppm` (lb/min), `pps`, `pph`, `g/s`, `kg/s`.

## Example results

![Three-duct comparison](examples/compare_ducts.png)

| | 1/4 in × 36 in | 1/4 in × 8 in | 3/8 in × 2 m |
|---|---|---|---|
| Wave transit L/c | 2.66 ms | 0.59 ms | 5.83 ms |
| Ripple during ramp | ±2.1 psi | ±0.6 psi | ±3.2 psi |
| Ringing period 4L/c | 10.7 ms | 2.4 ms | 23.3 ms |
| Peak outlet pressure | 203.0 psig | 200.6 psig | 206.1 psig |
| Ringing p-p 0–50 ms after ramp | 5.9 psi | 1.2 psi | 12.0 psi |
| Ringing p-p 200–250 ms after ramp | 0.9 psi | ≈0 | 5.6 psi |
| Steady Δp at 0.125 lb/min | 0.018 psi | 0.004 psi | 0.005 psi |

How much ringing is left after the ramp depends on where the duct is in its
4L/c cycle when the ramp stops. For the 3/8 in × 2 m duct, varying the ramp
rate from 1100 to 1300 psig/s moves the post-ramp ringing between 10 and
15 psi peak-to-peak (8 to 19 psi for a 3/4 in bore), so check a design over
the full range of expected ramp rates.

## Steady pressure-drop curves

`pressure_drop_curves.py` sweeps airflow and plots the steady pressure drop and
outlet pressure of the three ducts, using the solver's own isothermal
compressible friction model (Churchill f).

```bash
python pressure_drop_curves.py                    # 200 and 60 psig inlet, 0-0.25 lb/min
python pressure_drop_curves.py --p-in 200 150 60 --max-flow 3
python pressure_drop_curves.py --log              # log-log drop chart
```

![Pressure-drop curves](examples/pressure_drop_curves.png)

## Pressure along each duct, and steady-state check

`pressure_along_ducts.py` runs the transient solver for each duct and draws one
chart per duct: pressure versus time at five points along it, a zoom on the
ramp end, a position-time map of the waves, and profiles along the duct.

```bash
python pressure_along_ducts.py               # ~20 min on 4 cores (long steady runs)
python pressure_along_ducts.py --no-steady   # transient charts only (~1 min)
```

| Duct 1: 1/4 in × 36 in | Duct 2: 1/4 in × 8 in | Duct 3: 3/8 in × 2 m |
|---|---|---|
| ![](examples/pressure_along_duct_1.png) | ![](examples/pressure_along_duct_2.png) | ![](examples/pressure_along_duct_3.png) |

It also runs each duct to steady state (17 s, 17 s and 38.5 s, until the
ringing has died out and the compression-heated gas has cooled to the wall)
and compares the end state with the steady model used to size the orifice:

| | Duct 1 | Duct 2 | Duct 3 |
|---|---|---|---|
| Orifice flow, simulated | 0.1250 lb/min | 0.1250 lb/min | 0.1250 lb/min |
| Drop, simulated | 0.018221 psi | 0.0040491 psi | 0.0055666 psi |
| Drop, analytic at 0.125 lb/min | 0.018222 psi | 0.0040492 psi | 0.0055667 psi |
| Largest profile difference along the duct | 6e-7 psi | 1e-7 psi | 4e-8 psi |

![Steady-state check](examples/steady_state_check.png)

## Validation

- Steady Δp vs analytic isothermal flow (4 mm × 10 m): 1.986 vs 1.987 psi
- Peak transient Δp vs ramp rate × L/c: 3.18 / 0.70 / 6.95 vs 3.20 / 0.71 / 6.99 psi
- Ringing period equals 4L/c; doubling the grid changes the peak by < 0.2 psi

## Limitations

- Low Mach number (< 0.3): convective momentum flux and kinetic energy neglected
- Quasi-steady friction underestimates damping of fast oscillations
  (Zielke 1968), so ringing amplitudes are upper bounds
- Inlet is an ideal pressure source that reflects waves fully
