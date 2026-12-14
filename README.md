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

## Repository contents

| File | What it does |
|---|---|
| [`pneumatic_duct_transient.py`](pneumatic_duct_transient.py) | Transient solver and command-line tool (any duct, ramp, orifice) |
| [`compare_ducts.py`](compare_ducts.py) | Outlet pressure of the three study ducts during the ramp |
| [`pressure_along_ducts.py`](pressure_along_ducts.py) | Pressure along each duct over time; runs each duct to steady state and checks it against the analytic model |
| [`pressure_drop_curves.py`](pressure_drop_curves.py) | Steady pressure drop and outlet pressure versus airflow |
| [`docs/article.md`](docs/article.md) | Write-up of the method and results |
| [`docs/`](docs) | Calculation flowchart (PNG and interactive HTML) |
| [`examples/`](examples) | Charts and CSV files produced by the scripts above |

The three study ducts are 1/4 in × 36 in, 1/4 in × 8 in and 3/8 in × 2 m, each
ramped from 60 to 200 psig at 1200 psig/s and ending in an orifice sized for
0.125 lb/min at 200 psig.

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

# the three study ducts
python compare_ducts.py            # outlet pressure during the ramp        (~1 min)
python pressure_along_ducts.py     # pressure along each duct + steady check (~20 min)
python pressure_drop_curves.py     # steady drop vs airflow                  (~1 s)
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
| Steady Δp at 0.125 lb/min | 0.018 psi | 0.004 psi | 0.006 psi |

### Ringing frequency

Each duct rings in its quarter-wave mode: almost closed at the orifice and
held at fixed pressure at the inlet, so the fundamental is f = c / 4L, with
odd overtones at 3f, 5f, … (c = 343 m/s, air at 20 °C).

| Duct | Length | Period 4L/c | Frequency c/4L | Simulated | Overtones 3f, 5f |
|---|---|---|---|---|---|
| Duct 1: 1/4 in × 36 in | 0.914 m | 10.7 ms | 94 Hz | 92 Hz | 282, 469 Hz |
| Duct 2: 1/4 in × 8 in | 0.203 m | 2.37 ms | 422 Hz | 418 Hz | 1267, 2111 Hz |
| Duct 3: 3/8 in × 2 m | 2.00 m | 23.3 ms | 43 Hz | 42 Hz | 129, 215 Hz |

The frequency depends only on length (and gas temperature), not on diameter.
"Simulated" is measured from the outlet pressure over the first ten cycles
after the ramp, on the grids used in `compare_ducts.py`. It reads 1–2 % low
because of grid resolution: for duct 2, 30 / 60 / 120 cells give 418 / 421 /
423 Hz, approaching the theoretical value.

How much ringing is left after the ramp depends on where the duct is in its
4L/c cycle when the ramp stops. For the 3/8 in × 2 m duct, varying the ramp
rate from 1100 to 1300 psig/s moves the post-ramp ringing between 10 and
15 psi peak-to-peak (8 to 19 psi for a 3/4 in bore), so check a design over
the full range of expected ramp rates.

## Steady pressure-drop curves

`pressure_drop_curves.py` sweeps airflow and plots the steady pressure drop and
outlet pressure of the three ducts, using the solver's own isothermal
compressible friction model (Churchill f). Left: drop versus airflow at 200
psig (solid) and 60 psig (dashed) inlet. Right: outlet pressure, one panel per
inlet pressure.

```bash
python pressure_drop_curves.py                    # 200 and 60 psig inlet, 0-0.25 lb/min
python pressure_drop_curves.py --max-flow 10      # wider range, shows where each duct chokes
python pressure_drop_curves.py --p-in 200 150 60  # other inlet pressures
python pressure_drop_curves.py --log              # log-log drop chart
```

![Pressure-drop curves](examples/pressure_drop_curves.png)

| Steady drop, 200 psig inlet | 1/4 in × 36 in | 1/4 in × 8 in | 3/8 in × 2 m |
|---|---|---|---|
| 0.05 lb/min | 0.0036 psi | 0.0008 psi | 0.0010 psi |
| 0.125 lb/min (design) | 0.018 psi | 0.0040 psi | 0.0056 psi |
| 0.25 lb/min | 0.065 psi | 0.014 psi | 0.019 psi |

At 60 psig inlet the drops are about three times larger (0.19 psi for the
36 in duct at 0.25 lb/min). The flow is laminar below 0.03–0.04 lb/min, which
shows as a change of slope in the curves.

### Density-normalized drop, Δp · σ/σ₀

The script also writes `pressure_drop_curves_normalized.png`, with the drop
normalized to standard air density:

- σ/σ₀ = ρ_mean / ρ₀, with ρ_mean = (p₁ + p₂)/2RT the mean gas density in the
  duct and ρ₀ standard air at 14.696 psia and 20 °C (0.0752 lb/ft³)
- Δp · σ/σ₀ is the drop the duct would have at standard density

Rearranged, the isothermal model reads Δp · ρ_mean = (G²/2)[fL/D + 2 ln(p₁/p₂)],
and f depends only on airflow, so the normalized drop is a single curve per
duct whatever the inlet pressure: the 200 and 60 psig curves agree within 0.1 %.
To get the real drop at another pressure, divide by that pressure's σ/σ₀
(about p_abs / 14.696 psia; 14.6 at 200 psig, 5.08 at 60 psig).

![Normalized pressure-drop curves](examples/pressure_drop_curves_normalized.png)

| Δp · σ/σ₀ | 1/4 in × 36 in | 1/4 in × 8 in | 3/8 in × 2 m |
|---|---|---|---|
| 0.05 lb/min | 0.053 psi | 0.012 psi | 0.015 psi |
| 0.125 lb/min (design) | 0.27 psi | 0.059 psi | 0.081 psi |
| 0.25 lb/min | 0.94 psi | 0.21 psi | 0.28 psi |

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
- Three study ducts run to steady state: drop and profile match the analytic
  model within 1e-6 psi, and the orifice flow settles at 0.1250 lb/min
- Peak transient Δp vs ramp rate × L/c: 3.18 / 0.70 / 6.95 vs 3.20 / 0.71 / 6.99 psi
- Ringing period equals 4L/c; doubling the grid changes the peak by < 0.2 psi

## Limitations

- Low Mach number (< 0.3): convective momentum flux and kinetic energy neglected
- Quasi-steady friction underestimates damping of fast oscillations
  (Zielke 1968), so ringing amplitudes are upper bounds
- Inlet is an ideal pressure source that reflects waves fully
