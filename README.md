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

# three-duct comparison (0.25 in x 36 in, 0.25 in x 8 in, 0.75 in x 2 m)
python compare_ducts.py
```

Lengths accept `mm, cm, m, in, ft`; volumes `m3, L, cc, in3`; flows
`ppm` (lb/min), `pps`, `pph`, `g/s`, `kg/s`.

## Example results

![Three-duct comparison](examples/compare_ducts.png)

| | 0.25 in × 36 in | 0.25 in × 8 in | 0.75 in × 2 m |
|---|---|---|---|
| Wave transit L/c | 2.66 ms | 0.59 ms | 5.83 ms |
| Ripple during ramp | ±2.1 psi | ±0.6 psi | ±5.2 psi |
| Ringing period 4L/c | 10.7 ms | 2.4 ms | 23.3 ms |
| Peak outlet pressure | 203.0 psig | 200.6 psig | 203.7 psig |
| Ringing p-p 200–250 ms after ramp | 0.9 psi | ≈0 | 5.0 psi |
| Steady Δp at 0.125 lb/min | 0.018 psi | 0.004 psi | 0.0002 psi |

## Validation

- Steady Δp vs analytic isothermal flow (4 mm × 10 m): 1.986 vs 1.987 psi
- Peak transient Δp vs ramp rate × L/c: 3.18 / 0.70 / 6.94 vs 3.20 / 0.71 / 6.99 psi
- Ringing period equals 4L/c; doubling the grid changes the peak by < 0.2 psi

## Limitations

- Low Mach number (< 0.3): convective momentum flux and kinetic energy neglected
- Quasi-steady friction underestimates damping of fast oscillations
  (Zielke 1968), so ringing amplitudes are upper bounds
- Inlet is an ideal pressure source that reflects waves fully
