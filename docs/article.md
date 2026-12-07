# Transient Response of Pneumatic Ducts to Fast Pressure Ramps

Dec 7, 2026 · Gabriel Menezes da Silva

## Abstract

A pneumatic duct fed by a fast pressure ramp delivers that pressure to its outlet in steps, overshoots, and then rings at a frequency set only by its length. This article models a duct driven from 60 to 200 psig at 1200 psig/s and ending in a fixed orifice that passes 0.125 lb/min in steady state. A 1D compressible-flow solver with friction and wall heat transfer was written in Python and checked against analytic results. Three ducts were compared: 1/4 in × 36 in, 1/4 in × 8 in and 3/8 in × 2 m. All three track the inlet on average, with no meaningful lag. The 8 in duct stays within 0.7 psi of the inlet. The 3/8 in × 2 m duct overshoots by 6 psi and rings at 43 Hz: about 12 psi peak-to-peak just after the ramp, and still 5.6 psi 250 ms later. Steady pressure drop at 0.125 lb/min is negligible in every case (0.02 psi or less).

## 1. Introduction

The pressure at the end of a pneumatic line does not follow its source instantly. A change travels down the duct at the speed of sound, reflects at the far end, and can overshoot before it settles. For a sensor, valve or actuator at the end of the line, that transient matters as much as the steady pressure drop.

The case studied here is a supply that ramps from 60 to 200 psig at 1200 psig/s, a ramp of 116.7 ms. The duct ends in a fixed orifice sized to pass 0.125 lb/min (0.945 g/s) of air at 200 psig. The questions were:

1. What is the pressure drop along the duct, during the ramp and in steady state?
2. How does the outlet pressure follow the inlet in time: delay, overshoot and ringing?
3. How do diameter and length change that response?

## 2. Method

The solver integrates one-dimensional compressible flow along the duct, with mass flow ṁ = ρuA as the flow variable:

$$
\frac{\partial(\rho A)}{\partial t}+\frac{\partial \dot m}{\partial x}=0,\qquad \frac{\partial \dot m}{\partial t}+A\frac{\partial p}{\partial x}=-\frac{f\,\dot m|\dot m|}{2DA\rho}
$$

$$
\frac{\partial(\rho A c_v T)}{\partial t}+\frac{\partial(\dot m\,c_pT)}{\partial x}=h\,\pi D\,(T_w-T),\qquad p=\rho RT
$$

The duct is divided into N cells that hold mass and internal energy, joined by N links that hold mass flow (a staggered grid [7]). Friction uses the Churchill correlation [2], valid from laminar to turbulent flow. Wall heat transfer uses Nu = 3.66 in laminar flow [4] and the Gnielinski correlation in turbulent flow [3], with Sutherland laws for viscosity and conductivity [5].

The inlet is an ideal reservoir that follows the ramp at the supply temperature. The outlet is a compressible orifice, choked below a pressure ratio of 0.528 [1]. Its effective area is sized first, from the steady state: the isothermal friction drop along the duct [1] gives the orifice upstream pressure, and the orifice law then gives the area that passes 0.125 lb/min. With Cd = 0.62 this is a 0.745 mm (0.029 in) orifice. The duct starts at 60 psig carrying the orifice's steady flow, so the simulation begins without a start-up wave.

The 3N equations are advanced with fourth-order Runge–Kutta. The time step obeys the Courant–Friedrichs–Lewy (CFL) limit [8]: a wave may cross at most half a cell per step, so Δt = 0.5 Δx / max(c + |u|). The speed of sound is not imposed anywhere: waves travel at c = √(γRT) because the momentum, mass and energy equations together form a wave equation.

![Solver calculation flow](solver_flowchart_diagram.png)

*Figure 1. Solver calculation flow, numbered as in the code comments. The [full flowchart sheet](solver_flowchart_full.png) adds the equations at each step and the references.*

Steps 1 to 4 run once. The loop holds the physics and repeats 10,000 to 40,000 times for the ducts studied here.

## 3. Verification

The solver reproduces every analytic result it was checked against to within 1%.

| Check | Simulated | Expected |
| --- | --- | --- |
| Steady Δp, 4 mm × 10 m duct at 0.125 lb/min | 1.986 psi | 1.987 psi (isothermal friction flow) |
| Peak transient Δp, ducts 1 / 2 / 3 | 3.18 / 0.70 / 6.95 psi | 3.20 / 0.71 / 6.99 psi (ramp rate × L/c) |
| Ringing period | 4L/c | 4L/c (quarter-wave mode) |
| Grid doubled, change in peak outlet pressure | < 0.2 psi | 0 |

The second row is the most useful check for design. When the ramp is fast compared with the wave travel time, the largest pressure difference along the duct is simply the ramp rate times L/c, independent of friction.

## 4. Results

The shortest duct follows its inlet almost exactly; the 2 m duct overshoots most and rings longest. Each duct was run for 0.4 s with its own orifice, sized for 0.125 lb/min at 200 psig (0.0293 in in all three cases).

| Outlet response | Duct 1: 1/4 in × 36 in | Duct 2: 1/4 in × 8 in | Duct 3: 3/8 in × 2 m |
| --- | --- | --- | --- |
| Wave transit time L/c | 2.66 ms | 0.59 ms | 5.83 ms |
| Mean lag behind inlet during ramp | 0.14 ms | 0.01 ms | 0.41 ms |
| Step ripple around the ramp | ±2.1 psi | ±0.6 psi | ±3.2 psi |
| Ringing period 4L/c | 10.7 ms | 2.4 ms | 23.3 ms |
| Peak outlet pressure | 203.0 psig | 200.6 psig | 206.1 psig |
| Ringing peak-to-peak, 0–50 ms after ramp | 5.9 psi | 1.2 psi | 12.0 psi |
| Ringing peak-to-peak, 200–250 ms after ramp | 0.9 psi | about 0 | 5.6 psi |
| Largest inlet-to-outlet difference | 3.2 psi | 0.7 psi | 6.9 psi |
| Steady Δp at 0.125 lb/min | 0.018 psi | 0.004 psi | 0.005 psi |
| Peak gas temperature | 81 °C | 71 °C | 108 °C |

The compression that comes with the ramp heats the gas trapped near the closed end, up to 108 °C in duct 3. Hot gas passes less mass through a choked orifice. In a 1/2 in × 5 m test run, the orifice flow sat about 12% below 0.125 lb/min after the ramp and reached it only after about 3 s, once the gas had cooled to the wall temperature.

![Outlet pressure of the three ducts](../examples/compare_ducts.png)

*Figure 2. Outlet pressure of the three ducts against the imposed inlet ramp. Top left: full response. Top right: ramp start, where duct 3's first wave arrives at 10.8 ms and the outlet rises in steps. Bottom left: ramp end, with overshoot and ringing at 4L/c. Bottom right: inlet minus outlet pressure.*

## 5. Discussion

Each duct behaves like an organ pipe: almost closed at the orifice, held at fixed pressure at the inlet, with waves bouncing between the two ends.

**Dead time.** Nothing reaches the outlet until the first wave arrives, L/c after the ramp starts: 5.8 ms for the 2 m duct. Before then the gas at the outlet has no way of knowing that the inlet has changed.

**Steps during the ramp.** The tiny orifice acts almost like a wall. An arriving compression wave brings the gas there to rest and reflects with the same sign, doubling the local pressure rise. The supply reflects the returning wave with the opposite sign. The outlet therefore rises at twice the ramp rate for 2L/c, then stays flat for 2L/c, and repeats. On average it keeps pace with the inlet, which is why the mean lag is under 0.5 ms, but it alternates between running ahead and falling behind by about ±(ramp rate × L/c): ±7 psi for duct 3 in theory and ±3.2 psi simulated. Friction in the narrow bore smooths the steps, and the heated gas raises c.

**Ringing.** A pipe closed at one end and held at fixed pressure at the other has a natural mode with period 4L/c: 23.3 ms, or 43 Hz, for duct 3. Gas sloshes back and forth along the duct, trading momentum for compression like a mass on a spring. The sudden changes of slope at the start and end of the ramp each excite this mode.

**Damping.** Three paths can remove the ringing energy, and only friction does much here:

- Wall friction acts on the wall, and wall area per unit volume of gas is 4/D. A 3/8 in bore has two thirds of the wall of a 1/4 in bore per unit gas, and twice that of a 3/4 in bore.
- The 0.75 mm orifice passes about 1 g/s, so almost no wave energy leaves through it.
- The model's ideal supply reflects every wave back into the duct.

The simulation shows the effect. Duct 3's ringing falls from 12.0 to 5.6 psi peak-to-peak over 200 ms, a decay time of about 0.26 s. The same length at 3/4 in bore decays about half as fast (0.5 s), and duct 1 decays in about 0.11 s.

**Timing of the ramp end.** The start and the end of the ramp each excite the mode. Depending on where the duct is in its 23 ms cycle when the ramp stops, the end either reinforces or partly cancels the ringing left from the start. Changing the ramp rate by ±8% (1100 to 1300 psig/s) moved duct 3's ringing just after the ramp between 10 and 15 psi peak-to-peak. A 3/4 in bore was more sensitive, between 8 and 19 psi: at exactly 1200 psig/s it happened to sit near a cancellation.

**Design implications.** A sensor or valve at the end of duct 3 sees a 43 Hz oscillation of about ±6 psi just after every pressure change, still about ±3 psi 250 ms later, enough to trip limits or upset a regulator's control loop. Ripple scales with both length and ramp rate, so a shorter duct or a slower ramp reduces it directly. A smaller bore adds damping, and at 0.125 lb/min it costs almost no steady pressure drop. A damping restrictor at the inlet, or a snubber at the sensor, absorbs wave energy without changing the duct. Because the residual ringing depends on ramp timing, a design should be checked over the full range of expected ramp rates, not one value.

## 6. Limitations

The ringing amplitudes are upper bounds; the timing results are not affected.

- **Quasi-steady friction.** Friction is computed as if the flow were steady. Unsteady boundary layers add damping at high frequency [9], so real ringing dies out faster, especially in the 1/4 in lines.
- **Ideal supply.** A real regulator, valve or plenum absorbs part of each reflected wave instead of returning all of it.
- **Low Mach number.** Convective momentum and kinetic energy are neglected, which holds below Mach 0.3. The highest Mach number in these runs was 0.11, in duct 3.
- **First-order upwind energy transport.** It smears temperature fronts slightly but does not change pressures.
- **Air as a perfect gas**, with the wall held at a fixed temperature.

## 7. Conclusions

- At 0.125 lb/min the steady pressure drop is negligible in all three ducts, at most 0.018 psi; the transient sets the design.
- None of the ducts adds meaningful lag. The outlet follows the inlet in steps of ±(ramp rate × L/c) around the ramp, which also gives the largest pressure difference along the duct.
- Each duct rings at 4L/c after the ramp. Length sets the frequency, diameter sets how quickly the ringing dies away, and the timing of the ramp end sets how much is left.
- The 1/4 in × 8 in duct is effectively a direct connection. The 3/8 in × 2 m duct is the worst case: a 6 psi overshoot and a 43 Hz oscillation of 12 psi peak-to-peak that is still 5.6 psi after 250 ms.
- Shorter ducts, smaller bores, slower ramps or a damping restrictor all reduce the oscillation seen at the outlet.

## References

1. Shapiro, A. H. (1953). *The Dynamics and Thermodynamics of Compressible Fluid Flow*, Vol. 1. Ronald Press.
2. Churchill, S. W. (1977). Friction-factor equation spans all fluid-flow regimes. *Chemical Engineering*, 84(24), 91–92.
3. Gnielinski, V. (1976). New equations for heat and mass transfer in turbulent pipe and channel flow. *International Chemical Engineering*, 16(2), 359–368.
4. Incropera, F. P., DeWitt, D. P., Bergman, T. L., Lavine, A. S. *Fundamentals of Heat and Mass Transfer*. Wiley.
5. White, F. M. (2006). *Viscous Fluid Flow*, 3rd ed. McGraw-Hill.
6. Wylie, E. B., Streeter, V. L. (1993). *Fluid Transients in Systems*. Prentice Hall.
7. Patankar, S. V. (1980). *Numerical Heat Transfer and Fluid Flow*. Hemisphere.
8. Courant, R., Friedrichs, K., Lewy, H. (1928). Über die partiellen Differenzengleichungen der mathematischen Physik. *Mathematische Annalen*, 100, 32–74.
9. Zielke, W. (1968). Frequency-dependent friction in transient pipe flow. *Journal of Basic Engineering*, 90(1), 109–115.

The solver, comparison script and an annotated flowchart are in this repository: [pneumatic_duct_transient.py](../pneumatic_duct_transient.py), [compare_ducts.py](../compare_ducts.py) and the [flowchart](solver_flowchart_full.png).
