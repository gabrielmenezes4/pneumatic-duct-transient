#!/usr/bin/env python3
"""Compare outlet-pressure response of three ducts for a 60->200 psig ramp at
1200 psig/s, each ending in a fixed orifice sized for 0.125 lb/min steady flow
at 200 psig.

    python compare_ducts.py            -> table + compare_ducts.png + compare_ducts.csv
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pneumatic_duct_transient import (Duct, Gas, RampInput, Outlet, simulate,
                                      size_orifice_for_flow, pa_to_psig, IN, LBM, PSI)

CASES = [  # name, diameter [m], length [m], cells
    ("Duct 1: 0.25 in x 36 in", 0.25 * IN, 36 * IN, 60),
    ("Duct 2: 0.25 in x 8 in",  0.25 * IN, 8 * IN, 30),
    ("Duct 3: 0.375 in x 2 m",  0.375 * IN, 2.0, 80),
]
MDOT = 0.125 * LBM / 60          # 0.125 lb/min
T_END = 0.40                     # s
DT_OUT = 2e-5                    # s, fine sampling to resolve short-duct ringing

gas = Gas()
ramp = RampInput(60, 200, 1200)
results = []
for name, D, L, n in CASES:
    duct = Duct(L, D)
    d, CdA, _ = size_orifice_for_flow(MDOT, 200, duct, gas, Outlet())
    out = Outlet(orifice_diameter=d)
    r = simulate(duct, gas, ramp, out, n_cells=n, t_end=T_END, dt_out=DT_OUT)
    # outlet-specific metrics
    pin, pout, t = r.p_in, r.p[:, -1], r.t
    t0, t1 = ramp.t_start, ramp.t_start + ramp.ramp_time
    inramp = (t > t0 + 4 * L / 343) & (t < t1)         # after first wave arrival
    err = (pin - pout)[inramp] / PSI
    r.metrics["mean_lag_s"] = err.mean() / ramp.rate_psig_s
    r.metrics["ramp_ripple_psi"] = 0.5 * (err.max() - err.min())
    for key, (a_, b_) in {"ring_pp_early": (0, .05), "ring_pp_late": (.2, .25)}.items():
        w_ = (t >= t1 + a_) & (t < t1 + b_)
        r.metrics[key] = (pout[w_].max() - pout[w_].min()) / PSI
    results.append((name, duct, out, r))

# ---------------------------------------------------------------- table
rows = [
    ("Orifice dia (Cd 0.62)", lambda d, o, m: o.orifice_diameter / IN, "in"),
    ("Duct volume", lambda d, o, m: d.area * d.length / IN**3, "in^3"),
    ("Acoustic transit L/c", lambda d, o, m: m["wave_transit_time_s"] * 1e3, "ms"),
    ("Ringing period 4L/c", lambda d, o, m: 4 * m["wave_transit_time_s"] * 1e3, "ms"),
    ("Mean outlet lag in ramp", lambda d, o, m: m["mean_lag_s"] * 1e3, "ms"),
    ("Staircase ripple +/-", lambda d, o, m: m["ramp_ripple_psi"], "psi"),
    ("Ringing p-p 0-50ms post", lambda d, o, m: m["ring_pp_early"], "psi"),
    ("Ringing p-p 200-250ms post", lambda d, o, m: m["ring_pp_late"], "psi"),
    ("Peak outlet pressure", lambda d, o, m: m["outlet_peak_psig"], "psig"),
    ("Outlet overshoot", lambda d, o, m: m["outlet_overshoot_psi"], "psi"),
    ("Max dp inlet-outlet", lambda d, o, m: m["max_transient_dp_psi"], "psi"),
    ("Steady dp @0.125 lb/min", lambda d, o, m: m["steady_dp_analytic_psi"], "psi"),
    ("Peak gas temperature", lambda d, o, m: m["peak_gas_T_C"], "degC"),
]
w = 26
print(f"{'':28s}" + "".join(f"{c[0][:6]:>{w}s}" for c in CASES))
print(f"{'':28s}" + "".join(f"{c[0][8:]:>{w}s}" for c in CASES))
for label, fn, unit in rows:
    vals = "".join(f"{fn(d, o, r.metrics):>{w}.4g}" for _, d, o, r in results)
    print(f"{label + ' [' + unit + ']':28s}{vals}")

# ---------------------------------------------------------------- plots
fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
t0, t1 = ramp.t_start, ramp.t_start + ramp.ramp_time
colors = ["C0", "C1", "C2"]
r0 = results[0][3]

def outlet(r):
    return pa_to_psig(r.p[:, -1])

a = ax[0, 0]
a.plot(r0.t * 1e3, pa_to_psig(r0.p_in), "k--", lw=1, label="inlet (imposed)")
for (name, *_ , r), c in zip(results, colors):
    a.plot(r.t * 1e3, outlet(r), c, lw=1.3, label=name)
a.set(title="Outlet pressure - full response", xlabel="time [ms]", ylabel="psig",
      xlim=(0, 400))
a.legend(fontsize=8); a.grid(alpha=.3)

a = ax[0, 1]   # zoom: start of ramp
a.plot(r0.t * 1e3, pa_to_psig(r0.p_in), "k--", lw=1, label="inlet")
for (name, *_ , r), c in zip(results, colors):
    a.plot(r.t * 1e3, outlet(r), c, lw=1.3, label=name)
a.set(title="Zoom: ramp start (wave arrival, dead time)", xlabel="time [ms]",
      ylabel="psig", xlim=(t0 * 1e3 - 1, t0 * 1e3 + 25), ylim=(58, 90))
a.grid(alpha=.3)

a = ax[1, 0]   # zoom: end of ramp
a.plot(r0.t * 1e3, pa_to_psig(r0.p_in), "k--", lw=1, label="inlet")
for (name, *_ , r), c in zip(results, colors):
    a.plot(r.t * 1e3, outlet(r), c, lw=1.3, label=name)
a.set(title="Zoom: ramp end (overshoot / ringing)", xlabel="time [ms]",
      ylabel="psig", xlim=(t1 * 1e3 - 10, t1 * 1e3 + 60), ylim=(185, 210))
a.grid(alpha=.3)

a = ax[1, 1]
for (name, *_ , r), c in zip(results, colors):
    a.plot(r.t * 1e3, (r.p_in - r.p[:, -1]) / PSI, c, lw=1.1, label=name)
a.axhline(0, color="k", lw=.5)
a.set(title="Inlet - outlet pressure difference", xlabel="time [ms]", ylabel="psi",
      xlim=(0, 250))
a.legend(fontsize=8); a.grid(alpha=.3)

fig.suptitle("60 -> 200 psig @ 1200 psig/s, end orifice sized for 0.125 lb/min at 200 psig")
fig.tight_layout()
fig.savefig("compare_ducts.png", dpi=130)
print("plot saved: compare_ducts.png")

# ---------------------------------------------------------------- csv of outlet pressures
cols = [r0.t, pa_to_psig(r0.p_in)] + [outlet(r) for *_, r in results]
np.savetxt("compare_ducts.csv", np.column_stack(cols), delimiter=",", comments="",
           header="t_s,p_inlet_psig," + ",".join(f"p_outlet_duct{i + 1}_psig" for i in range(3)))
print("csv saved: compare_ducts.csv")
