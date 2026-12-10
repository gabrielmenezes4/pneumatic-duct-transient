#!/usr/bin/env python3
"""Pressure along each duct over time, and a steady-state check of the
transient solver against the analytic steady model.

For each of the three ducts (60 -> 200 psig at 1200 psig/s, end orifice sized
for 0.125 lb/min at 200 psig) this script runs pneumatic_duct_transient.simulate
twice:

  1. a SHORT run (0.4 s, fine sampling) to show the transient: pressure at
     several stations along the duct versus time, a position-time map of the
     waves, and pressure profiles along the duct at chosen instants;
     -> examples/pressure_along_duct_1.png, _2.png, _3.png (one chart per duct)

  2. a LONG run, long enough for the ringing to die out AND for the
     compression-heated gas to cool back to the wall temperature, to check
     that the transient solver settles on the same answer as the steady model
     used to size the orifice (flowchart Step 2):
        p1^2 - p2^2 = G^2 R T [ f L/D + 2 ln(p1/p2) ]   (isothermal, Churchill f)
     -> examples/steady_state_check.png and a console table

    python pressure_along_ducts.py                 # everything (~10 min on 4 cores)
    python pressure_along_ducts.py --no-steady     # transient charts only (~1 min)
    python pressure_along_ducts.py --t-steady 5    # force the long-run length [s]
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np
import matplotlib
matplotlib.use("Agg")                     # render to file, no display needed
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

# Same model, gas, units and orifice sizing as the transient solver.
from pneumatic_duct_transient import (Duct, Gas, RampInput, Outlet, Result, simulate,
                                      size_orifice_for_flow, steady_dp_isothermal,
                                      psig_to_pa, pa_to_psig, IN, LBM, PSI)


# ============================================================================
# Block 1 - Inputs (identical to compare_ducts.py)
# ============================================================================
CASES = [  # label, internal diameter [m], length [m], cells
    ("Duct 1: 1/4 in × 36 in", 0.25 * IN, 36 * IN, 60),
    ("Duct 2: 1/4 in × 8 in",  0.25 * IN, 8 * IN, 30),
    ("Duct 3: 3/8 in × 2 m",   0.375 * IN, 2.0, 80),
]
MDOT = 0.125 * LBM / 60                   # design flow, 0.125 lb/min [kg/s]
PPM = LBM / 60                            # 1 lb/min [kg/s]
RAMP = RampInput(60, 200, 1200)           # 60 -> 200 psig at 1200 psig/s
T_SHORT, DT_SHORT = 0.40, 1e-4            # transient run: length, sampling [s]
DT_LONG = 2e-3                            # steady run sampling [s]
STATIONS = [0.0, 0.25, 0.5, 0.75, 1.0]    # positions along the duct, x/L


# ============================================================================
# Block 2 - Run length needed to reach steady state
# ============================================================================
def steady_run_length(duct: Duct, gas: Gas):
    """Estimate how long the LONG run must be [s].

    Three processes must finish before the duct is in steady state:
      - acoustic ringing, damped by laminar wall friction (f = 64/Re gives a
        flow decay rate 32 mu / (rho D^2); half of the oscillation energy is
        in compression, so the amplitude decays at half that rate):
        tau_ring = rho D^2 / (16 mu)   (an upper bound: early ringing is faster)
      - cooling of the compression-heated gas through the wall:
        tau_th = rho cp D / (4 h),  h = Nu k / D,  Nu = 3.66 (laminar)
      - flushing of the duct contents through the orifice:
        tau_res = (gas mass in duct) / mdot
    The run lasts 7 times the longest of these (residual < 0.1 %), at least 2 s."""
    T, p = gas.T_supply, psig_to_pa(RAMP.p_end_psig)
    rho = p / (gas.R * T)
    D = duct.diameter
    tau_ring = rho * D**2 / (16 * gas.mu(T))
    tau_th = rho * gas.cp * D**2 / (4 * 3.66 * gas.k(T))
    tau_res = rho * duct.area * duct.length / MDOT
    return max(2.0, 7 * max(tau_ring, tau_th, tau_res)), (tau_ring, tau_th, tau_res)


# ============================================================================
# Block 3 - One simulation (run in a worker process)
# ============================================================================
def run_case(job):
    """job = (case index, 'short' | 'long', t_end or None). Sizes the orifice
    for 0.125 lb/min at 200 psig exactly as compare_ducts.py does, runs the
    transient solver and returns (index, kind, Result, orifice diameter)."""
    i, kind, t_end = job
    _, D, L, n = CASES[i]
    gas, duct = Gas(), Duct(L, D)
    d, _, _ = size_orifice_for_flow(MDOT, RAMP.p_end_psig, duct, gas, Outlet())
    out = Outlet(orifice_diameter=d)
    if kind == "short":
        r = simulate(duct, gas, RAMP, out, n_cells=n, t_end=T_SHORT, dt_out=DT_SHORT)
    else:
        r = simulate(duct, gas, RAMP, out, n_cells=n, t_end=t_end, dt_out=DT_LONG)
    return i, kind, r, d


# ============================================================================
# Block 4 - Chart of the transient along one duct
# ============================================================================
def plot_duct(i, r, r_long, fname):
    """Four panels for one duct:
      (a) pressure vs time at stations x/L = 0, 0.25, 0.5, 0.75, 1, full run
      (b) the same, zoomed on the end of the ramp (overshoot and ringing)
      (c) position-time map of p(x, t) - p_in(t): how far each point of the
          duct is above (red) or below (blue) the inlet; wave fronts appear
          as diagonal stripes travelling at the speed of sound
      (d) pressure profile along the duct, minus the inlet pressure, at chosen
          instants, plus the final steady profile from the long run"""
    label, D, L, _ = CASES[i]
    t_ms = r.t * 1e3
    x = np.concatenate(([0.0], r.x))                       # add the inlet (x = 0)
    p_x = np.column_stack((r.p_in, r.p))                   # [n_t, N + 1] Pa abs
    t0, t1 = RAMP.t_start, RAMP.t_start + RAMP.ramp_time
    c0 = float(Gas().sound_speed(Gas().T_supply))
    period = 4 * L / c0                                     # ringing period 4L/c

    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    cmap = plt.get_cmap("viridis")

    # (a)/(b) pressure at stations along the duct versus time
    for k, s in enumerate(STATIONS):
        j = int(np.argmin(np.abs(x - s * L)))              # nearest grid point
        name = ("inlet" if s == 0 else "outlet" if s == 1 else f"x = {s:g} L") + \
            f" ({x[j]:.3g} m)"
        col = cmap(k / (len(STATIONS) - 1) * 0.9)
        for a in (ax[0, 0], ax[0, 1]):
            a.plot(t_ms, pa_to_psig(p_x[:, j]), color=col, lw=1.3 if s in (0, 1) else 1.0,
                   ls="--" if s == 0 else "-", label=name)
    ax[0, 0].set(title="(a) Pressure at points along the duct", xlabel="time [ms]",
                 ylabel="pressure [psig]", xlim=(0, T_SHORT * 1e3))
    ax[0, 0].legend(fontsize=8, loc="lower right")
    ax[0, 1].set(title="(b) Zoom: end of the ramp", xlabel="time [ms]",
                 ylabel="pressure [psig]",
                 xlim=(t1 * 1e3 - 10, t1 * 1e3 + max(60, 3 * period * 1e3)))
    w = (r.t > t1 - 0.01) & (r.t < t1 + max(0.06, 3 * period))
    lo, hi = pa_to_psig(p_x[w].min()), pa_to_psig(p_x[w].max())
    ax[0, 1].set_ylim(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo))

    # (c) position-time map of the deviation from the inlet pressure
    #     The window is scaled to the duct's own ringing period (2 periods
    #     before the ramp end to 6 after) so the waves are resolved in every duct.
    dev = (p_x - r.p_in[:, None]) / PSI
    m = (r.t >= t1 - 2 * period) & (r.t <= min(T_SHORT, t1 + 6 * period))
    vmax = np.abs(dev[m]).max()
    pc = ax[1, 0].pcolormesh(t_ms[m], x, dev[m].T, cmap="RdBu_r", shading="auto",
                             norm=TwoSlopeNorm(0, -vmax, vmax), rasterized=True)
    fig.colorbar(pc, ax=ax[1, 0], label="p(x, t) − p_inlet(t)  [psi]")
    ax[1, 0].axvline(t1 * 1e3, color="k", lw=0.7, ls=":")
    ax[1, 0].text(t1 * 1e3, L, " ramp end", va="top", fontsize=8)
    ax[1, 0].set(title="(c) Pressure relative to the inlet, around the ramp end",
                 xlabel="time [ms]", ylabel="position along duct x [m]")

    # (d) profiles along the duct at chosen instants (deviation from inlet)
    snaps = [(t0 + 0.5 * (t1 - t0), "mid-ramp"),
             (t1, "ramp end"),
             (t1 + period / 4, "ramp end + ¼ period"),
             (t1 + period / 2, "ramp end + ½ period"),
             (t1 + 0.1, "ramp end + 100 ms")]
    scol = plt.get_cmap("plasma")
    for k, (ts, nm) in enumerate(snaps):
        n = int(np.argmin(np.abs(r.t - ts)))
        ax[1, 1].plot(x, dev[n], color=scol(k / len(snaps) * 0.85), lw=1.3,
                      label=f"{nm}, t = {r.t[n] * 1e3:.1f} ms")
    if r_long is not None:   # final steady profile, last sample of the long run
        xl = np.concatenate(([0.0], r_long.x))
        dl = (np.concatenate(([r_long.p_in[-1]], r_long.p[-1])) - r_long.p_in[-1]) / PSI
        ax[1, 1].plot(xl, dl, "k-", lw=2, label=f"steady, t = {r_long.t[-1]:.1f} s")
    ax[1, 1].axhline(0, color="k", lw=0.5)
    ax[1, 1].set(title="(d) Pressure profile along the duct, relative to the inlet",
                 xlabel="position along duct x [m]", ylabel="p(x) − p_inlet  [psi]",
                 xlim=(0, L))
    ax[1, 1].legend(fontsize=8)

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.suptitle(f"{label}: 60 → 200 psig at 1200 psig/s, end orifice for 0.125 lb/min · "
                 f"L/c = {L / c0 * 1e3:.2f} ms, ringing period 4L/c = {period * 1e3:.1f} ms",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(fname, dpi=120)
    plt.close(fig)
    print(f"plot saved: {fname}")


# ============================================================================
# Block 5 - Steady-state check: transient solver vs analytic steady model
# ============================================================================
def steady_values(i, r):
    """Final values of the long run (averaged over its last 0.2 s) and the
    analytic steady model at the same inlet pressure.
    Two analytic references are used:
      - design: drop at exactly 0.125 lb/min (what the orifice was sized for)
      - same-flow: drop at the flow the simulation actually ends with, which
        isolates the friction model from any leftover thermal error in flow."""
    _, D, L, _ = CASES[i]
    gas, duct = Gas(), Duct(L, D)
    win = r.t >= r.t[-1] - 0.2
    p_in = r.p_in[win].mean()
    p_out = r.p[win, -1].mean()
    q_out = r.q_out[win].mean()
    p_des, dp_des = steady_dp_isothermal(MDOT, p_in, duct, gas)
    _, dp_same = steady_dp_isothermal(q_out, p_in, duct, gas)
    # analytic profile along the duct: same equation applied to a length x
    p_prof = [steady_dp_isothermal(q_out, p_in, Duct(xx, D), gas)[0] for xx in r.x]
    return dict(p_in=p_in, p_out=p_out, q_out=q_out, dp_sim=p_in - p_out,
                p_out_design=p_des, dp_design=dp_des, dp_same=dp_same,
                T_out=r.T[win, -1].mean(), p_prof=np.array(p_prof),
                p_prof_sim=r.p[win].mean(axis=0),
                # drift over the last second: how settled the run is
                q_drift=abs(q_out - r.q_out[r.t >= r.t[-1] - 1.0][0]) / q_out)


def plot_steady(longs, fname):
    """Three rows, one column per duct:
      row 1: inlet-to-outlet drop vs time, with the analytic steady drop
      row 2: orifice flow vs time against 0.125 lb/min, and outlet gas
             temperature (right axis) - the slow part of the settling
      row 3: final steady pressure profile along the duct vs analytic"""
    fig, ax = plt.subplots(3, 3, figsize=(16, 11))
    for i, r in sorted(longs.items()):
        label, D, L, _ = CASES[i]
        sv = steady_values(i, r)
        # row 1: drop vs time; y range set by the analytic value so the early
        # ringing (several psi) is clipped and the approach is visible
        a = ax[0, i]
        a.plot(r.t, (r.p_in - r.p[:, -1]) / PSI, "C0", lw=1, label="simulated p_in − p_out")
        a.axhline(sv["dp_design"] / PSI, color="k", ls="--", lw=1,
                  label=f"analytic at 0.125 lb/min: {sv['dp_design'] / PSI:.4f} psi")
        a.set(title=label, xlabel="time [s]", ylabel="drop inlet → outlet [psi]",
              ylim=(-2 * sv["dp_design"] / PSI, 4 * sv["dp_design"] / PSI),
              xlim=(0, r.t[-1]))
        a.legend(fontsize=8)
        # row 2: outflow and outlet temperature vs time
        a = ax[1, i]
        a.plot(r.t, r.q_out / PPM, "C2", lw=1.2, label="orifice flow")
        a.axhline(0.125, color="k", ls="--", lw=1, label="0.125 lb/min (design)")
        a.set(xlabel="time [s]", ylabel="orifice flow [lb/min]", xlim=(0, r.t[-1]),
              ylim=(0.09, 0.15))
        b = a.twinx()
        b.plot(r.t, r.T[:, -1] - 273.15, "C3", lw=1, alpha=0.7, label="outlet gas T")
        b.set_ylabel("outlet gas temperature [°C]", color="C3")
        h1, l1 = a.get_legend_handles_labels(); h2, l2 = b.get_legend_handles_labels()
        a.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower right")
        # row 3: steady profile along the duct, deviation from inlet
        a = ax[2, i]
        a.plot(r.x, (sv["p_prof_sim"] - sv["p_in"]) / PSI, "o", ms=3, color="C0",
               label="simulated (final)")
        a.plot(r.x, (sv["p_prof"] - sv["p_in"]) / PSI, "k-", lw=1.2,
               label="analytic, same flow")
        a.set(xlabel="position along duct x [m]", ylabel="p(x) − p_inlet [psi]", xlim=(0, L))
        a.legend(fontsize=8)
        for aa in ax[:, i]:
            aa.grid(alpha=0.3)
    fig.suptitle("Steady-state check: transient solver run to steady state vs the analytic "
                 "steady model (isothermal compressible flow, Churchill f), 200 psig inlet",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(fname, dpi=120)
    plt.close(fig)
    print(f"plot saved: {fname}")


def print_steady_table(longs):
    """Console table comparing the long-run end state with the steady model."""
    rows = [
        ("run length [s]", lambda r, s: r.t[-1]),
        ("orifice flow, sim [lb/min]", lambda r, s: s["q_out"] / PPM),
        ("orifice flow, design [lb/min]", lambda r, s: 0.125),
        ("outlet gas T, sim [°C]", lambda r, s: s["T_out"] - 273.15),
        ("outlet p, sim [psig]", lambda r, s: pa_to_psig(s["p_out"])),
        ("outlet p, analytic [psig]", lambda r, s: pa_to_psig(s["p_out_design"])),
        ("drop, sim [psi]", lambda r, s: s["dp_sim"] / PSI),
        ("drop, analytic @0.125 [psi]", lambda r, s: s["dp_design"] / PSI),
        ("drop, analytic @sim flow [psi]", lambda r, s: s["dp_same"] / PSI),
        ("flow drift last 1 s [%]", lambda r, s: 100 * s["q_drift"]),
    ]
    vals = {i: steady_values(i, r) for i, r in longs.items()}
    print("\nSteady-state check (long run vs analytic steady model)")
    print(f"{'':32s}" + "".join(f"{CASES[i][0][:6]:>14s}" for i in sorted(longs)))
    for name, fn in rows:
        print(f"{name:32s}" + "".join(f"{fn(longs[i], vals[i]):>14.5g}" for i in sorted(longs)))
    return vals


# ============================================================================
# Block 6 - Cache of the long runs (optional, --cache)
# ============================================================================
def _cache_file(folder, job):
    i, _, t_end = job
    return os.path.join(folder, f"long_duct{i + 1}_{t_end:.2f}s.npz")


def _save(f, r):
    np.savez_compressed(f, t=r.t, x=r.x, p=r.p, T=r.T, q=r.q, p_in=r.p_in, q_out=r.q_out)


def _load(f):
    d = np.load(f)
    return Result(d["t"], d["x"], d["p"], d["T"], d["q"], d["p_in"], d["q_out"])


# ============================================================================
# Block 7 - Main: launch the runs in parallel, then plot and report
# ============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-steady", action="store_true", help="skip the long steady-state runs")
    ap.add_argument("--t-steady", type=float, default=None,
                    help="length of the long runs [s] (default: estimated per duct)")
    ap.add_argument("--outdir", default="examples")
    ap.add_argument("--jobs", type=int, default=4, help="parallel processes")
    ap.add_argument("--cache", default=None,
                    help="folder to save/load the long runs (.npz), to replot without rerunning")
    a = ap.parse_args()

    gas = Gas()
    jobs = [(i, "short", None) for i in range(len(CASES))]
    if not a.no_steady:
        for i, (label, D, L, _) in enumerate(CASES):
            t_need, (tr, tt, tres) = steady_run_length(Duct(L, D), gas)
            t_run = a.t_steady or t_need
            print(f"{label}: ringing decay {tr:.2f} s, thermal {tt:.2f} s, "
                  f"flushing {tres:.2f} s -> long run {t_run:.1f} s")
            jobs.append((i, "long", t_run))
    # Longest jobs first so the pool finishes as early as possible.
    # With --cache, long runs already computed with the same length are loaded
    # from disk instead of rerun (they take minutes; the plots take seconds).
    longs = {}
    if a.cache:
        os.makedirs(a.cache, exist_ok=True)
        for j in [j for j in jobs if j[1] == "long"]:
            f = _cache_file(a.cache, j)
            if os.path.exists(f):
                longs[j[0]] = _load(f)
                jobs.remove(j)
                print(f"loaded {f}")
    jobs.sort(key=lambda j: -(j[2] or 0))
    with Pool(a.jobs) as pool:
        out = pool.map(run_case, jobs)
    shorts = {i: r for i, k, r, _ in out if k == "short"}
    for i, k, r, _ in out:
        if k == "long":
            longs[i] = r
            if a.cache:
                _save(_cache_file(a.cache, (i, k, r.t[-1])), r)

    for i in range(len(CASES)):
        plot_duct(i, shorts[i], longs.get(i), f"{a.outdir}/pressure_along_duct_{i + 1}.png")
    if longs:
        print_steady_table(longs)
        plot_steady(longs, f"{a.outdir}/steady_state_check.png")


if __name__ == "__main__":
    main()
