#!/usr/bin/env python3
"""Steady pressure-drop curves (pressure vs airflow) for the three ducts.

Uses the same steady pressure-drop model as pneumatic_duct_transient.py
(flowchart Step 2, also the steady-dp check in Step 6):

    isothermal compressible pipe flow with friction [Shapiro 1953]
        p1^2 - p2^2 = G^2 R T [ f L/D + 2 ln(p1/p2) ],   G = mdot / A
    Darcy friction factor f from Churchill (1977), all flow regimes,
    viscosity from Sutherland's law, wall roughness 15 um.

For each duct and each inlet pressure, the airflow is swept from zero up to a
maximum; at every flow the outlet pressure p2 and the drop dp = p1 - p2 are
computed. Results go to a chart (pressure_drop_curves.png) and a table
(pressure_drop_curves.csv).

Density-normalized drop (second chart, pressure_drop_curves_normalized.png):

    sigma / sigma_0 = rho_mean / rho_0
        rho_mean = (p1 + p2) / (2 R T)      mean gas density in the duct
        rho_0    = 14.696 psia, 20 °C       standard air, 1.204 kg/m^3 (0.0752 lb/ft^3)
    dp_0 = dp * sigma / sigma_0             drop the duct would have at standard density

  Rearranging the isothermal equation with p1^2 - p2^2 = 2 rho_mean R T dp:
        dp * rho_mean = (G^2 / 2) [ f L/D + 2 ln(p1/p2) ]
  f depends only on Re = G D / mu, so dp * sigma/sigma_0 depends on airflow but
  not on the inlet pressure (apart from the small 2 ln(p1/p2) acceleration
  term): curves for different inlet pressures collapse onto one per duct.

    python pressure_drop_curves.py                         # 200 and 60 psig inlet, 0-0.25 lb/min
    python pressure_drop_curves.py --max-flow 10           # up to 10 lb/min (shows choking)
    python pressure_drop_curves.py --log                   # log-log dp chart
    python pressure_drop_curves.py --p-in 200 100 60 15    # more inlet pressures

The curves are for steady flow only: no ramp, no waves, no orifice. They show
how much pressure a duct loses when it carries a given airflow continuously.
"""
import argparse
import math

import numpy as np
import matplotlib
matplotlib.use("Agg")                    # render to file, no display needed
import matplotlib.pyplot as plt

# Reuse the solver's own model, gas properties and unit constants, so these
# curves are computed with exactly the same equations as the transient code.
from pneumatic_duct_transient import (Duct, Gas, churchill_f, steady_dp_isothermal,
                                      psig_to_pa, pa_to_psig, IN, LBM, PSI)


# ============================================================================
# Block 1 - Inputs: the three ducts, the operating point and the flow units
# ============================================================================
CASES = [  # label, internal diameter [m], length [m]
    ("Duct 1: 1/4 in × 36 in", 0.25 * IN, 36 * IN),
    ("Duct 2: 1/4 in × 8 in",  0.25 * IN, 8 * IN),
    ("Duct 3: 3/8 in × 2 m",   0.375 * IN, 2.0),
]
COLORS = ["C0", "C1", "C2"]               # same colours as compare_ducts.png
PPM = LBM / 60                            # 1 lb/min in kg/s (0.00756 kg/s)
DESIGN_FLOW_PPM = 0.125                   # steady flow of the orifice studied
RE_LAMINAR = 2300                         # laminar / transition boundary
P_STD = 101325.0                          # reference pressure, 14.696 psia [Pa]
T_STD = 293.15                            # reference temperature, 20 °C [K]


# ============================================================================
# Block 2 - One point of a curve: drop, outlet pressure and flow regime
# ============================================================================
def duct_point(mdot, p_in, duct: Duct, gas: Gas):
    """Steady state of one duct at one airflow.

    mdot  : mass flow [kg/s]
    p_in  : inlet pressure [Pa abs]
    Returns a dict with outlet pressure [Pa abs], drop [Pa], Reynolds number,
    Darcy f, inlet/outlet velocity [m/s] and isothermal outlet Mach number.
    p_out and dp are NaN past the duct's limiting (choking) flow."""
    T = gas.T_supply                      # isothermal: gas stays at supply/wall T
    G = mdot / duct.area                  # mass flux [kg/m^2/s]
    Re = G * duct.diameter / gas.mu(T)    # Re = rho u D / mu = G D / mu (constant along duct)
    f = float(churchill_f(max(Re, 1e-9), duct.roughness / duct.diameter))

    # Same function the transient solver uses for its steady-state Step 2.
    p_out, dp = steady_dp_isothermal(mdot, p_in, duct, gas)

    # Isothermal flow chokes when u = sqrt(RT) at the outlet (Mach 1/sqrt(gamma)).
    # Past that the equation has no physical solution, so the point is dropped.
    M_iso = G * math.sqrt(gas.R * T) / p_out if np.isfinite(p_out) else np.nan
    if not np.isfinite(p_out) or M_iso >= 1.0:
        p_out, dp = np.nan, np.nan
    u_in = G * gas.R * T / p_in           # u = G / rho, rho = p / (R T)
    u_out = G * gas.R * T / p_out if np.isfinite(p_out) else np.nan
    # Density ratio sigma/sigma_0: mean gas density in the duct over standard
    # air (14.696 psia, 20 °C). rho = p / (R T), so with T = T_STD the ratio
    # reduces to mean absolute pressure over 14.696 psia.
    rho_0 = P_STD / (gas.R * T_STD)
    rho_mean = 0.5 * (p_in + p_out) / (gas.R * T)
    sigma = rho_mean / rho_0
    return dict(p_out=p_out, dp=dp, Re=Re, f=f, u_in=u_in, u_out=u_out,
                mach_out=u_out / float(gas.sound_speed(T)),
                sigma=sigma, dp_norm=dp * sigma)


# ============================================================================
# Block 3 - Whole curve: sweep airflow for one duct at one inlet pressure
# ============================================================================
def pressure_drop_curve(duct: Duct, gas: Gas, p_in_psig, flows_ppm):
    """Evaluate duct_point over an array of flows [lb/min].
    Returns arrays (all the same length as flows_ppm) of dp [psi],
    outlet pressure [psig], Reynolds number, outlet Mach number,
    sigma/sigma_0 [-] and the normalized drop dp * sigma/sigma_0 [psi]."""
    p_in = psig_to_pa(p_in_psig)
    pts = [duct_point(q * PPM, p_in, duct, gas) for q in flows_ppm]
    dp_psi = np.array([p["dp"] for p in pts]) / PSI
    p_out_psig = np.array([pa_to_psig(p["p_out"]) for p in pts])
    Re = np.array([p["Re"] for p in pts])
    mach = np.array([p["mach_out"] for p in pts])
    sigma = np.array([p["sigma"] for p in pts])
    dp_norm = np.array([p["dp_norm"] for p in pts]) / PSI
    return dp_psi, p_out_psig, Re, mach, sigma, dp_norm


def laminar_limit_ppm(duct: Duct, gas: Gas):
    """Flow at which Re = 2300 (end of laminar flow) [lb/min].
    Re = 4 mdot / (pi D mu)  ->  mdot = Re pi D mu / 4. Independent of pressure."""
    return RE_LAMINAR * math.pi * duct.diameter * gas.mu(gas.T_supply) / 4 / PPM


# ============================================================================
# Block 4 - Command line
# ============================================================================
def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--p-in", type=float, nargs="+", default=[200.0, 60.0],
                    help="inlet pressure(s) [psig]; the first is drawn solid (default 200 60)")
    ap.add_argument("--max-flow", type=float, default=0.25,
                    help="largest airflow on the curves [lb/min] (default 0.25)")
    ap.add_argument("--points", type=int, default=300, help="points per curve")
    ap.add_argument("--log", action="store_true", help="log-log axes for the drop chart")
    ap.add_argument("--png", default="pressure_drop_curves.png")
    ap.add_argument("--png-norm", default="pressure_drop_curves_normalized.png",
                    help="file for the density-normalized chart (dp * sigma/sigma_0)")
    ap.add_argument("--csv", default="pressure_drop_curves.csv")
    return ap.parse_args()


# ============================================================================
# Block 5 - Main: compute curves, print a table, write CSV and chart
# ============================================================================
def main():
    a = parse_args()
    gas = Gas()
    ducts = [(label, Duct(L, D)) for label, D, L in CASES]

    # Flow grid. With --log the points are spaced logarithmically so the
    # laminar (straight-line) part at low flow is resolved too.
    if a.log:
        flows = np.logspace(math.log10(a.max_flow) - 3, math.log10(a.max_flow), a.points)
    else:
        flows = np.linspace(0.0, a.max_flow, a.points)

    # --- 5a. Compute every curve: results[(duct index, inlet psig)] = arrays
    results = {}
    for i, (_, duct) in enumerate(ducts):
        for p in a.p_in:
            results[(i, p)] = pressure_drop_curve(duct, gas, p, flows)

    # --- 5b. Console table at a few reference flows, first inlet pressure
    p_ref = a.p_in[0]
    # five evenly spaced flows up to --max-flow, plus the 0.125 lb/min design flow
    ref_flows = sorted({round(a.max_flow * k / 5, 6) for k in range(1, 6)} | {DESIGN_FLOW_PPM})
    ref_flows = [q for q in ref_flows if q <= a.max_flow]
    print(f"Steady pressure drop [psi] at {p_ref:g} psig inlet (isothermal, Churchill f)")
    print(f"{'flow [lb/min]':>14s}" + "".join(f"{lbl[:6]:>12s}" for lbl, _ in ducts))
    for q in ref_flows:
        row = ""
        for _, duct in ducts:
            pt = duct_point(q * PPM, psig_to_pa(p_ref), duct, gas)
            row += f"{pt['dp'] / PSI:>12.4g}" if np.isfinite(pt["dp"]) else f"{'choked':>12s}"
        print(f"{q:>14g}{row}")
    print(f"Normalized drop dp * sigma/sigma_0 [psi] (sigma_0 = 14.696 psia, 20 °C)")
    for q in ref_flows:
        row = ""
        for _, duct in ducts:
            vals = [duct_point(q * PPM, psig_to_pa(p), duct, gas)["dp_norm"] / PSI
                    for p in a.p_in]
            row += f"{vals[0]:>12.4g}" if np.isfinite(vals[0]) else f"{'choked':>12s}"
        print(f"{q:>14g}{row}")
    print(f"{'laminar up to':>14s}" + "".join(
        f"{laminar_limit_ppm(d, gas):>12.3g}" for _, d in ducts) + "   [lb/min, Re = 2300]")

    # --- 5c. CSV: one column of flow, then for each duct/inlet: dp, outlet
    #     psig, sigma/sigma_0 and the normalized drop dp * sigma/sigma_0
    cols, names = [flows], ["flow_lb_min"]
    for i, (_, _) in enumerate(ducts):
        for p in a.p_in:
            dp, pout, *_ = results[(i, p)]
            sigma, dp_norm = results[(i, p)][4:6]
            cols += [dp, pout, sigma, dp_norm]
            tag = f"duct{i + 1}_"
            names += [f"{tag}dp_psi_at_{p:g}psig", f"{tag}p_out_psig_at_{p:g}psig",
                      f"{tag}sigma_ratio_at_{p:g}psig", f"{tag}dp_norm_psi_at_{p:g}psig"]
    np.savetxt(a.csv, np.column_stack(cols), delimiter=",", header=",".join(names),
               comments="", fmt="%.6g")
    print(f"csv saved: {a.csv}")

    # --- 5d. Chart:
    #   left        = drop vs flow for every duct and inlet pressure; ○ marks the
    #                 end of laminar flow, × marks where a duct chokes
    #   right column = outlet pressure [psig] vs flow, one panel per inlet
    #                 pressure, each with its own scale so the small drops at
    #                 low flow stay visible
    n_p = len(a.p_in)
    fig = plt.figure(figsize=(15, 3.2 + 2.6 * n_p))
    gs = fig.add_gridspec(n_p, 2, width_ratios=(1.25, 1))
    ax1 = fig.add_subplot(gs[:, 0])
    ax_out = [fig.add_subplot(gs[k, 1]) for k in range(n_p)]
    styles = ["-", "--", ":", "-."]                       # one line style per inlet pressure
    for i, (label, duct) in enumerate(ducts):
        q_lam = laminar_limit_ppm(duct, gas)
        for k, p in enumerate(a.p_in):
            dp, pout, *_ = results[(i, p)]
            ls = styles[k % len(styles)]
            ax1.plot(flows, dp, color=COLORS[i], ls=ls, lw=1.6,
                     label=f"{label}, {p:g} psig inlet")
            ax_out[k].plot(flows, pout, color=COLORS[i], ls=ls, lw=1.6, label=label)
            # Mark the end of laminar flow (Re = 2300) on each drop curve.
            if flows[0] <= q_lam <= flows[-1]:
                ax1.plot(q_lam, np.interp(q_lam, flows, dp), "o", color=COLORS[i],
                         ms=5, mfc="white")
            # Mark where the curve stops because the duct chokes.
            ok = np.isfinite(dp)
            if not ok.all() and ok.any():
                j = np.flatnonzero(ok)[-1]
                ax1.plot(flows[j], dp[j], "x", color=COLORS[i], ms=8, mew=2)
                ax_out[k].plot(flows[j], pout[j], "x", color=COLORS[i], ms=8, mew=2)

    for ax in [ax1] + ax_out:                               # design flow of the study
        ax.axvline(DESIGN_FLOW_PPM, color="k", lw=0.8, ls=":")
        ax.grid(alpha=0.3, which="both")
        ax.set_xlabel("airflow [lb/min]")
    ax1.text(DESIGN_FLOW_PPM, 0.98, " design flow 0.125 lb/min",
             transform=ax1.get_xaxis_transform(), va="top", fontsize=8)
    if a.log:
        ax1.set(xscale="log", yscale="log")
    else:
        ax1.set_xlim(0, a.max_flow); ax1.set_ylim(bottom=0)
        for ax in ax_out:
            ax.set_xlim(0, a.max_flow)
    ax1.set(title=f"Pressure drop along the duct (inlet − outlet), 0–{a.max_flow:g} lb/min",
            ylabel="Δp [psi]")
    for k, p in enumerate(a.p_in):
        ax_out[k].set(title=f"Outlet pressure, inlet held at {p:g} psig",
                      ylabel="outlet pressure [psig]")
        ax_out[k].ticklabel_format(axis="y", useOffset=False)
    ax_out[0].legend(fontsize=8, loc="lower left")
    ax1.legend(fontsize=8.5, loc="upper left")
    fig.suptitle("Steady pressure-drop curves, air at 20 °C · isothermal compressible flow, "
                 "Churchill friction   (○ end of laminar flow, Re = 2300;  × duct chokes)",
                 fontsize=10.5)
    fig.tight_layout()
    fig.savefig(a.png, dpi=130)
    print(f"plot saved: {a.png}")

    # --- 5e. Normalized chart:
    #   left  = dp * sigma/sigma_0 vs flow: the drop at standard density. One
    #           curve per duct and inlet pressure; they lie on top of each other
    #           because f depends on airflow only (see the module docstring)
    #   right = drop at the design flow (0.125 lb/min) vs inlet pressure,
    #           real (dashed) and normalized (solid): the real drop falls as
    #           1/(sigma/sigma_0) while the normalized one stays flat. The top
    #           axis gives sigma/sigma_0 for each inlet pressure.
    fig, (axn, axs) = plt.subplots(1, 2, figsize=(15, 6.2),
                                   gridspec_kw=dict(width_ratios=(1.25, 1)))
    for i, (label, duct) in enumerate(ducts):
        for k, p in enumerate(a.p_in):
            sigma, dp_norm = results[(i, p)][4:6]
            ls = styles[k % len(styles)]
            axn.plot(flows, dp_norm, color=COLORS[i], ls=ls, lw=1.6 + 0.6 * (k == 0),
                     alpha=1 if k == 0 else 0.9, label=f"{label}, {p:g} psig inlet")
    p_sweep = np.linspace(0.0, 250.0, 126)                    # inlet pressure [psig]
    for i, (label, duct) in enumerate(ducts):
        pts = [duct_point(DESIGN_FLOW_PPM * PPM, psig_to_pa(p), duct, gas) for p in p_sweep]
        axs.plot(p_sweep, [q["dp"] / PSI for q in pts], color=COLORS[i], ls="--", lw=1.4)
        axs.plot(p_sweep, [q["dp_norm"] / PSI for q in pts], color=COLORS[i], lw=1.8,
                 label=label)
    axs.plot([], [], "k-", label="Δp · σ/σ₀ (normalized)")
    axs.plot([], [], "k--", label="Δp (real)")
    axs.set(yscale="log", xlim=(0, 250), xlabel="inlet pressure [psig]",
            ylabel="pressure drop [psi]",
            title=f"At {DESIGN_FLOW_PPM:g} lb/min: real vs normalized drop")
    # top axis: sigma/sigma_0 for each inlet pressure (drop is negligible here,
    # so the mean density is the inlet density: sigma/sigma_0 = p_abs / 14.696 psia)
    top = axs.secondary_xaxis("top", functions=(
        lambda p: (np.asarray(p) * PSI + P_STD) / P_STD,
        lambda r: (np.asarray(r) * P_STD - P_STD) / PSI))
    top.set_xlabel("σ/σ₀  [–]")
    axs.legend(fontsize=8.5, loc="center right")
    axs.grid(alpha=0.3, which="both")
    for ax in (axn,):
        ax.axvline(DESIGN_FLOW_PPM, color="k", lw=0.8, ls=":")
        ax.grid(alpha=0.3, which="both")
        ax.set_xlabel("airflow [lb/min]")
        if not a.log:
            ax.set_xlim(0, a.max_flow)
    for p in a.p_in:                                       # sigma/sigma_0 of each curve
        sig = results[(0, p)][4][0]
        axn.plot([], [], " ", label=f"σ/σ₀ = {sig:.2f} at {p:g} psig inlet")
    axn.text(DESIGN_FLOW_PPM, 0.98, " design flow 0.125 lb/min",
             transform=axn.get_xaxis_transform(), va="top", fontsize=8)
    if a.log:
        axn.set(xscale="log", yscale="log")
    else:
        axn.set_ylim(bottom=0)
    axn.set(title="Normalized pressure drop Δp · σ/σ₀ (drop at standard air density)",
            ylabel="Δp · σ/σ₀  [psi]")
    axn.legend(fontsize=8.5, loc="upper left")
    fig.suptitle("σ/σ₀: mean gas density in the duct over standard air (14.696 psia, 20 °C, "
                 "0.0752 lb/ft³) · same steady model as pressure_drop_curves.png", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(a.png_norm, dpi=130)
    print(f"plot saved: {a.png_norm}")


if __name__ == "__main__":
    main()
