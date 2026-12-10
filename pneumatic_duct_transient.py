#!/usr/bin/env python3
"""
pneumatic_duct_transient.py
===========================

Pressure drop and transient response of a pneumatic duct (gas line) driven by a
pressure ramp ("step") at its inlet, e.g. 60 -> 200 psig at 1200 psig/s.

Model
-----
1D compressible flow on a staggered finite-volume grid (lumped transmission line):

    cells (mass m_i, internal energy U_i)   <- pressure / temperature nodes
    links (mass flow q_j)                   <- momentum nodes between cells

    reservoir p_in(t) --q0--> [cell 0] --q1--> [cell 1] ... [cell N-1] --> outlet BC

Equations per cell / link:
    dm_i/dt = q_in - q_out
    dU_i/dt = cp*T_up*q_in - cp*T_up*q_out + Q_wall           (upwind enthalpy)
    dq_j/dt = (A/dx)(p_up - p_dn) - f(Re,eps/D) * q|q| / (2 D A rho)

    p = (gamma-1) U / V,   T = U / (m cv)

* Friction factor: Churchill (1977) correlation -> valid laminar, transitional
  and turbulent, with wall roughness.
* Wall heat transfer (optional): Nu = 3.66 laminar, Gnielinski turbulent,
  wall held at T_wall. Off -> adiabatic duct.
* Outlet (default): fixed orifice sized so that the steady flow at the final
  inlet pressure equals --mdot (default 0.125 lb/min = 0.125 "ppm").
  Alternatives: closed (dead-ended) duct, optional terminal volume (actuator / PRV
  chamber / sensor cavity), optional orifice venting to a back pressure
  (compressible, choked/unchoked).
* Convective momentum flux is neglected -> valid for duct Mach < ~0.3
  (the script warns if that is exceeded).

Outputs: outlet pressure lag, overshoot from wave reflection, instantaneous and
steady pressure drop, peak temperature, plus an analytic steady-state pressure
drop (isothermal compressible Darcy-Weisbach) for comparison.

Usage examples
--------------
    python pneumatic_duct_transient.py --diameter 1in --length 20ft          # 0.125 lb/min orifice
    python pneumatic_duct_transient.py -d 0.5in -l 5m --mdot 0.2ppm
    python pneumatic_duct_transient.py -d 0.5in -l 5m --mdot 0                # closed end
    python pneumatic_duct_transient.py -d 12mm -l 5m --orifice 4mm --volume 0.5L
    python pneumatic_duct_transient.py --sweep -d 0.25in 0.5in 1in -l 2m 5m 10m 20m

Units accepted on the command line: mm, cm, m, in, ft (lengths);
m3, L, cc, in3 (volumes).  Internally everything is SI.

Map to the flowchart (docs/solver_flowchart.html)
-------------------------------------------------
Code blocks are tagged "[Step N]" with the same numbering as the flowchart
cards. Search for the tag to jump between the flowchart and the code.

    [Step 1]  Inputs ................... Gas, Duct, RampInput, Outlet, parse_*()
    [Step 2]  Size the end orifice ..... size_orifice_for_flow(),
                                         steady_dp_isothermal(), orifice_mdot()
    [Step 3]  Build the staggered grid . simulate()
    [Step 4]  Initial state ............ simulate()
    [Step 5]  Time loop ................ simulate() -> rhs() + RK4 loop
      [5a] Inlet boundary .............. rhs()
      [5b] Cell state and properties ... rhs(), Gas.mu(), Gas.k()
      [5c] Link momentum and friction .. rhs(), churchill_f()
      [5d] Mass and energy balance ..... rhs(), orifice_mdot()
      [5e] Wall heat transfer .......... rhs(), nusselt()
      [5f] RK4 step, dt from CFL ....... simulate() while-loop
    [Step 6]  Post-processing .......... compute_metrics()
    [Step 7]  Outputs .................. print_report(), plot_result(), sweep(), main()

References (numbers as on the flowchart page):
    [1] Shapiro (1953)  [2] Churchill (1977)  [3] Gnielinski (1976)
    [4] Incropera & DeWitt  [5] White (2006)  [6] Wylie & Streeter (1993)
    [7] Patankar (1980)  [8] Courant, Friedrichs & Lewy (1928)
"""
from __future__ import annotations

import argparse
import math
import re
from dataclasses import dataclass, field

import numpy as np

# ----------------------------------------------------------------------------
# Units & constants
# ----------------------------------------------------------------------------
PSI = 6894.757293168  # Pa
P_ATM = 101325.0      # Pa
IN = 0.0254
FT = 0.3048

_LEN = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": IN, "ft": FT, "": 1.0}
LBM = 0.45359237     # kg
_MDOT = {"ppm": LBM / 60, "lb/min": LBM / 60, "lbm/min": LBM / 60, "pps": LBM,
         "lb/s": LBM, "lbm/s": LBM, "pph": LBM / 3600, "lb/h": LBM / 3600,
         "g/s": 1e-3, "kg/s": 1.0, "kg/min": 1 / 60, "": 1.0}
_VOL = {"m3": 1.0, "l": 1e-3, "cc": 1e-6, "ml": 1e-6, "in3": IN**3, "": 1.0}


def psig_to_pa(psig: float) -> float:
    return psig * PSI + P_ATM


def pa_to_psig(pa):
    return (np.asarray(pa) - P_ATM) / PSI


def _parse(text: str, table: dict) -> float:
    m = re.fullmatch(r"\s*([0-9.eE+-]+)\s*([a-zA-Z0-9/]*)\s*", str(text))
    if not m or m.group(2).lower() not in table:
        raise argparse.ArgumentTypeError(f"cannot parse '{text}' (units: {list(table)})")
    return float(m.group(1)) * table[m.group(2).lower()]


def parse_length(t: str) -> float:
    return _parse(t, _LEN)


def parse_volume(t: str) -> float:
    return _parse(t, _VOL)


def parse_mdot(t: str) -> float:
    return _parse(t, _MDOT)


# ----------------------------------------------------------------------------
# [Step 1] Inputs: geometry, gas, ramp and outlet requirement
#   p_in(t) = p0 + (p1 - p0) * clip((t - t0) / t_r, 0, 1),  t_r = (p1 - p0) / rate
#   cp = gamma R / (gamma - 1),  cv = R / (gamma - 1)
#   psig -> Pa abs: p = 6894.76 * psig + 101325  (psig_to_pa above)
# ----------------------------------------------------------------------------
@dataclass
class Gas:
    R: float = 287.05          # J/kg/K (air)
    gamma: float = 1.4
    T_supply: float = 293.15   # K, temperature of gas entering the duct
    T_wall: float = 293.15     # K

    @property
    def cp(self):
        return self.gamma * self.R / (self.gamma - 1)

    @property
    def cv(self):
        return self.R / (self.gamma - 1)

    # [Step 5b] Gas properties used inside rhs(): Sutherland laws for air [5]
    @staticmethod
    def mu(T):
        """Sutherland viscosity for air [Pa s]."""
        return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)

    @staticmethod
    def k(T):
        """Thermal conductivity of air [W/m/K] (Sutherland-type fit)."""
        return 0.0241 * (T / 273.15) ** 1.5 * (273.15 + 194.0) / (T + 194.0)

    # c = sqrt(gamma R T). Used only for the CFL time step [Step 5f] and the
    # L/c, 4L/c metrics [Step 6]; the physical wave speed emerges from 5b-5d.
    def sound_speed(self, T):
        return np.sqrt(self.gamma * self.R * T)


@dataclass
class Duct:
    length: float               # m
    diameter: float             # m (internal)
    roughness: float = 15e-6    # m (drawn stainless/aluminium tube ~1.5-15 um)

    @property
    def area(self):
        return math.pi * self.diameter**2 / 4


@dataclass
class RampInput:
    p_start_psig: float = 60.0
    p_end_psig: float = 200.0
    rate_psig_s: float = 1200.0
    t_start: float = 0.005      # s, ramp begins here

    @property
    def ramp_time(self):
        return abs(self.p_end_psig - self.p_start_psig) / self.rate_psig_s

    def pressure(self, t):
        """Inlet absolute pressure [Pa] at time t (the clipped ramp of Step 1,
        imposed as the reservoir boundary in Step 5a)."""
        s = np.clip((t - self.t_start) / self.ramp_time, 0.0, 1.0)
        return psig_to_pa(self.p_start_psig + s * (self.p_end_psig - self.p_start_psig))


@dataclass
class Outlet:
    end_volume: float = 0.0          # m^3 lumped at the duct end (actuator, etc.)
    orifice_diameter: float = 0.0    # m, 0 -> closed end
    Cd: float = 0.62
    p_back_psig: float = 0.0


@dataclass
class Result:
    t: np.ndarray
    x: np.ndarray                    # position of each cell pressure [m], (i+1) dx
    p: np.ndarray                    # [n_t, N] Pa abs
    T: np.ndarray                    # [n_t, N] K
    q: np.ndarray                    # [n_t, N] kg/s at links
    p_in: np.ndarray                 # [n_t]
    q_out: np.ndarray                # [n_t] outlet orifice flow
    metrics: dict = field(default_factory=dict)


# ----------------------------------------------------------------------------
# Correlations (called from Steps 2, 5c, 5d and 5e)
# ----------------------------------------------------------------------------
def churchill_f(Re, rel_rough):
    """[Step 5c] Darcy friction factor, Churchill (1977) [2], all flow regimes.

        f = 8 [ (8/Re)^12 + (A + B)^(-3/2) ]^(1/12)
        A = [2.457 ln(1 / ((7/Re)^0.9 + 0.27 eps/D))]^16,  B = (37530/Re)^16
    For Re < 10, f = 64/Re directly (avoids overflow of (8/Re)^12).
    Also used for the steady duct drop in Step 2."""
    Re = np.asarray(Re, dtype=float)
    lam = Re < 10.0                      # pure laminar: avoid overflow of (8/Re)^12
    Re_c = np.maximum(Re, 10.0)
    A = (2.457 * np.log(1.0 / ((7.0 / Re_c) ** 0.9 + 0.27 * rel_rough))) ** 16
    B = (37530.0 / Re_c) ** 16
    f = 8.0 * ((8.0 / Re_c) ** 12 + 1.0 / (A + B) ** 1.5) ** (1.0 / 12.0)
    return np.where(lam, 64.0 / np.maximum(Re, 1e-12), f)


def nusselt(Re, Pr, f):
    """[Step 5e] Nusselt number for wall heat transfer.

        Re < 2300 : Nu = 3.66 (laminar, constant wall temperature) [4]
        Re > 4000 : Nu = (f/8)(Re-1000)Pr / (1 + 12.7 sqrt(f/8)(Pr^(2/3)-1)) [3]
    Linear blend in between."""
    gn = (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * np.sqrt(f / 8) * (Pr ** (2 / 3) - 1))
    w = np.clip((Re - 2300.0) / (4000.0 - 2300.0), 0.0, 1.0)
    return (1 - w) * 3.66 + w * np.maximum(gn, 3.66)


def orifice_mdot(p_up, T_up, p_dn, Cd, A_o, gas: Gas):
    """[Step 2 / 5d] Compressible orifice mass flow (isentropic nozzle x Cd) [1],
    sign-aware.

        mdot = Cd A_o p_u / sqrt(R T_u) * sqrt(2g/(g-1) (r^(2/g) - r^((g+1)/g)))
        r = max(p_d/p_u, r*),  r* = (2/(g+1))^(g/(g-1)) = 0.528 (choked below)
    Used to size the orifice in Step 2 and as the outlet boundary in Step 5d."""
    g, R = gas.gamma, gas.R
    sign = np.sign(p_up - p_dn)
    pu = np.where(sign >= 0, p_up, p_dn)
    pd = np.where(sign >= 0, p_dn, p_up)
    Tu = T_up  # small error if reverse flow; fine for venting outlets
    r = np.clip(pd / pu, 0.0, 1.0)
    r_crit = (2 / (g + 1)) ** (g / (g - 1))
    r = np.maximum(r, r_crit)  # choked
    psi = np.sqrt(2 * g / (g - 1) * (r ** (2 / g) - r ** ((g + 1) / g)))
    return sign * Cd * A_o * pu / np.sqrt(R * Tu) * psi


# ----------------------------------------------------------------------------
# Transient solver
# ----------------------------------------------------------------------------
def simulate(duct: Duct, gas: Gas, ramp: RampInput, outlet: Outlet,
             n_cells: int = 80, t_end: float | None = None,
             heat_transfer: bool = True, cfl: float = 0.5,
             dt_out: float = 2e-4) -> Result:
    """Steps 3 to 6: build the grid, set the initial state, run the time loop
    and compute the metrics. Returns the stored time histories."""
    # ------------------------------------------------------------------
    # [Step 3] Build the staggered grid [7]
    #   N cells hold mass m_i and internal energy U_i (pressure nodes);
    #   N links hold mass flow q_j (momentum nodes). Link 0 joins the inlet
    #   reservoir to cell 0; the last cell discharges through the orifice.
    #   dx = L/N,  V_i = A dx,  V_(N-1) += V_end
    # ------------------------------------------------------------------
    N = n_cells
    L, D, A = duct.length, duct.diameter, duct.area
    dx = L / N
    V = np.full(N, A * dx)
    V[-1] += outlet.end_volume
    A_o = math.pi * outlet.orifice_diameter**2 / 4
    p_back = psig_to_pa(outlet.p_back_psig)
    eps_D = duct.roughness / D
    cv, cp, R, g = gas.cv, gas.cp, gas.R, gas.gamma
    Pr = 0.71
    wall_area = math.pi * D * dx

    c0 = float(gas.sound_speed(gas.T_supply))
    if t_end is None:
        # End time of the Step 5 loop: ramp + enough wave round-trips /
        # friction settling time
        tau_f = (psig_to_pa(ramp.p_end_psig) / (R * gas.T_supply)) * D**2 / (32 * gas.mu(gas.T_supply))
        vol_ratio = 1 + outlet.end_volume / (A * L)
        t_end = ramp.t_start + ramp.ramp_time + max(0.15, 40 * L / c0,
                                                    3 * L**2 / (c0**2 * tau_f) * vol_ratio)
        t_end = min(t_end, 20.0)

    # ------------------------------------------------------------------
    # [Step 4] Initial state at p_start (60 psig)
    #   m_i = p0 V_i / (R T_s),  U_i = m_i cv T_s,  q_j = mdot_orifice(p0, T_s)
    #   Starting with the steady orifice flow avoids a spurious start-up wave.
    # ------------------------------------------------------------------
    p0 = ramp.pressure(0.0)
    T0 = np.full(N, gas.T_supply)
    m = p0 * V / (R * T0)
    U = m * cv * T0
    q = np.zeros(N)
    if A_o > 0:   # start from the steady flow the orifice passes at p_start
        q[:] = float(orifice_mdot(p0, gas.T_supply, p_back, outlet.Cd, A_o, gas))

    # ------------------------------------------------------------------
    # [Step 5] Time loop. rhs() holds Steps 5a-5e: it returns the time
    # derivatives (dm/dt, dU/dt, dq/dt) and is evaluated 4x per RK4 step (5f).
    # Together 5b-5d form the wave equation, so pressure waves travel at
    # c = sqrt(gamma R T) without c being imposed anywhere [6].
    # ------------------------------------------------------------------
    def rhs(t, m, U, q):
        # [Step 5b] Cell state: rho = m/V, T = U/(m cv), p = rho R T
        rho = m / V
        T = U / (m * cv)
        p = rho * R * T

        # [Step 5a] Inlet boundary: ideal reservoir at the imposed ramp
        #   p_res = p_in(t), T_res = T_supply, rho_res = p_res / (R T_supply)
        p_res = ramp.pressure(t)
        T_res = gas.T_supply
        rho_res = p_res / (R * T_res)

        # [Step 5c] Link momentum and friction [2], [6]
        #   dq_j/dt = (A/dx)(p_(j-1) - p_j) - f q_j|q_j| / (2 D A rho_bar_j)
        #   Re = |q| D / (A mu),  rho_bar_j = mean of the two neighbour cells
        # upstream/downstream states for each link j (links 0..N-1, link j feeds cell j)
        p_up = np.concatenate(([p_res], p[:-1]))
        T_up_n = np.concatenate(([T_res], T[:-1]))
        rho_up = np.concatenate(([rho_res], rho[:-1]))
        p_dn, T_dn, rho_dn = p, T, rho
        rho_l = 0.5 * (rho_up + rho_dn)
        T_l = 0.5 * (T_up_n + T_dn)
        mu = gas.mu(T_l)                          # [Step 5b] Sutherland viscosity
        Re = np.abs(q) * D / (A * mu)
        f = churchill_f(Re, eps_D)
        dq = (A / dx) * (p_up - p_dn) - f * q * np.abs(q) / (2 * D * A * rho_l)

        # [Step 5d] Mass and energy balance [1], [7]
        #   dm_i/dt = q_i - q_(i+1)
        #   dU_i/dt = cp T_up,i q_i - cp T_up,(i+1) q_(i+1) + Q_i
        #   T_up = temperature of the upstream cell (first-order upwind)
        #   Outlet: q_N = mdot_orifice(p_(N-1), T_(N-1), p_back)
        T_adv = np.where(q >= 0, T_up_n, T_dn)
        H = cp * T_adv * q                        # enthalpy flow on each link
        q_out = orifice_mdot(p[-1], T[-1], p_back, outlet.Cd, A_o, gas) if A_o > 0 else 0.0
        q_next = np.concatenate((q[1:], [q_out]))
        H_next = np.concatenate((H[1:], [cp * T[-1] * q_out]))
        dm = q - q_next
        dU = H - H_next

        # [Step 5e] Wall heat transfer [3], [4] (off with --adiabatic)
        #   Q_i = h pi D dx (T_w - T_i),  h = Nu k / D,  Pr = 0.71
        if heat_transfer:
            qc = 0.5 * (np.abs(q) + np.abs(q_next))
            Re_c = qc * D / (A * gas.mu(T))
            Nu = nusselt(Re_c, Pr, churchill_f(Re_c, eps_D))
            h = Nu * gas.k(T) / D                 # [Step 5b] Sutherland conductivity
            dU = dU + h * wall_area * (gas.T_wall - T)
        return dm, dU, dq, p, T, q_out

    # ------------------------------------------------------------------
    # [Step 5f] RK4 step with CFL-limited time step [8]
    #   y = [m, U, q],  y_(n+1) = y_n + dt/6 (k1 + 2 k2 + 2 k3 + k4)
    #   dt = cfl * dx / max(c + |u|),  cfl = 0.5
    #   Samples are stored every dt_out; steps are trimmed to land on them.
    #   The loop condition below is the "t < t_end ?" diamond.
    # ------------------------------------------------------------------
    n_out = int(t_end / dt_out) + 1
    t_s = np.linspace(0, t_end, n_out)
    P = np.empty((n_out, N)); TT = np.empty((n_out, N)); QQ = np.empty((n_out, N))
    PIN = np.empty(n_out); QOUT = np.empty(n_out)
    k_out = 0
    t = 0.0
    while k_out < n_out:
        dm1, dU1, dq1, p, T, qo = rhs(t, m, U, q)
        # store samples falling at the current time
        while k_out < n_out and t_s[k_out] <= t + 1e-15:
            P[k_out], TT[k_out], QQ[k_out] = p, T, q
            PIN[k_out], QOUT[k_out] = ramp.pressure(t), qo
            k_out += 1
        if k_out >= n_out:
            break
        # CFL limit: a wave may cross at most cfl * dx per step
        u = np.abs(q) / (A * m / V)
        dt = cfl * dx / float(np.max(gas.sound_speed(T) + u))
        dt = min(dt, t_s[k_out] - t) if t_s[k_out] - t > 1e-12 else dt
        # k1 is (dm1, dU1, dq1) above; k2..k4 below, then the RK4 combination
        dm2, dU2, dq2, *_ = rhs(t + dt / 2, m + dt / 2 * dm1, U + dt / 2 * dU1, q + dt / 2 * dq1)
        dm3, dU3, dq3, *_ = rhs(t + dt / 2, m + dt / 2 * dm2, U + dt / 2 * dU2, q + dt / 2 * dq2)
        dm4, dU4, dq4, *_ = rhs(t + dt, m + dt * dm3, U + dt * dU3, q + dt * dq3)
        m = m + dt / 6 * (dm1 + 2 * dm2 + 2 * dm3 + dm4)
        U = U + dt / 6 * (dU1 + 2 * dU2 + 2 * dU3 + dU4)
        q = q + dt / 6 * (dq1 + 2 * dq2 + 2 * dq3 + dq4)
        t += dt

    # "t < t_end ?" answered no: leave the loop and go to Step 6
    # Position of each stored pressure. The momentum equation joins the inlet
    # (x = 0) to cell 0, and each cell to the next, over one full dx, so cell
    # i's pressure belongs at (i + 1) dx and the last cell sits at the outlet,
    # x = L (the orifice).
    x = (np.arange(N) + 1.0) * dx
    res = Result(t_s, x, P, TT, QQ, PIN, QOUT)
    res.metrics = compute_metrics(res, duct, gas, ramp, outlet)   # [Step 6]
    return res


# ----------------------------------------------------------------------------
# Steady-state helpers ([Step 2]) and post-processing ([Step 6])
# ----------------------------------------------------------------------------
def _first_cross(t, y, level, t_min=0.0):
    idx = np.where((y >= level) & (t >= t_min))[0]
    return float(t[idx[0]]) if idx.size else float("nan")


def steady_dp_isothermal(mdot, p_in, duct: Duct, gas: Gas, T=None):
    """[Step 2] Analytic steady outlet pressure for isothermal compressible
    pipe flow with friction [1] (also the steady-dp check in Step 6):
        p1^2 - p2^2 = G^2 R T [ f L/D + 2 ln(p1/p2) ],  G = mdot / A
    Solved for p2 by fixed-point iteration.
    Returns (p_out [Pa abs], dp [Pa]). NaN if the duct would choke."""
    T = gas.T_supply if T is None else T
    if mdot <= 0:
        return p_in, 0.0
    G = mdot / duct.area
    f = float(churchill_f(G * duct.diameter / gas.mu(T), duct.roughness / duct.diameter))
    K = G**2 * gas.R * T
    p2 = p_in
    for _ in range(200):
        arg = p_in**2 - K * (f * duct.length / duct.diameter + 2 * math.log(p_in / p2))
        if arg <= 0:
            return float("nan"), float("nan")
        p2_new = math.sqrt(arg)
        if abs(p2_new - p2) < 1e-6:
            break
        p2 = p2_new
    return p2, p_in - p2


def size_orifice_for_flow(mdot, p_in_psig, duct: Duct, gas: Gas, outlet: Outlet):
    """[Step 2] Size the end orifice: effective orifice size that passes
    `mdot` [kg/s] in steady state when the duct inlet is held at `p_in_psig`.

        CdA = mdot / mdot(CdA = 1),  d = sqrt(4 CdA / (pi Cd))

    Steady state: duct friction drop (isothermal compressible Darcy) brings the
    pressure down to p_out, then the orifice (choked or not) passes mdot at p_out.
    Gas at the orifice is taken at T_wall with heat transfer (the duct relaxes to
    the wall temperature), else at T_supply.
    Returns (orifice diameter [m] for outlet.Cd, Cd*A [m^2], p_out [Pa abs])."""
    p_in = psig_to_pa(p_in_psig)
    p_out, _ = steady_dp_isothermal(mdot, p_in, duct, gas)
    if not np.isfinite(p_out):
        raise ValueError("requested flow chokes the duct itself - duct too small/long")
    T_out = gas.T_wall
    unit_flow = float(orifice_mdot(p_out, T_out, psig_to_pa(outlet.p_back_psig), 1.0, 1.0, gas))
    CdA = mdot / unit_flow
    d = math.sqrt(4 * CdA / (outlet.Cd * math.pi))
    return d, CdA, p_out


def compute_metrics(r: Result, duct: Duct, gas: Gas, ramp: RampInput, outlet: Outlet):
    """[Step 6] Post-processing of the stored inlet/outlet histories:
    wave transit L/c, outlet delay and lag, settling, peak and overshoot,
    transient drop max(p_in - p_x) (tracks rate * L/c), final values averaged
    over the last max(16 L/c, 5 dt_out), and the steady drop re-checked with
    the Step 2 equation."""
    t, pin, pout = r.t, r.p_in, r.p[:, -1]
    p0, p1 = psig_to_pa(ramp.p_start_psig), psig_to_pa(ramp.p_end_psig)
    c0 = float(gas.sound_speed(gas.T_supply))
    # "final" values: average over the last ~4 acoustic periods (4L/c each) so
    # residual sloshing in a closed duct does not bias them
    win = t >= t[-1] - max(16 * duct.length / c0, 5 * (t[1] - t[0]))
    p_final = pout[win].mean()
    pin_final = pin[win].mean()
    span_in = p1 - p0
    span_out = p_final - pout[0]

    t_in90 = _first_cross(t, pin, p0 + 0.9 * span_in)
    t_out10 = _first_cross(t, pout, pout[0] + 0.1 * span_out, ramp.t_start)
    t_out90 = _first_cross(t, pout, pout[0] + 0.9 * span_out, ramp.t_start)
    # settle: last time outlet is outside +/-2% of its final rise
    outside = np.abs(pout - p_final) > 0.02 * abs(span_out)
    t_settle = float(t[np.where(outside)[0][-1]]) if outside.any() else 0.0

    dp_inst = pin[:, None] - r.p           # inlet minus every station
    rho = r.p / (gas.R * r.T)
    u = r.q / (duct.area * rho)
    mach = np.abs(u) / gas.sound_speed(r.T)

    # flow leaving through the end orifice (or mean duct flow if closed end)
    q_ss = float(r.q_out[win].mean()) if outlet.orifice_diameter > 0 else float(r.q[win].mean())
    p_ss_an, dp_ss_an = steady_dp_isothermal(q_ss, pin_final, duct, gas)

    m = {
        "ramp_time_s": ramp.ramp_time,
        "wave_transit_time_s": duct.length / c0,
        "outlet_delay_10pct_s": t_out10 - ramp.t_start,
        "outlet_lag_90pct_vs_inlet_s": t_out90 - t_in90,
        "outlet_settle_2pct_s": t_settle - (ramp.t_start + ramp.ramp_time),
        "outlet_peak_psig": float(pa_to_psig(pout.max())),
        "outlet_overshoot_psi": float((pout.max() - max(p_final, p1 if outlet.orifice_diameter == 0 else p_final)) / PSI),
        "max_transient_dp_psi": float(dp_inst.max() / PSI),
        "min_transient_dp_psi": float(dp_inst.min() / PSI),   # <0 => outlet above inlet (reflection)
        "steady_outlet_psig": float(pa_to_psig(p_final)),
        "steady_dp_psi": float((pin_final - p_final) / PSI),
        "steady_mdot_kg_s": q_ss,
        "steady_dp_analytic_psi": dp_ss_an / PSI,
        "peak_gas_T_C": float(r.T.max() - 273.15),
        "final_outlet_T_C": float(r.T[win, -1].mean() - 273.15),
        "T_wall_C": gas.T_wall - 273.15,
        "max_mach": float(mach.max()),
    }
    return m


# ----------------------------------------------------------------------------
# [Step 7] Outputs: console report, plots, sweep table, CSV (in main)
# ----------------------------------------------------------------------------
def print_report(duct: Duct, ramp: RampInput, outlet: Outlet, m: dict):
    """[Step 7] Console report, with warnings for Mach > 0.3 and unsettled T."""
    print("=" * 66)
    print(f"Duct: L = {duct.length:.3f} m ({duct.length / FT:.2f} ft), "
          f"D = {duct.diameter * 1e3:.2f} mm ({duct.diameter / IN:.3f} in)")
    print(f"Input: {ramp.p_start_psig:g} -> {ramp.p_end_psig:g} psig at {ramp.rate_psig_s:g} psig/s")
    oc = ("closed end" if outlet.orifice_diameter == 0 else
          f"orifice {outlet.orifice_diameter * 1e3:.3f} mm ({outlet.orifice_diameter / IN:.4f} in), "
          f"Cd={outlet.Cd}, CdA={outlet.Cd * math.pi * outlet.orifice_diameter**2 / 4 * 1e6:.4f} mm^2")
    print(f"Outlet: {oc}, end volume = {outlet.end_volume * 1e3:.3f} L")
    print("-" * 66)
    rows = [
        ("Ramp time", m["ramp_time_s"] * 1e3, "ms"),
        ("Acoustic transit time L/c", m["wave_transit_time_s"] * 1e3, "ms"),
        ("Outlet dead time (10% rise)", m["outlet_delay_10pct_s"] * 1e3, "ms"),
        ("Outlet lag at 90% vs inlet", m["outlet_lag_90pct_vs_inlet_s"] * 1e3, "ms"),
        ("Settling (2%) after ramp end", m["outlet_settle_2pct_s"] * 1e3, "ms"),
        ("Peak outlet pressure", m["outlet_peak_psig"], "psig"),
        ("Outlet overshoot", m["outlet_overshoot_psi"], "psi"),
        ("Max transient dp (in - x)", m["max_transient_dp_psi"], "psi"),
        ("Min transient dp (reflection)", m["min_transient_dp_psi"], "psi"),
        ("Steady outlet pressure", m["steady_outlet_psig"], "psig"),
        ("Steady dp (simulation)", m["steady_dp_psi"], "psi"),
        ("Steady dp (analytic isoth.)", m["steady_dp_analytic_psi"], "psi"),
        ("Final orifice/duct mass flow", m["steady_mdot_kg_s"] * 1e3, "g/s"),
        ("Final orifice/duct mass flow", m["steady_mdot_kg_s"] / (LBM / 60), "lb/min"),
        ("Peak gas temperature", m["peak_gas_T_C"], "degC"),
        ("Final gas T at orifice", m["final_outlet_T_C"], "degC"),
        ("Max Mach in duct", m["max_mach"], "-"),
    ]
    for name, val, unit in rows:
        print(f"  {name:<32s} {val:>12.4g} {unit}")
    if m["max_mach"] > 0.3:
        print("  WARNING: Mach > 0.3 - convective momentum neglected, results approximate.")
    if abs(m["final_outlet_T_C"] - m["T_wall_C"]) > 5:
        print("  NOTE: gas heated by compression has not cooled to wall temperature yet; the\n"
              "        orifice flow is still below its steady value (hot gas -> lower mdot).\n"
              "        Use --t-end 3 (or longer) to see full thermal settling.")
    print("=" * 66)


def plot_result(r: Result, duct: Duct, ramp: RampInput, fname: str | None = None):
    """[Step 7] Four-panel plot: pressures, inlet-outlet dp, axial profiles,
    temperature and flow."""
    import matplotlib
    if fname:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    t_ms = r.t * 1e3
    n = r.p.shape[1]
    a = ax[0, 0]
    a.plot(t_ms, pa_to_psig(r.p_in), "k--", label="inlet (imposed)")
    for frac in (0.25, 0.5, 0.75):
        i = min(int(frac * n), n - 1)
        a.plot(t_ms, pa_to_psig(r.p[:, i]), lw=1, label=f"x = {r.x[i]:.2f} m")
    a.plot(t_ms, pa_to_psig(r.p[:, -1]), lw=2, label="outlet")
    a.set(xlabel="time [ms]", ylabel="pressure [psig]", title="Pressure response")
    a.grid(alpha=.3); a.legend(fontsize=8)

    a = ax[0, 1]
    a.plot(t_ms, (r.p_in - r.p[:, -1]) / PSI)
    a.axhline(0, color="k", lw=.5)
    a.set(xlabel="time [ms]", ylabel="p_in - p_out [psi]", title="Pressure drop along duct")
    a.grid(alpha=.3)

    a = ax[1, 0]
    t_marks = ramp.t_start + ramp.ramp_time * np.array([0.25, 0.5, 1.0])
    t_marks = np.append(t_marks, [t_marks[-1] + 2 * duct.length / 343, r.t[-1]])
    for tm in t_marks:
        k = int(np.argmin(np.abs(r.t - tm)))
        a.plot(r.x, pa_to_psig(r.p[k]), label=f"t = {r.t[k] * 1e3:.1f} ms")
    a.set(xlabel="x [m]", ylabel="pressure [psig]", title="Pressure profile along duct")
    a.grid(alpha=.3); a.legend(fontsize=8)

    a = ax[1, 1]
    a.plot(t_ms, r.T[:, -1] - 273.15, label="outlet gas T")
    a.plot(t_ms, r.T.max(axis=1) - 273.15, "--", label="max gas T in duct")
    a2 = a.twinx()
    a2.plot(t_ms, r.q[:, 0] * 1e3, "C3", lw=1, label="inlet mass flow")
    a2.set_ylabel("inlet mass flow [g/s]", color="C3")
    a.set(xlabel="time [ms]", ylabel="temperature [degC]", title="Temperature & flow")
    a.grid(alpha=.3); a.legend(fontsize=8, loc="upper left")

    fig.suptitle(f"L = {duct.length:.2f} m, D = {duct.diameter * 1e3:.1f} mm, "
                 f"{ramp.p_start_psig:g}->{ramp.p_end_psig:g} psig @ {ramp.rate_psig_s:g} psig/s")
    fig.tight_layout()
    if fname:
        fig.savefig(fname, dpi=130)
        print(f"plot saved: {fname}")
    else:
        plt.show()


def sweep(diameters, lengths, gas, ramp, outlet, n_cells=60, heat_transfer=True, fname=None):
    """[Step 7] Runs Steps 2-6 for every diameter x length and tabulates them."""
    keys = ["outlet_lag_90pct_vs_inlet_s", "outlet_overshoot_psi",
            "max_transient_dp_psi", "steady_dp_psi"]
    table = {k: np.full((len(diameters), len(lengths)), np.nan) for k in keys}
    print(f"{'D [mm]':>8} {'L [m]':>8} {'lag90 [ms]':>11} {'overshoot':>10} "
          f"{'max dp':>9} {'steady dp':>10}   [psi]")
    for i, D in enumerate(diameters):
        for j, L in enumerate(lengths):
            duct = Duct(L, D)
            o = outlet(duct) if callable(outlet) else outlet
            r = simulate(duct, gas, ramp, o, n_cells=n_cells, heat_transfer=heat_transfer)
            for k in keys:
                table[k][i, j] = r.metrics[k]
            mm = r.metrics
            print(f"{D * 1e3:8.2f} {L:8.2f} {mm[keys[0]] * 1e3:11.2f} {mm[keys[1]]:10.2f} "
                  f"{mm[keys[2]]:9.2f} {mm[keys[3]]:10.3f}")
    if fname is not None:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for i, D in enumerate(diameters):
            ax[0].plot(lengths, table[keys[0]][i] * 1e3, "o-", label=f"D = {D * 1e3:.1f} mm")
            ax[1].plot(lengths, table[keys[2]][i], "o-", label=f"D = {D * 1e3:.1f} mm")
        ax[0].set(xlabel="length [m]", ylabel="outlet lag @90% [ms]", title="Response lag")
        ax[1].set(xlabel="length [m]", ylabel="max transient dp [psi]", title="Peak pressure drop")
        for a in ax:
            a.grid(alpha=.3); a.legend()
        fig.tight_layout(); fig.savefig(fname, dpi=130)
        print(f"sweep plot saved: {fname}")
    return table


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def main():
    # [Step 1] Inputs from the command line
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-d", "--diameter", type=parse_length, nargs="+", default=[parse_length("0.5in")])
    ap.add_argument("-l", "--length", type=parse_length, nargs="+", default=[parse_length("5m")])
    ap.add_argument("--roughness", type=parse_length, default=15e-6)
    ap.add_argument("--p-start", type=float, default=60.0, help="psig")
    ap.add_argument("--p-end", type=float, default=200.0, help="psig")
    ap.add_argument("--rate", type=float, default=1200.0, help="psig/s")
    ap.add_argument("--T-supply", type=float, default=20.0, help="degC")
    ap.add_argument("--T-wall", type=float, default=None, help="degC (default = supply)")
    ap.add_argument("--mdot", type=parse_mdot, default=parse_mdot("0.125ppm"),
                    help="steady flow through the end orifice; the orifice is sized to pass it "
                         "(units: ppm=lb/min, pps, pph, g/s, kg/s; default 0.125ppm; 0 = closed end)")
    ap.add_argument("--mdot-at", type=float, default=None,
                    help="inlet pressure [psig] at which --mdot applies (default = --p-end)")
    ap.add_argument("--orifice", type=parse_length, default=None,
                    help="fixed outlet orifice diameter instead of --mdot (0 = closed end)")
    ap.add_argument("--Cd", type=float, default=0.62)
    ap.add_argument("--p-back", type=float, default=0.0, help="orifice back pressure, psig")
    ap.add_argument("--volume", type=parse_volume, default=0.0, help="terminal volume, e.g. 0.5L")
    ap.add_argument("--cells", type=int, default=80)
    ap.add_argument("--t-end", type=float, default=None, help="s")
    ap.add_argument("--adiabatic", action="store_true", help="disable wall heat transfer")
    ap.add_argument("--sweep", action="store_true", help="run all diameter x length combinations")
    ap.add_argument("--plot", default="duct_transient.png", help="output png ('show' = window)")
    ap.add_argument("--csv", default=None, help="save outlet/inlet time history to CSV")
    a = ap.parse_args()

    gas = Gas(T_supply=a.T_supply + 273.15,
              T_wall=(a.T_wall if a.T_wall is not None else a.T_supply) + 273.15)
    ramp = RampInput(a.p_start, a.p_end, a.rate)
    outlet = Outlet(a.volume, 0.0, a.Cd, a.p_back)
    p_size = a.p_end if a.mdot_at is None else a.mdot_at

    def outlet_for(duct):
        """[Step 2] Fixed orifice: either given, or sized so the steady flow
        equals --mdot."""
        if a.orifice is not None:
            return Outlet(a.volume, a.orifice, a.Cd, a.p_back)
        if a.mdot <= 0:
            return Outlet(a.volume, 0.0, a.Cd, a.p_back)
        d, CdA, p_out = size_orifice_for_flow(a.mdot, p_size, duct, gas, outlet)
        print(f"Orifice sized for {a.mdot / (LBM / 60):.4g} lb/min ({a.mdot * 1e3:.4g} g/s) "
              f"at {p_size:g} psig inlet: d = {d * 1e3:.3f} mm ({d / IN:.4f} in) @ Cd={a.Cd}, "
              f"CdA = {CdA * 1e6:.4f} mm^2, orifice upstream p = {pa_to_psig(p_out):.2f} psig")
        return Outlet(a.volume, d, a.Cd, a.p_back)

    if a.sweep or len(a.diameter) > 1 or len(a.length) > 1:
        sweep(a.diameter, a.length, gas, ramp, outlet_for, n_cells=min(a.cells, 40),
              heat_transfer=not a.adiabatic,
              fname=None if a.plot == "show" else a.plot.replace(".png", "_sweep.png"))
        return

    duct = Duct(a.length[0], a.diameter[0], a.roughness)
    outlet = outlet_for(duct)                                    # [Step 2]
    r = simulate(duct, gas, ramp, outlet, n_cells=a.cells, t_end=a.t_end,
                 heat_transfer=not a.adiabatic)                  # [Steps 3-6]
    # [Step 7] Outputs
    print_report(duct, ramp, outlet, r.metrics)
    if a.csv:
        np.savetxt(a.csv, np.column_stack([r.t, pa_to_psig(r.p_in), pa_to_psig(r.p[:, -1]),
                                           r.q[:, 0], r.T[:, -1] - 273.15]),
                   delimiter=",", header="t_s,p_in_psig,p_out_psig,mdot_in_kg_s,T_out_C", comments="")
        print(f"csv saved: {a.csv}")
    plot_result(r, duct, ramp, None if a.plot == "show" else a.plot)


if __name__ == "__main__":
    main()
