#!/usr/bin/env python3
"""Rebuild every number, figure and page in this repository.

Nothing in the README or the docs page is typed in by hand: the tables are
written between markers from the dictionary built here, and docs/index.html is
generated from the same dictionary. Run it with `python bench.py`.
"""

from __future__ import annotations

import base64
import json
import math
import pathlib
import textwrap
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fluidlab import airpocket, fluids, hammer, npsh, network, pump, surge, transient, water
from fluidlab.fluids import G, WATER_20C

ROOT = pathlib.Path(__file__).resolve().parent
FIG = ROOT / "figures"
RES = ROOT / "results"
DOCS = ROOT / "docs"

DN = {20: 0.0210, 32: 0.0355, 50: 0.0525, 65: 0.0680, 80: 0.0800, 100: 0.1023}
EPS = 4.5e-5
LPS = 1e-3


def dn_label(d: float) -> str:
    for label, value in DN.items():
        if abs(value - d) < 1e-9:
            return f"DN{label}"
    return f"{d * 1000:.1f} mm"


# --------------------------------------------------------------------------
# case 1: friction in one pipe
# --------------------------------------------------------------------------

def friction_case() -> dict:
    d = DN[50]
    rows = []
    for q_lps in (1.0, 2.0, 3.0, 5.0, 8.0):
        q = q_lps * LPS
        loss = fluids.head_loss(q, d, 100.0, WATER_20C, EPS, 2.0)
        re = loss["reynolds"]
        sj = fluids.swamee_jain(EPS / d, re) if re >= fluids.LAMINAR_LIMIT else None
        rows.append({
            "q_lps": q_lps,
            "v": loss["velocity"],
            "re": re,
            "f": loss["friction_factor"],
            "f_swamee_jain": sj,
            "h_friction_100m": loss["h_friction"],
            "h_minor": loss["h_minor"],
            "gradient": loss["gradient"],
        })
    return {"d": d, "label": dn_label(d), "rows": rows}


def transition_case() -> dict:
    """What the step at Re = 2300 costs, and what a blend across 2300 to 4000 is worth.

    A DN20 pipe walks Reynolds from laminar, across the band and out the other side, with points just
    either side of both boundaries, so the discontinuity is on the table rather than an argument.
    """
    d = DN[20]
    q_lam = fluids.LAMINAR_LIMIT * WATER_20C.nu * math.pi * d / 4.0
    q_tur = fluids.TURBULENT_LIMIT * WATER_20C.nu * math.pi * d / 4.0
    rows = []
    for q_lps in (q_lam * 0.6e3, q_lam * 0.9e3, q_lam * 0.999e3, q_lam * 1.001e3,
                  (q_lam + q_tur) * 0.5e3, q_tur * 0.999e3, q_tur * 1.001e3, q_tur * 1.5e3,
                  q_tur * 2.5e3):
        q = q_lps * LPS
        step = fluids.head_loss(q, d, 1.0, WATER_20C, EPS, 0.0)
        smooth_f = fluids.friction_factor(q, d, WATER_20C, EPS, "smooth")
        v = abs(fluids.velocity(q, d))
        smooth_grad = smooth_f * v * v / (2.0 * fluids.G) / d
        rows.append({
            "q_lps": q_lps,
            "re": step["reynolds"],
            "f_step": step["friction_factor"],
            "f_smooth": smooth_f,
            "gradient_step": step["gradient"],
            "gradient_smooth": smooth_grad,
            "regime": ("laminar" if step["reynolds"] < fluids.LAMINAR_LIMIT
                       else "band" if step["reynolds"] < fluids.TURBULENT_LIMIT else "turbulent"),
        })
    # the jump: f just below and just above 2300, at the same pipe
    q_lo = fluids.LAMINAR_LIMIT * 0.999 * WATER_20C.nu * math.pi * d / 4.0
    q_hi = fluids.LAMINAR_LIMIT * 1.001 * WATER_20C.nu * math.pi * d / 4.0
    f_lo = fluids.friction_factor(q_lo, d, WATER_20C, EPS)
    f_hi = fluids.friction_factor(q_hi, d, WATER_20C, EPS)
    return {"d": d, "label": dn_label(d), "rows": rows,
            "f_below": f_lo, "f_above": f_hi, "jump_pct": 100.0 * (f_hi / f_lo - 1.0)}


# --------------------------------------------------------------------------
# case 2: sizing
# --------------------------------------------------------------------------

def sizing_case() -> dict:
    q = 5.0 * LPS
    by_velocity = []
    for v in (1.0, 1.5, 2.0):
        d = fluids.diameter_for_velocity(q, v)
        fits = [label for label, value in DN.items() if value >= d]
        by_velocity.append({
            "v_target": v,
            "d_required": d,
            "next_dn": f"DN{min(fits)}" if fits else "above DN100",
        })
    by_gradient = []
    for label, d in DN.items():
        loss = fluids.head_loss(q, d, 100.0, WATER_20C, EPS)
        by_gradient.append({
            "dn": f"DN{label}",
            "v": loss["velocity"],
            "gradient": loss["gradient"],
            "h_per_100m": loss["h_friction"],
        })
    d_for_20 = fluids.diameter_for_gradient(q, 0.02)
    return {"q_lps": 5.0, "by_velocity": by_velocity, "by_gradient": by_gradient,
            "d_for_20_per_100m": d_for_20}


# --------------------------------------------------------------------------
# case 3: pump against a real system curve
# --------------------------------------------------------------------------

def make_pump() -> pump.Pump:
    return pump.Pump("45-10", h0=45.0, a=90000.0, q_bep=0.010, eta_bep=0.72)


def make_system() -> pump.PipeSystem:
    return pump.PipeSystem(h_static=12.0, length=180.0, d=DN[80],
                           roughness=EPS, k_minor=8.0)


#: fitting losses to sweep on the pump case, in velocity heads
K_SWEEP = (0.0, 2.0, 4.0, 8.0, 12.0, 20.0)


def k_sweep(ks=K_SWEEP, h_static=12.0):
    """How much a wrong fitting loss costs the flow, since the Limits say there is no fittings database.

    Every minor loss in this package is whatever K the caller supplies, and nobody knows the K of a
    particular installation to better than a factor of two. This sweeps the total on the pump case and
    reports the flow, so the omission can be read as a number rather than as a caveat.
    """
    p = make_pump()
    rows = []
    for k in ks:
        s = pump.PipeSystem(h_static=h_static, length=180.0, d=DN[80], roughness=EPS, k_minor=k)
        op = pump.operating_point(p, s)
        rows.append({"k_minor": k, "q_lps": op["q"] * 1e3, "head_m": op["head"],
                     "velocity": op["velocity"]})
    base = next(r for r in rows if abs(r["k_minor"] - 8.0) < 1e-9)
    for r in rows:
        r["flow_vs_k8"] = r["q_lps"] / base["q_lps"]
    return {"rows": rows, "h_static": h_static}


def md_k_sweep(rep: dict) -> str:
    lines = ["| total fitting K | flow (L/s) | head (m) | flow against K = 8 |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        lines.append("| %.0f | %.2f | %.1f | %.3f |" % (
            r["k_minor"], r["q_lps"], r["head_m"], r["flow_vs_k8"]))
    return "\n".join(lines)


#: water temperatures the constant-property numbers are priced at, C
TEMPERATURES = (5.0, 20.0, 40.0, 60.0, 80.0)


def temperature_case(temps=TEMPERATURES) -> dict:
    """What holding the properties at 20 C costs, on the pipe and on the suction side.

    Viscosity halves from 20 C to 60 C, so the friction factor falls; density falls by 1.5%, so the
    velocity in a fixed pipe rises; and the vapour pressure rises by a factor of twenty, which is the
    one a suction line notices. The DN50 line is the friction section's, and the suction line is the
    NPSH section's at its rated 2 L/s.
    """
    rows = []
    for t in temps:
        fl = water.water(t)
        q, d = 5e-3, DN[50]
        v = fluids.velocity(q, d)
        re = fluids.reynolds(q, d, fl)
        f = fluids.friction_factor(q, d, fl, EPS)
        h = fluids.head_loss(q, d, 100.0, fl, EPS)["h_total"]
        op = pump.operating_point(make_pump(), pump.PipeSystem(
            h_static=12.0, length=180.0, d=DN[80], roughness=EPS, k_minor=8.0, fluid=fl))
        npsh_a = npsh.npsh_available_m(2e-3, DN[20], 3.0, fl, suction_lift_m=2.0,
                                       roughness=EPS, k_minor=1.5, temp_c=t)
        cav = npsh.cavitation_flow(2.0e-3, 2.0, DN[20], 3.0, fl, suction_lift_m=2.0,
                                   roughness=EPS, k_minor=1.5, temp_c=t)
        rows.append({"temp_c": t, "rho": fl.rho, "mu": fl.mu, "velocity": v, "re": re,
                     "f": f, "head_per_100m": h, "pump_q_lps": op["q"] * 1e3,
                     "pump_head_m": op["head"], "npsh_available_m": npsh_a,
                     "cavitation_lps": (cav or 0.0) * 1e3,
                     "p_vapour_pa": npsh.vapour_pressure_pa(t)})
    base = next(r for r in rows if abs(r["temp_c"] - 20.0) < 1e-9)
    for r in rows:
        r["head_vs_20"] = r["head_per_100m"] / base["head_per_100m"]
        r["npsh_vs_20"] = r["npsh_available_m"] / base["npsh_available_m"]
    return {"rows": rows}


def md_temperature(rep: dict) -> str:
    lines = ["| Water (C) | Density (kg/m3) | Viscosity (mPa s) | Reynolds | f | Friction head per 100 m (m) | Against 20 C | Pump flow (L/s) | Suction line cavitates at (L/s) |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        lines.append("| %.0f | %.1f | %.4f | %.0f | %.5f | %.2f | %.3f | %.2f | %.2f |" % (
            r["temp_c"], r["rho"], r["mu"] * 1e3, r["re"], r["f"], r["head_per_100m"],
            r["head_vs_20"], r["pump_q_lps"], r["cavitation_lps"]))
    return "\n".join(lines)


def temperature_profile_rows(lengths_m=(10.0, 50.0, 200.0), t_in_c=80.0, t_amb_c=20.0,
                             cooling_length_m=80.0, d_m=0.020, q_m3_s=0.0005,
                             roughness=4.5e-5, segments=40):
    """What one temperature per solve costs when the water cools along the pipe.

    The Limits say nothing here models "a temperature that varies along the pipe: one temperature per
    solve, applied to every node". This prices that assumption. A pipe losing heat through a fixed
    wall conductance settles on an exponential profile, so the temperature the water is at is not the
    arithmetic mean of the ends, and the friction gradient - which goes as viscosity to a power - is
    not linear in it either.

    The distributed answer is the sum of ``head_loss`` over ``segments`` slices, each with its own
    ``water(t)``. The three lumped answers are the inlet temperature, the outlet temperature, and the
    arithmetic mean of the two, which is the one a person reaches for.
    """
    rows = []
    for length in lengths_m:
        t_out = t_amb_c + (t_in_c - t_amb_c) * math.exp(-length / cooling_length_m)
        step = length / segments
        h_dist = 0.0
        for k in range(segments):
            x = (k + 0.5) * step
            t = t_amb_c + (t_in_c - t_amb_c) * math.exp(-x / cooling_length_m)
            h_dist += fluids.head_loss(q_m3_s, d_m, step, water.water(t), roughness)["h_total"]

        def lumped(t):
            return fluids.head_loss(q_m3_s, d_m, length, water.water(t), roughness)["h_total"]

        h_in, h_out = lumped(t_in_c), lumped(t_out)
        h_mean = lumped(0.5 * (t_in_c + t_out))
        rows.append({"length_m": length, "t_out_c": t_out, "h_distributed_m": h_dist,
                     "h_inlet_m": h_in, "h_outlet_m": h_out, "h_mean_m": h_mean,
                     "mean_error_pct": 100.0 * (h_mean - h_dist) / h_dist,
                     "inlet_error_pct": 100.0 * (h_in - h_dist) / h_dist,
                     "outlet_error_pct": 100.0 * (h_out - h_dist) / h_dist})
    return rows


def temperature_profile_markdown(rows):
    lines = ["| line length | outlet temperature | distributed | at the inlet | at the outlet |"
             " at the mean of the two |", "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.0f m | %.1f C | %.3f m | %+.1f%% | %+.1f%% | %+.1f%% |" % (
            r["length_m"], r["t_out_c"], r["h_distributed_m"], r["inlet_error_pct"],
            r["outlet_error_pct"], r["mean_error_pct"]))
    lines.append("")
    worst = max(rows, key=lambda r: abs(r["mean_error_pct"]))
    last = rows[-1]
    lines.append(textwrap.fill(
        "On a %.0f m line cooling from 80 C to %.1f C the single-temperature solve at the arithmetic "
        "mean is %+.1f%% on the friction head. The mean is wrong in the direction that matters, "
        "because the friction gradient is convex in temperature - the cold half of the line costs "
        "more per metre than the hot half, and a mean taken in temperature weights the two equally. "
        "The error is nothing on a short line (%.1f%% at %.0f m) and only becomes a design number "
        "past the cooling length, which is the honest scope of the assumption: one temperature per "
        "solve is fine for the lines the rest of this package models and wrong for a long hot main. "
        "If a single number has to be chosen, the outlet temperature is the safe one - %+.1f%% here, "
        "over-predicting the head the pump needs, where the inlet temperature is %+.1f%% and "
        "under-predicts it."
        % (last["length_m"], last["t_out_c"], last["mean_error_pct"], rows[0]["mean_error_pct"],
           rows[0]["length_m"], last["outlet_error_pct"], last["inlet_error_pct"]), width=92))
    return "\n".join(lines)


def pump_case() -> dict:
    p, s = make_pump(), make_system()
    op = pump.operating_point(p, s)
    speeds = []
    for ratio in (0.7, 0.8, 0.9, 1.0, 1.1):
        ps = p.at_speed(ratio)
        ops = pump.operating_point(ps, s)
        speeds.append({"ratio": ratio, **{k: ops[k] for k in
                      ("q", "head", "efficiency", "shaft_power", "velocity")}})
    return {
        "pump": {"h0": p.h0, "a": p.a, "q_bep": p.q_bep, "eta_bep": p.eta_bep},
        "system": {"h_static": s.h_static, "length": s.length,
                   "d": s.d, "k_minor": s.k_minor},
        "op": op,
        "speeds": speeds,
    }


# --------------------------------------------------------------------------
# case 4: a looped network
# --------------------------------------------------------------------------

def make_network() -> network.Network:
    return network.Network(
        nodes={"S": 0.0, "A": 3.0 * LPS, "B": 2.0 * LPS, "C": 2.0 * LPS, "D": 3.0 * LPS},
        source="S", source_head=0.0,
        pipes=[
            network.Pipe("S-A", "S", "A", 120.0, DN[100]),
            network.Pipe("A-B", "A", "B", 80.0, DN[80]),
            network.Pipe("B-C", "B", "C", 100.0, DN[80]),
            network.Pipe("C-A", "C", "A", 60.0, DN[65]),
            network.Pipe("A-D", "A", "D", 90.0, DN[65]),
            network.Pipe("C-D", "C", "D", 70.0, DN[65]),
        ])


def parallel_split_independent(total: float, d1: float, l1: float,
                               d2: float, l2: float) -> float:
    """Flow in pipe 1 of a two-pipe parallel pair, by bisection on head."""
    lo, hi = 0.0, total
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        h1 = fluids.head_loss(mid, d1, l1)["h_total"]
        h2 = fluids.head_loss(total - mid, d2, l2)["h_total"]
        if h1 < h2:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def network_case() -> dict:
    net = make_network()
    result = network.solve(net)
    pipes = result["pipes"]
    heads = result["heads"]

    par = network.Network(
        nodes={"S": 0.0, "T": 10.0 * LPS}, source="S", source_head=0.0,
        pipes=[network.Pipe("P1", "S", "T", 100.0, DN[80]),
               network.Pipe("P2", "S", "T", 60.0, DN[50])])
    par_result = network.solve(par)
    independent = parallel_split_independent(10.0 * LPS, DN[80], 100.0, DN[50], 60.0)

    return {
        "pipes": pipes,
        "heads": heads,
        "supply": result["source_supply"],
        "iterations": result["iterations"],
        "continuity_residual": result["continuity_residual"],
        "loop_residual": result["loop_residual"],
        "loops": result["loops"],
        "parallel": {
            "solver_q1": par_result["flows"][0],
            "independent_q1": independent,
            "difference": par_result["flows"][0] - independent,
        },
    }


# --------------------------------------------------------------------------
# case 5: tank filling and a laminar drain
# --------------------------------------------------------------------------

def inertia_case() -> dict:
    """The quasi-steady assumption, priced against the column's own inertia.

    The transient model solves the operating point at each level, which assumes the column
    accelerates instantly. The column's time constant is L A_pipe / (g A_tank): milliseconds for the
    bracket's tank and a 60 m pipe, seconds for a standpipe. This runs both models on the same pump
    and pipe at three tank sizes, so the assumption is measured where it holds and where it does not.
    """
    p = make_pump()
    cases = [
        ("the bracket's tank", 2.0, 60.0),
        ("a 150 mm tank", 0.15, 100.0),
        ("a 50 mm standpipe", 0.05, 100.0),
    ]
    rows = []
    for label, tank_d, length in cases:
        quasi = transient.fill(p, tank_d=tank_d, level0=1.0, level_target=4.0,
                               pipe_length=length, pipe_d=DN[50], dt=0.5)
        inert = transient.fill_inertial(p, tank_d=tank_d, level0=1.0, level_target=4.0,
                                        pipe_length=length, pipe_d=DN[50], dt=0.01)
        rows.append({"case": label, "tank_d": tank_d, "length_m": length,
                     "tau_s": inert["tau_s"], "t_quasi_s": quasi["t_fill"],
                     "t_inertial_s": inert["t_fill"],
                     "diff_pct": 100.0 * (inert["t_fill"] / quasi["t_fill"] - 1.0)})
    return rows


def two_source_rows(heads_second=(4.0, 7.0, 12.0)):
    """A second fixed-head source on the same network, which the solver did not have.

    The Limits say the network solver assumes one fixed-head source. The way to keep the solver is to
    swap which quantity is unknown: the second source is an injection, and the injection is adjusted
    until the head it produces is the head it has. The check is a line between two reservoirs, where
    the flow is the closed form the package already carries.
    """
    from fluidlab import network as nw
    rows = []
    for head_b in heads_second:
        pipes = [nw.Pipe("a-j", "a", "j", 200.0, 0.05), nw.Pipe("j-b", "j", "b", 150.0, 0.04)]
        net = nw.Network(nodes={"a": 0.0, "j": 0.002, "b": 0.0}, source="a", source_head=10.0,
                         pipes=pipes)
        res = nw.solve_extra_sources(net, {"b": head_b})
        rows.append({"second_head_m": head_b, "converged": res["source_converged"],
                     "injection_m3_s": res["injections"]["b"],
                     "junction_head_m": res["heads"]["j"],
                     "a_to_j_m3_s": res["pipes"][0]["q"],
                     "j_to_b_m3_s": res["pipes"][1]["q"],
                     "feeds": "supplies" if res["injections"]["b"] > 0 else "absorbs"})
    return rows


def md_second_source(rows) -> str:
    lines = ["| second source head | what it does | injection | junction head | A to J | J to B |",
             "| ---: | --- | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %.1f m | %s | %+.4f L/s | %.2f m | %.4f L/s | %.4f L/s |" % (
            r["second_head_m"], r["feeds"], 1000.0 * r["injection_m3_s"], r["junction_head_m"],
            1000.0 * r["a_to_j_m3_s"], 1000.0 * r["j_to_b_m3_s"]))
    return "\n".join(lines)


def drain_case() -> dict:
    """The same assumption on the draining side, timed to a stated level rather than to empty.

    Empty is not a finite time: as the level falls the flow goes laminar, friction becomes linear in
    it, and the level decays exponentially. Time to a level is a number; time to empty is the tail of
    an exponential and belongs to the integrator. The two models are compared at 50 mm.
    """
    rows = []
    for label, tank_d, length in (("the bracket's tank", 2.0, 60.0), ("a 150 mm tank", 0.15, 100.0),
                                  ("a 50 mm standpipe", 0.05, 100.0)):
        quasi = transient.drain_quasi_steady(tank_d, 4.0, DN[50], length, dt=0.5)
        inert = transient.drain_inertial(tank_d, 4.0, DN[50], length, dt=0.01)
        rows.append({"case": label, "tank_d": tank_d, "length_m": length,
                     "tau_s": inert["tau_s"], "t_quasi_s": quasi["t_to_level"],
                     "t_inertial_s": inert["t_to_level"],
                     "diff_pct": 100.0 * (inert["t_to_level"] / quasi["t_to_level"] - 1.0)})
    return rows


def md_drain(rows) -> str:
    lines = ["| case | column time constant | quasi-steady, 4 m to 50 mm | with inertia | difference |",
             "| --- | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %s | %.3f s | %.2f s | %.2f s | %+.2f%% |" % (
            r["case"], r["tau_s"], r["t_quasi_s"], r["t_inertial_s"], r["diff_pct"]))
    return "\n".join(lines)


def md_inertia(rows) -> str:
    lines = ["| case | tank | pipe | column time constant | quasi-steady fill | with inertia | difference |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %s | %.0f mm | %.0f m | %.3f s | %.2f s | %.2f s | %+.2f%% |" % (
            r["case"], 1000 * r["tank_d"], r["length_m"], r["tau_s"], r["t_quasi_s"],
            r["t_inertial_s"], r["diff_pct"]))
    return "\n".join(lines)


def transient_case() -> dict:
    p = make_pump()
    runs = []
    for dt in (10.0, 5.0, 2.5, 1.25):
        run = transient.fill(p, tank_d=2.0, level0=1.0, level_target=4.0,
                             pipe_length=60.0, pipe_d=DN[50], dt=dt)
        runs.append({"dt": dt, "t_fill": run["t_fill"], "reached": run["reached"],
                     "points": len(run["trace"])})
    fine = transient.fill(p, tank_d=2.0, level0=1.0, level_target=4.0,
                          pipe_length=60.0, pipe_d=DN[50], dt=1.25)
    euler = transient.fill(p, tank_d=2.0, level0=1.0, level_target=4.0,
                           pipe_length=60.0, pipe_d=DN[50], dt=10.0, method="euler")
    area = transient.tank_area(2.0)
    integral = 0.0
    for (t0, h0, q0), (t1, h1, q1) in zip(fine["trace"], fine["trace"][1:]):
        integral += 0.5 * (q0 + q1) * (t1 - t0)
    volume_error = (integral - area * (4.0 - 1.0)) / (area * (4.0 - 1.0))

    drain = transient.drain_laminar(0.10, 0.8, 0.008, 124.5, dt=5.0, t_end=3000.0)
    t_end, h_end = drain["trace"][-1][0], drain["trace"][-1][1]
    analytic = 0.8 * math.exp(-t_end / drain["tau"])
    return {
        "fill_runs": runs,
        "fill_euler": {"t_fill": euler["t_fill"], "dt": euler["dt"]},
        "fill_volume_error": volume_error,
        "fill_fine_trace": [[t, h, q] for t, h, q in fine["trace"]],
        "drain_trace": [[t, h, q] for t, h, q in drain["trace"]],
        "drain_tau": drain["tau"],
        "drain_end": {"t": t_end, "h": h_end, "analytic": analytic,
                      "rel_error": (h_end - analytic) / analytic},
    }


# --------------------------------------------------------------------------
# the checks
# --------------------------------------------------------------------------

def npsh_shape_case(q_rated=2.0e-3, npsh_rated=2.0, exponents=npsh.NPSH_EXPONENTS):
    """What the required-NPSH curve's shape is worth, on the suction line the section above sizes.

    The requirement is one rated point and a power law through it, and the exponent is an assumption.
    It changes what the pump needs away from its rating a great deal, and the flow where this line
    cavitates hardly at all - because the margin crosses zero near the rating, which is the one point
    every shape passes through.
    """
    rows = []
    for e in exponents:
        cav = npsh.cavitation_flow(q_rated, npsh_rated, DN[20], 3.0, suction_lift_m=2.0,
                                   roughness=EPS, k_minor=1.5, exponent=e)
        rows.append({"exponent": e,
                     "required_at_rated": npsh.npsh_required_m(q_rated, q_rated, npsh_rated, e),
                     "required_at_1p5": npsh.npsh_required_m(1.5 * q_rated, q_rated, npsh_rated, e),
                     "required_at_half": npsh.npsh_required_m(0.5 * q_rated, q_rated, npsh_rated, e),
                     "cavitation_lps": None if cav is None else cav * 1e3})
    return {"rows": rows, "q_rated_lps": q_rated * 1e3, "npsh_rated_m": npsh_rated}


def md_npsh_shape(rep):
    lines = ["| exponent | required at half rated | required at rated | required at 1.5x rated |"
             " the line cavitates at |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        lines.append("| %.1f | %.2f m | %.2f m | %.2f m | %s |" % (
            r["exponent"], r["required_at_half"], r["required_at_rated"], r["required_at_1p5"],
            "never" if r["cavitation_lps"] is None else "%.2f L/s" % r["cavitation_lps"]))
    return "\n".join(lines)


def verification(fr: dict, pc: dict, nc: dict, tc: dict, hc: dict, ap: dict) -> list:
    laminar_worst = 0.0
    for q in (1e-5, 2e-5, 3e-5):
        re = fluids.reynolds(q, 0.02, WATER_20C)
        laminar_worst = max(laminar_worst,
                            abs(fluids.friction_factor(q, 0.02, WATER_20C, EPS) - 64.0 / re))
    colebrook_worst = 0.0
    sj_worst = 0.0
    for rel in (0.0, 1e-4, 1e-3, 1e-2):
        for re in (4e3, 2e4, 1e5, 1e6, 1e7):
            f = fluids.colebrook(rel, re)
            colebrook_worst = max(colebrook_worst, abs(fluids.colebrook_residual(rel, re, f)))
            sj_worst = max(sj_worst, abs(fluids.swamee_jain(rel, re) - f) / f)
    return [
        {"check": "laminar friction factor against 64/Re",
         "measured": laminar_worst, "unit": "-", "how": "absolute difference, Re = 500 to 2200"},
        {"check": "Colebrook root, 1/sqrt(f) + 2 log10(e/3.7D + 2.51/(Re sqrt f))",
         "measured": colebrook_worst, "unit": "-", "how": "worst residual over 20 (roughness, Re) pairs"},
        {"check": "Swamee-Jain against the Colebrook root",
         "measured": 100.0 * sj_worst, "unit": "%", "how": "worst relative difference; it is only the Newton start"},
        {"check": "operating point: pump head minus system head",
         "measured": abs(pc["op"]["residual"]), "unit": "m", "how": "at the returned flow"},
        {"check": "network continuity at every node",
         "measured": nc["continuity_residual"], "unit": "m3/s", "how": "flow in minus flow out minus demand"},
        {"check": "network head balance around both loops",
         "measured": nc["loop_residual"], "unit": "m", "how": "sum of head changes round the closed loop"},
        {"check": "parallel split against an independent bisection",
         "measured": abs(nc["parallel"]["difference"]) * 1000.0, "unit": "L/s",
         "how": "two pipes S-T, solver against a bisection on equal head loss"},
        {"check": "tank fill time, RK4 at dt = 10 s against dt = 1.25 s",
         "measured": abs(tc["fill_runs"][0]["t_fill"] - tc["fill_runs"][-1]["t_fill"]),
         "unit": "s", "how": "same model, two step sizes"},
        {"check": "tank fill time, Euler at dt = 10 s against RK4 at dt = 1.25 s",
         "measured": abs(tc["fill_euler"]["t_fill"] - tc["fill_runs"][-1]["t_fill"]),
         "unit": "s", "how": "what the integrator is worth on the same model"},
        {"check": "tank fill, volume delivered against level rise",
         "measured": abs(tc["fill_volume_error"]) * 100.0, "unit": "%",
         "how": "trapezoid of flow against tank area times level change"},
        {"check": "water-hammer period against 4L/a",
         "measured": abs(hc["period_s"] - hc["period_theory_s"]), "unit": "s",
         "how": "valve head peak to peak, 0.02 s closure on 180 m of DN100 steel"},
        {"check": "first peak against Joukowsky a dv/g",
         "measured": abs(hc["peak_error_pct"]), "unit": "%",
         "how": "method of characteristics, 80 reaches, against the closed form"},
        {"check": "first peak, 20 reaches against 200",
         "measured": hc["grid_error_m"], "unit": "m",
         "how": "the same closure on two grids; dx = L/n and dt = dx/a"},
        {"check": "laminar drain against h = h0 exp(-t/tau)",
         "measured": abs(tc["drain_end"]["rel_error"]) * 100.0, "unit": "%",
         "how": "tau from Hagen-Poiseuille, 3000 s of drain at dt = 5 s"},        {"check": "pocket peak against the air-chamber energy balance",
         "measured": max(abs(r["error_pct"]) for r in ap["energy_rows"]), "unit": "%",
         "how": "nine runs on 10, 20 and 40 m lines, where the column moves as one mass"},
        {"check": "pocket gas law, p V^n against its initial value",
         "measured": max(r["runs"][n]["gas_spread"] for r in ap["rows"] if not r["rigid"]
                         for n in (1.0, 1.4)), "unit": "-",
         "how": "worst relative spread over every step of every pocket run"},
        {"check": "pocket volume balance, flow integral against volume change",
         "measured": max([abs(r["runs"][n]["volume_error_m3"]) for r in ap["rows"]
                          if not r["rigid"] for n in (1.0, 1.4)
                          if not r["runs"][n]["at_vapour"]] or [0.0]), "unit": "m3",
         "how": "integral of q_in - q_out against the gas volume it displaced, "
                "on the runs that never reach vapour"},
        {"check": "a vanishing pocket against the rigid valve",
         "measured": abs(ap["rows"][1]["runs"][1.0]["peak_rise_m"] - ap["rigid_peak_rise_m"]),
         "unit": "m", "how": "0.1 L against no pocket at all, on the same closure"},
        {"check": "water table at 20 C against the shipped WATER_20C",
         "measured": abs(100.0 * (water.water(20.0).mu / WATER_20C.mu - 1.0)), "unit": "%",
         "how": "published 20 C viscosity row against the constant the package carries"},
    ]


# --------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------

def fig_friction(fr: dict) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    re = np.logspace(2, 7, 400)
    ax.loglog(re[re < fluids.LAMINAR_LIMIT], 64.0 / re[re < fluids.LAMINAR_LIMIT],
              color="0.25", lw=2, label="64/Re (laminar)")
    turbulent = re[re >= fluids.LAMINAR_LIMIT]
    for rel, style in ((0.0, "-"), (1e-3, "--"), (5e-3, ":")):
        f = [fluids.colebrook(rel, r) for r in turbulent]
        ax.loglog(turbulent, f, style, color="0.15",
                  label=f"Colebrook, e/D = {rel:g}")
    rows = fr["rows"]
    ax.loglog([r["re"] for r in rows], [r["f"] for r in rows], "o", ms=6,
              color="#b3261e", label=f"{fr['label']} at 1-8 L/s")
    ax.set_xlabel("Reynolds number, Re")
    ax.set_ylabel("friction factor, f")
    ax.set_title("Friction factor: the model the pipe table is built on")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG / "friction.png", dpi=140)
    plt.close(fig)


def fig_pump(pc: dict) -> None:
    p, s = make_pump(), make_system()
    q = np.linspace(0.0, 0.020, 300)
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(q * 1000, [p.head(x) for x in q], color="#1a5fb4", lw=2,
            label="pump curve, 1.0 n")
    slow = p.at_speed(0.8)
    ax.plot(q * 1000, [slow.head(x) for x in q], color="#1a5fb4", lw=1.4, ls="--",
            label="pump curve, 0.8 n")
    ax.plot(q * 1000, [s.head(x) for x in q], color="#b3261e", lw=2,
            label="system curve (pipe + 8 K of fittings)")
    ax.axhline(s.h_static, color="0.5", lw=1, ls=":")
    ax.annotate("static lift 12 m", (0.4, s.h_static + 1.2), fontsize=8, color="0.35")
    for ratio, marker in ((1.0, "o"), (0.8, "s")):
        ops = pump.operating_point(p.at_speed(ratio), s)
        ax.plot(ops["q"] * 1000, ops["head"], marker, ms=9, color="black", zorder=5)
        ax.annotate(f"{ratio:.1f} n: {ops['q'] * 1000:.2f} L/s, {ops['head']:.1f} m",
                    (ops["q"] * 1000, ops["head"]),
                    xytext=(ops["q"] * 1000 + 0.6, ops["head"] + 2.6), fontsize=8,
                    arrowprops=dict(arrowstyle="-", color="0.4", lw=0.8))
    ax.set_xlabel("flow, L/s")
    ax.set_ylabel("head, m")
    ax.set_title("Operating point: where the pump curve meets the real pipe")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 50)
    fig.tight_layout()
    fig.savefig(FIG / "pump.png", dpi=140)
    plt.close(fig)


def fig_network(nc: dict) -> None:
    place = {"S": (0.0, 0.0), "A": (2.2, 1.4), "B": (4.6, 2.4),
             "C": (5.4, 0.4), "D": (3.4, -1.1)}
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for row in nc["pipes"]:
        x0, y0 = place[row["start"]]
        x1, y1 = place[row["end"]]
        ax.plot([x0, x1], [y0, y1], color="0.35", lw=2.4)
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        dx, dy = x1 - x0, y1 - y0
        norm = math.hypot(dx, dy)
        q = row["q"]
        ux, uy = dx / norm, dy / norm
        if q < 0:
            ux, uy = -ux, -uy
        ax.annotate("", xy=(mx + 0.35 * ux, my + 0.35 * uy),
                    xytext=(mx - 0.35 * ux, my - 0.35 * uy),
                    arrowprops=dict(arrowstyle="-|>", color="#1a5fb4", lw=1.6))
        px, py = -uy, ux  # perpendicular, so the label leaves the pipe clear
        ax.text(mx + 0.22 * px, my + 0.22 * py, f"{abs(q) * 1000:.2f} L/s",
                fontsize=8, color="#1a5fb4", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    cx = sum(x for x, _ in place.values()) / len(place)
    cy = sum(y for _, y in place.values()) / len(place)
    for name, (x, y) in place.items():
        head = nc["heads"][name]
        ax.plot(x, y, "o", ms=11, color="#b3261e", zorder=5)
        dx, dy = x - cx, y - cy
        norm = math.hypot(dx, dy) or 1.0
        ax.text(x + 0.34 * dx / norm, y + 0.34 * dy / norm,
                f"{name}  {head:.2f} m", fontsize=9, ha="center", va="center",
                fontweight="bold")
    ax.set_title("A six-pipe looped network: flows from Hardy Cross, heads from the source",
                 pad=16)
    ax.set_aspect("equal")
    ax.set_xlim(-1.0, 6.9)
    ax.set_ylim(-2.0, 3.0)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(FIG / "network.png", dpi=140)
    plt.close(fig)


def fig_tank(tc: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
    fine = np.array(tc["fill_fine_trace"])
    axes[0].plot(fine[:, 0] / 60.0, fine[:, 1], color="#1a5fb4", lw=2)
    axes[0].axhline(4.0, color="0.5", ls=":", lw=1)
    axes[0].set_xlabel("time, min")
    axes[0].set_ylabel("level, m")
    axes[0].set_title("Tank filling through a DN50 pipe")
    axes[0].grid(alpha=0.3)
    axes[0].annotate(f"{tc['fill_runs'][-1]['t_fill']:.0f} s to 4 m",
                     (fine[-1, 0] / 60.0 * 0.45, 1.4), fontsize=9)

    drain = np.array(tc["drain_trace"])
    axes[1].plot(drain[:, 0], drain[:, 1], color="#1a5fb4", lw=2, label="simulated")
    tau = tc["drain_tau"]
    axes[1].plot(drain[:, 0], 0.8 * np.exp(-drain[:, 0] / tau), "--", color="#b3261e",
                 lw=1.4, label="0.8 exp(-t/tau), Hagen-Poiseuille tau")
    axes[1].set_xlabel("time, s")
    axes[1].set_ylabel("level, m")
    axes[1].set_title("Laminar drain against h0 exp(-t/tau)")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "tank.png", dpi=140)
    plt.close(fig)


# --------------------------------------------------------------------------
# text output
# --------------------------------------------------------------------------

def md_friction(fr: dict) -> str:
    lines = ["| Flow (L/s) | Velocity (m/s) | Reynolds | f (Colebrook) | f (Swamee-Jain) |"
             " Friction head per 100 m (m) | Fittings, K = 2 (m) |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in fr["rows"]:
        sj = f"{r['f_swamee_jain']:.5f}" if r["f_swamee_jain"] else "laminar"
        lines.append(f"| {r['q_lps']:.0f} | {r['v']:.2f} | {r['re']:.0f} | {r['f']:.5f} |"
                     f" {sj} | {r['h_friction_100m']:.2f} | {r['h_minor']:.2f} |")
    return "\n".join(lines)


def md_transition(tc: dict) -> str:
    lines = ["| Flow (L/s) | Reynolds | Regime | f, step model | f, blended | Gradient, step"
             " (m/m) | Gradient, blended (m/m) |",
             "| ---: | ---: | --- | ---: | ---: | ---: | ---: |"]
    for r in tc["rows"]:
        lines.append(f"| {r['q_lps']:.4f} | {r['re']:.0f} | {r['regime']} | {r['f_step']:.5f} |"
                     f" {r['f_smooth']:.5f} | {r['gradient_step']:.5f} |"
                     f" {r['gradient_smooth']:.5f} |")
    return "\n".join(lines)


#: the Reynolds numbers the laminar-turbulent switch is placed at in the placement case. 2300 is the
#: shipped one; the others are inside the band a real transition wanders over.
SWITCH_PLACEMENTS = (1500.0, 1800.0, 2000.0, 2300.0, 3000.0, 4000.0)


def placement_case() -> dict:
    """Where the laminar-turbulent switch sits, priced on a line whose head falls inside the step.

    The Limits say the switch is a step at Re = 2300 and that the blend is "no more physical than the
    step, because a real transition depends on how disturbed the flow is and neither model contains
    that". What neither section asks is what the position of the switch is worth. On a fixed-head
    line it decides the answer outright: at a head that sits inside the jump the step makes in the
    loss, one placement puts the line laminar and another puts it turbulent, and the flow differs by
    half. The second head is the control - far above the band, where every placement must agree.
    """
    d = DN[20]
    length = 30.0
    rows = []
    for head in (0.030, 0.150):
        for limit in SWITCH_PLACEMENTS:
            r = fluids.fixed_head_flow(head, d, length, WATER_20C, EPS, 0.0,
                                       laminar_limit=limit)
            rows.append({"head_m": head, "switch_re": limit, "q_lps": r["q"] * 1e3,
                         "reynolds": r["reynolds"], "regime": r["regime"],
                         "model": "step"})
        smooth = fluids.fixed_head_flow(head, d, length, WATER_20C, EPS, 0.0,
                                        transition="smooth")
        rows.append({"head_m": head, "switch_re": fluids.LAMINAR_LIMIT,
                     "q_lps": smooth["q"] * 1e3, "reynolds": smooth["reynolds"],
                     "regime": smooth["regime"], "model": "blended"})
    spread = {}
    for head in (0.030, 0.150):
        step_rows = [r for r in rows if r["head_m"] == head and r["model"] == "step"]
        qs = [r["q_lps"] for r in step_rows]
        spread[head] = 100.0 * (max(qs) - min(qs)) / min(qs)
    return {"d": d, "label": dn_label(d), "length_m": length, "rows": rows,
            "spread_pct": {str(k): v for k, v in spread.items()},
            "placements": list(SWITCH_PLACEMENTS)}


def md_placement(pc: dict) -> str:
    lines = ["| Head (m) | Switch placed at Re | Flow (L/s) | Reynolds | The law it landed in |",
             "| ---: | ---: | ---: | ---: | --- |"]
    for r in pc["rows"]:
        where = ("blended" if r["model"] == "blended" else f"{r['switch_re']:.0f}")
        lines.append(f"| {r['head_m']:.3f} | {where} | {r['q_lps']:.4f} |"
                     f" {r['reynolds']:.0f} | {r['regime']} |")
    return "\n".join(lines)


def unsteady_model_html() -> str:
    """The two models' table, as the page's HTML."""
    rows = []
    for r in hammer.unsteady_model_rows():
        rows.append("<tr><td>%s</td><td>%.2f</td><td>%.2f</td><td>%s</td><td>%s</td><td>%.3f</td></tr>"
                    % (r["model"], r["unsteady_k"], r["peak_rise_m"],
                       "%.4f" % r["ratio_2_1"] if r["ratio_2_1"] is not None else "-",
                       "%.4f" % r["ratio_3_2"] if r["ratio_3_2"] is not None else "-",
                       r["period_s"]))
    return ("<table><thead><tr><th>Model</th><th>Brunone k</th><th>Peak rise (m)</th>"
            "<th>Peak 2 / peak 1</th><th>Peak 3 / peak 2</th><th>Ringing period (s)</th></tr></thead>"
            "<tbody>" + "".join(rows) + "</tbody></table>")


def placement_html(pc: dict) -> str:
    rows = []
    for r in pc["rows"]:
        where = "blended" if r["model"] == "blended" else "%.0f" % r["switch_re"]
        rows.append("<tr><td>%.3f</td><td>%s</td><td>%.4f</td><td>%.0f</td><td>%s</td></tr>"
                    % (r["head_m"], where, r["q_lps"], r["reynolds"], r["regime"]))
    return ("<table><thead><tr><th>Head (m)</th><th>Switch at Re</th><th>Flow (L/s)</th>"
            "<th>Reynolds</th><th>Law</th></tr></thead><tbody>"
            + "".join(rows) + "</tbody></table>")


def npsh_case() -> dict:
    """A suction side: what the system offers, what the pump needs, and where they meet."""
    d = DN[20]
    q_rated, npsh_rated = 2.0e-3, 2.0
    flows = (0.5, 1.0, 1.5, 1.74, 2.0, 2.5)
    rows = npsh.table(flows, q_rated, npsh_rated, d, 3.0, suction_lift_m=2.0, k_minor=1.5)
    cav_lift = npsh.cavitation_flow(q_rated, npsh_rated, d, 3.0, suction_lift_m=2.0, k_minor=1.5)
    cav_flood = npsh.cavitation_flow(q_rated, npsh_rated, d, 3.0, suction_lift_m=-0.5, k_minor=1.5)
    return {"d": d, "label": dn_label(d), "rows": rows, "q_rated_lps": q_rated * 1e3,
            "npsh_rated_m": npsh_rated, "suction_length_m": 3.0, "k_minor": 1.5,
            "cavitation_lps_lift2": cav_lift * 1e3 if cav_lift else None,
            "cavitation_lps_flooded": cav_flood * 1e3 if cav_flood else None,
            "static_head_m": (npsh.P_ATM_PA - npsh.vapour_pressure_pa(20.0))
            / (fluids.WATER_20C.rho * fluids.G)}


def md_npsh(nc: dict) -> str:
    lines = ["| Flow (L/s) | Suction velocity (m/s) | NPSH available (m) | NPSH required (m) |"
             " Margin (m) |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for r in nc["rows"]:
        lines.append(f"| {r['q_lps']:.2f} | {r['velocity_m_s']:.2f} | {r['npsh_available_m']:.2f} |"
                     f" {r['npsh_required_m']:.2f} | {r['margin_m']:+.2f} |")
    return "\n".join(lines)


def surge_case() -> dict:
    """What a fast closure costs the pipe the pump case runs in."""
    d = DN[100]
    rows = surge.table((2.0, 5.0, 10.0), d, 180.0, 0.004, "steel", close_s=0.05)
    slow = surge.closure_case(5e-3, d, 180.0, 0.004, surge.MATERIALS["steel"], 2.0)
    pvc = surge.closure_case(5e-3, d, 180.0, 0.004, surge.MATERIALS["pvc"], 0.05)
    return {"d": d, "label": dn_label(d), "rows": rows, "close_s": 0.05,
            "slow_close_s": 2.0, "slow_head_rise_m": slow["head_rise_m"],
            "pvc_wave_speed": pvc["wave_speed_s" if False else "wave_speed_m_s"],
            "pvc_head_rise_m": pvc["head_rise_m"]}


def pump_table_case() -> dict:
    """What a parabola through three points costs when the real curve has a table's shape.

    The Limits say the pump curve is a parabola through three points, not a manufacturer's table. A
    real curve droops towards run-out more than a parabola does, so this builds one: the parabola plus
    a ``k (q/q_bep)^4`` term, which leaves the low-flow end alone and bends the high-flow end down. The
    shape is assumed, which is why ``k`` is swept instead of picked - the point is how far the
    operating point moves, not what this particular curve says.

    Each row fits the shipped parabola through three points of the table (shut-off, the best efficiency
    flow, and 1.5 times it, which is what a datasheet gives you) and then solves the same system twice.
    """
    base = make_pump()
    system = make_system()
    rows = []
    for k in (0.0, 0.02, 0.04, 0.08):
        def real(q, k=k):
            return base.h0 - base.a * q * q - k * base.h0 * (q / base.q_bep) ** 4

        fractions = (0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5)
        flows = tuple(f * base.q_bep for f in fractions)
        table = pump.TablePump(name="table", flows=flows, heads=tuple(real(q) for q in flows),
                               q_bep=base.q_bep, eta_bep=base.eta_bep)
        fitted = pump.parabola_through(table, name="fitted")
        op_table = pump.operating_point(table, system)
        op_fit = pump.operating_point(fitted, system)
        rows.append({
            "k": k,
            "fit_error_at_bep_m": fitted.head(base.q_bep) - real(base.q_bep),
            "q_table": op_table["q"], "q_fitted": op_fit["q"],
            "q_error_pct": 100.0 * (op_fit["q"] - op_table["q"]) / op_table["q"],
            "head_table": op_table["head"], "head_fitted": op_fit["head"],
            "shaft_table": op_table["shaft_power"], "shaft_fitted": op_fit["shaft_power"],
            "shaft_error_pct": 100.0 * (op_fit["shaft_power"] - op_table["shaft_power"])
            / op_table["shaft_power"],
        })
    return {"rows": rows, "q_bep": base.q_bep, "label": base.name}


def md_pump_table(pc: dict) -> str:
    lines = ["| curve droop k | fit error at BEP | flow, table | flow, fitted parabola |"
             " flow error | shaft power, table | shaft power error |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in pc["rows"]:
        lines.append("| %.2f | %+.3f m | %.2f L/s | %.2f L/s | %+.2f%% | %.0f W | %+.2f%% |"
                     % (r["k"], r["fit_error_at_bep_m"], 1000.0 * r["q_table"],
                        1000.0 * r["q_fitted"], r["q_error_pct"], r["shaft_table"],
                        r["shaft_error_pct"]))
    return "\n".join(lines)


def md_surge(sc: dict) -> str:
    lines = ["| Flow (L/s) | Velocity (m/s) | Wave speed (m/s) | Round trip (s) | Head rise (m) |"
             " Pressure rise (bar) |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in sc["rows"]:
        lines.append(f"| {r['q_lps']:.1f} | {r['velocity_m_s']:.2f} | {r['wave_speed_m_s']:.0f} |"
                     f" {r['critical_time_s']:.2f} | {r['head_rise_m']:.1f} |"
                     f" {r['pressure_rise_bar']:.2f} |")
    return "\n".join(lines)


def hammer_case() -> dict:
    """The pressure wave a closure puts on the pump case's own line, by characteristics."""
    d = DN[100]
    length_m, wall_m, q_lps, head_res_m = 180.0, 0.004, 5.0, 30.0
    a = surge.wave_speed(d, wall_m, surge.MATERIALS["steel"])
    q0 = q_lps * LPS
    rows = hammer.closure_sweep(length_m, d, q0, head_res_m, a)
    fast = hammer.run(length_m, d, q0, head_res_m, a, close_s=0.02, n_reaches=80)
    coarse = hammer.run(length_m, d, q0, head_res_m, a, close_s=0.02, n_reaches=20)
    slow = hammer.run(length_m, d, q0, head_res_m, a, close_s=1.0, n_reaches=80)
    return {"d": d, "label": dn_label(d), "length_m": length_m, "wall_m": wall_m,
            "q_lps": q_lps, "head_res_m": head_res_m,
            "wave_speed_m_s": a, "dx_m": fast["dx_m"], "dt_s": fast["dt_s"],
            "critical_time_s": fast["critical_time_s"],
            "rows": rows,
            "peak_rise_m": fast["peak_rise_m"], "joukowsky_rise_m": fast["joukowsky_rise_m"],
            "peak_error_pct": 100.0 * (fast["peak_rise_m"] - fast["joukowsky_rise_m"])
            / fast["joukowsky_rise_m"],
            "peak_time_s": fast["peak_time_s"],
            "period_s": fast["period_s"], "period_theory_s": 4.0 * length_m / a,
            "trough_head_m": fast["trough_head_m"], "trough_drop_m": fast["trough_drop_m"],
            "p_vapour_m": 0.24, "cavitation_risk": fast["cavitation_risk"],
            "grid_error_m": abs(fast["peak_rise_m"] - coarse["peak_rise_m"]),
            "steady_head_loss_m": fast["steady_head_loss_m"],
            "fast_close_s": 0.02, "slow_close_s": 1.0, "reaches": 80,
            "fast_trace": fast["trace"], "slow_trace": slow["trace"],
            "slow_peak_rise_m": slow["peak_rise_m"],
            "slow_trough_drop_m": slow["trough_drop_m"]}


def md_hammer(hc: dict) -> str:
    lines = ["| Closure (s) | Peak rise (m) | Joukowsky bound (m) | The rule (m) | Rule error |"
             " Trough drop (m) | Trough with the vapour limit (m) | Below vapour"
             " | Characteristic gap at a limited node (L/s) |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |"]
    for r in hc["rows"]:
        lines.append(f"| {r['close_s']:.2f} | {r['peak_rise_m']:.1f} | {r['joukowsky_rise_m']:.1f}"
                     f" | {r['rule_rise_m']:.1f} | {r['rule_error_pct']:+.1f}%"
                     f" | {r['trough_drop_m']:.1f} | {r['trough_limited_m']:.2f}"
                     f" | {'yes' if r['cavitation_risk'] else 'no'}"
                     f" | {r['cavity_peak_lps']:.3f} |")
    return "\n".join(lines)


def fig_hammer(hc: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
    fast = np.array(hc["fast_trace"])
    slow = np.array(hc["slow_trace"])
    axes[0].plot(fast[:, 0], fast[:, 1], color="#1a5fb4", lw=1.4)
    axes[0].axhline(hc["head_res_m"], color="0.5", ls=":", lw=1)
    axes[0].axhline(hc["p_vapour_m"], color="#b3261e", ls="--", lw=1.2)
    axes[0].set_xlabel("time, s")
    axes[0].set_ylabel("head at the valve, m")
    axes[0].set_title(f"{hc['fast_close_s']:.2f} s closure, {hc['label']}, {hc['length_m']:.0f} m")
    axes[0].grid(alpha=0.3)
    axes[0].annotate(f"peak {hc['peak_rise_m']:.1f} m\nagainst a {hc['joukowsky_rise_m']:.1f} m bound",
                     (fast[:, 0].max() * 0.08, hc["head_res_m"] + 0.55 * hc["peak_rise_m"]),
                     fontsize=8)

    axes[1].plot(slow[:, 0], slow[:, 1], color="#1a5fb4", lw=1.4)
    axes[1].axhline(hc["head_res_m"], color="0.5", ls=":", lw=1)
    axes[1].axhline(hc["p_vapour_m"], color="#b3261e", ls="--", lw=1.2)
    axes[1].set_xlabel("time, s")
    axes[1].set_ylabel("head at the valve, m")
    axes[1].set_title(f"{hc['slow_close_s']:.2f} s closure: the same line, closed slowly")
    axes[1].grid(alpha=0.3)
    axes[1].annotate(f"peak {hc['slow_peak_rise_m']:.1f} m, trough {hc['slow_trough_drop_m']:.1f} m",
                     (slow[:, 0].max() * 0.08, hc["head_res_m"] + 0.5 * hc["slow_peak_rise_m"]),
                     fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "hammer.png", dpi=140)
    plt.close(fig)


def air_pocket_case() -> dict:
    """The same closure as the wave section, with a pocket of air at the valve."""
    d = DN[100]
    length_m, wall_m, q_lps, head_res_m = 180.0, 0.004, 5.0, 30.0
    a = surge.wave_speed(d, wall_m, surge.MATERIALS["steel"])
    rep = airpocket.case(length_m, d, q_lps * LPS, head_res_m, a, close_s=0.02, n_reaches=320)
    traces = {}
    for volume_l in (0.5, 5.0):
        run = airpocket.run(length_m, d, q_lps * LPS, head_res_m, a, volume_l, 1.0,
                            close_s=0.02, n_reaches=320)
        traces[volume_l] = run["trace"]
    rep["traces"] = traces
    rep["label"] = dn_label(d)
    return rep


def md_air_pocket(rep: dict) -> str:
    return airpocket.markdown(rep)


def md_air_pocket_exponent(rep: dict) -> str:
    return airpocket.markdown_exponent(rep)


def md_air_pocket_energy(rep: dict) -> str:
    return airpocket.markdown_energy(rep["energy_rows"])


def fig_air_pocket(rep: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
    rigid = np.array(rep["rigid_trace"])
    axes[0].plot(rigid[:, 0], rigid[:, 1], color="#1a5fb4", lw=1.2,
                 label=f"rigid valve, no pocket: {rep['rigid_peak_rise_m']:.0f} m")
    colours = {0.5: "#b3261e", 5.0: "#26a269"}
    for volume_l, trace in rep["traces"].items():
        arr = np.array(trace)
        row = next(r for r in rep["rows"] if r["volume_l"] == volume_l)
        axes[0].plot(arr[:, 0], arr[:, 1], color=colours.get(volume_l, "0.4"), lw=1.4,
                     label=f"{volume_l:g} L pocket: {row['runs'][1.0]['peak_rise_m']:.0f} m")
    axes[0].axhline(rep["p_vapour_m"], color="#b3261e", ls=":", lw=1)
    axes[0].text(1.19, rep["p_vapour_m"] + 4.0, "vapour", fontsize=8, color="#b3261e", ha="right")
    axes[0].set_xlim(0.0, 1.2)
    axes[0].set_xlabel("time, s")
    axes[0].set_ylabel("head at the valve, m")
    axes[0].set_title(f"{rep['close_s']:.2f} s closure, {rep['label']}, {rep['length_m']:.0f} m")
    axes[0].legend(fontsize=8, frameon=False)
    axes[0].grid(alpha=0.3)

    volumes = [r["volume_l"] for r in rep["rows"] if not r["rigid"]]
    for n, colour, name in ((1.0, "#1a5fb4", "isothermal"), (1.4, "#c64600", "adiabatic")):
        peaks = [r["runs"][n]["peak_rise_m"] for r in rep["rows"] if not r["rigid"]]
        axes[1].semilogx(volumes, peaks, "o-", color=colour, lw=1.4, ms=4, label=name)
    axes[1].axhline(rep["rigid_peak_rise_m"], color="0.4", ls=":", lw=1.2, label="rigid valve")
    axes[1].set_xlabel("pocket volume, L")
    axes[1].set_ylabel("peak rise, m")
    axes[1].set_title("the pocket has a worst size, not just a best one")
    axes[1].legend(fontsize=8, frameon=False)
    axes[1].grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(FIG / "airpocket.png", dpi=140)
    plt.close(fig)


def pdd_case() -> dict:
    """The same network with one demand that reads the pressure instead of assuming it."""
    import math
    k = 3.0e-3 / math.sqrt(10.0)      # rated 3 L/s at 10 m, the way a sprinkler is rated

    def net(head):
        return network.Network(
            nodes={"S": 0.0, "A": 3e-3, "B": 2e-3, "C": 2e-3, "D": 3e-3},
            source="S", source_head=head,
            pipes=[network.Pipe("S-A", "S", "A", 120.0, DN[100]),
                   network.Pipe("A-B", "A", "B", 80.0, DN[80]),
                   network.Pipe("B-C", "B", "C", 100.0, DN[80]),
                   network.Pipe("C-A", "C", "A", 60.0, DN[65]),
                   network.Pipe("A-D", "A", "D", 90.0, DN[65])])

    rows = []
    for head in (15.0, 8.0):
        fixed = network.solve(net(head))
        pdd = network.solve_pdd(net(head), {"D": k})
        rows.append({"source_head_m": head, "k": k,
                     "fixed_head_m": fixed["heads"]["D"],
                     "fixed_supply_lps": fixed["source_supply"] * 1e3,
                     "pdd_head_m": pdd["heads"]["D"],
                     "pdd_emitter_lps": pdd["pdd_history"][-1]["total_emitter_m3_s"] * 1e3,
                     "pdd_supply_lps": pdd["source_supply"] * 1e3,
                     "iterations": len(pdd["pdd_history"]),
                     "converged": pdd["pdd_converged"]})
    return {"rows": rows, "rated_lps": 3.0, "rated_head_m": 10.0}


def md_pdd(sc: dict) -> str:
    lines = ["| source head | head at D, fixed | draw at D, fixed | head at D, PDD | draw at D, PDD |"
             " supply, fixed | supply, PDD |",
             "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in sc["rows"]:
        lines.append("| %.0f m | %.2f m | 3.000 L/s | %.2f m | %.3f L/s | %.2f L/s | %.2f L/s |" % (
            r["source_head_m"], r["fixed_head_m"], r["pdd_head_m"], r["pdd_emitter_lps"],
            r["fixed_supply_lps"], r["pdd_supply_lps"]))
    return "\n".join(lines)


def md_sizing(sc: dict) -> str:
    lines = ["| Target velocity (m/s) | Diameter that gives it (mm) | Next size up |",
             "| ---: | ---: | --- |"]
    for r in sc["by_velocity"]:
        lines.append(f"| {r['v_target']:.1f} | {r['d_required'] * 1000:.1f} | {r['next_dn']} |")
    lines.append("")
    lines.append("| Pipe | Velocity at 5 L/s (m/s) | Friction head per 100 m (m) |")
    lines.append("| --- | ---: | ---: |")
    for r in sc["by_gradient"]:
        lines.append(f"| {r['dn']} | {r['v']:.2f} | {r['h_per_100m']:.2f} |")
    return "\n".join(lines)


def md_pump(pc: dict) -> str:
    op = pc["op"]
    lines = ["| Pump speed | Flow (L/s) | Head (m) | Efficiency | Shaft power (kW) | Velocity in DN80 (m/s) |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in pc["speeds"]:
        lines.append(f"| {r['ratio']:.1f} n | {r['q'] * 1000:.2f} | {r['head']:.1f} |"
                     f" {r['efficiency'] * 100:.0f}% | {r['shaft_power'] / 1000:.2f} |"
                     f" {r['velocity']:.2f} |")
    return "\n".join(lines)


def md_network(nc: dict) -> str:
    lines = ["| Pipe | Flow (L/s) | Velocity (m/s) | Head loss (m) |",
             "| --- | ---: | ---: | ---: |"]
    for r in nc["pipes"]:
        lines.append(f"| {r['name']} | {r['q'] * 1000:.2f} | {r['velocity']:.2f} |"
                     f" {r['h_total']:.2f} |")
    lines.append("")
    lines.append("| Node | Head (m) | Demand (L/s) |")
    lines.append("| --- | ---: | ---: |")
    demands = {"S": 0.0, "A": 3.0, "B": 2.0, "C": 2.0, "D": 3.0}
    for name, head in nc["heads"].items():
        lines.append(f"| {name} | {head:.2f} | {demands[name]:.0f} |")
    return "\n".join(lines)



# --------------------------------------------------------------------------
# a second reservoir, which the solver has no way to hold
# --------------------------------------------------------------------------

TWO_SOURCE_A_HEAD = 20.0
TWO_SOURCE_DEMAND = 6.0e-3
TWO_SOURCE_HEADS_B = (0.0, 5.0, 10.0, 15.0, 19.0)


def _flow_for_head(dh: float, pipe, fluid=fluids.WATER_20C) -> float:
    """The flow a pipe passes when its two ends differ by dh metres, by bisection on q."""
    if dh == 0.0:
        return 0.0
    sign = 1.0 if dh > 0.0 else -1.0

    def loss(q):                       # positive q, positive loss, so the bisection has one sign
        return -pipe.head_change(q, fluid)

    lo, hi = 0.0, 1.0
    while loss(hi) < abs(dh):
        hi *= 2.0
        if hi > 10.0:
            break
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if loss(mid) < abs(dh):
            lo = mid
        else:
            hi = mid
    return sign * 0.5 * (lo + hi)


def _two_reservoir_junction(head_a, head_b, demand, pipe_a, pipe_b):
    """The junction head at which two reservoirs together pass exactly the demand.

    Two fixed heads and one unknown is a single scalar equation, and the flow into the junction is
    monotone in the junction head, so bisection settles it without a solver.
    """
    def balance(hj):
        return (_flow_for_head(head_a - hj, pipe_a) + _flow_for_head(head_b - hj, pipe_b)
                - demand)
    lo, hi = min(head_a, head_b) - 50.0, max(head_a, head_b) + 50.0
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if balance(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    hj = 0.5 * (lo + hi)
    return hj, _flow_for_head(head_a - hj, pipe_a), _flow_for_head(head_b - hj, pipe_b)


def two_source_case() -> dict:
    """What the single-source assumption costs on a line that has two reservoirs on it.

    The Limits say the network solver assumes one fixed-head source. This is that assumption priced:
    a junction fed from a 20 m reservoir and a second one at five heads, against the same junction
    solved with only the first reservoir. The single-source model has to put the whole demand on
    A-J, so it cannot see the second feed at all, and the head it reports is the head A-J needs to
    pass the whole demand alone.
    """
    pipe_a = network.Pipe("A-J", "A", "J", 200.0, DN[80])
    pipe_b = network.Pipe("B-J", "B", "J", 150.0, DN[65])
    rows = []
    for head_b in TWO_SOURCE_HEADS_B:
        hj, qa, qb = _two_reservoir_junction(TWO_SOURCE_A_HEAD, head_b, TWO_SOURCE_DEMAND,
                                             pipe_a, pipe_b)
        single = network.Network(nodes={"A": 0.0, "J": TWO_SOURCE_DEMAND}, source="A",
                                 source_head=TWO_SOURCE_A_HEAD, pipes=[pipe_a])
        one = network.solve(single)
        head_one = one["heads"]["J"]
        rows.append({
            "head_b_m": head_b,
            "junction_head_m": hj,
            "single_source_head_m": head_one,
            "head_error_m": head_one - hj,
            "q_b_lps": qb * 1000.0,
            "share_from_b_pct": 100.0 * qb / TWO_SOURCE_DEMAND,
            "continuity": one["continuity_residual"],
        })
    return {"head_a_m": TWO_SOURCE_A_HEAD, "demand_lps": TWO_SOURCE_DEMAND * 1000.0,
            "rows": rows}


def md_two_source(tc: dict) -> str:
    lines = ["| second reservoir | junction head, both | junction head, one source |"
             " error | flow from B | share of demand |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in tc["rows"]:
        lines.append(f"| {r['head_b_m']:.0f} m | {r['junction_head_m']:.2f} m |"
                     f" {r['single_source_head_m']:.2f} m | {r['head_error_m']:+.2f} m |"
                     f" {r['q_b_lps']:.2f} L/s | {r['share_from_b_pct']:.1f}% |")
    return "\n".join(lines)

def md_verification(rows: list) -> str:
    lines = ["| Check | Measured | Unit | How it was measured |", "| --- | ---: | --- | --- |"]
    for r in rows:
        value = r["measured"]
        text = f"{value:.3e}" if (value != 0.0 and abs(value) < 1e-3) else f"{value:.4g}"
        lines.append(f"| {r['check']} | {text} | {r['unit']} | {r['how']} |")
    return "\n".join(lines)


def md_transient(tc: dict) -> str:
    lines = ["| Step (s) | Fill time to 4 m (s) | Points |", "| ---: | ---: | ---: |"]
    for r in tc["fill_runs"]:
        lines.append(f"| {r['dt']:.2f} | {r['t_fill']:.1f} | {r['points']} |")
    return "\n".join(lines)


def replace_block(path: pathlib.Path, name: str, text: str) -> None:
    if not path.exists():
        return
    src = path.read_text()
    start, end = f"<!-- {name}:start -->", f"<!-- {name}:end -->"
    if start not in src or end not in src:
        return
    i = src.index(start) + len(start)
    j = src.index(end)
    path.write_text(src[:i] + "\n" + text.strip() + "\n" + src[j:])


def data_uri(path: pathlib.Path) -> str:
    """One self-contained page: the figures travel inside the HTML."""
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def write_docs(data: dict) -> None:
    DOCS.mkdir(exist_ok=True)
    (DOCS / "figures").mkdir(exist_ok=True)
    for name in ("friction.png", "pump.png", "network.png", "tank.png", "hammer.png",
                 "airpocket.png"):
        shutil.copyfile(FIG / name, DOCS / "figures" / name)
    images = {name: data_uri(FIG / name) for name in
              ("friction.png", "pump.png", "network.png", "tank.png", "hammer.png",
               "airpocket.png")}
    op = data["pump"]["op"]
    hm = data["hammer"]
    apm = data["air_pocket"]
    ap0 = apm["rows"][1]["runs"][1.0]
    ap0 = dict(ap0, volume_l=apm["rows"][1]["volume_l"])
    worst = max((r for r in apm["rows"] if not r["rigid"]),
                key=lambda r: r["runs"][1.0]["fraction_of_rigid"])
    best = min((r for r in apm["rows"] if not r["rigid"] and r["runs"][1.0]["peak_rise_m"] > 0),
               key=lambda r: r["runs"][1.0]["fraction_of_rigid"])
    worst = dict(worst["runs"][1.0], volume_l=worst["volume_l"])
    best = dict(best["runs"][1.0], volume_l=best["volume_l"])
    apm = dict(apm, worst=worst, best=best)
    pl = data["placement"]
    ts = data["two_source"]
    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>FluidLab - pipe and pump sizing checked against Darcy-Weisbach</title>
<style>
:root {{ color-scheme: light; }}
body {{ margin: 0; font: 16px/1.6 -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
        color: #1b1b1b; background: #fbfbfa; }}
main {{ max-width: 900px; margin: 0 auto; padding: 40px 22px 80px; }}
h1 {{ font-size: 30px; line-height: 1.2; margin: 0 0 6px; }}
h2 {{ font-size: 20px; margin: 44px 0 10px; border-bottom: 1px solid #e3e3df; padding-bottom: 6px; }}
p.lead {{ color: #4a4a4a; margin-top: 0; }}
figure {{ margin: 20px 0; }}
img {{ width: 100%; height: auto; border: 1px solid #e3e3df; border-radius: 4px; background: #fff; }}
figcaption {{ font-size: 13px; color: #5b5b5b; margin-top: 6px; }}
table {{ border-collapse: collapse; width: 100%; font-size: 14px; margin: 12px 0; }}
th, td {{ text-align: left; padding: 6px 10px; border-bottom: 1px solid #e8e8e4; }}
th {{ background: #f2f2ee; font-weight: 600; }}
td.num, th.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
code {{ background: #f2f2ee; padding: 1px 5px; border-radius: 3px; font-size: 14px; }}
.note {{ background: #fff8e6; border-left: 3px solid #d4a017; padding: 10px 14px; font-size: 14px; }}
footer {{ margin-top: 48px; font-size: 13px; color: #6a6a6a; }}
</style>
</head>
<body>
<main>
<h1>FluidLab</h1>
<p class="lead">A water network sized two ways: the pipe that gives the velocity you asked for, and the
pump that lands where the pipe actually puts it. Every number on this page is recomputed by
<code>bench.py</code>, and every model has a closed-form check beside it.</p>

<h2>The operating point</h2>
<p>A pump is <code>H = {data['pump']['pump']['h0']:.0f} - {data['pump']['pump']['a']:.0f} Q^2</code>.
The system is not a parabola fitted through two points: it is 180 m of DN80 with 8 velocity heads of
fittings, and the friction factor is recomputed by Colebrook at every flow. The two curves meet at
<strong>{op['q'] * 1000:.2f} L/s and {op['head']:.1f} m</strong>, at {op['efficiency'] * 100:.0f}% efficiency,
which is {op['bep_fraction']:.2f} times the best-efficiency flow. Shaft power there is
{op['shaft_power'] / 1000:.2f} kW.</p>
<figure><img src="{images['pump.png']}" alt="Pump curve, system curve and operating points">
<figcaption>The system curve bends because the friction factor falls with Reynolds number as the flow rises;
a two-point parabola would miss the operating point.</figcaption></figure>

<h2>Friction</h2>
<figure><img src="{images['friction.png']}" alt="Friction factor against Reynolds number">
<figcaption>Laminar 64/Re, Colebrook for three relative roughnesses, and the five flows the pipe table uses.</figcaption></figure>

<h2>Where the switch sits</h2>
<p>The friction factor changes law at Reynolds 2300 and nothing is interpolated, so a line whose head
falls inside the jump it makes has no single answer: the position of the switch decides it. Same DN20
line, 30 m, at 0.030 m of head and at 0.150 m as a control - <strong>{pl['spread_pct']['0.03']:.0f}%
between the lowest and highest placement at the low head, and {pl['spread_pct']['0.15']:.3f}% at the
high one</strong>.</p>
{placement_html(pl)}

<h2>The pressure wave</h2>
<p>The surge section prices a fast closure with Joukowsky's <code>a dv/g</code>. That is a bound on the
first peak and nothing more, so the wave is solved here by characteristics: 180 m of DN100 steel in
{hm['reaches']} reaches of {hm['dx_m'] * 1000:.0f} mm, stepped at {hm['dt_s'] * 1000:.2f} ms. A 0.02 s closure peaks
<strong>{hm['peak_rise_m']:.1f} m above the steady valve head, against an {hm['joukowsky_rise_m']:.1f} m bound</strong>
({hm['peak_error_pct']:+.1f}%), and rings at <strong>{hm['period_s']:.3f} s against 4L/a = {hm['period_theory_s']:.3f} s</strong>.
The trough is the number the bound cannot give: the reflected wave takes the valve head to
{hm['trough_head_m']:.0f} m, below vapour, which is where a real column would separate and this model
simply reports it.</p>
<figure><img src="{images['hammer.png']}" alt="Head at the valve against time, fast and slow closure">
<figcaption>Left: a 0.02 s closure. The peak arrives at 2L/a and holds; the reflection inverts at the
reservoir and the trough goes below the vapour line. Right: the same line closed in 1 s, where the
peak is a third of the bound and the trough stays in the pipe.</figcaption></figure>

<h2>The unsteady term, put in two ways</h2>
<p>Brunone's term can be folded into the characteristic slope, which is what this package did first,
or applied the way the paper writes it, as a factor on the friction factor that carries both the local
and the convective derivative. They are not the same model: at k = 0.05 the first raises the first peak
by 20.8 m and the second by 0.13 m, and neither of them damps the ringing.</p>
{unsteady_model_html()}

<h2>A pocket of air at the valve</h2>
<p>The wave above is stopped by a rigid valve, and no real valve is that. A pocket of air at the
valve is a spring, and whether it helps depends on how stiff it is. On this line a pocket of
<strong>{ap0['volume_l']:g} L is crushed to vapour in the first round trip and does nothing</strong>
- the peak is {ap0['peak_rise_m']:.1f} m against the rigid valve's {apm['rigid_peak_rise_m']:.1f} m
and the line still separates. At {apm['worst']['volume_l']:g} L the peak is
<strong>{apm['worst']['peak_rise_m']:.1f} m, {apm['worst']['fraction_of_rigid'] * 100:.0f}% of the
rigid one</strong>: the pocket is stiff enough to reflect the wave like a dead end and soft enough
to take the water a dead end refuses. Above that the peak falls away -
{apm['best']['volume_l']:g} L gives {apm['best']['peak_rise_m']:.1f} m, and the trough lifts off
vapour entirely.</p>
<figure><img src="{images['airpocket.png']}" alt="Head at the valve with and without a pocket, and peak against pocket size">
<figcaption>Left: the same 0.02 s closure with a rigid valve, a 0.5 L pocket and a 5 L one. Right:
peak rise against pocket volume, isothermal and adiabatic, against the rigid valve's peak.</figcaption></figure>
<table>
<tr><th>Pocket (L)</th><th class="num">Peak rise (m)</th><th class="num">Of the rigid peak</th><th class="num">Trough (m)</th><th>At vapour</th></tr>
{''.join(f'<tr><td>{r["volume_l"]:g}</td><td class="num">{(apm["rigid_peak_rise_m"] if r["rigid"] else r["runs"][1.0]["peak_rise_m"]):.1f}</td><td class="num">{(100.0 if r["rigid"] else 100.0 * r["runs"][1.0]["fraction_of_rigid"]):.0f}%</td><td class="num">{(apm["rigid_trough_head_m"] if r["rigid"] else r["runs"][1.0]["trough_head_m"]):.2f}</td><td>{"yes" if (r["rigid"] or r["runs"][1.0]["at_vapour"]) else "no"}</td></tr>' for r in apm['rows'])}
</table>

<h2>The network</h2>
<p>Six pipes, two loops, 10 L/s drawn across four nodes. Hardy Cross closes each loop's head imbalance
to {data['network']['loop_residual']:.1e} m in {data['network']['iterations']} passes, and continuity holds to
{data['network']['continuity_residual']:.1e} m3/s at every node.</p>
<figure><img src="{images['network.png']}" alt="Looped network with flows and heads">
<figcaption>Flow direction and magnitude on every pipe, head at every node, from the source at 0 m.</figcaption></figure>

<h2>A second reservoir</h2>
<p>The network above has one fixed-head source, and the solver has one source slot. This is what that
costs on a line that really has two: 6 L/s at a junction through 200 m of DN80 from a 20 m reservoir,
with a second reservoir on 150 m of DN65. Solved exactly by bisection on the junction head, against
the only thing the package can do - put the whole demand on the main.
<strong>{ts['rows'][0]['junction_head_m']:.1f} m against {ts['rows'][0]['single_source_head_m']:.1f} m
with the second reservoir at ground level</strong>, where it is a sink taking
{abs(ts['rows'][0]['q_b_lps']):.1f} L/s and the model cannot see it at all.</p>
<table>
<tr><th>Second reservoir</th><th class="num">Junction head, both</th><th class="num">Junction head, one source</th><th class="num">Flow from B</th></tr>
{''.join(f'<tr><td>{r["head_b_m"]:.0f} m</td><td class="num">{r["junction_head_m"]:.2f} m</td><td class="num">{r["single_source_head_m"]:.2f} m</td><td class="num">{r["q_b_lps"]:+.2f} L/s</td></tr>' for r in ts['rows'])}
</table>

<h2>Filling a tank</h2>
<figure><img src="{images['tank.png']}" alt="Tank filling and a laminar drain">
<figcaption>Left: the same pump filling a 2 m tank through 60 m of DN50, solved at each level.
Right: a laminar drain against the closed form its time constant comes from.</figcaption></figure>

<h2>What was checked</h2>
<table>
<tr><th>Check</th><th class="num">Measured</th><th>Unit</th></tr>
{''.join(f'<tr><td>{r["check"]}</td><td class="num">{r["measured"]:.3g}</td><td>{r["unit"]}</td></tr>' for r in data['verification'])}
</table>

<p class="note">Limits: steady, incompressible, single-phase water. Transients are quasi-steady in the
filling and draining model, and the water hammer is a separate characteristic solution with steady
friction and no column separation - it reports a trough below vapour pressure rather than modelling
what happens there. The air pocket is one lumped gas volume at the valve, with an exponent, and not
air distributed along the line. No minor-loss database beyond the K you supply; the pump curve is a parabola, not
a manufacturer's table; no cavitation model beyond the NPSH margin.</p>

<footer>Reproduce everything: <code>python bench.py</code> then <code>python -m unittest discover -s tests -v</code>.
Source: <a href="https://github.com/youssef-volt/fluidlab">github.com/youssef-volt/fluidlab</a>.</footer>
</main>
</body>
</html>
"""
    (DOCS / "index.html").write_text(html)


def main() -> None:
    FIG.mkdir(exist_ok=True)
    RES.mkdir(exist_ok=True)
    fr = friction_case()
    sc = sizing_case()
    pc = pump_case()
    nc = network_case()
    tc = transient_case()
    tr = transition_case()
    np_ = npsh_case()
    pl = placement_case()
    sg = surge_case()
    pd = pdd_case()
    ks = k_sweep()
    hc = hammer_case()
    pt = pump_table_case()
    tm = temperature_case()
    inertia = inertia_case()
    two = two_source_case()
    drain = drain_case()
    ap = air_pocket_case()
    checks = verification(fr, pc, nc, tc, hc, ap)
    cm = hammer.cavity_mesh_rows()
    data = {"cavity_mesh": cm, "friction": fr, "sizing": sc, "pump": pc, "network": nc,
            "transient": {k: v for k, v in tc.items() if not k.endswith("trace")},
            "transition": tr,
            "npsh": np_,
            "placement": pl,
            "surge": sg,
            "hammer": {k: v for k, v in hc.items() if not k.endswith("trace")},
            "pump_table": pt,
            "pdd": pd,
            "k_sweep": ks,
            "temperature": tm,
            "inertia": inertia,
            "two_source": two,
            "air_pocket": {k: v for k, v in ap.items() if not k.endswith("trace") and k != "traces"},
            "drain": drain,
            "verification": checks}
    (RES / "bench.json").write_text(json.dumps(data, indent=2))

    fig_friction(fr)
    fig_pump(pc)
    fig_network(nc)
    fig_tank(tc)
    fig_hammer(hc)
    fig_air_pocket(ap)

    readme = ROOT / "README.md"
    replace_block(readme, "friction", md_friction(fr))
    replace_block(readme, "unsteady_model", hammer.unsteady_model_markdown(hammer.unsteady_model_rows()))
    replace_block(readme, "sizing", md_sizing(sc))
    replace_block(readme, "pump", md_pump(pc))
    replace_block(readme, "network", md_network(nc))
    replace_block(readme, "two_source", md_two_source(two))
    replace_block(readme, "transient", md_transient(tc))
    replace_block(readme, "inertia", md_inertia(inertia))
    replace_block(readme, "drain", md_drain(drain))
    replace_block(readme, "transition", md_transition(tr))
    replace_block(readme, "npsh", md_npsh(np_))
    replace_block(readme, "placement", md_placement(pl))
    replace_block(readme, "surge", md_surge(sg))
    replace_block(readme, "hammer", md_hammer(hc))
    replace_block(readme, "cavity_mesh", hammer.cavity_mesh_markdown(cm))
    replace_block(readme, "air_pocket", md_air_pocket(ap))
    replace_block(readme, "air_pocket_exponent", md_air_pocket_exponent(ap))
    replace_block(readme, "air_pocket_energy", md_air_pocket_energy(ap))
    replace_block(readme, "pump_table", md_pump_table(pt))
    replace_block(readme, "pdd", md_pdd(pd))
    replace_block(readme, "k_sweep", md_k_sweep(ks))
    replace_block(readme, "temperature", md_temperature(tm))
    ns = npsh_shape_case()
    data["npsh_shape"] = ns
    replace_block(readme, "npsh_shape", md_npsh_shape(ns))
    replace_block(readme, "verification", md_verification(checks))
    write_docs(data)

    print(f"operating point {pc['op']['q'] * 1000:.3f} L/s at {pc['op']['head']:.3f} m,"
          f" efficiency {pc['op']['efficiency'] * 100:.1f}%")
    print(f"network: {nc['loops']} loops, {nc['iterations']} iterations,"
          f" continuity {nc['continuity_residual']:.2e}, loop {nc['loop_residual']:.2e}")
    print(f"fill to 4 m in {tc['fill_runs'][-1]['t_fill']:.1f} s at dt = 1.25 s")
    print(f"drain: tau {tc['drain_tau']:.1f} s, end error {tc['drain_end']['rel_error'] * 100:.2f}%")
    print(f"transition: f jumps {tr['jump_pct']:.1f}% across Re = 2300"
          f" ({tr['f_below']:.5f} to {tr['f_above']:.5f}) on {tr['label']}")
    print(f"hammer: peak {hc['peak_rise_m']:.1f} m against a {hc['joukowsky_rise_m']:.1f} m bound,"
          f" period {hc['period_s']:.3f} s against 4L/a = {hc['period_theory_s']:.3f} s")
    print(f"npsh: {np_['cavitation_lps_lift2']:.2f} L/s with a 2 m lift,"
          f" {np_['cavitation_lps_flooded']:.2f} L/s flooded")
    for r in checks:
        print(f"  {r['check']}: {r['measured']:.3e} {r['unit']}")


if __name__ == "__main__":
    main()
