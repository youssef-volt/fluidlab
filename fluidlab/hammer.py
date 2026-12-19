"""The pressure wave itself: method of characteristics on a single pipe.

The surge section prices a fast closure with Joukowsky's ``a dv / g`` and scales it by ``2L/a``
against the closure time for a slow one. That is a bound on the first peak, and the Limits have said
since the first version that nothing here models the wave, its reflection, or column separation.
This module solves the wave.

The two equations are the ones the quasi-steady model throws away: along a characteristic running at
``+a`` and ``-a``, the head and flow changes are tied together. Discretising the pipe into reaches of
``dx`` and stepping at ``dt = dx / a`` puts the two characteristics of every interior node on its two
neighbours, which is the classical method of characteristics:

    C+ :  H_P = H[i-1] + B (Q[i-1] - Q_P) - R Q[i-1] |Q[i-1]|
    C- :  H_P = H[i+1] - B (Q[i+1] - Q_P) + R Q[i+1] |Q[i+1]|

with ``B = a / (g A)`` and ``R = f dx / (2 g D A^2)``. Solving the pair gives the head and flow at the
next time level for every interior node. The reservoir end holds a constant head, which reflects the
wave with its sign inverted; the valve end has a flow that follows the closure schedule, which is
what makes the first peak.

Friction is steady by default (Darcy-Weisbach at the local flow, frozen at the steady-state factor),
and a steady friction model under-damps a real line: the wall shear in a decelerating flow is larger
than the quasi-steady value, so the successive peaks in a real pipe fall away faster than the ones
here. ``unsteady_k`` adds Brunone's local-acceleration term to both characteristics,

    C+ :  H_P = H[i-1] + B (Q[i-1] - Q_P) - R Q[i-1] |Q[i-1]| - k B (Q_P - Q[i-1])

which is linear in ``Q_P`` and folds into the same solve as ``B' = B (1 + k)``. It leaves the first
peak alone, because that peak is set by the closure before the shear has anything to say, and it is
what takes the decay from the quasi-steady rate towards a real one.

There is still no column separation and no air pocket. ``vapour_limit`` holds the head at vapour
pressure where the unconstrained solution would go below it, which is what stops the reported trough
being a pressure no pipe can hold, but it is a limit rather than a model: no cavity volume is
tracked, nothing separates, no collapse shock comes back up the line, and the flow at a limited node
keeps the value the unconstrained characteristics gave it, so head and flow there are not a solution
of either characteristic. The reason a real cavity model does not open one on this mesh is in the
README: on a fast closure the head crosses vapour pressure inside a single time step, by which point
the flow at the node has already reversed, and a discrete cavity opens only while the pipe is still
delivering water towards the closed valve.
"""
from __future__ import annotations

import math

from . import fluids, surge


def _area(d: float) -> float:
    return 0.25 * math.pi * d * d


def run(length_m: float, d: float, q0: float, head_res_m: float, wave_speed: float,
        close_s: float = 0.05, n_reaches: int = 80, t_end_s: float | None = None,
        roughness: float = 4.5e-5, fluid: fluids.Fluid = fluids.WATER_20C,
        p_vapour_m: float = 0.24, unsteady_k: float = 0.0,
        vapour_limit: bool = False) -> dict:
    """One closure on a reservoir-pipe-valve line, solved by characteristics.

    ``q0`` is the steady flow before the closure and ``head_res_m`` the reservoir head at the
    upstream end. The valve's flow falls linearly to zero over ``close_s`` and stays there, so the
    line rings against the reservoir afterwards. The trace is the valve end, which is where the
    peak is.

    ``vapour_limit`` stops the head going below ``p_vapour_m``: a node whose unconstrained head
    would fall below it is held at vapour pressure instead. That is a limit on the reported
    pressure, not a cavity model - see the module docstring. The report always carries the
    unconstrained trough beside the limited one, so the two can be read against each other.
    """
    if n_reaches < 4:
        raise ValueError("need at least four reaches")
    a = float(wave_speed)
    area = _area(d)
    dx = length_m / n_reaches
    dt = dx / a
    b = a / (fluids.G * area)
    # Brunone's local-acceleration term folds into the characteristic slope: B' = B (1 + k)
    bp = b * (1.0 + unsteady_k)
    f = fluids.friction_factor(q0, d, fluid, roughness)
    r = f * dx / (2.0 * fluids.G * d * area * area)

    v0 = q0 / area
    h_f = f * (length_m / d) * v0 * v0 / (2.0 * fluids.G)
    head = [head_res_m - h_f * (i / n_reaches) for i in range(n_reaches + 1)]
    flow = [q0] * (n_reaches + 1)
    h_valve0 = head[-1]

    if t_end_s is None:
        t_end_s = max(6.0 * surge.critical_time_s(length_m, a), 2.0 * close_s)
    steps = int(math.ceil(t_end_s / dt))
    trace: list[tuple[float, float, float]] = [(0.0, head[-1], flow[-1])]
    min_head = head[-1]
    limited_steps = 0

    for step in range(1, steps + 1):
        t = step * dt
        cp = [0.0] * (n_reaches + 1)
        cm = [0.0] * (n_reaches + 1)
        for i in range(1, n_reaches + 1):
            ql = flow[i - 1]
            cp[i] = head[i - 1] + bp * ql - r * ql * abs(ql)
        for i in range(0, n_reaches):
            qr = flow[i + 1]
            cm[i] = head[i + 1] - bp * qr + r * qr * abs(qr)

        new_h = [0.0] * (n_reaches + 1)
        new_q = [0.0] * (n_reaches + 1)
        # reservoir: constant head, so only the C- characteristic is used
        new_h[0] = head_res_m
        new_q[0] = (head_res_m - cm[0]) / bp
        for i in range(1, n_reaches):
            new_q[i] = (cp[i] - cm[i]) / (2.0 * bp)
            new_h[i] = cp[i] - bp * new_q[i]
            if vapour_limit and new_h[i] < p_vapour_m:
                # the head cannot go below vapour: hold the node there and leave the flow
                # where the unconstrained characteristics put it
                new_h[i] = p_vapour_m
                limited_steps += 1
        # valve: the closure schedule sets the flow, so only C+ is used
        frac = 0.0 if close_s <= 0.0 else min(max((t - dt) / close_s, 0.0), 1.0)
        new_q[n_reaches] = q0 * (1.0 - frac)
        new_h[n_reaches] = cp[n_reaches] - bp * new_q[n_reaches]
        if vapour_limit and new_h[n_reaches] < p_vapour_m:
            new_h[n_reaches] = p_vapour_m
            limited_steps += 1

        head, flow = new_h, new_q
        min_head = min(min_head, head[-1])
        trace.append((t, head[-1], flow[-1]))

    peak = max(trace, key=lambda row: row[1])
    trough = min(trace, key=lambda row: row[1])
    peaks = _peaks(trace)
    period = None
    if len(peaks) >= 2:
        period = peaks[-1][0] - peaks[0][0]
        period = period / (len(peaks) - 1)
    report = {
        "wave_speed_m_s": a, "dx_m": dx, "dt_s": dt, "reaches": n_reaches,
        "friction_factor": f, "steady_head_loss_m": h_f,
        "velocity_m_s": v0,
        "joukowsky_rise_m": surge.joukowsky_head_m(a, v0),
        "critical_time_s": surge.critical_time_s(length_m, a),
        "close_s": close_s, "unsteady_k": unsteady_k,
        "peak_head_m": peak[1], "peak_rise_m": peak[1] - h_valve0, "peak_time_s": peak[0],
        "trough_head_m": trough[1], "trough_drop_m": h_valve0 - trough[1],
        "min_head_m": min_head, "period_s": period,
        "vapour_limit": vapour_limit, "p_vapour_m": p_vapour_m,
        "vapour_limited_node_steps": limited_steps,
        "trace": trace,
    }
    if vapour_limit:
        free = run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s,
                   n_reaches=n_reaches, t_end_s=t_end_s, roughness=roughness, fluid=fluid,
                   p_vapour_m=p_vapour_m, unsteady_k=unsteady_k, vapour_limit=False)
        report["min_head_unlimited_m"] = free["min_head_m"]
        report["trough_unlimited_drop_m"] = free["trough_drop_m"]
        report["vapour_limited"] = free["min_head_m"] < p_vapour_m
    else:
        report["min_head_unlimited_m"] = min_head
        report["trough_unlimited_drop_m"] = report["trough_drop_m"]
        report["vapour_limited"] = False
    # the flag is about the water, not about the run: it is set from the unconstrained solution,
    # so it still warns when the limit is what is holding the head up
    report["cavitation_risk"] = report["min_head_unlimited_m"] < p_vapour_m
    return report


#: the Brunone coefficients the sweep walks; 0 is the quasi-steady model every table uses
UNSTEADY_KS = (0.0, 0.01, 0.02, 0.05)


def unsteady_sweep(ks=UNSTEADY_KS, length_m: float = 120.0, d: float = 0.05, q0: float = 0.008,
                   head_res_m: float = 60.0, wave_speed: float = 1000.0,
                   close_s: float = 0.02) -> list[dict]:
    """What the local-acceleration half of unsteady friction does to the trace, and what it does not.

    The Limits say the friction factor is frozen at its steady value, so the decay here is a steady
    friction model's. Brunone's unsteady friction is the obvious next step, and its local-acceleration
    half is a term in ``dV/dt`` that folds into the characteristic slope. This measures the result
    rather than asserting it: the first peak and the ratio between successive peaks, against the
    coefficient.
    """
    rows = []
    for k in ks:
        rep = run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s, unsteady_k=k)
        peaks = _peaks(rep["trace"])[:4]
        amps = [h - (head_res_m - rep["steady_head_loss_m"]) for _, h in peaks]
        rows.append({"unsteady_k": k, "peak_rise_m": rep["peak_rise_m"],
                     "first_amp_m": amps[0] if amps else None,
                     "ratio_2_1": (amps[1] / amps[0]) if len(amps) > 1 and amps[0] else None,
                     "ratio_3_2": (amps[2] / amps[1]) if len(amps) > 2 and amps[1] else None})
    return rows


def unsteady_markdown(rows) -> str:
    out = ["| Brunone k | first peak rise | peak 2 / peak 1 | peak 3 / peak 2 |",
           "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.2f | %.1f m | %.3f | %.3f |" % (
            r["unsteady_k"], r["peak_rise_m"], r["ratio_2_1"], r["ratio_3_2"]))
    return "\n".join(out)


def _peaks(trace: list[tuple[float, float, float]]) -> list[tuple[float, float]]:
    """Local maxima of the valve head, at least a quarter period apart."""
    out: list[tuple[float, float]] = []
    for k in range(1, len(trace) - 1):
        if trace[k][1] > trace[k - 1][1] and trace[k][1] >= trace[k + 1][1]:
            out.append((trace[k][0], trace[k][1]))
    return out


def closure_sweep(length_m: float, d: float, q0: float, head_res_m: float,
                  wave_speed: float, close_times: tuple[float, ...] = (0.02, 0.05, 0.2, 0.5,
                                                                     1.0, 2.0),
                  n_reaches: int = 80, roughness: float = 4.5e-5,
                  fluid: fluids.Fluid = fluids.WATER_20C) -> list[dict]:
    """What each closure time costs, beside the bound and the scaling rule this package shipped.

    ``surge.closure_case`` estimates a slow closure as the full rise times ``2L/a / close``. That is
    an engineering rule, not a solution; this runs the solution and reports the two side by side.
    """
    full = surge.joukowsky_head_m(wave_speed, abs(fluids.velocity(q0, d)))
    critical = surge.critical_time_s(length_m, wave_speed)
    rows = []
    for close_s in close_times:
        rep = run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s,
                  n_reaches=n_reaches, roughness=roughness, fluid=fluid)
        rule = full * (1.0 if close_s <= critical else critical / close_s)
        limited = run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s,
                      n_reaches=n_reaches, roughness=roughness, fluid=fluid,
                      vapour_limit=True)
        rows.append({
            "close_s": close_s, "peak_rise_m": rep["peak_rise_m"],
            "joukowsky_rise_m": full, "rule_rise_m": rule,
            "rule_error_pct": 100.0 * (rule - rep["peak_rise_m"]) / rep["peak_rise_m"],
            "trough_drop_m": rep["trough_drop_m"], "period_s": rep["period_s"],
            "cavitation_risk": rep["cavitation_risk"], "fast": close_s <= critical,
            "trough_limited_m": limited["min_head_m"],
            "vapour_limited": limited["vapour_limited"],
        })
    return rows
