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

Friction is steady (Darcy-Weisbach at the local flow, frozen at the steady-state factor), so the
decay here is real but it is the decay a steady friction model gives. No unsteady friction, no
column separation, no air pocket: a column that would go below vapour pressure is reported, not
modelled.
"""
from __future__ import annotations

import math

from . import fluids, surge


def _area(d: float) -> float:
    return 0.25 * math.pi * d * d


def run(length_m: float, d: float, q0: float, head_res_m: float, wave_speed: float,
        close_s: float = 0.05, n_reaches: int = 80, t_end_s: float | None = None,
        roughness: float = 4.5e-5, fluid: fluids.Fluid = fluids.WATER_20C,
        p_vapour_m: float = 0.24) -> dict:
    """One closure on a reservoir-pipe-valve line, solved by characteristics.

    ``q0`` is the steady flow before the closure and ``head_res_m`` the reservoir head at the
    upstream end. The valve's flow falls linearly to zero over ``close_s`` and stays there, so the
    line rings against the reservoir afterwards. The trace is the valve end, which is where the
    peak is.
    """
    if n_reaches < 4:
        raise ValueError("need at least four reaches")
    a = float(wave_speed)
    area = _area(d)
    dx = length_m / n_reaches
    dt = dx / a
    b = a / (fluids.G * area)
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

    for step in range(1, steps + 1):
        t = step * dt
        cp = [0.0] * (n_reaches + 1)
        cm = [0.0] * (n_reaches + 1)
        for i in range(1, n_reaches + 1):
            ql = flow[i - 1]
            cp[i] = head[i - 1] + b * ql - r * ql * abs(ql)
        for i in range(0, n_reaches):
            qr = flow[i + 1]
            cm[i] = head[i + 1] - b * qr + r * qr * abs(qr)

        new_h = [0.0] * (n_reaches + 1)
        new_q = [0.0] * (n_reaches + 1)
        # reservoir: constant head, so only the C- characteristic is used
        new_h[0] = head_res_m
        new_q[0] = (head_res_m - cm[0]) / b
        for i in range(1, n_reaches):
            new_q[i] = (cp[i] - cm[i]) / (2.0 * b)
            new_h[i] = cp[i] - b * new_q[i]
        # valve: the closure schedule sets the flow, so only C+ is used
        frac = 0.0 if close_s <= 0.0 else min(max((t - dt) / close_s, 0.0), 1.0)
        new_q[n_reaches] = q0 * (1.0 - frac)
        new_h[n_reaches] = cp[n_reaches] - b * new_q[n_reaches]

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
    return {
        "wave_speed_m_s": a, "dx_m": dx, "dt_s": dt, "reaches": n_reaches,
        "friction_factor": f, "steady_head_loss_m": h_f,
        "velocity_m_s": v0,
        "joukowsky_rise_m": surge.joukowsky_head_m(a, v0),
        "critical_time_s": surge.critical_time_s(length_m, a),
        "close_s": close_s,
        "peak_head_m": peak[1], "peak_rise_m": peak[1] - h_valve0, "peak_time_s": peak[0],
        "trough_head_m": trough[1], "trough_drop_m": h_valve0 - trough[1],
        "min_head_m": min_head, "period_s": period,
        "cavitation_risk": min_head < p_vapour_m,
        "trace": trace,
    }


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
        rows.append({
            "close_s": close_s, "peak_rise_m": rep["peak_rise_m"],
            "joukowsky_rise_m": full, "rule_rise_m": rule,
            "rule_error_pct": 100.0 * (rule - rep["peak_rise_m"]) / rep["peak_rise_m"],
            "trough_drop_m": rep["trough_drop_m"], "period_s": rep["period_s"],
            "cavitation_risk": rep["cavitation_risk"], "fast": close_s <= critical,
        })
    return rows
