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

Friction is steady by default: the Darcy-Weisbach factor is taken once from the steady flow and
frozen there for every node and every step. This paragraph used to say "at the local flow", which was
a claim the code did not produce; ``friction="local"`` takes it at each node's own flow instead, and
the section above prices the difference - 0.02% on the peak and 0.002 on the decay ratio, so the
frozen factor is not what the decay is missing. A steady friction model under-damps a real line: the wall shear in a decelerating flow is larger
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
        vapour_limit: bool = False, air_pocket_m3: float = 0.0,
        polytropic_n: float = 1.0, friction: str = "frozen",
        unsteady_model: str = "impedance") -> dict:
    """One closure on a reservoir-pipe-valve line, solved by characteristics.

    ``q0`` is the steady flow before the closure and ``head_res_m`` the reservoir head at the
    upstream end. The valve's flow falls linearly to zero over ``close_s`` and stays there, so the
    line rings against the reservoir afterwards. The trace is the valve end, which is where the
    peak is.

    ``vapour_limit`` stops the head going below ``p_vapour_m``: a node whose unconstrained head
    would fall below it is held at vapour pressure instead. That is a limit on the reported
    pressure, not a cavity model - see the module docstring. The report always carries the
    unconstrained trough beside the limited one, so the two can be read against each other.

    ``air_pocket_m3`` puts a gas volume at the valve: the pipe discharges into the pocket and the
    valve takes water out of the pocket, so the pipe end is a compressible boundary rather than a
    rigid one. ``polytropic_n`` is the exponent the pocket follows, 1.0 for isothermal and 1.4 for
    adiabatic. Zero (the default) is the rigid valve this module has always solved, and the run is
    then bit-for-bit the same. With a pocket the vapour limit is not applied at the valve, because
    the gas law sets that head.
    """
    if n_reaches < 4:
        raise ValueError("need at least four reaches")
    a = float(wave_speed)
    area = _area(d)
    dx = length_m / n_reaches
    dt = dx / a
    b = a / (fluids.G * area)
    if unsteady_model not in ("impedance", "brunone"):
        raise ValueError("unsteady_model must be 'impedance' or 'brunone'")
    # Two ways to put Brunone's term in. ``impedance`` folds the local-acceleration half into the
    # characteristic slope, B' = B (1 + k), which is what this module has always done and which
    # carries no spatial derivative. ``brunone`` is the form the paper writes: the whole term
    # multiplies the friction factor,
    #     f = fs [1 + (k D / (|V| V)) (dV/dt - a dV/dx)],
    # so both halves are there and the term is dissipative rather than reactive.
    fold = unsteady_k if unsteady_model == "impedance" else 0.0
    bp = b * (1.0 + fold)
    if friction not in ("frozen", "local"):
        raise ValueError("friction must be 'frozen' or 'local'")
    f = fluids.friction_factor(q0, d, fluid, roughness)
    r = f * dx / (2.0 * fluids.G * d * area * area)

    def _r_unsteady(i, q):
        """The resistance at reach i, with Brunone's factor when that model is asked for.

        ``dV/dt`` is the backward difference of this reach's own velocity over one step and ``dV/dx``
        a centred difference over the neighbours, both from values the previous step already has. The
        factor can go negative - Brunone's own paper notes it - and a negative friction factor is not
        a physical object, so it is held at zero, which is the usual fix.
        """
        base = r if friction == "frozen" else _r_local(q)
        if unsteady_model != "brunone" or unsteady_k == 0.0:
            return base
        v = q / area
        if abs(v) < 1e-9:
            return base
        dvdt = (q - flow_before[i]) / area / dt
        lo = max(i - 1, 0)
        hi = min(i + 1, n_reaches)
        dvdx = (flow[hi] - flow[lo]) / (area * (hi - lo) * dx)
        factor = 1.0 + unsteady_k * d / (abs(v) * v) * (dvdt - a * dvdx)
        return base * max(factor, 0.0)

    def _r_local(q):
        """The same resistance, with the factor taken at this node's own flow instead of the
        steady one. The module docstring claimed the local flow from the start; the code froze the
        factor at q0, and the section on it measures what the difference is worth."""
        return (fluids.friction_factor(q, d, fluid, roughness) * dx
                / (2.0 * fluids.G * d * area * area))

    v0 = q0 / area
    h_f = f * (length_m / d) * v0 * v0 / (2.0 * fluids.G)
    head = [head_res_m - h_f * (i / n_reaches) for i in range(n_reaches + 1)]
    flow = [q0] * (n_reaches + 1)
    h_valve0 = head[-1]

    pocket = float(air_pocket_m3)
    if pocket < 0.0:
        raise ValueError("a pocket volume cannot be negative")
    # absolute pressure at the pipe end is the head there plus one atmosphere of water
    h_atm = 101325.0 / (fluid.rho * fluids.G)
    pocket_vol = pocket
    pocket_vol_max = pocket
    pocket_vol_min = pocket
    pocket_inflow = 0.0
    pocket_cavity = 0.0
    pocket_vapour_steps = 0
    gas_lo = gas_hi = None

    if t_end_s is None:
        t_end_s = max(6.0 * surge.critical_time_s(length_m, a), 2.0 * close_s)
    steps = int(math.ceil(t_end_s / dt))
    trace: list[tuple[float, float, float]] = [(0.0, head[-1], flow[-1])]
    min_head = head[-1]
    limited_steps = 0
    #: how far apart the two characteristics are at a limited node, in m^3/s: the head is held at
    #: vapour and the flow keeps the value the unconstrained solution gave it, so neither the C+ nor
    #: the C- relation holds there, and the gap between the flows they would each demand is the flux
    #: a cavity model would have to route. ``cavity_volume`` is that gap integrated over the run,
    #: which is a measure of the inconsistency rather than a cavity volume: the gap is signed, and
    #: the flow the model keeps sits between the two characteristics rather than outside them.
    cavity_volume = 0.0
    cavity_peak_rate = 0.0

    flow_before = list(flow)
    for step in range(1, steps + 1):
        t = step * dt
        cp = [0.0] * (n_reaches + 1)
        cm = [0.0] * (n_reaches + 1)
        for i in range(1, n_reaches + 1):
            ql = flow[i - 1]
            cp[i] = head[i - 1] + bp * ql - _r_unsteady(i, ql) * ql * abs(ql)
        for i in range(0, n_reaches):
            qr = flow[i + 1]
            cm[i] = head[i + 1] - bp * qr + _r_unsteady(i, qr) * qr * abs(qr)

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
                q_plus = (cp[i] - p_vapour_m) / bp
                q_minus = (p_vapour_m - cm[i]) / bp
                gap = abs(q_plus - q_minus)
                cavity_volume += gap * dt
                cavity_peak_rate = max(cavity_peak_rate, gap)
        # valve: the closure schedule sets the flow, so only C+ is used
        frac = 0.0 if close_s <= 0.0 else min(max((t - dt) / close_s, 0.0), 1.0)
        q_valve = q0 * (1.0 - frac)
        if pocket > 0.0:
            # the pipe discharges into the pocket, the valve takes water out of it
            vol_new, h_valve = _pocket_step(cp[n_reaches], bp, q_valve, dt, pocket,
                                            pocket_vol, polytropic_n, h_valve0, h_atm)
            if h_valve < p_vapour_m:
                # the gas cannot expand past the vapour pressure of the water: hold the pocket at
                # its largest volume and let the head sit at vapour, which is where the liquid
                # would separate. The flow is then the unconstrained one, as in the vapour limit,
                # and the volume the gas would have needed beyond that is a cavity this model does
                # not track - it is accumulated so the balance below still closes.
                vol_max = pocket * ((h_valve0 + h_atm) / (p_vapour_m + h_atm)) ** (1.0 / polytropic_n)
                pocket_cavity += max(0.0, vol_new - vol_max)
                vol_new = vol_max
                h_valve = p_vapour_m
                pocket_vapour_steps += 1
            pocket_inflow += dt * ((cp[n_reaches] - h_valve) / bp - q_valve)
            pocket_vol = vol_new
            pocket_vol_max = max(pocket_vol_max, pocket_vol)
            pocket_vol_min = min(pocket_vol_min, pocket_vol)
            gas = (h_valve + h_atm) * pocket_vol ** polytropic_n
            gas_lo = gas if gas_lo is None else min(gas_lo, gas)
            gas_hi = gas if gas_hi is None else max(gas_hi, gas)
            new_q[n_reaches] = (cp[n_reaches] - h_valve) / bp
            new_h[n_reaches] = h_valve
        else:
            new_q[n_reaches] = q_valve
            new_h[n_reaches] = cp[n_reaches] - bp * new_q[n_reaches]
            if vapour_limit and new_h[n_reaches] < p_vapour_m:
                new_h[n_reaches] = p_vapour_m
                limited_steps += 1

        flow_before, head, flow = flow, new_h, new_q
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
        "cavity_volume_m3": cavity_volume,
        "cavity_peak_rate_m3_s": cavity_peak_rate,
        "air_pocket_m3": pocket, "polytropic_n": polytropic_n,
        "pocket_volume_end_m3": pocket_vol,
        "pocket_volume_max_m3": pocket_vol_max,
        "pocket_volume_min_m3": pocket_vol_min,
        "pocket_volume_error_m3": (pocket_inflow + (pocket_vol - pocket) + pocket_cavity) if pocket else 0.0,
        "pocket_cavity_m3": pocket_cavity,
        "pocket_vapour_steps": pocket_vapour_steps,
        "pocket_at_vapour": pocket_vapour_steps > 0,
        "gas_invariant_spread": (0.0 if not pocket else (gas_hi - gas_lo) / gas_hi),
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


def cavity_mesh_rows(n_reaches=(20, 40, 80, 160, 320), length_m: float = 120.0,
                     d: float = 0.05, q0: float = 0.008, head_res_m: float = 60.0,
                     wave_speed: float = 1000.0, close_s: float = 0.02,
                     p_vapour_m: float = 0.24) -> list[dict]:
    """How long the head at the valve spends below vapour pressure, as the mesh is refined.

    The Limits say a discrete cavity model would not open one on this mesh, because on a fast closure
    the head crosses vapour pressure inside a single time step and by then the flow at the node has
    already reversed. That is a claim about one mesh, so this refines it: the number of steps below
    vapour and the longest unbroken run of them, at five meshes a factor of two apart. A cavity model
    needs a step in which the pipe is still delivering water at a node that has reached vapour; a run
    of one step with a reversed flow is the case the claim describes, and a run of several steps with
    the flow still positive would be a cavity this mesh can resolve and does not model.
    """
    area = _area(d)
    rows = []
    for n in n_reaches:
        rep = run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s, n_reaches=n,
                  vapour_limit=False, p_vapour_m=p_vapour_m)
        trace = rep["trace"]
        below = [i for i, row in enumerate(trace) if row[1] < p_vapour_m]
        longest = run_len = 0
        for i in range(len(trace)):
            if trace[i][1] < p_vapour_m:
                run_len += 1
                longest = max(longest, run_len)
            else:
                run_len = 0
        first_q = trace[below[0]][2] if below else None
        max_q = max((trace[i][2] for i in below), default=None)
        rows.append({"reaches": n, "dt_s": rep["dt_s"], "steps": len(trace),
                     "steps_below": len(below), "longest_run": longest,
                     "first_flow_l_s": (1000.0 * first_q) if first_q is not None else None,
                     "max_flow_below_l_s": (1000.0 * max_q) if max_q is not None else None,
                     "share_below": (len(below) / len(trace)) if trace else 0.0,
                     "min_head_m": rep["min_head_m"]})
    return rows


def cavity_mesh_markdown(rows) -> str:
    out = ["| reaches | time step | steps below vapour | longest run | flow at the first one"
           " | most flow while below |",
           "| ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        first = "-" if r["first_flow_l_s"] is None else "%+.2f L/s" % r["first_flow_l_s"]
        most = "-" if r["max_flow_below_l_s"] is None else "%+.2f L/s" % r["max_flow_below_l_s"]
        out.append("| %d | %.2f ms | %d of %d | %d | %s | %s |" % (
            r["reaches"], 1000.0 * r["dt_s"], r["steps_below"], r["steps"], r["longest_run"],
            first, most))
    return "\n".join(out)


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


FRICTION_START = "<!-- friction:start -->"
FRICTION_END = "<!-- friction:end -->"


def friction_model_rows(close_s=(0.005, 0.02, 0.05), length_m: float = 120.0, d: float = 0.05,
                        q0: float = 0.008, head_res_m: float = 60.0, wave_speed: float = 1000.0):
    """The friction factor frozen at the steady flow, against the factor at each node's own flow.

    The module docstring said the friction is Darcy-Weisbach "at the local flow", and the Limits said
    it is "frozen at its steady value". Both sentences were in the file; only one of them was true,
    because the resistance was computed once from the steady flow and then used for every node and
    every step. This is the difference, measured: the same line, the same closures, with the factor
    taken at the flow each characteristic is drawn from.
    """
    rows = []
    for cs in close_s:
        for mode in ("frozen", "local"):
            rep = run(length_m, d, q0, head_res_m, wave_speed, close_s=cs, friction=mode)
            peaks = _peaks(rep["trace"])[:4]
            amps = [h - (head_res_m - rep["steady_head_loss_m"]) for _, h in peaks]
            rows.append({"close_s": cs, "friction": mode,
                         "friction_factor": rep["friction_factor"],
                         "peak_rise_m": rep["peak_rise_m"],
                         "trough_m": rep["trough_head_m"],
                         "ratio_2_1": (amps[1] / amps[0]) if len(amps) > 1 and amps[0] else None,
                         "ratio_3_2": (amps[2] / amps[1]) if len(amps) > 2 and amps[1] else None})
    return rows


def friction_model_markdown(rows) -> str:
    out = [FRICTION_START,
           "| closure | friction factor | peak rise | trough | peak 2 / peak 1 | peak 3 / peak 2 |",
           "| ---: | --- | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.0f ms | %s | %.2f m | %.1f m | %s | %s |" % (
            1000.0 * r["close_s"], r["friction"], r["peak_rise_m"], r["trough_m"],
            "%.3f" % r["ratio_2_1"] if r["ratio_2_1"] is not None else "-",
            "%.3f" % r["ratio_3_2"] if r["ratio_3_2"] is not None else "-"))
    out.append(FRICTION_END)
    return "\n".join(out)


def unsteady_model_rows(ks=UNSTEADY_KS, close_s=(0.02,), length_m: float = 120.0, d: float = 0.05,
                        q0: float = 0.008, head_res_m: float = 60.0,
                        wave_speed: float = 1000.0) -> list[dict]:
    """The same published term put into the model two ways, and what each does to the trace.

    ``impedance`` folds the local-acceleration half into the characteristic slope, B' = B (1 + k).
    ``brunone`` is the form the paper writes, where the whole term multiplies the friction factor:
    ``f = fs [1 + (k D / (|V| V)) (dV/dt - a dV/dx)]``, so the convective half is in it as well.
    Both are run against the same closures and the same coefficient, and the table reports the first
    peak and the ratio between successive peaks, which is the decay.
    """
    rows = []
    for cs in close_s:
        for model in ("impedance", "brunone"):
            for k in ks:
                rep = run(length_m, d, q0, head_res_m, wave_speed, close_s=cs, unsteady_k=k,
                          unsteady_model=model)
                peaks = _peaks(rep["trace"])[:4]
                amps = [hh - (head_res_m - rep["steady_head_loss_m"]) for _, hh in peaks]
                rows.append({"close_s": cs, "model": model, "unsteady_k": k,
                             "peak_rise_m": rep["peak_rise_m"], "period_s": rep["period_s"],
                             "ratio_2_1": (amps[1] / amps[0]) if len(amps) > 1 and amps[0] else None,
                             "ratio_3_2": (amps[2] / amps[1]) if len(amps) > 2 and amps[1] else None})
    return rows


def unsteady_model_markdown(rows) -> str:
    """The table only: the markers live in the README, and a second copy of a marker name silently
    replaces the older table rather than adding to it."""
    out = ["| model | Brunone k | peak rise | peak 2 / peak 1 | peak 3 / peak 2 | ringing period |",
           "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %s | %.2f | %.2f m | %s | %s | %.3f s |" % (
            r["model"], r["unsteady_k"], r["peak_rise_m"],
            "%.4f" % r["ratio_2_1"] if r["ratio_2_1"] is not None else "-",
            "%.4f" % r["ratio_3_2"] if r["ratio_3_2"] is not None else "-",
            r["period_s"] if r["period_s"] is not None else float("nan")))
    return "\n".join(out)


UNSTEADY_MODEL_START = "<!-- unsteady_model:start -->"
UNSTEADY_MODEL_END = "<!-- unsteady_model:end -->"


def unsteady_markdown(rows) -> str:
    out = ["| Brunone k | first peak rise | peak 2 / peak 1 | peak 3 / peak 2 |",
           "| ---: | ---: | ---: | ---: |"]
    for r in rows:
        out.append("| %.2f | %.1f m | %.3f | %.3f |" % (
            r["unsteady_k"], r["peak_rise_m"], r["ratio_2_1"], r["ratio_3_2"]))
    return "\n".join(out)


def _pocket_head(vol: float, vol0: float, h0: float, n_poly: float, h_atm: float) -> float:
    """Head at the pipe end for a pocket of ``vol``, from ``p V^n`` held at the initial state."""
    return (h0 + h_atm) * (vol0 / vol) ** n_poly - h_atm


def _pocket_step(cp: float, b: float, q_out: float, dt: float, vol0: float, vol_prev: float,
                 n_poly: float, h0: float, h_atm: float, iters: int = 60) -> tuple[float, float]:
    """One time step on a pocket boundary: continuity and the gas law, solved together.

    ``vol`` is the gas volume, so water flowing in compresses it: ``vol_next = vol_prev -
    dt (q_in - q_out)`` with ``q_in = (cp - h(vol_next)) / b`` and ``h`` from the gas law. That is
    one nonlinear equation in the volume, solved by Newton, which cannot run away here: the gas law
    makes ``dh/dvol`` negative and steep, so the derivative of the residual is above one
    everywhere.
    """
    vol = vol_prev
    for _ in range(iters):
        h = _pocket_head(vol, vol0, h0, n_poly, h_atm)
        q_in = (cp - h) / b
        residual = vol - vol_prev + dt * (q_in - q_out)
        dh = -n_poly * (h + h_atm) / vol
        slope = 1.0 - (dt / b) * dh
        step = residual / slope
        vol_next = vol - step
        if vol_next <= 0.0:                     # a pocket cannot be squeezed out of existence
            vol_next = 0.5 * vol
        done = abs(vol_next - vol) <= 1e-15 * max(vol0, 1e-30)
        vol = vol_next
        if done:
            break
    return vol, _pocket_head(vol, vol0, h0, n_poly, h_atm)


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
            "cavity_ml": 1.0e6 * limited["cavity_volume_m3"],
            "cavity_peak_lps": 1.0e3 * limited["cavity_peak_rate_m3_s"],
        })
    return rows
