"""Entrapped air at the valve: the gas volume the wave has to compress instead of a dead end.

The wave section prices a closure against a rigid valve, and the Limits have said since then that
nothing here has an air pocket. Real lines have them: a high point, a valve that traps a bubble,
a line that was never bled. A pocket is a spring at the end of the column, and whether it helps or
hurts is not obvious - it depends on how stiff it is compared with the water that is trying to
compress it.

The boundary is the classical one. The pipe discharges into a gas volume ``V`` at absolute pressure
``p``; the valve takes water out of the pocket; the gas follows ``p V^n = const`` between the
initial state and now. Continuity and the gas law are one nonlinear equation in ``V`` per time
step, which :func:`fluidlab.hammer._pocket_step` solves. Two limits bound it: a pocket small enough
to be crushed is a rigid valve again, and a pocket large enough not to feel the transient is a
constant-pressure boundary that reflects the wave with its sign inverted.

The closed-form check is the air-chamber energy balance. When the pocket's own period is long
compared with the round trip ``2L/a`` the column moves as one mass, and the kinetic energy it
brings, ``rho L A v^2 / 2``, is spent compressing the gas against the reservoir head:

    rho L A v^2 / 2 = p0 V0 [ln r - (1 - 1/r)]        (isothermal, r = V0 / V)

:func:`energy_peak_m` solves that for the compression ratio and returns the peak head it implies.
On a short line the characteristic solution matches it to a few per cent, which is what says the
boundary is the classical one and not something that merely looks plausible.
"""
from __future__ import annotations

import math

from . import fluids, hammer

#: the pocket volumes the table walks, litres; 0 is the rigid valve the wave section already has
AIR_POCKETS_L = (0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 20.0)
#: isothermal and adiabatic: a small pocket in metal exchanges heat with the wall, a large one does
#: not, and nothing here knows which, so both are reported
POLYTROPIC = (1.0, 1.4)


def h_atm_m(fluid: fluids.Fluid = fluids.WATER_20C) -> float:
    """One standard atmosphere in metres of the fluid."""
    return 101325.0 / (fluid.rho * fluids.G)


def pocket_period_s(length_m: float, volume_m3: float, head_m: float,
                    polytropic_n: float = 1.0, fluid: fluids.Fluid = fluids.WATER_20C) -> float:
    """The period of the column bouncing on the pocket, ``2 pi sqrt(L V / (n g H))``, s.

    It is the oscillator the pocket makes with the pipe's own inertia: the gas is the spring, the
    column of length ``L`` is the mass. A run has to be long enough to see a period of it, and the
    peak for a pocket this size arrives about a quarter of one in.
    """
    if volume_m3 <= 0.0:
        raise ValueError("a period needs a pocket")
    return 2.0 * math.pi * math.sqrt(length_m * volume_m3 / (polytropic_n * fluids.G * (head_m + h_atm_m(fluid))))


def energy_peak_m(length_m: float, d: float, q0: float, volume_m3: float, head_m: float,
                  polytropic_n: float = 1.0,
                  fluid: fluids.Fluid = fluids.WATER_20C) -> float:
    """The peak rise a rigid column gives, from the air-chamber energy balance, m.

    ``head_m`` is the steady head at the valve and ``q0`` the flow before the closure. The equation
    is solved for the compression ratio ``r = V0 / V`` by bisection, which needs no derivative and
    cannot land on a second root: the left side rises monotonically in ``r``.
    """
    area = 0.25 * math.pi * d * d
    v0 = q0 / area
    energy = 0.5 * fluid.rho * length_m * area * v0 * v0
    p0 = fluid.rho * fluids.G * (head_m + h_atm_m(fluid))
    if energy <= 0.0:
        return 0.0

    def work(r: float) -> float:
        if polytropic_n == 1.0:
            gas = p0 * volume_m3 * math.log(r)
        else:
            gas = p0 * volume_m3 / (polytropic_n - 1.0) * (r ** (polytropic_n - 1.0) - 1.0)
        return gas - p0 * volume_m3 * (1.0 - 1.0 / r)

    lo, hi = 1.0 + 1e-15, 4.0
    while work(hi) < energy:
        hi *= 2.0
        if hi > 1e6:
            raise ValueError("the energy balance does not close; check the inputs")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if work(mid) < energy:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    return p0 * r / (fluid.rho * fluids.G) - h_atm_m(fluid) - head_m


def run(length_m: float, d: float, q0: float, head_res_m: float, wave_speed: float,
        volume_l: float, polytropic_n: float = 1.0, close_s: float = 0.02,
        n_reaches: int = 320, roughness: float = 4.5e-5,
        fluid: fluids.Fluid = fluids.WATER_20C, t_end_s: float | None = None) -> dict:
    """One closure with a pocket of ``volume_l`` litres at the valve.

    ``t_end_s`` defaults to the longer of six round trips and four pocket periods, because the
    peak of a soft pocket arrives long after the wave has stopped ringing - a run timed on
    ``2L/a`` alone reports the first swing and calls it the peak.
    """
    volume = volume_l / 1000.0
    if t_end_s is None:
        steady_head = head_res_m - 0.0
        period = pocket_period_s(length_m, volume, steady_head, polytropic_n, fluid) if volume > 0 else 0.0
        t_end_s = max(6.0 * 2.0 * length_m / wave_speed, 4.0 * period, 2.0 * close_s)
    return hammer.run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s,
                      n_reaches=n_reaches, t_end_s=t_end_s, roughness=roughness, fluid=fluid,
                      air_pocket_m3=volume, polytropic_n=polytropic_n)


def case(length_m: float, d: float, q0: float, head_res_m: float, wave_speed: float,
         close_s: float = 0.02, n_reaches: int = 320, volumes_l=AIR_POCKETS_L,
         polytropic=POLYTROPIC, roughness: float = 4.5e-5,
         fluid: fluids.Fluid = fluids.WATER_20C) -> dict:
    """What each pocket does to the same closure, against the rigid valve it replaces."""
    rigid = hammer.run(length_m, d, q0, head_res_m, wave_speed, close_s=close_s,
                       n_reaches=n_reaches, roughness=roughness, fluid=fluid)
    head_steady = rigid["trace"][0][1]
    rows = []
    for volume_l in volumes_l:
        if volume_l <= 0.0:
            rows.append({"volume_l": 0.0, "runs": {}, "rigid": True,
                         "period_s": None, "steps_per_period": None})
            continue
        runs = {}
        for n in polytropic:
            rep = run(length_m, d, q0, head_res_m, wave_speed, volume_l, n, close_s=close_s,
                      n_reaches=n_reaches, roughness=roughness, fluid=fluid)
            period = pocket_period_s(length_m, volume_l / 1000.0, head_steady, n, fluid)
            runs[n] = {
                "peak_rise_m": rep["peak_rise_m"],
                "fraction_of_rigid": rep["peak_rise_m"] / rigid["peak_rise_m"],
                "trough_head_m": rep["trough_head_m"],
                "trough_drop_m": head_steady - rep["trough_head_m"],
                "at_vapour": rep["pocket_at_vapour"],
                "volume_min_l": rep["pocket_volume_min_m3"] * 1000.0,
                "gas_spread": rep["gas_invariant_spread"],
                "volume_error_m3": rep["pocket_volume_error_m3"],
                "period_s": period,
                "steps_per_period": period / rep["dt_s"],
            }
        rows.append({"volume_l": volume_l, "runs": runs, "rigid": False,
                     "period_s": runs[polytropic[0]]["period_s"],
                     "steps_per_period": runs[polytropic[0]]["steps_per_period"]})
    return {"d": d, "length_m": length_m, "q0": q0, "head_res_m": head_res_m,
            "wave_speed_m_s": wave_speed, "close_s": close_s, "n_reaches": n_reaches,
            "dt_s": rigid["dt_s"], "dx_m": rigid["dx_m"],
            "rigid_peak_rise_m": rigid["peak_rise_m"],
            "rigid_trough_head_m": rigid["trough_head_m"],
            "rigid_joukowsky_rise_m": rigid["joukowsky_rise_m"],
            "head_steady_m": head_steady, "p_vapour_m": rigid["p_vapour_m"],
            "polytropic": tuple(polytropic), "rows": rows,
            "rigid_trace": rigid["trace"],
            "energy_rows": energy_check(fluid=fluid)}


def energy_check(lengths_m=(10.0, 20.0, 40.0), volumes_l=(5.0, 20.0, 50.0),
                 d: float = 0.1, q0: float = 0.005, head_res_m: float = 30.0,
                 wave_speed: float | None = None, close_s: float = 0.001,
                 polytropic_n: float = 1.0, roughness: float = 4.5e-5,
                 fluid: fluids.Fluid = fluids.WATER_20C) -> list[dict]:
    """The closed-form check: on a line short enough for the column to move as one mass, does the
    characteristic solution give the peak the air-chamber energy balance gives?

    ``2L/a`` has to be a small fraction of the pocket's own period for that to hold, so the line is
    short and the pocket is not: the ratio is reported with each row rather than assumed.
    """
    from . import surge
    a = wave_speed if wave_speed is not None else surge.wave_speed(d, 0.004, surge.MATERIALS["steel"])
    rows = []
    for length_m in lengths_m:
        for volume_l in volumes_l:
            period = pocket_period_s(length_m, volume_l / 1000.0, head_res_m, polytropic_n, fluid)
            rep = run(length_m, d, q0, head_res_m, a, volume_l, polytropic_n, close_s=close_s,
                      n_reaches=max(8, int(round(length_m / 1.0))), roughness=roughness,
                      fluid=fluid, t_end_s=4.0 * period)
            head = rep["trace"][0][1]
            energy = energy_peak_m(length_m, d, q0, volume_l / 1000.0, head, polytropic_n, fluid)
            rows.append({"length_m": length_m, "volume_l": volume_l,
                         "round_trip_s": 2.0 * length_m / a, "period_s": period,
                         "round_trip_over_period": 2.0 * length_m / a / period,
                         "model_peak_m": rep["peak_rise_m"], "energy_peak_m": energy,
                         "error_pct": 100.0 * (rep["peak_rise_m"] / energy - 1.0)})
    return rows


def markdown_energy(rows) -> str:
    lines = ["| Line (m) | Pocket (L) | Peak, characteristics (m) | Peak, energy balance (m) | Difference |",
             "| ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        lines.append("| %g | %g | %.3f | %.3f | %+.1f%% |" % (
            r["length_m"], r["volume_l"], r["model_peak_m"], r["energy_peak_m"], r["error_pct"]))
    return "\n".join(lines)


def markdown(rep: dict, polytropic=(1.0, 1.4)) -> str:
    """The table: what each pocket does, isothermal beside adiabatic."""
    head = ["| Pocket (L) | Peak rise (m) | Of the rigid peak | Trough (m) | At vapour |",
            "| ---: | ---: | ---: | ---: | :---: |"]
    for r in rep["rows"]:
        if r["rigid"]:
            head.append("| 0 | %.1f | 100%% | %.1f | yes |" % (
                rep["rigid_peak_rise_m"], rep["rigid_trough_head_m"]))
            continue
        run = r["runs"][polytropic[0]]
        head.append("| %g | %.1f | %.0f%% | %.2f | %s |" % (
            r["volume_l"], run["peak_rise_m"], 100.0 * run["fraction_of_rigid"],
            run["trough_head_m"], "yes" if run["at_vapour"] else "no"))
    return "\n".join(head)


def markdown_exponent(rep: dict, polytropic=(1.0, 1.4)) -> str:
    """What the exponent is worth, on the pockets big enough to compress."""
    lines = ["| Pocket (L) | Peak rise, isothermal (m) | Peak rise, adiabatic (m) | Adiabatic - isothermal |",
             "| ---: | ---: | ---: | ---: |"]
    for r in rep["rows"]:
        if r["rigid"]:
            continue
        a = r["runs"][polytropic[0]]
        b = r["runs"][polytropic[1]]
        lines.append("| %g | %.1f | %.1f | %+.1f%% |" % (
            r["volume_l"], a["peak_rise_m"], b["peak_rise_m"],
            100.0 * (b["peak_rise_m"] / a["peak_rise_m"] - 1.0)))
    return "\n".join(lines)
