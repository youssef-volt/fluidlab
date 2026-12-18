"""Water hammer: the pressure rise a sudden stop puts on a pipe.

The Limits say transients are quasi-steady - no water hammer, no inertia in the column, no surge -
and that is the largest thing missing from a filling or draining calculation. It is also closed form,
so it can be priced rather than waved at.

A valve that closes faster than the pressure wave takes to travel to the reservoir and back stops the
column before any of it can be relieved, and the rise is Joukowsky's:

    dH = a * dv / g

with ``a`` the wave speed in the pipe, not the speed of sound in open water. The pipe wall stretches
under the pulse and slows the wave: Korteweg's form,

    a = sqrt( (K/rho) / (1 + (K D) / (E e)) )

with ``K`` the bulk modulus of the water, ``E`` the pipe's, ``D`` its bore and ``e`` its wall. The
closure is "fast" when it takes less than ``2L/a``, the round trip to the reservoir.
"""
import math

from . import fluids

#: bulk modulus of water at 20 C, Pa
K_WATER_PA = 2.15e9

#: pipe materials: Young's modulus, Pa. Assumed values, stated in the README.
MATERIALS = {"steel": 200.0e9, "copper": 117.0e9, "pvc": 2.8e9, "hdpe": 0.9e9}


def wave_speed(d, wall_m, e_pa, k_pa=K_WATER_PA, rho=fluids.WATER_20C.rho):
    """Korteweg wave speed in a pipe, m/s."""
    if d <= 0 or wall_m <= 0 or e_pa <= 0:
        raise ValueError("bore, wall and modulus must be positive")
    return math.sqrt((k_pa / rho) / (1.0 + (k_pa * d) / (e_pa * wall_m)))


def joukowsky_head_m(a, dv):
    """The head rise of an instantaneous stop, m: a dv / g."""
    return a * abs(dv) / fluids.G


def critical_time_s(length_m, a):
    """The round trip to the reservoir, 2L/a: a closure faster than this is instantaneous."""
    return 2.0 * length_m / a


def closure_case(q, d, length_m, wall_m, e_pa, close_s, fluid=fluids.WATER_20C):
    """What a closure over ``close_s`` costs, against the instantaneous bound."""
    v = abs(fluids.velocity(q, d))
    a = wave_speed(d, wall_m, e_pa, rho=fluid.rho)
    critical = critical_time_s(length_m, a)
    full = joukowsky_head_m(a, v)
    # a slow closure lets the reservoir relieve the wave: the rise falls as the closure time grows,
    # and the usual engineering estimate is the full rise scaled by critical / close
    ratio = 1.0 if close_s <= critical else critical / close_s
    rise = full * ratio
    return {"velocity_m_s": v, "wave_speed_m_s": a, "critical_time_s": critical,
            "close_s": close_s, "head_rise_m": rise, "head_rise_instant_m": full,
            "pressure_rise_bar": rise * fluid.rho * fluids.G / 1e5,
            "fast_closure": close_s <= critical}


def table(flows_lps, d, length_m, wall_m, material="steel", close_s=0.05,
          fluid=fluids.WATER_20C):
    """One row per flow: the wave speed, the round trip, and what the closure costs."""
    rows = []
    e_pa = MATERIALS[material]
    for q_lps in flows_lps:
        out = closure_case(q_lps * 1e-3, d, length_m, wall_m, e_pa, close_s, fluid)
        rows.append({"q_lps": q_lps, **out})
    return rows
