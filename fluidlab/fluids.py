"""Friction and minor losses in a water-carrying pipe.

Darcy-Weisbach is the loss model throughout:

    h = (f L/D + K) V^2 / (2 g)

The friction factor f is 64/Re in the laminar range and the Colebrook-White
solution in the turbulent range. Colebrook is implicit, so it is solved for
x = 1/sqrt(f) by Newton from a Swamee-Jain start; `colebrook_residual` is the
check the tests use to prove the root is real and not just plausible.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

G = 9.80665


@dataclass(frozen=True)
class Fluid:
    name: str
    rho: float          # density, kg/m^3
    mu: float           # dynamic viscosity, Pa s

    @property
    def nu(self) -> float:
        return self.mu / self.rho


WATER_20C = Fluid("water at 20 C", 998.2, 1.002e-3)
LAMINAR_LIMIT = 2300.0
#: where a blend between the laminar and turbulent laws ends, Reynolds. Above it, Colebrook is the
#: law this package uses and the transition has no say; the band 2300 to 4000 is the one a step
#: model pretends does not exist.
TURBULENT_LIMIT = 4000.0


def area(d: float) -> float:
    return 0.25 * math.pi * d * d


def velocity(q: float, d: float) -> float:
    return q / area(d)


def reynolds(q: float, d: float, fluid: Fluid) -> float:
    return 4.0 * fluid.rho * abs(q) / (math.pi * d * fluid.mu)


def swamee_jain(rel_roughness: float, re: float) -> float:
    """Explicit approximation to Colebrook, accurate to about 1% here."""
    return 0.25 / math.log10(rel_roughness / 3.7 + 5.74 / re ** 0.9) ** 2


def colebrook(rel_roughness: float, re: float, tol: float = 1e-13,
              max_iter: int = 80) -> float:
    """Solve 1/sqrt(f) = -2 log10(e/3.7D + 2.51/(Re sqrt(f))) for f."""
    a = rel_roughness / 3.7
    x = 1.0 / math.sqrt(swamee_jain(rel_roughness, re))
    for _ in range(max_iter):
        b = a + 2.51 * x / re
        g = x + 2.0 * math.log10(b)
        dg = 1.0 + (2.0 / math.log(10.0)) * (2.51 / re) / b
        step = g / dg
        x -= step
        if abs(step) < tol:
            return 1.0 / (x * x)
    raise RuntimeError("Colebrook did not converge")


def colebrook_residual(rel_roughness: float, re: float, f: float) -> float:
    return 1.0 / math.sqrt(f) + 2.0 * math.log10(
        rel_roughness / 3.7 + 2.51 / (re * math.sqrt(f))
    )


def friction_factor(q: float, d: float, fluid: Fluid, roughness: float,
                    transition: str = "step", laminar_limit: float | None = None) -> float:
    """Laminar below Re = 2300, Colebrook above it.

    ``transition="step"`` is the shipped model: the law changes at 2300 and nothing is interpolated,
    which is a discontinuity in f of the size this package's transition section measures.
    ``transition="smooth"`` blends the two laws across 2300 to 4000 in log Reynolds, which is not a
    transition model either - a real transition depends on disturbance, not on Reynolds alone - but
    it is continuous, and the section says what that is worth.

    ``laminar_limit`` moves the switch. It is the Reynolds number the law changes at, and the
    section on where the switch sits prices it: a real transition depends on how disturbed the flow
    is, which nothing here knows, so the position is a modelling choice and not a measurement.
    """
    limit = LAMINAR_LIMIT if laminar_limit is None else float(laminar_limit)
    re = reynolds(q, d, fluid)
    if re < 1e-9:
        return 0.0
    if re < limit:
        return 64.0 / re
    if transition == "smooth" and re < TURBULENT_LIMIT:
        lam = 64.0 / limit
        tur = colebrook(roughness / d, TURBULENT_LIMIT)
        x = (math.log(re) - math.log(limit)) / (math.log(TURBULENT_LIMIT)
                                                 - math.log(limit))
        return lam + x * (tur - lam)
    return colebrook(roughness / d, re)


def head_loss(q: float, d: float, length: float, fluid: Fluid = WATER_20C,
              roughness: float = 4.5e-5, k_minor: float = 0.0,
              transition: str = "step", laminar_limit: float | None = None) -> dict:
    """Head loss over `length` metres of pipe carrying q, plus fittings."""
    f = friction_factor(q, d, fluid, roughness, transition, laminar_limit)
    v = abs(velocity(q, d))
    dynamic = v * v / (2.0 * G)
    h_friction = f * (length / d) * dynamic
    h_minor = k_minor * dynamic
    return {
        "q": q,
        "velocity": v,
        "reynolds": reynolds(q, d, fluid),
        "friction_factor": f,
        "h_friction": h_friction,
        "h_minor": h_minor,
        "h_total": h_friction + h_minor,
        "gradient": (h_friction + h_minor) / length if length else 0.0,
    }


def diameter_for_velocity(q: float, v_target: float) -> float:
    """Inside diameter that gives v_target at flow q."""
    return math.sqrt(4.0 * q / (math.pi * v_target))


def diameter_for_gradient(q: float, gradient: float, fluid: Fluid = WATER_20C,
                          roughness: float = 4.5e-5, k_minor: float = 0.0,
                          lo: float = 1e-3, hi: float = 2.0,
                          tol: float = 1e-11) -> float:
    """Inside diameter whose head gradient at flow q equals `gradient`.

    Bisection in log(d): the gradient falls monotonically with diameter, so the
    bracket is safe as long as the two ends straddle the target.
    """
    def g(d):
        return head_loss(q, d, 1.0, fluid, roughness, k_minor)["gradient"] - gradient

    if g(lo) < 0.0 or g(hi) > 0.0:
        raise ValueError("gradient not bracketed between lo and hi")
    a, b = math.log(lo), math.log(hi)
    for _ in range(200):
        m = 0.5 * (a + b)
        if g(math.exp(m)) > 0.0:
            a = m
        else:
            b = m
        if b - a < tol:
            break
    return math.exp(0.5 * (a + b))


def fixed_head_flow(head_m: float, d: float, length_m: float, fluid: Fluid = WATER_20C,
                    roughness: float = 4.5e-5, k_minor: float = 0.0,
                    transition: str = "step", laminar_limit: float | None = None,
                    iterations: int = 200) -> dict:
    """The flow a line passes for a fixed head, solving ``H = (f L/d + K) v^2 / 2g``.

    A reservoir feeding a pipe that discharges to atmosphere: the head is what is left after the
    static lift, and the flow is what the friction law says carries it. The solve is a bisection on
    the head, which needs no derivative and cannot wander across the step in ``f`` - that step is
    the point of the section that uses this, and a Newton step taken across it converges to
    whichever side it happens to land on.
    """
    lo, hi = 1e-9, 10.0
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        h = head_loss(mid, d, length_m, fluid, roughness, k_minor, transition, laminar_limit)
        if h["h_total"] < head_m:
            lo = mid
        else:
            hi = mid
    q = 0.5 * (lo + hi)
    out = head_loss(q, d, length_m, fluid, roughness, k_minor, transition, laminar_limit)
    out["head_m"] = head_m
    out["laminar_limit"] = LAMINAR_LIMIT if laminar_limit is None else float(laminar_limit)
    out["regime"] = ("laminar" if out["reynolds"] < out["laminar_limit"] else "turbulent")
    return out
