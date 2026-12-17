"""Pump curve, system curve, and the point where they meet.

A centrifugal pump is modelled as H = h0 - a Q^2, which is the shape the
manufacturer's curve has near the best efficiency point. The system curve is
not a parabola fitted through two points: it is the pipe itself, with the
friction factor recomputed by Colebrook at every flow, so the curve bends where
the real one does. The operating point is the root of pump head minus system
head, found by bisection on a bracket that is proved to straddle zero.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .fluids import G, WATER_20C, Fluid, head_loss


@dataclass(frozen=True)
class Pump:
    name: str
    h0: float           # shut-off head, m
    a: float            # m per (m^3/s)^2
    q_bep: float        # flow at best efficiency, m^3/s
    eta_bep: float      # efficiency there, 0-1

    def head(self, q: float) -> float:
        return self.h0 - self.a * q * q

    def slope(self, q: float) -> float:
        return -2.0 * self.a * q

    def efficiency(self, q: float) -> float:
        r = q / self.q_bep
        return self.eta_bep * max(0.0, r * (2.0 - r))

    def hydraulic_power(self, q: float, fluid: Fluid = WATER_20C) -> float:
        return fluid.rho * G * q * self.head(q)

    def shaft_power(self, q: float, fluid: Fluid = WATER_20C) -> float:
        eta = self.efficiency(q)
        if eta <= 0.0:
            return float("inf")
        return self.hydraulic_power(q, fluid) / eta

    def at_speed(self, ratio: float) -> "Pump":
        """Affinity laws: head scales with ratio^2, flow with ratio."""
        return Pump(
            name=f"{self.name} at {ratio:.2f} n",
            h0=self.h0 * ratio * ratio,
            a=self.a,
            q_bep=self.q_bep * ratio,
            eta_bep=self.eta_bep,
        )


@dataclass(frozen=True)
class PipeSystem:
    """Static lift plus the real pipe: friction recomputed at each flow."""
    h_static: float
    length: float
    d: float
    roughness: float = 4.5e-5
    k_minor: float = 0.0
    fluid: Fluid = WATER_20C

    def head(self, q: float) -> float:
        return self.h_static + head_loss(
            q, self.d, self.length, self.fluid, self.roughness, self.k_minor
        )["h_total"]

    def curve(self, q_max: float, n: int = 200):
        return [(q_max * i / n, self.head(q_max * i / n)) for i in range(n + 1)]


def operating_point(pump: Pump, system: PipeSystem, q_hi: float | None = None,
                    tol: float = 1e-12, max_iter: int = 300) -> dict:
    """Flow where pump head equals system head, by bisection."""
    def f(q):
        return pump.head(q) - system.head(q)

    if q_hi is None:
        q_hi = pump.q_bep * 1.5
        while f(q_hi) > 0.0:
            q_hi *= 1.5
            if q_hi > 100.0 * pump.q_bep:
                raise ValueError("pump curve never crosses the system curve")
    if f(0.0) <= 0.0:
        raise ValueError("system static head is above pump shut-off head")
    if f(q_hi) >= 0.0:
        raise ValueError("bracket does not straddle the root")
    lo, hi = 0.0, q_hi
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    q = 0.5 * (lo + hi)
    return {
        "q": q,
        "head": pump.head(q),
        "system_head": system.head(q),
        "residual": pump.head(q) - system.head(q),
        "efficiency": pump.efficiency(q),
        "shaft_power": pump.shaft_power(q),
        "hydraulic_power": pump.hydraulic_power(q),
        "velocity": q / (0.25 * math.pi * system.d ** 2),
        "bep_fraction": q / pump.q_bep,
    }
