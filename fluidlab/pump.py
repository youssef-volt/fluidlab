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


def _pchip_slopes(xs, ys):
    """Monotone cubic (Fritsch-Carlson) slopes for a table: no overshoot between measured points.

    A manufacturer's curve is a handful of measured points, and interpolating them with a spline that
    overshoots would invent a head the pump does not make. These slopes keep the interpolant monotone
    wherever the table is, which is the least a curve fit to a datasheet should promise.
    """
    n = len(xs)
    h = [xs[i + 1] - xs[i] for i in range(n - 1)]
    delta = [(ys[i + 1] - ys[i]) / h[i] for i in range(n - 1)]
    m = [0.0] * n
    m[0], m[-1] = delta[0], delta[-1]
    for i in range(1, n - 1):
        if delta[i - 1] * delta[i] <= 0.0:
            m[i] = 0.0
        else:
            w1, w2 = 2.0 * h[i] + h[i - 1], h[i] + 2.0 * h[i - 1]
            m[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i])
    return m


@dataclass(frozen=True)
class TablePump:
    """A pump whose curve is a table, the way a datasheet gives it.

    ``Pump`` is a parabola through three points, and the Limits have always said so. A real curve is a
    handful of measured points with a shape the parabola only approximates: flatter near shut-off,
    steeper at run-out. This interpolates the table instead, monotonically, so it can be fed to
    ``operating_point`` wherever a ``Pump`` can.
    """

    name: str
    flows: tuple[float, ...]
    heads: tuple[float, ...]
    q_bep: float
    eta_bep: float

    def __post_init__(self):
        if len(self.flows) < 2 or len(self.flows) != len(self.heads):
            raise ValueError("a table needs at least two points, flows and heads of equal length")
        if any(b <= a for a, b in zip(self.flows, self.flows[1:])):
            raise ValueError("table flows must increase")

    @property
    def h0(self) -> float:
        return self.heads[0]

    def head(self, q: float) -> float:
        xs, ys = self.flows, self.heads
        q = min(max(q, xs[0]), xs[-1])
        m = _pchip_slopes(xs, ys)
        for i in range(len(xs) - 1):
            if q <= xs[i + 1]:
                h = xs[i + 1] - xs[i]
                t = (q - xs[i]) / h
                t2, t3 = t * t, t * t * t
                return ((2 * t3 - 3 * t2 + 1) * ys[i] + (t3 - 2 * t2 + t) * h * m[i]
                        + (-2 * t3 + 3 * t2) * ys[i + 1] + (t3 - t2) * h * m[i + 1])
        return ys[-1]

    def slope(self, q: float) -> float:
        d = 1e-6
        return (self.head(q + d) - self.head(q - d)) / (2.0 * d)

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

    def at_speed(self, ratio: float) -> "TablePump":
        return TablePump(name=f"{self.name} at {ratio:.2f} n",
                         flows=tuple(f * ratio for f in self.flows),
                         heads=tuple(h * ratio * ratio for h in self.heads),
                         q_bep=self.q_bep * ratio, eta_bep=self.eta_bep)


def table_from_pump(pump: Pump, fractions=(0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5)) -> TablePump:
    """Sample a pump curve into a table, the way a datasheet would present it."""
    flows = tuple(f * pump.q_bep for f in fractions)
    return TablePump(name=pump.name + " (table)", flows=flows,
                     heads=tuple(pump.head(q) for q in flows),
                     q_bep=pump.q_bep, eta_bep=pump.eta_bep)


def parabola_through(pump: Pump, fractions=(0.0, 1.0, 1.5), name="fitted parabola") -> Pump:
    """The parabola that passes through three points of a curve: the fit this package ships."""
    xs = [f * pump.q_bep for f in fractions]
    ys = [pump.head(q) for q in xs]
    # H = h0 - a q^2 through the last two points, h0 pinned at the first
    h0 = ys[0]
    a = (h0 - ys[-1]) / (xs[-1] ** 2)
    return Pump(name=name, h0=h0, a=a, q_bep=pump.q_bep, eta_bep=pump.eta_bep)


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
