"""Tank filling and draining, quasi-steady.

The pipe and the pump are solved for flow at each instant from the current
water level, and the level is integrated with that flow. The model is
quasi-steady: it assumes the pipe's flow adjusts to the level faster than the
level changes, which is true for the tanks and pipes used here and is listed as
a limit for anything faster.
"""

from __future__ import annotations

import math

from .fluids import G, WATER_20C, Fluid, head_loss
from .pump import PipeSystem, Pump, operating_point


def tank_area(d: float) -> float:
    return 0.25 * math.pi * d * d


def fill(pump: Pump, tank_d: float, level0: float, level_target: float,
         pipe_length: float, pipe_d: float, roughness: float = 4.5e-5,
         k_minor: float = 0.0, dt: float = 5.0, t_max: float = 100000.0,
         fluid: Fluid = WATER_20C, method: str = "rk4") -> dict:
    """Integrate the level until it reaches level_target or t_max."""
    a_tank = tank_area(tank_d)

    def rate(h: float) -> float:
        if pump.h0 <= h:
            return 0.0
        system = PipeSystem(h_static=h, length=pipe_length, d=pipe_d,
                            roughness=roughness, k_minor=k_minor, fluid=fluid)
        return operating_point(pump, system)["q"] / a_tank

    def step_rk4(h: float, step: float) -> float:
        k1 = rate(h)
        k2 = rate(h + 0.5 * step * k1)
        k3 = rate(h + 0.5 * step * k2)
        k4 = rate(h + step * k3)
        return h + step * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0

    def step_euler(h: float, step: float) -> float:
        return h + step * rate(h)

    stepper = step_rk4 if method == "rk4" else step_euler
    t, h = 0.0, level0
    trace = [(t, h, rate(h) * a_tank)]
    while t < t_max and h < level_target:
        previous = h
        h = stepper(h, dt)
        t += dt
        if h >= level_target:
            # linear interpolation inside the last step
            frac = (level_target - previous) / (h - previous) if h != previous else 1.0
            t = t - dt + frac * dt
            h = level_target
        trace.append((t, h, rate(h) * a_tank))
    return {"t_fill": t if h >= level_target else float("nan"),
            "reached": h >= level_target,
            "trace": trace,
            "method": method,
            "dt": dt}


def drain_laminar(tank_d: float, level0: float, pipe_d: float, pipe_length: float,
                  dt: float = 1.0, t_end: float = 900.0,
                  fluid: Fluid = WATER_20C) -> dict:
    """Drain through a long small pipe, so the loss is Hagen-Poiseuille."""
    a_tank = tank_area(tank_d)

    def flow(h: float) -> float:
        if h <= 0.0:
            return 0.0
        lo, hi = 1e-12, 1e-3
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            loss = head_loss(mid, pipe_d, pipe_length, fluid)["h_total"]
            if loss > h:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    tau = a_tank * 128.0 * fluid.mu * pipe_length / (fluid.rho * G * math.pi * pipe_d ** 4)
    def step(h: float, step_dt: float) -> float:
        k1 = flow(h) / a_tank
        k2 = flow(max(0.0, h - 0.5 * step_dt * k1)) / a_tank
        k3 = flow(max(0.0, h - 0.5 * step_dt * k2)) / a_tank
        k4 = flow(max(0.0, h - step_dt * k3)) / a_tank
        return max(0.0, h - step_dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0)

    t, h = 0.0, level0
    trace = [(t, h, flow(h))]
    while t < t_end:
        h = step(h, dt)
        t += dt
        trace.append((t, h, flow(h)))
    return {"trace": trace, "tau": tau, "t_end": t_end, "dt": dt}
