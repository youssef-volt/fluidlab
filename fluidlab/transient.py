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


def _pipe_area(d: float) -> float:
    return 0.25 * math.pi * d * d


def fill_inertial(pump: Pump, tank_d: float, level0: float, level_target: float,
                  pipe_length: float, pipe_d: float, roughness: float = 4.5e-5,
                  k_minor: float = 0.0, dt: float = 0.05, t_max: float = 100000.0,
                  fluid: Fluid = WATER_20C) -> dict:
    """Filling with the water column's own inertia, which the quasi-steady model drops.

    The quasi-steady model solves the operating point at each level, which assumes the column
    accelerates instantly. This integrates the momentum equation for the column alongside the level:

        dh/dt = q / A_tank
        dq/dt = (g A_pipe / L) (H_pump(q) - h - h_loss(q))

    so the flow has its own time constant, L A_pipe / (g A_tank), and the question the section asks
    is whether that constant is small against the fill time. RK4 on the pair, with the same
    interpolation at the target level the quasi-steady fill uses.
    """
    a_tank = tank_area(tank_d)
    a_pipe = _pipe_area(pipe_d)

    def deriv(h: float, q: float):
        drive = pump.head(q) - h if pump is not None else h
        loss = head_loss(q, pipe_d, pipe_length, fluid, roughness, k_minor)["h_total"]
        return q / a_tank, (G * a_pipe / pipe_length) * (drive - loss)

    t, h, q = 0.0, level0, 0.0
    trace = [(t, h, q)]
    while t < t_max and h < level_target:
        k1 = deriv(h, q)
        k2 = deriv(h + 0.5 * dt * k1[0], q + 0.5 * dt * k1[1])
        k3 = deriv(h + 0.5 * dt * k2[0], q + 0.5 * dt * k2[1])
        k4 = deriv(h + dt * k3[0], q + dt * k3[1])
        h_prev = h
        h = h + dt * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        q = max(0.0, q + dt * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0)
        t += dt
        if h >= level_target:
            frac = (level_target - h_prev) / (h - h_prev) if h != h_prev else 1.0
            t = t - dt + frac * dt
            h = level_target
        trace.append((t, h, q))
    return {"t_fill": t if h >= level_target else float("nan"),
            "reached": h >= level_target, "trace": trace,
            "tau_s": pipe_length * a_pipe / (G * a_tank)}


def drain_inertial(tank_d: float, level0: float, pipe_d: float, pipe_length: float,
                   roughness: float = 4.5e-5, k_minor: float = 0.0, dt: float = 0.05,
                   t_max: float = 100000.0, fluid: Fluid = WATER_20C,
                   level_target: float = 0.05) -> dict:
    """Draining to ``level_target`` with the column's inertia: the level drives the flow.

    The target is not zero on purpose. As the level falls the flow goes laminar, where friction is
    linear in the flow, so the level decays exponentially and neither model reaches zero in finite
    time - the "empty" time is the tail of an exponential and belongs to the integrator, not to the
    tank. Time to a stated level is a number; time to empty is not.
    """
    a_tank = tank_area(tank_d)
    a_pipe = _pipe_area(pipe_d)

    def deriv(h: float, q: float):
        loss = head_loss(q, pipe_d, pipe_length, fluid, roughness, k_minor)["h_total"]
        return -q / a_tank, (G * a_pipe / pipe_length) * (h - loss)

    t, h, q = 0.0, level0, 0.0
    trace = [(t, h, q)]
    while t < t_max and h > level_target:
        k1 = deriv(h, q)
        k2 = deriv(h + 0.5 * dt * k1[0], q + 0.5 * dt * k1[1])
        k3 = deriv(h + 0.5 * dt * k2[0], q + 0.5 * dt * k2[1])
        k4 = deriv(h + dt * k3[0], q + dt * k3[1])
        h = h + dt * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        q = max(0.0, q + dt * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0)
        t += dt
        trace.append((t, max(0.0, h), q))
    return {"t_to_level": t, "trace": trace,
            "tau_s": pipe_length * a_pipe / (G * a_tank)}


def drain_quasi_steady(tank_d: float, level0: float, pipe_d: float, pipe_length: float,
                       roughness: float = 4.5e-5, k_minor: float = 0.0, dt: float = 1.0,
                       t_max: float = 100000.0, fluid: Fluid = WATER_20C,
                       level_target: float = 0.05) -> dict:
    """Draining with the flow solved at each level, which is the quasi-steady model's own claim."""
    a_tank = tank_area(tank_d)

    def flow(h: float) -> float:
        if h <= 0.0:
            return 0.0
        lo, hi = 1e-9, 1.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if head_loss(mid, pipe_d, pipe_length, fluid, roughness, k_minor)["h_total"] < h:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    t, h = 0.0, level0
    while t < t_max and h > level_target:
        h -= dt * flow(h) / a_tank
        t += dt
    return {"t_to_level": t, "trace": [(t, max(0.0, h), flow(max(0.0, h)))]}
