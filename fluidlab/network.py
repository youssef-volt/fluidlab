"""Steady flow in a branching, looped pipe network.

The network is solved by Hardy Cross on the fundamental loops: the spanning
tree carries the demands, and every non-tree pipe closes one loop whose head
imbalance is driven to zero. A pump can sit on any pipe as a head gain.

The solver reports its own two residuals - continuity at every node and head
balance around every loop - because those are the two statements that make a
flow distribution a solution of the network, and nothing else does.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .fluids import WATER_20C, Fluid, head_loss
from .pump import Pump


@dataclass
class Pipe:
    name: str
    start: str
    end: str
    length: float
    d: float
    roughness: float = 4.5e-5
    k_minor: float = 0.0
    pump: Pump | None = None

    def head_change(self, q: float, fluid: Fluid = WATER_20C) -> float:
        """Head at `end` minus head at `start` when q flows start -> end."""
        loss = head_loss(q, self.d, self.length, fluid, self.roughness,
                         self.k_minor)["h_total"]
        loss = loss if q >= 0.0 else -loss
        gain = self.pump.head(abs(q)) if self.pump is not None else 0.0
        return gain - loss

    def d_head_dq(self, q: float, fluid: Fluid = WATER_20C) -> float:
        step = 1e-6 * max(1.0, abs(q))
        return (self.head_change(q + step, fluid)
                - self.head_change(q - step, fluid)) / (2.0 * step)


@dataclass
class Network:
    nodes: dict            # name -> demand drawn from the network, m^3/s
    source: str            # node held at a fixed head
    source_head: float
    pipes: list
    fluid: Fluid = WATER_20C


def _tree_path(parent: dict, pipes: list, a: str, b: str) -> list:
    """Pipes and signs traversed going from node a to node b along the tree."""
    to_parent = {}
    n = a
    while parent[n] is not None:
        i, up = parent[n]
        p = pipes[i]
        to_parent[n] = (i, +1.0 if p.start == n else -1.0)
        n = up
    lca = n
    up_b = []
    n = b
    while n not in to_parent and parent[n] is not None:
        i, up = parent[n]
        p = pipes[i]
        up_b.append((i, +1.0 if p.start == up else -1.0))
        n = up
    lca = n
    path = []
    n = a
    while n != lca:
        path.append(to_parent[n])
        n = parent[n][1]
    path.extend(reversed(up_b))
    return path


def solve_pdd(net: Network, emitters: dict, iterations: int = 80, tol: float = 1e-9,
              max_iter: int = 500) -> dict:
    """Solve the network with pressure-dependent demand at the nodes named in ``emitters``.

    ``emitters`` maps a node to its emitter coefficient ``k`` in ``q = k sqrt(h)``, with ``h`` the
    pressure head above the node's elevation - which here is the head the solver reports, since the
    source is the datum. The fixed demands in ``net.nodes`` stay where they are, so a network can mix
    the two.

    The iteration is the physical one: solve for flows at the current demands, read the heads, let each
    emitter draw what its own pressure allows, solve again. It converges because an emitter's demand
    falls as the pressure it causes falls, which is negative feedback; the loop stops when no emitter's
    demand moves by more than ``tol``.
    """
    import copy
    work = copy.deepcopy(net)
    fixed = dict(work.nodes)
    history = []
    for step in range(iterations):
        result = solve(work, max_iter=max_iter)
        heads = result["heads"]
        moved = 0.0
        for node, k in emitters.items():
            pressure = max(heads.get(node, 0.0), 0.0)
            drawn = k * math.sqrt(pressure)
            moved = max(moved, abs(drawn - work.nodes.get(node, 0.0)))
            work.nodes[node] = drawn
        history.append({"iteration": step, "max_change_m3_s": moved,
                        "total_emitter_m3_s": sum(work.nodes[n] for n in emitters)})
        if moved < tol:
            break
    result = solve(work, max_iter=max_iter)
    result["emitters"] = dict(emitters)
    result["fixed_demands"] = fixed
    result["pdd_history"] = history
    result["pdd_converged"] = bool(history and history[-1]["max_change_m3_s"] < tol)
    return result


def solve(net: Network, tol: float = 1e-12, max_iter: int = 500) -> dict:
    names = set(net.nodes)
    if net.source not in names:
        raise ValueError(f"source {net.source!r} is not a node")
    for p in net.pipes:
        if p.start not in names or p.end not in names:
            raise ValueError(f"pipe {p.name!r} ends at an unknown node")

    adj = {n: [] for n in names}
    for i, p in enumerate(net.pipes):
        adj[p.start].append((i, p.end))
        adj[p.end].append((i, p.start))

    parent = {net.source: None}
    order = [net.source]
    tree = set()
    for n in order:
        for i, other in adj[n]:
            if other not in parent:
                parent[other] = (i, n)
                tree.add(i)
                order.append(other)
    if len(parent) != len(names):
        missing = sorted(names - set(parent))
        raise ValueError(f"nodes not connected to the source: {missing}")

    # tree flows from continuity, deepest node first
    sub = {n: net.nodes[n] for n in names}
    q = {i: 0.0 for i in range(len(net.pipes))}
    for n in reversed(order):
        if parent[n] is None:
            continue
        i, up = parent[n]
        p = net.pipes[i]
        q[i] = (+1.0 if p.start == up else -1.0) * sub[n]
        sub[up] += sub[n]
    # a non-tree pipe starts at zero: any non-zero seed would break continuity,
    # and the loop corrections supply the flow it needs.
    for i in range(len(net.pipes)):
        if i not in tree:
            q[i] = 0.0

    loops = []
    for i in range(len(net.pipes)):
        if i in tree:
            continue
        p = net.pipes[i]
        loops.append([(i, +1.0)] + _tree_path(parent, net.pipes, p.end, p.start))

    history = []
    for _ in range(max_iter):
        worst = 0.0
        for loop in loops:
            def imbalance(dq: float, loop=loop) -> float:
                total = 0.0
                for i, sgn in loop:
                    total += sgn * net.pipes[i].head_change(q[i] + sgn * dq, net.fluid)
                return total

            # the loop's head imbalance rises monotonically with the loop flow,
            # so a bracket plus bisection cannot overshoot the way a Newton step can
            span = max(1e-5, max(abs(q[i]) for i, _ in loop))
            lo, hi = -span, span
            g_lo, g_hi = imbalance(lo), imbalance(hi)
            for _ in range(80):
                if g_lo * g_hi <= 0.0:
                    break
                span *= 2.0
                lo, hi = -span, span
                g_lo, g_hi = imbalance(lo), imbalance(hi)
            if g_lo * g_hi > 0.0:
                raise RuntimeError("a loop's head imbalance does not bracket a root")
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                if imbalance(mid) * g_lo > 0.0:
                    lo = mid
                else:
                    hi = mid
                if hi - lo < 1e-15:
                    break
            dq = 0.5 * (lo + hi)
            worst = max(worst, abs(dq))
            for i, sgn in loop:
                q[i] += sgn * dq
        history.append(worst)
        if worst < tol:
            break

    heads = {net.source: net.source_head}
    for n in order[1:]:
        i, up = parent[n]
        p = net.pipes[i]
        change = p.head_change(q[i], net.fluid)
        heads[n] = heads[up] + change if p.start == up else heads[up] - change

    continuity = {}
    for n in names:
        if n == net.source:
            continue
        net_out = 0.0
        for i, p in enumerate(net.pipes):
            if p.start == n:
                net_out += q[i]
            elif p.end == n:
                net_out -= q[i]
        continuity[n] = net_out + net.nodes[n]

    supply = 0.0
    for i, p in enumerate(net.pipes):
        if p.start == net.source:
            supply += q[i]
        elif p.end == net.source:
            supply -= q[i]

    loop_residual = []
    for loop in loops:
        loop_residual.append(sum(sgn * net.pipes[i].head_change(q[i], net.fluid)
                                 for i, sgn in loop))

    pipe_rows = []
    for i, p in enumerate(net.pipes):
        loss = head_loss(q[i], p.d, p.length, net.fluid, p.roughness, p.k_minor)
        pipe_rows.append({
            "name": p.name,
            "start": p.start,
            "end": p.end,
            "q": q[i],
            "velocity": loss["velocity"],
            "reynolds": loss["reynolds"],
            "friction_factor": loss["friction_factor"],
            "h_total": loss["h_total"],
        })

    return {
        "flows": q,
        "heads": heads,
        "pipes": pipe_rows,
        "loops": len(loops),
        "iterations": len(history),
        "continuity": continuity,
        "source_supply": supply,
        "continuity_residual": max((abs(v) for v in continuity.values()), default=0.0),
        "loop_residual": max((abs(v) for v in loop_residual), default=0.0),
        "history": history,
    }
