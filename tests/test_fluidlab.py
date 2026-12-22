"""Checks that each number the library returns is the number the physics says.

Run with:  python -m unittest discover -s tests -v
"""

import math
import os
import pathlib
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import bench
from fluidlab import airpocket, fluids, hammer, network, npsh, pump, surge, transient, water
from fluidlab.fluids import G, WATER_20C


class TestFriction(unittest.TestCase):
    def test_laminar_is_sixty_four_over_re(self):
        for q in (1e-5, 2e-5, 3e-5):
            d = 0.02
            re = fluids.reynolds(q, d, WATER_20C)
            self.assertLess(re, fluids.LAMINAR_LIMIT)
            self.assertAlmostEqual(
                fluids.friction_factor(q, d, WATER_20C, 4.5e-5), 64.0 / re, places=12)

    def test_colebrook_root_is_real(self):
        for rel in (0.0, 1e-4, 1e-3, 5e-2):
            for re in (4e3, 1e5, 1e6, 1e7):
                f = fluids.colebrook(rel, re)
                self.assertLess(abs(fluids.colebrook_residual(rel, re, f)), 1e-10,
                                msg=f"rel={rel} re={re} f={f}")

    def test_swamee_jain_is_close_enough_to_start_newton(self):
        worst = 0.0
        for rel in (0.0, 1e-4, 1e-3, 1e-2):
            for re in (4e3, 2e4, 1e5, 1e6, 1e7):
                f = fluids.colebrook(rel, re)
                worst = max(worst, abs(fluids.swamee_jain(rel, re) - f) / f)
        self.assertLess(worst, 0.05)

    def test_head_loss_matches_darcy_weisbach(self):
        q, d, length, k = 0.005, 0.0525, 120.0, 2.5
        out = fluids.head_loss(q, d, length, WATER_20C, 4.5e-5, k)
        v = 4.0 * q / (math.pi * d * d)
        expected = (out["friction_factor"] * length / d + k) * v * v / (2.0 * G)
        self.assertAlmostEqual(out["h_total"], expected, places=12)
        self.assertAlmostEqual(out["velocity"], v, places=12)

    def test_gradient_and_diameter_round_trip(self):
        q, target = 0.005, 0.02
        d = fluids.diameter_for_gradient(q, target)
        self.assertAlmostEqual(
            fluids.head_loss(q, d, 1.0)["gradient"] / target, 1.0, places=6)

    def test_diameter_for_velocity_round_trip(self):
        q, v_target = 0.005, 1.5
        d = fluids.diameter_for_velocity(q, v_target)
        self.assertAlmostEqual(fluids.velocity(q, d), v_target, places=12)


class TestPump(unittest.TestCase):
    def setUp(self):
        self.pump = pump.Pump("test", 45.0, 90000.0, 0.010, 0.72)
        self.system = pump.PipeSystem(12.0, 180.0, 0.080, 4.5e-5, 8.0)

    def test_operating_point_balances_head(self):
        op = pump.operating_point(self.pump, self.system)
        self.assertLess(abs(op["residual"]), 1e-8)
        self.assertAlmostEqual(op["head"], self.system.head(op["q"]), places=8)

    def test_operating_point_agrees_with_a_scan(self):
        op = pump.operating_point(self.pump, self.system)
        lo, hi = 0.0, 0.05
        f = lambda q: self.pump.head(q) - self.system.head(q)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0.0:
                lo = mid
            else:
                hi = mid
        self.assertAlmostEqual(op["q"], 0.5 * (lo + hi), places=9)

    def test_affinity_laws(self):
        slow = self.pump.at_speed(0.8)
        for q in (0.002, 0.008, 0.012):
            self.assertAlmostEqual(slow.head(0.8 * q), 0.64 * self.pump.head(q), places=10)

    def test_shaft_power_is_hydraulic_over_efficiency(self):
        q = 0.010
        eta = self.pump.efficiency(q)
        self.assertAlmostEqual(self.pump.shaft_power(q),
                               self.pump.hydraulic_power(q) / eta, places=9)


def two_pipe_loop_network():
    return network.Network(
        nodes={"S": 0.0, "A": 0.003, "B": 0.002, "C": 0.002, "D": 0.003},
        source="S", source_head=0.0,
        pipes=[
            network.Pipe("S-A", "S", "A", 120.0, 0.100),
            network.Pipe("A-B", "A", "B", 80.0, 0.080),
            network.Pipe("B-C", "B", "C", 100.0, 0.080),
            network.Pipe("C-A", "C", "A", 60.0, 0.065),
            network.Pipe("A-D", "A", "D", 90.0, 0.065),
            network.Pipe("C-D", "C", "D", 70.0, 0.065),
        ])


class TestNetwork(unittest.TestCase):
    def test_looped_network_satisfies_continuity_and_loops(self):
        result = network.solve(two_pipe_loop_network())
        self.assertLess(result["continuity_residual"], 1e-12)
        self.assertLess(result["loop_residual"], 1e-8)
        self.assertEqual(result["loops"], 2)

    def test_source_supply_equals_total_demand(self):
        net = two_pipe_loop_network()
        result = network.solve(net)
        self.assertAlmostEqual(result["source_supply"], sum(net.nodes.values()), places=12)

    def test_parallel_pipes_match_an_independent_split(self):
        total = 0.010
        net = network.Network(
            nodes={"S": 0.0, "T": total}, source="S", source_head=0.0,
            pipes=[network.Pipe("P1", "S", "T", 100.0, 0.080),
                   network.Pipe("P2", "S", "T", 60.0, 0.050)])
        result = network.solve(net)
        q1 = result["flows"][0]
        lo, hi = 0.0, total
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            h1 = fluids.head_loss(mid, 0.080, 100.0)["h_total"]
            h2 = fluids.head_loss(total - mid, 0.050, 60.0)["h_total"]
            if h1 < h2:
                lo = mid
            else:
                hi = mid
        self.assertAlmostEqual(q1, 0.5 * (lo + hi), places=8)

    def test_series_pipes_add_their_losses(self):
        net = network.Network(
            nodes={"S": 0.0, "M": 0.0, "T": 0.004}, source="S", source_head=10.0,
            pipes=[network.Pipe("P1", "S", "M", 50.0, 0.060),
                   network.Pipe("P2", "M", "T", 70.0, 0.050)])
        result = network.solve(net)
        h1 = fluids.head_loss(0.004, 0.060, 50.0)["h_total"]
        h2 = fluids.head_loss(0.004, 0.050, 70.0)["h_total"]
        self.assertAlmostEqual(result["heads"]["T"], 10.0 - h1 - h2, places=9)

    def test_a_pump_edge_adds_head(self):
        p = pump.Pump("boost", 30.0, 40000.0, 0.008, 0.70)
        net = network.Network(
            nodes={"S": 0.0, "T": 0.005}, source="S", source_head=0.0,
            pipes=[network.Pipe("S-T", "S", "T", 200.0, 0.080, pump=p)])
        result = network.solve(net)
        q = result["flows"][0]
        loss = fluids.head_loss(q, 0.080, 200.0)["h_total"]
        self.assertAlmostEqual(result["heads"]["T"], p.head(q) - loss, places=8)


class TestTransient(unittest.TestCase):
    def setUp(self):
        self.pump = pump.Pump("test", 45.0, 90000.0, 0.010, 0.72)

    def test_fill_time_is_resolved_by_the_step(self):
        coarse = transient.fill(self.pump, 2.0, 1.0, 4.0, 60.0, 0.050, dt=10.0)
        fine = transient.fill(self.pump, 2.0, 1.0, 4.0, 60.0, 0.050, dt=1.25)
        self.assertTrue(coarse["reached"] and fine["reached"])
        self.assertLess(abs(coarse["t_fill"] - fine["t_fill"]), 2.0)

    def test_fill_conserves_volume(self):
        result = transient.fill(self.pump, 2.0, 1.0, 4.0, 60.0, 0.050, dt=5.0)
        area = transient.tank_area(2.0)
        integral = 0.0
        for (t0, h0, q0), (t1, h1, q1) in zip(result["trace"], result["trace"][1:]):
            integral += 0.5 * (q0 + q1) * (t1 - t0)
        self.assertAlmostEqual(integral / (area * (4.0 - 1.0)), 1.0, places=3)

    def test_drain_matches_hagen_poiseuille(self):
        result = transient.drain_laminar(0.10, 0.8, 0.008, 124.5, dt=5.0, t_end=3000.0)
        t_end, h_end = result["trace"][-1][0], result["trace"][-1][1]
        analytic = 0.8 * math.exp(-t_end / result["tau"])
        self.assertLess(abs(h_end - analytic) / analytic, 1e-3)
        # the case has to stay laminar for Hagen-Poiseuille to be the right law
        re = fluids.reynolds(result["trace"][0][2], 0.008, WATER_20C)
        self.assertLess(re, 1500.0)


class TransitionTest(unittest.TestCase):
    """The step at Re = 2300 and the blend that replaces it."""

    d = 0.0210
    eps = 4.5e-5

    def _q(self, re):
        return re * WATER_20C.nu * math.pi * self.d / 4.0

    def test_the_step_model_jumps_at_the_laminar_limit(self):
        below = fluids.friction_factor(self._q(2299.0), self.d, WATER_20C, self.eps)
        above = fluids.friction_factor(self._q(2301.0), self.d, WATER_20C, self.eps)
        self.assertGreater(above / below - 1.0, 0.5)

    def test_the_blend_is_continuous_across_the_same_boundary(self):
        below = fluids.friction_factor(self._q(2299.0), self.d, WATER_20C, self.eps, "smooth")
        above = fluids.friction_factor(self._q(2301.0), self.d, WATER_20C, self.eps, "smooth")
        self.assertLess(abs(above / below - 1.0), 0.01)

    def test_the_blend_is_the_step_outside_the_band(self):
        for re in (500.0, 1500.0, 6000.0, 20000.0):
            q = self._q(re)
            self.assertAlmostEqual(
                fluids.friction_factor(q, self.d, WATER_20C, self.eps),
                fluids.friction_factor(q, self.d, WATER_20C, self.eps, "smooth"), places=12)

    def test_the_blend_runs_between_the_two_laws(self):
        lam = 64.0 / fluids.LAMINAR_LIMIT
        tur = fluids.colebrook(self.eps / self.d, fluids.TURBULENT_LIMIT)
        last = None
        for re in (2300.0, 2600.0, 3000.0, 3500.0, 3999.0):
            f = fluids.friction_factor(self._q(re), self.d, WATER_20C, self.eps, "smooth")
            self.assertGreaterEqual(f, min(lam, tur) - 1e-12)
            self.assertLessEqual(f, max(lam, tur) + 1e-12)
            if last is not None:
                self.assertGreaterEqual(f, last)      # monotone in the band
            last = f

    def test_the_readme_transition_table_is_what_bench_writes(self):
        import bench
        case = bench.transition_case()
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        self.assertIn(bench.md_transition(case), text)
        self.assertGreater(case["jump_pct"], 50.0)


class NpshTest(unittest.TestCase):
    """The suction side: available NPSH, required NPSH, and where they meet."""

    def test_the_vapour_pressure_matches_the_steam_tables(self):
        self.assertAlmostEqual(fluids.WATER_20C.rho, 998.2, places=1)
        # the correlation is within half a percent of the steam tables, which is far inside what a
        # suction-side margin cares about
        for temp, table_pa in ((20.0, 2339.0), (50.0, 12352.0)):
            got = npsh.vapour_pressure_pa(temp)
            self.assertLess(abs(got - table_pa) / table_pa, 0.005, (temp, got, table_pa))

    def test_the_static_head_is_ten_metres_at_twenty_degrees(self):
        static = (npsh.P_ATM_PA - npsh.vapour_pressure_pa(20.0)) / (fluids.WATER_20C.rho * fluids.G)
        self.assertAlmostEqual(static, 10.11, places=2)

    def test_available_npsh_falls_with_flow_and_with_lift(self):
        kw = dict(d=0.021, suction_length_m=3.0, k_minor=1.5)
        low = npsh.npsh_available_m(0.5e-3, suction_lift_m=2.0, **kw)
        high = npsh.npsh_available_m(2.0e-3, suction_lift_m=2.0, **kw)
        self.assertLess(high, low)
        self.assertLess(npsh.npsh_available_m(0.5e-3, suction_lift_m=2.0, **kw),
                        npsh.npsh_available_m(0.5e-3, suction_lift_m=0.0, **kw))

    def test_the_cavitation_flow_is_where_the_margin_reaches_zero(self):
        kw = dict(d=0.021, suction_length_m=3.0, suction_lift_m=2.0, k_minor=1.5)
        q = npsh.cavitation_flow(2.0e-3, 2.0, **kw)
        margin = (npsh.npsh_available_m(q, **kw) - npsh.npsh_required_m(q, 2.0e-3, 2.0))
        self.assertLess(abs(margin), 1e-6)
        self.assertGreater(q, 0.0)

    def test_the_readme_npsh_table_is_what_bench_writes(self):
        import bench
        case = bench.npsh_case()
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_npsh(case), text)
        self.assertLess(case["cavitation_lps_lift2"], case["q_rated_lps"])


class SurgeTest(unittest.TestCase):
    """Water hammer: the wave speed, Joukowsky's rise, and the closure that is fast enough for it."""

    def test_the_wave_speed_is_the_textbook_one_for_steel_and_slower_in_plastic(self):
        steel = surge.wave_speed(0.1023, 0.004, surge.MATERIALS["steel"])
        pvc = surge.wave_speed(0.1023, 0.004, surge.MATERIALS["pvc"])
        self.assertTrue(1200.0 < steel < 1400.0, steel)      # water in a steel pipe, ~1300 m/s
        self.assertTrue(250.0 < pvc < 450.0, pvc)            # a polymer pipe is a softer spring
        self.assertLess(pvc, steel)

    def test_joukowsky_gives_about_twelve_bar_per_metre_per_second(self):
        a = 1300.0
        rise_bar = surge.joukowsky_head_m(a, 1.0) * fluids.WATER_20C.rho * fluids.G / 1e5
        self.assertAlmostEqual(rise_bar, 13.0, places=1)

    def test_a_closure_faster_than_the_round_trip_gets_the_full_rise(self):
        d, length = 0.1023, 180.0
        fast = surge.closure_case(5e-3, d, length, 0.004, surge.MATERIALS["steel"], 0.05)
        slow = surge.closure_case(5e-3, d, length, 0.004, surge.MATERIALS["steel"], 2.0)
        self.assertTrue(fast["fast_closure"])
        self.assertAlmostEqual(fast["head_rise_m"], fast["head_rise_instant_m"], places=6)
        self.assertFalse(slow["fast_closure"])
        self.assertLess(slow["head_rise_m"], fast["head_rise_m"] / 5.0)

    def test_the_readme_surge_table_is_what_bench_writes(self):
        import bench
        case = bench.surge_case()
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_surge(case), text)


class PressureDependentDemandTest(unittest.TestCase):
    """An emitter draws what its pressure allows, and the network answers for it."""

    @staticmethod
    def net(head):
        import math
        return network.Network(
            nodes={"S": 0.0, "A": 3e-3, "B": 2e-3, "C": 2e-3, "D": 3e-3}, source="S",
            source_head=head,
            pipes=[network.Pipe("S-A", "S", "A", 120.0, 0.1023),
                   network.Pipe("A-B", "A", "B", 80.0, 0.0802),
                   network.Pipe("B-C", "B", "C", 100.0, 0.0802),
                   network.Pipe("C-A", "C", "A", 60.0, 0.0652),
                   network.Pipe("A-D", "A", "D", 90.0, 0.0652)])

    def test_the_emitter_draws_k_root_h_at_the_head_it_gets(self):
        import math
        k = 3e-3 / math.sqrt(10.0)
        out = network.solve_pdd(self.net(15.0), {"D": k})
        self.assertTrue(out["pdd_converged"])
        drawn = out["pdd_history"][-1]["total_emitter_m3_s"]
        self.assertAlmostEqual(drawn, k * math.sqrt(out["heads"]["D"]), places=9)

    def test_a_low_source_head_draws_less_and_the_network_says_so(self):
        import math
        k = 3e-3 / math.sqrt(10.0)
        good = network.solve_pdd(self.net(15.0), {"D": k})
        poor = network.solve_pdd(self.net(8.0), {"D": k})
        self.assertGreater(good["pdd_history"][-1]["total_emitter_m3_s"],
                           poor["pdd_history"][-1]["total_emitter_m3_s"])
        self.assertLess(poor["source_supply"], good["source_supply"])

    def test_the_readme_pdd_table_is_what_bench_writes(self):
        import bench
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_pdd(bench.pdd_case()), text)


class FittingLossTest(unittest.TestCase):
    """What an unknown K costs, since there is no fittings database."""

    def test_the_whole_range_of_k_is_worth_about_a_tenth_of_the_flow(self):
        rows = bench.k_sweep()["rows"]
        self.assertAlmostEqual(rows[-1]["q_lps"] / rows[0]["q_lps"], 0.90, delta=0.03)
        self.assertTrue(all(a["q_lps"] > b["q_lps"] for a, b in zip(rows, rows[1:])))

    def test_the_static_head_does_not_change_that_sensitivity(self):
        deep = bench.k_sweep(h_static=12.0)["rows"]
        shallow = bench.k_sweep(h_static=2.0)["rows"]
        ratio_deep = deep[-1]["q_lps"] / deep[0]["q_lps"]
        ratio_shallow = shallow[-1]["q_lps"] / shallow[0]["q_lps"]
        self.assertAlmostEqual(ratio_deep, ratio_shallow, delta=0.02)

    def test_the_readme_quotes_the_k_sweep_table(self):
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_k_sweep(bench.k_sweep()), text)


class WaterHammerTest(unittest.TestCase):
    """The wave itself: the bound, the reflection, and the rule that was shipped without it."""

    D = 0.1023
    L = 180.0

    def setUp(self):
        self.a = surge.wave_speed(self.D, 0.004, surge.MATERIALS["steel"])
        self.rep = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80)

    def test_the_line_rings_at_four_l_over_a(self):
        self.assertAlmostEqual(self.rep["period_s"], 4.0 * self.L / self.a, delta=0.005)

    def test_the_first_peak_is_the_joukowsky_bound_plus_the_friction_head(self):
        bound = surge.joukowsky_head_m(self.a, self.rep["velocity_m_s"])
        self.assertAlmostEqual(self.rep["peak_rise_m"] / bound, 1.0, delta=0.02)
        # the excess over the closed form is the steady friction head the bound leaves out
        self.assertAlmostEqual(self.rep["peak_rise_m"] - bound,
                               self.rep["steady_head_loss_m"], delta=0.25)

    def test_the_peak_is_the_models_and_not_the_meshs(self):
        coarse = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=20)
        fine = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=200)
        self.assertLess(abs(coarse["peak_rise_m"] - fine["peak_rise_m"]), 0.05)

    def test_the_reflection_is_the_number_the_bound_cannot_give(self):
        # a fast closure takes the valve head below vapour, which is where the bound stops applying
        self.assertLess(self.rep["trough_head_m"], 0.0)
        self.assertTrue(self.rep["cavitation_risk"])
        # and a slow one does not: the closure time that protects the peak is not the only one that
        # matters, which is the whole point of solving the wave
        slow = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.5, n_reaches=80)
        self.assertGreater(slow["trough_head_m"], 0.0)
        self.assertFalse(slow["cavitation_risk"])

    def test_the_vapour_limit_holds_the_trough_at_vapour_pressure(self):
        limited = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80,
                             vapour_limit=True)
        # the unconstrained trough is a pressure no pipe holds; the limited one is vapour pressure
        self.assertLess(limited["min_head_unlimited_m"], 0.0)
        self.assertAlmostEqual(limited["min_head_m"], limited["p_vapour_m"], delta=1e-9)
        self.assertTrue(limited["vapour_limited"])
        # and the flag is about the water, so it still warns while the limit is holding the head up
        self.assertTrue(limited["cavitation_risk"])

    def test_the_vapour_limit_leaves_the_peak_alone(self):
        free = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80)
        limited = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80,
                             vapour_limit=True)
        # the peak is set before the trough, so a limit on the trough must not move it
        self.assertAlmostEqual(limited["peak_rise_m"], free["peak_rise_m"], delta=1e-9)

    def test_the_characteristic_gap_is_zero_unless_the_limit_binds(self):
        fast = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80,
                          vapour_limit=True)
        slow = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.5, n_reaches=80,
                          vapour_limit=True)
        self.assertGreater(fast["cavity_peak_rate_m3_s"], 0.0)
        self.assertEqual(slow["cavity_peak_rate_m3_s"], 0.0)
        self.assertEqual(slow["cavity_volume_m3"], 0.0)

    def test_a_faster_closure_leaves_the_two_characteristics_further_apart(self):
        fast = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.02, n_reaches=80,
                          vapour_limit=True)
        slower = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.2, n_reaches=80,
                            vapour_limit=True)
        self.assertGreater(fast["cavity_peak_rate_m3_s"], 2.0 * slower["cavity_peak_rate_m3_s"])
        # and the gap is a fraction of the line's own flow, not a rounding artefact
        self.assertGreater(fast["cavity_peak_rate_m3_s"] / 5e-3, 0.2)

    def test_the_vapour_limit_does_nothing_to_a_closure_that_does_not_separate(self):
        free = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.5, n_reaches=80)
        limited = hammer.run(self.L, self.D, 5e-3, 30.0, self.a, close_s=0.5, n_reaches=80,
                             vapour_limit=True)
        self.assertFalse(limited["vapour_limited"])
        self.assertEqual(limited["vapour_limited_node_steps"], 0)
        self.assertAlmostEqual(limited["trough_head_m"], free["trough_head_m"], delta=1e-9)

    def test_the_closure_rule_the_surge_section_uses_is_within_five_percent(self):
        rows = hammer.closure_sweep(self.L, self.D, 5e-3, 30.0, self.a)
        self.assertEqual(len(rows), 6)
        for row in rows:
            self.assertLess(abs(row["rule_error_pct"]), 5.0, row)
        # the rule gets worse as the closure gets slower, which is why the worst row is the last
        self.assertLess(rows[-1]["rule_error_pct"], rows[0]["rule_error_pct"])

    def test_the_readme_quotes_the_hammer_table(self):
        hc = bench.hammer_case()
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_hammer(hc), text)
        # every cell, not the header: a hand-edited peak or trough fails here
        for row in hc["rows"]:
            self.assertIn(f"| {row['close_s']:.2f} | {row['peak_rise_m']:.1f} |", text)


class PumpTableTest(unittest.TestCase):
    """A datasheet table instead of a parabola, and what the parabola costs."""

    def setUp(self):
        self.base = bench.make_pump()
        self.table = pump.table_from_pump(self.base)

    def test_the_table_reproduces_its_own_points_exactly(self):
        for q, h in zip(self.table.flows, self.table.heads):
            self.assertAlmostEqual(self.table.head(q), h, places=12)

    def test_the_interpolant_stays_monotone_between_the_points(self):
        qs = [self.table.flows[0] + (self.table.flows[-1] - self.table.flows[0]) * i / 400.0
              for i in range(401)]
        heads = [self.table.head(q) for q in qs]
        self.assertTrue(all(b <= a + 1e-12 for a, b in zip(heads, heads[1:])))

    def test_a_table_of_the_parabola_solves_to_the_same_operating_point(self):
        system = bench.make_system()
        a = pump.operating_point(self.base, system)
        b = pump.operating_point(self.table, system)
        self.assertAlmostEqual(b["q"] / a["q"], 1.0, delta=2e-3)

    def test_a_drooping_curve_moves_the_operating_point_and_the_fit_moves_it_wrong(self):
        rows = bench.pump_table_case()["rows"]
        self.assertEqual(len(rows), 4)
        self.assertAlmostEqual(rows[0]["q_error_pct"], 0.0, delta=0.1)
        # the fitted parabola under-reads flow and power once the curve droops
        for r in rows[1:]:
            self.assertLess(r["q_error_pct"], 0.0, r)
            self.assertLess(r["shaft_error_pct"], 0.0, r)
        self.assertLess(rows[-1]["q_error_pct"], rows[1]["q_error_pct"])

    def test_the_readme_quotes_the_pump_table(self):
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_pump_table(bench.pump_table_case()), text)


class TestUnsteadyFriction(unittest.TestCase):
    """The local-acceleration term: what it raises, and the decay it leaves alone."""

    def test_zero_k_is_the_quasi_steady_solution(self):
        from fluidlab import hammer
        a = hammer.run(120.0, 0.05, 0.008, 60.0, 1000.0, close_s=0.02)
        b = hammer.run(120.0, 0.05, 0.008, 60.0, 1000.0, close_s=0.02, unsteady_k=0.0)
        self.assertEqual(a["peak_rise_m"], b["peak_rise_m"])
        self.assertEqual(a["min_head_m"], b["min_head_m"])

    def test_the_local_acceleration_term_raises_the_peak(self):
        from fluidlab import hammer
        rows = hammer.unsteady_sweep()
        peaks = [r["peak_rise_m"] for r in rows]
        self.assertEqual(peaks, sorted(peaks), peaks)
        self.assertGreater(peaks[-1], 1.02 * peaks[0])

    def test_and_does_not_damp_the_decay(self):
        """The finding: the ratio between successive peaks barely moves, and not downwards."""
        from fluidlab import hammer
        rows = hammer.unsteady_sweep()
        ratios = [r["ratio_2_1"] for r in rows]
        self.assertGreaterEqual(ratios[-1], ratios[0] - 1e-3, ratios)
        self.assertLess(abs(ratios[-1] - ratios[0]), 0.01, ratios)

    def test_the_two_ways_of_putting_brunone_in_are_not_the_same_model(self):
        """The slope folding raises the peak by several per cent; the paper's factor by hundredths."""
        from fluidlab import hammer
        rows = hammer.unsteady_model_rows(ks=(0.0, 0.05), close_s=(0.02,))
        base = [r for r in rows if r["unsteady_k"] == 0.0]
        self.assertAlmostEqual(base[0]["peak_rise_m"], base[1]["peak_rise_m"], places=9)
        imp = [r for r in rows if r["model"] == "impedance" and r["unsteady_k"] == 0.05][0]
        bru = [r for r in rows if r["model"] == "brunone" and r["unsteady_k"] == 0.05][0]
        self.assertGreater(imp["peak_rise_m"] / base[0]["peak_rise_m"] - 1.0, 0.03)
        self.assertLess(abs(bru["peak_rise_m"] / base[0]["peak_rise_m"] - 1.0), 0.001)

    def test_and_neither_of_them_damps_the_ringing(self):
        """The Limits said the damping lived in the convective part. It does not: 0.1% on the decay."""
        from fluidlab import hammer
        rows = hammer.unsteady_model_rows(ks=(0.0, 0.05), close_s=(0.02,))
        base = [r for r in rows if r["unsteady_k"] == 0.0][0]
        for r in rows:
            if r["unsteady_k"] == 0.05:
                self.assertLess(abs(r["ratio_2_1"] / base["ratio_2_1"] - 1.0), 0.01, r["model"])

    def test_neither_way_moves_the_wave_speed(self):
        from fluidlab import hammer
        for model in ("impedance", "brunone"):
            rep = hammer.run(120.0, 0.05, 0.008, 60.0, 1000.0, close_s=0.02, unsteady_k=0.05,
                             unsteady_model=model)
            self.assertAlmostEqual(rep["period_s"], 4 * 120.0 / 1000.0, delta=0.01, msg=model)

    def test_the_readme_quotes_the_two_model_table(self):
        from fluidlab import hammer
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        for line in hammer.unsteady_model_markdown(hammer.unsteady_model_rows()).splitlines():
            self.assertIn(line, text)

    def test_the_readme_quotes_the_unsteady_table_it_measured(self):
        from fluidlab import hammer
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(hammer.unsteady_markdown(hammer.unsteady_sweep()), text)
        self.assertIn("dissipative half of unsteady friction", text)




class SecondSourceTest(unittest.TestCase):
    """A second fixed-head source, which the network solver did not have."""

    def test_a_line_between_two_reservoirs_is_the_closed_form(self):
        from fluidlab import network as nw, fluids as fl
        pipe = nw.Pipe("p", "a", "b", 200.0, 0.05)
        net = nw.Network(nodes={"a": 0.0, "b": 0.0}, source="a", source_head=10.0, pipes=[pipe])
        res = nw.solve_extra_sources(net, {"b": 4.0})
        self.assertTrue(res["source_converged"])
        self.assertAlmostEqual(res["injections"]["b"], -fl.fixed_head_flow(6.0, 0.05, 200.0)["q"],
                               places=9)
        self.assertAlmostEqual(res["heads"]["b"], 4.0, places=6)

    def test_the_second_source_supplies_above_the_junction_and_absorbs_below_it(self):
        rows = bench.two_source_rows()
        self.assertEqual([r["feeds"] for r in rows], ["absorbs", "supplies", "supplies"])
        # and the injection rises with the head it is held at
        self.assertLess(rows[0]["injection_m3_s"], rows[1]["injection_m3_s"])
        self.assertLess(rows[1]["injection_m3_s"], rows[2]["injection_m3_s"])

    def test_the_junction_head_is_below_both_sources_because_it_has_a_demand(self):
        # a draw-off can only lower the head: the junction sits below the higher source in every row,
        # and below the lower one too wherever that source is supplying
        for r in bench.two_source_rows():
            self.assertLessEqual(r["junction_head_m"], max(10.0, r["second_head_m"]) + 1e-6)
            if r["feeds"] == "supplies":
                self.assertLessEqual(r["junction_head_m"], min(10.0, r["second_head_m"]) + 1e-6)

    def test_the_readme_quotes_the_second_source_table(self):
        readme = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "README.md")).read()
        for line in bench.md_second_source(bench.two_source_rows()).splitlines():
            self.assertIn(line, readme, line)



class TestTheAirPocket(unittest.TestCase):
    """A gas volume at the valve, and the three things that make it a model rather than a knob."""

    D = 0.1023
    LENGTH = 180.0
    Q0 = 5e-3
    HEAD_RES = 30.0

    @classmethod
    def setUpClass(cls):
        cls.a = surge.wave_speed(cls.D, 0.004, surge.MATERIALS["steel"])
        cls.rigid = hammer.run(cls.LENGTH, cls.D, cls.Q0, cls.HEAD_RES, cls.a,
                               close_s=0.02, n_reaches=320)
        cls.case = airpocket.case(cls.LENGTH, cls.D, cls.Q0, cls.HEAD_RES, cls.a,
                                  close_s=0.02, n_reaches=320)
        cls.rows = {r["volume_l"]: r for r in cls.case["rows"]}

    def test_a_vanishing_pocket_gives_the_rigid_valve_back(self):
        # the limit that has to hold: no pocket is a dead end, and a pocket too small to compress
        # must not invent a softer or a harder boundary
        peak = self.rows[0.1]["runs"][1.0]["peak_rise_m"]
        self.assertLess(abs(peak - self.rigid["peak_rise_m"]), 0.002 * self.rigid["peak_rise_m"])

    def test_a_pocket_too_small_to_compress_still_separates_the_line(self):
        run = self.rows[0.1]["runs"][1.0]
        self.assertTrue(run["at_vapour"])
        self.assertLess(abs(run["trough_head_m"] - self.case["p_vapour_m"]), 1e-9)

    def test_the_pocket_has_a_worst_size_and_it_is_not_zero(self):
        # half a litre is above the rigid peak, five litres is a third of it: the response is not
        # monotone in the pocket size, which is the whole reason this is swept
        self.assertGreater(self.rows[0.5]["runs"][1.0]["peak_rise_m"],
                           1.03 * self.rigid["peak_rise_m"])
        self.assertLess(self.rows[5.0]["runs"][1.0]["peak_rise_m"],
                        0.45 * self.rigid["peak_rise_m"])

    def test_the_gas_law_holds_at_every_step(self):
        for volume_l in (0.5, 5.0):
            for n in (1.0, 1.4):
                run = self.rows[volume_l]["runs"][n]
                self.assertLess(run["gas_spread"], 1e-12, "p V^n drifted at %g L, n = %g"
                                % (volume_l, n))

    def test_the_water_that_entered_is_the_volume_the_gas_lost(self):
        for volume_l in (1.0, 5.0, 20.0):
            run = self.rows[volume_l]["runs"][1.0]
            self.assertFalse(run["at_vapour"])
            self.assertLess(abs(run["volume_error_m3"]), 1e-9,
                            "the flow integral and the gas volume disagree at %g L" % volume_l)

    def test_the_peak_is_the_air_chamber_energy_balance_when_the_column_is_rigid(self):
        # the closed form the boundary condition has to reproduce: kinetic energy into the gas
        rows = airpocket.energy_check()
        self.assertGreater(len(rows), 5)
        worst = max(abs(r["error_pct"]) for r in rows)
        self.assertLess(worst, 3.0, "characteristics and the energy balance differ by %.2f%%"
                        % worst)

    def test_the_pocket_period_is_the_oscillator_the_run_has_to_be_long_enough_for(self):
        # four periods of the slowest pocket, which is why a run timed on 2L/a alone reports the
        # first swing as the peak
        for volume_l in (5.0, 20.0):
            run = airpocket.run(self.LENGTH, self.D, self.Q0, self.HEAD_RES, self.a, volume_l)
            period = airpocket.pocket_period_s(self.LENGTH, volume_l / 1000.0,
                                               run["trace"][0][1])
            self.assertGreater(run["trace"][-1][0], 3.5 * period,
                               "the run stopped before the pocket had finished swinging")

    def test_the_readme_quotes_the_pocket_tables_it_measured(self):
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(airpocket.markdown(self.case), text)
        self.assertIn(airpocket.markdown_exponent(self.case), text)
        self.assertIn(airpocket.markdown_energy(self.case["energy_rows"]), text)


class TestTheStatedCounts(unittest.TestCase):
    """The README quotes how many checks this suite runs, and it went stale once.

    It claimed 38 checks and 44 in the layout section while the suite ran 53, because the numbers
    were maintained by hand and tests were added without them. A count nobody checks is a count
    that drifts, so this checks it.
    """

    def test_the_readme_states_the_number_of_checks_this_suite_runs(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        source = pathlib.Path(__file__).resolve().read_text()
        counted = len(re.findall(r"^\s+def test_", source, re.M))
        stated = re.search(r"# (\d+) checks", text)
        self.assertIsNotNone(stated, "the reproduce block does not state a count")
        self.assertEqual(int(stated.group(1)), counted,
                         "README says %s, this file defines %d" % (stated.group(1), counted))
        layout = re.search(r"tests/\s+(\d+) unittest checks", text)
        self.assertIsNotNone(layout, "the layout block does not state a count")
        self.assertEqual(int(layout.group(1)), counted,
                         "the layout block says %s, this file defines %d"
                         % (layout.group(1), counted))

    def test_the_layout_states_the_number_of_modules_in_the_package(self):
        # the same drift, one directory over: it said "the four modules" while there were eight
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        modules = [p for p in (root / "fluidlab").glob("*.py") if p.name != "__init__.py"]
        stated = re.search(r"fluidlab/\s+the (\w+) modules", text)
        self.assertIsNotNone(stated, "the layout block does not state a module count")
        words = {"four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9,
                 "ten": 10, "eleven": 11, "twelve": 12}
        self.assertIn(stated.group(1), words, "unrecognised number word %r" % stated.group(1))
        self.assertEqual(words[stated.group(1)], len(modules),
                         "the layout says %s modules, the package has %d"
                         % (stated.group(1), len(modules)))


class TestWater(unittest.TestCase):
    """The property table, and what the constant-temperature numbers in the README cost."""

    def test_the_published_20_c_row_is_the_fluid_the_package_carries(self):
        w = water.water(20.0)
        self.assertAlmostEqual(w.rho, WATER_20C.rho, delta=0.002 * WATER_20C.rho)
        self.assertAlmostEqual(w.mu, WATER_20C.mu, delta=0.01 * WATER_20C.mu)

    def test_interpolation_is_linear_between_tabulated_rows(self):
        mid = water.water(25.0)
        lo, hi = water.water(20.0), water.water(30.0)
        self.assertAlmostEqual(mid.mu, 0.5 * (lo.mu + hi.mu), places=12)
        self.assertAlmostEqual(mid.rho, 0.5 * (lo.rho + hi.rho), places=9)

    def test_outside_the_table_is_refused_rather_than_extrapolated(self):
        for t in (-1.0, 101.0, 150.0):
            with self.assertRaises(ValueError):
                water.water(t)

    def test_hot_water_costs_friction_and_a_third_of_the_suction_capacity(self):
        rows = bench.temperature_case()["rows"]
        # viscosity falls with temperature, so the friction factor does too, monotonically
        self.assertEqual([r["temp_c"] for r in rows], [5.0, 20.0, 40.0, 60.0, 80.0])
        for a, b in zip(rows, rows[1:]):
            self.assertLess(b["f"], a["f"])
        # the suction capacity is not monotone: from 5 C to 40 C the falling friction pays for the
        # rising vapour pressure almost exactly, and above that the vapour pressure wins
        self.assertAlmostEqual(rows[0]["cavitation_lps"], rows[1]["cavitation_lps"], places=2)
        # the friction head moves by a few percent across the range, the suction capacity by a third
        self.assertLess(abs(rows[-1]["head_vs_20"] - 1.0), 0.10)
        self.assertLess(rows[-1]["cavitation_lps"], 0.75 * rows[0]["cavitation_lps"])
        # and the 20 C row is the NPSH section's own number, to the centimetre
        twenty = next(r for r in rows if r["temp_c"] == 20.0)
        self.assertAlmostEqual(twenty["npsh_available_m"], -0.56, places=2)

    def test_the_readme_quotes_the_whole_temperature_table(self):
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        for line in bench.md_temperature(bench.temperature_case()).splitlines():
            self.assertIn(line, text)

class TestNpshShape(unittest.TestCase):
    """The requirement curve's exponent, which the Limits call an assumption."""

    def test_the_exponent_is_worth_a_factor_at_high_flow_and_two_percent_at_cavitation(self):
        rep = bench.npsh_shape_case()
        rows = {r["exponent"]: r for r in rep["rows"]}
        self.assertAlmostEqual(rows[2.0]["required_at_rated"], 2.0, places=9)
        self.assertGreater(rows[3.0]["required_at_1p5"], 2.2 * rows[1.0]["required_at_1p5"])
        cav = [rows[e]["cavitation_lps"] for e in (1.0, 1.5, 2.0, 3.0)]
        self.assertLess(max(cav) / min(cav) - 1.0, 0.05, cav)
        # the shipped exponent is the one the rest of the section quotes
        self.assertAlmostEqual(rows[2.0]["cavitation_lps"], 1.74, places=2)

    def test_a_non_positive_exponent_is_refused(self):
        for e in (0.0, -1.0):
            with self.assertRaises(ValueError):
                npsh.npsh_required_m(1e-3, 2e-3, 2.0, e)

    def test_the_readme_quotes_the_requirement_shape_table(self):
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        for line in bench.md_npsh_shape(bench.npsh_shape_case()).splitlines():
            self.assertIn(line, text)


class TemperatureProfileTests(unittest.TestCase):
    """What one temperature per solve costs on a line that cools along its length."""

    @classmethod
    def setUpClass(cls):
        import bench
        cls.rows = bench.temperature_profile_rows()

    def test_a_short_line_does_not_care(self):
        self.assertLess(abs(self.rows[0]["mean_error_pct"]), 0.2, self.rows[0])

    def test_a_long_hot_main_does(self):
        last = self.rows[-1]
        self.assertLess(last["mean_error_pct"], -1.0, last)
        # the mean under-predicts, the outlet over-predicts: the sign is the point
        self.assertGreater(last["outlet_error_pct"], 0.0, last)
        self.assertLess(last["inlet_error_pct"], last["mean_error_pct"], last)

    def test_the_distributed_answer_sits_between_the_two_ends(self):
        for r in self.rows:
            self.assertGreater(r["h_distributed_m"], 0.0)
            self.assertLess(min(r["h_inlet_m"], r["h_outlet_m"]), r["h_distributed_m"], r)
            self.assertGreater(max(r["h_inlet_m"], r["h_outlet_m"]), r["h_distributed_m"], r)

    def test_the_readme_quotes_the_profile_table(self):
        import bench
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        for line in bench.temperature_profile_markdown(self.rows).splitlines():
            if line.startswith("|"):
                self.assertIn(line, text)



class ColumnInertiaTests(unittest.TestCase):
    """The quasi-steady tank: right for the bracket, wrong for a standpipe, and why."""

    @classmethod
    def setUpClass(cls):
        import bench
        cls.rows = {r["case"]: r for r in bench.inertia_case()}
        cls.readme = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()

    def test_the_bracket_tank_does_not_care(self):
        r = self.rows["the bracket's tank"]
        self.assertLess(r["tau_s"], 0.01)
        self.assertLess(abs(r["diff_pct"]), 0.5, r)

    def test_a_standpipe_cares_a_lot(self):
        # the control: same pump and pipe, a tank small enough that the column never settles
        r = self.rows["a 50 mm standpipe"]
        self.assertGreater(r["tau_s"], 5.0)
        self.assertGreater(r["diff_pct"], 50.0, r)

    def test_the_difference_grows_with_the_time_constant(self):
        order = ["the bracket's tank", "a 150 mm tank", "a 50 mm standpipe"]
        diffs = [self.rows[k]["diff_pct"] for k in order]
        taus = [self.rows[k]["tau_s"] for k in order]
        self.assertEqual(taus, sorted(taus))
        self.assertEqual(diffs, sorted(diffs))

    def test_the_inertial_fill_settles_on_the_operating_point(self):
        # physics: held at one level long enough, the flow must be the steady operating point
        from fluidlab import pump as pump_mod
        import bench
        p = bench.make_pump()
        run = transient.fill_inertial(p, tank_d=2.0, level0=1.0, level_target=4.0,
                                      pipe_length=60.0, pipe_d=0.0525, dt=0.5)
        t, h, q = run["trace"][-1]
        steady = pump_mod.operating_point(p, pump_mod.PipeSystem(
            h_static=h, length=60.0, d=0.0525))["q"]
        self.assertAlmostEqual(q / steady, 1.0, places=2)

    def test_the_readme_quotes_the_inertia_table(self):
        import bench
        for line in bench.md_inertia(bench.inertia_case()).splitlines():
            self.assertIn(line, self.readme, line)

    def test_the_drain_comparison_agrees_where_the_constant_is_short(self):
        import bench
        rows = {r["case"]: r for r in bench.drain_case()}
        r = rows["the bracket's tank"]
        self.assertLess(abs(r["diff_pct"]), 1.0, r)

    def test_the_drain_flips_sign_when_the_constant_outgrows_the_drain(self):
        # faster where the column can follow, slower where it cannot: both signs are the same physics
        import bench
        rows = {r["case"]: r for r in bench.drain_case()}
        self.assertLess(rows["a 150 mm tank"]["diff_pct"], 0.0, rows["a 150 mm tank"])
        self.assertGreater(rows["a 50 mm standpipe"]["diff_pct"], 0.0, rows["a 50 mm standpipe"])

    def test_the_readme_quotes_the_drain_table(self):
        import bench
        for line in bench.md_drain(bench.drain_case()).splitlines():
            self.assertIn(line, self.readme, line)

class TestSwitchPlacement(unittest.TestCase):
    """Where the laminar-turbulent switch sits, on a line whose head falls inside the step."""

    @classmethod
    def setUpClass(cls):
        import bench
        cls.case = bench.placement_case()
        cls.rows = cls.case["rows"]

    def _step_flows(self, head):
        return [r["q_lps"] for r in self.rows if r["head_m"] == head and r["model"] == "step"]

    def test_the_control_head_is_flat_across_every_placement(self):
        flows = self._step_flows(0.150)
        self.assertLess((max(flows) - min(flows)) / min(flows), 1e-9, flows)

    def test_the_band_head_moves_by_half_across_the_placements(self):
        flows = self._step_flows(0.030)
        spread = 100.0 * (max(flows) - min(flows)) / min(flows)
        self.assertGreater(spread, 40.0, flows)
        self.assertLess(spread, 60.0, flows)

    def test_the_blend_lands_inside_the_step_spread_and_on_no_step_answer(self):
        flows = self._step_flows(0.030)
        blended = next(r["q_lps"] for r in self.rows
                       if r["head_m"] == 0.030 and r["model"] == "blended")
        self.assertGreater(blended, min(flows))
        self.assertLess(blended, max(flows))
        for q in flows:
            self.assertGreater(abs(blended - q) / q, 0.01, (blended, q))

    def test_the_switch_defaults_to_the_shipped_limit(self):
        from fluidlab import fluids
        q, d = 0.05e-3, 0.0210
        self.assertEqual(fluids.friction_factor(q, d, fluids.WATER_20C, 4.5e-5),
                         fluids.friction_factor(q, d, fluids.WATER_20C, 4.5e-5,
                                                laminar_limit=fluids.LAMINAR_LIMIT))
        self.assertEqual(fluids.head_loss(q, d, 30.0)["h_total"],
                         fluids.head_loss(q, d, 30.0,
                                          laminar_limit=fluids.LAMINAR_LIMIT)["h_total"])

    def test_the_readme_quotes_the_placement_table(self):
        import bench
        text = (pathlib.Path(__file__).resolve().parent.parent / "README.md").read_text()
        self.assertIn(bench.md_placement(self.case), text)

class TestSecondReservoir(unittest.TestCase):
    """The solver holds one fixed head, and the Limits say so. This is what that costs."""

    @classmethod
    def setUpClass(cls):
        cls.case = bench.two_source_case()
        cls.rows = {r["head_b_m"]: r for r in cls.case["rows"]}

    def test_the_exact_solution_agrees_with_the_solver_when_the_second_reservoir_is_inert(self):
        # the single-source answer is right exactly when B's head equals that answer, and then B
        # passes nothing - so the two solutions have to meet there
        one = self.rows[19.0]["single_source_head_m"]
        pipe_a = network.Pipe("A-J", "A", "J", 200.0, bench.DN[80])
        pipe_b = network.Pipe("B-J", "B", "J", 150.0, bench.DN[65])
        hj, qa, qb = bench._two_reservoir_junction(20.0, one, 6.0e-3, pipe_a, pipe_b)
        self.assertAlmostEqual(hj, one, places=6)
        self.assertAlmostEqual(qb, 0.0, places=9)
        self.assertAlmostEqual(qa, 6.0e-3, places=9)

    def test_a_low_second_reservoir_drains_the_line_and_the_model_cannot_see_it(self):
        row = self.rows[0.0]
        self.assertLess(row["q_b_lps"], -5.0)                 # it is a sink, not a source
        self.assertGreater(row["head_error_m"], 10.0)          # head the line does not have
        self.assertLess(row["junction_head_m"], 7.0)

    def test_a_high_second_reservoir_supplies_the_line_and_the_model_still_misses(self):
        row = self.rows[19.0]
        self.assertGreater(row["q_b_lps"], 1.5)
        self.assertLess(row["head_error_m"], -1.0)             # now the model is the low one

    def test_the_single_source_solve_is_a_solution_of_the_problem_it_was_given(self):
        self.assertLess(max(abs(r["continuity"]) for r in self.case["rows"]), 1e-12)

    def test_the_readme_quotes_the_two_reservoir_table(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        for line in bench.md_two_source(self.case).splitlines():
            self.assertIn(line, text)

class CavityMeshTests(unittest.TestCase):
    """The Limits' cavity claim, checked against the mesh instead of asserted on one of them."""

    rows = hammer.cavity_mesh_rows(n_reaches=(20, 80, 320))

    def test_the_head_spends_half_the_trace_below_vapour_at_every_mesh(self):
        for r in self.rows:
            self.assertGreater(r["share_below"], 0.45, r)
            self.assertLess(r["share_below"], 0.52, r)
            self.assertGreater(r["longest_run"], 10, r)

    def test_the_flow_at_the_valve_is_never_positive_while_the_head_is_below_vapour(self):
        for r in self.rows:
            self.assertIsNotNone(r["max_flow_below_l_s"], r)
            self.assertLessEqual(r["max_flow_below_l_s"], 1e-9, r)

    def test_the_readme_quotes_the_mesh_table(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        for line in hammer.cavity_mesh_markdown(self.rows).splitlines():
            self.assertIn(line, text)


class TestTheFrictionFactor(unittest.TestCase):
    """Frozen at the steady flow or taken at the local one, and what the choice is worth."""

    @classmethod
    def setUpClass(cls):
        from fluidlab import hammer
        cls.rows = hammer.friction_model_rows(close_s=(0.02,))

    def test_the_two_friction_models_agree_on_the_peak_to_a_few_centimetres(self):
        by = {r["friction"]: r for r in self.rows}
        self.assertLess(abs(by["local"]["peak_rise_m"] - by["frozen"]["peak_rise_m"]), 0.2,
                        by)
        self.assertGreater(by["frozen"]["peak_rise_m"], 400.0, by["frozen"])

    def test_and_the_local_factor_damps_a_little_more(self):
        by = {r["friction"]: r for r in self.rows}
        self.assertLess(by["local"]["ratio_2_1"], by["frozen"]["ratio_2_1"], by)
        self.assertLess(abs(by["local"]["ratio_2_1"] - by["frozen"]["ratio_2_1"]), 0.01, by)

    def test_the_readme_quotes_the_friction_table(self):
        from fluidlab import hammer
        root = pathlib.Path(__file__).resolve().parent.parent
        text = (root / "README.md").read_text()
        for line in hammer.friction_model_markdown(
                hammer.friction_model_rows(close_s=(0.02,))).splitlines():
            self.assertIn(line, text)


if __name__ == "__main__":
    unittest.main()
