"""NPSH: whether the pump's suction side can be designed at all.

The Limits say there is no NPSH or cavitation model, so a suction-side design is out of scope. This
closes that with the two numbers every pump datasheet carries. NPSH available is what the system
offers the impeller eye:

    NPSHa = (p_atm - p_v) / (rho g) - H_suction - h_loss

with the vapour pressure at the water temperature, the static suction lift and the friction and
minor losses in the suction line. NPSH required is what the pump needs, which no curve in this
repository has, so it is a parameter: ``k q^2`` through one rated point, which is the shape most
centrifugal pumps follow.

Cavitation starts where the two meet. That is the design question - not the flow the pump can
deliver, but the flow at which the suction side stops being able to feed it.
"""
import math

from . import fluids

#: atmospheric pressure at sea level, Pa
P_ATM_PA = 101325.0


def vapour_pressure_pa(temp_c=20.0):
    """Saturated vapour pressure of water, Pa, from the Tetens form of the Clausius-Clapeyron curve.

    It gives 2333 Pa at 20 C and 12361 Pa at 50 C, against 2339 and 12352 in the steam tables: within
    a third of a percent, which is far inside what a suction-side margin cares about.
    """
    return 610.94 * math.exp(17.625 * temp_c / (temp_c + 243.04))


def suction_head_loss_m(q, d, length_m, fluid=fluids.WATER_20C, roughness=4.5e-5, k_minor=0.0):
    """The head the suction line costs at this flow, m."""
    return fluids.head_loss(q, d, length_m, fluid, roughness, k_minor)["h_total"]


def npsh_available_m(q, d, suction_length_m, fluid=fluids.WATER_20C, suction_lift_m=0.0,
                     roughness=4.5e-5, k_minor=0.0, temp_c=20.0, p_atm_pa=P_ATM_PA):
    """NPSH the system offers at this flow, m.

    ``suction_lift_m`` is positive when the water surface is below the pump inlet, which is the
    ordinary case for a sump, and negative for a flooded suction.
    """
    p_v = vapour_pressure_pa(temp_c)
    static = (p_atm_pa - p_v) / (fluid.rho * fluids.G)
    loss = suction_head_loss_m(q, d, suction_length_m, fluid, roughness, k_minor)
    return static - suction_lift_m - loss


#: the exponent the required-NPSH curve is usually given, and the range a real pump's curve covers.
#: q^2 is the common shape; a curve that is flatter at low flow (a larger exponent) or steeper
#: (a smaller one) is a different pump, and nothing here measures which one you have.
NPSH_EXPONENT = 2.0
NPSH_EXPONENTS = (1.0, 1.5, 2.0, 3.0)


def npsh_required_m(q, q_rated, npsh_rated_m, exponent=NPSH_EXPONENT):
    """NPSH the pump needs at this flow, from one rated point and a power law through it.

    ``exponent`` is 2 for the usual ``k q^2`` shape. It is an assumption, not a measurement, and the
    section above sweeps it: the rated point is fixed either way, so the exponent decides what the
    pump needs *away* from its rating, which is exactly where a suction line gets into trouble.
    """
    if q_rated <= 0 or npsh_rated_m < 0:
        raise ValueError("the rated point must be positive")
    if exponent <= 0:
        raise ValueError("the exponent must be positive")
    return npsh_rated_m * (q / q_rated) ** exponent


def cavitation_flow(q_rated, npsh_rated_m, d, suction_length_m, fluid=fluids.WATER_20C,
                    suction_lift_m=0.0, roughness=4.5e-5, k_minor=0.0, temp_c=20.0,
                    p_atm_pa=P_ATM_PA, q_hi=None, exponent=NPSH_EXPONENT):
    """The flow at which available NPSH falls to required, m^3/s, or None if it never does."""
    kw = dict(d=d, suction_length_m=suction_length_m, fluid=fluid, suction_lift_m=suction_lift_m,
              roughness=roughness, k_minor=k_minor, temp_c=temp_c, p_atm_pa=p_atm_pa)

    def margin(q):
        return (npsh_available_m(q, **kw)
                - npsh_required_m(q, q_rated, npsh_rated_m, exponent))

    if margin(0.0) <= 0.0:
        return 0.0                       # cavitates before it starts: the lift alone is too much
    hi = q_hi if q_hi is not None else 10.0 * q_rated
    if margin(hi) > 0.0:
        return None
    lo = 0.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if margin(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def table(flows_lps, q_rated, npsh_rated_m, d, suction_length_m, fluid=fluids.WATER_20C,
          suction_lift_m=0.0, roughness=4.5e-5, k_minor=0.0, temp_c=20.0):
    """One row per flow: what the system offers, what the pump needs, and the margin."""
    rows = []
    for q_lps in flows_lps:
        q = q_lps * 1e-3
        avail = npsh_available_m(q, d, suction_length_m, fluid, suction_lift_m, roughness,
                                 k_minor, temp_c)
        need = npsh_required_m(q, q_rated, npsh_rated_m)
        rows.append({"q_lps": q_lps, "velocity_m_s": abs(fluids.velocity(q, d)),
                     "npsh_available_m": avail, "npsh_required_m": need,
                     "margin_m": avail - need})
    return rows
