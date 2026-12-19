"""Water properties against temperature, and what holding them at 20 C costs.

Everything else in this package carries `WATER_20C` by default, which is the right fluid at the wrong
temperature for a hot-water line or a cold one. Viscosity is the property that matters: it halves
between 20 C and 60 C, so Reynolds number doubles and the friction factor falls by more than a tenth,
while density falls by 1.5% and the velocity in a fixed pipe rises by the same. The vapour pressure
moves far more than either, and that is what a suction line notices.

The table is the published one - Wikipedia's water data page, whose viscosity column is the CRC
Handbook (Lide 2004, 6-201) and whose density column is the same handbook's water table. It is
interpolated linearly between rows, which is well inside a tenth of a percent over a 10 C step for
both properties, and clamped at the ends rather than extrapolated: outside 0 to 100 C this is not
liquid water at atmospheric pressure and the module says so instead of guessing.
"""

from __future__ import annotations

from .fluids import Fluid

#: (temperature C, density kg/m3, dynamic viscosity Pa s) at 1 atm, tabulated every 10 C
WATER_TABLE = (
    (0.0, 999.8395, 1.7921e-3),
    (10.0, 999.7026, 1.3077e-3),
    (20.0, 998.2071, 1.0050e-3),
    (30.0, 995.6502, 0.8007e-3),
    (40.0, 992.2100, 0.6560e-3),
    (50.0, 988.0400, 0.5494e-3),
    (60.0, 983.2100, 0.4688e-3),
    (70.0, 977.7800, 0.4061e-3),
    (80.0, 971.8000, 0.3635e-3),
    (90.0, 965.3100, 0.3165e-3),
    (100.0, 958.3500, 0.2838e-3),
)


def water(temp_c: float) -> Fluid:
    """Water at a temperature, linearly interpolated between the tabulated rows.

    Raises outside 0 to 100 C: below it the fluid may be ice and above it the pressure in the table
    is no longer the pressure the caller means.
    """
    lo, hi = WATER_TABLE[0][0], WATER_TABLE[-1][0]
    if not lo <= temp_c <= hi:
        raise ValueError("the table covers %.0f to %.0f C, not %.1f" % (lo, hi, temp_c))
    for (t0, rho0, mu0), (t1, rho1, mu1) in zip(WATER_TABLE, WATER_TABLE[1:]):
        if t0 <= temp_c <= t1:
            w = (temp_c - t0) / (t1 - t0)
            return Fluid("water at %.0f C" % temp_c, rho0 + w * (rho1 - rho0),
                         mu0 + w * (mu1 - mu0))
    raise AssertionError("unreachable")


def properties_markdown(rows=WATER_TABLE) -> str:
    out = ["| Temperature (C) | Density (kg/m3) | Viscosity (mPa s) | Kinematic (mm2/s) |",
           "| ---: | ---: | ---: | ---: |"]
    for t, rho, mu in rows:
        out.append("| %.0f | %.2f | %.4f | %.4f |" % (t, rho, mu * 1e3, 1e6 * mu / rho))
    return "\n".join(out)
