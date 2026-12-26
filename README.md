# FluidLab

<p align="center">
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-0b7285?style=flat-square">
  <img alt="deps" src="https://img.shields.io/badge/deps-numpy%C2%B7%20matplotlib-0b7285?style=flat-square">
  <img alt="pipes" src="https://img.shields.io/badge/pipes-networks-1f6f43?style=flat-square">
  <img alt="code licence" src="https://img.shields.io/badge/code%20licence-MIT-1f6f43?style=flat-square">
  <img alt="ci" src="https://github.com/youssef-volt/fluidlab/actions/workflows/ci.yml/badge.svg">
</p>

Size a water pipe two ways - the diameter that gives the velocity you asked for, and the pump that
lands where the pipe actually puts it - then solve the network the pipe belongs to. Every number here
is recomputed by `bench.py`, and every model has a closed-form check beside it.

![Pump curve, system curve and the operating point they share](figures/pump.png)

## Reproduce it

Requires Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
python bench.py                                  # figures, tables, docs/index.html
python -m unittest discover -s tests -v          # 112 checks
```

The check that these are the numbers the current code produces: clone the repository, run the
generator above, and require `git status` empty. Nothing here is cached, so that re-simulates
every number rather than replaying a saved file.

The workflow in `.github/workflows/ci.yml` runs the generator and the 112 checks on every push. This
README has to come back byte for byte, which is the claim: every number in it is what the code produces
now. The figures are drawn from floating point and the page embeds the same numbers, so a runner's
arithmetic moves their last digits and the job prints that instead of failing on it; `results/bench.json`
is compared number by number at a relative 1e-9 by `tools/check_committed.py`, and `results/page.png` is
a headless-Chrome render rather than a product of the generator. The badge above is that run.

`bench.py` writes `results/bench.json`, the four figures in `figures/`, and the page in `docs/`.
No data download, no hardware, no external service.

## What is in it

| Module | What it solves |
| --- | --- |
| `fluidlab/fluids.py` | Reynolds number, laminar 64/Re, Colebrook-White by Newton, minor losses, diameter from a velocity or a head gradient |
| `fluidlab/pump.py` | Pump curve `H = h0 - a Q^2`, a system curve built from the real pipe, the operating point, affinity laws, shaft power |
| `fluidlab/network.py` | Steady flow in a branching and looped network by Hardy Cross on the fundamental loops, with optional pump edges |
| `fluidlab/transient.py` | Tank filling through a pump and pipe, and a laminar drain, both quasi-steady |

## Sizing

At 5 L/s, the diameter that gives a target velocity, and the friction gradient each stock size
carries at the same flow:

<!-- sizing:start -->
| Target velocity (m/s) | Diameter that gives it (mm) | Next size up |
| ---: | ---: | --- |
| 1.0 | 79.8 | DN80 |
| 1.5 | 65.1 | DN65 |
| 2.0 | 56.4 | DN65 |

| Pipe | Velocity at 5 L/s (m/s) | Friction head per 100 m (m) |
| --- | ---: | ---: |
| DN20 | 14.44 | 1235.97 |
| DN32 | 5.05 | 81.18 |
| DN50 | 2.31 | 11.03 |
| DN65 | 1.38 | 3.00 |
| DN80 | 0.99 | 1.34 |
| DN100 | 0.61 | 0.40 |
<!-- sizing:end -->

The 1.5 m/s line is the usual design rule and it asks for 65.1 mm, which is just under DN65; the same
5 L/s forced through DN50 is a 2.31 m/s jet that costs 11 m of head per 100 m of pipe.

## Friction

DN50, 100 m, steel roughness 45 µm, five flows from 1 to 8 L/s. Swamee-Jain is shown beside
Colebrook only to say how far the explicit approximation is from the root; the code uses it as the
Newton start and never as an answer.

<!-- friction:start -->
| Flow (L/s) | Velocity (m/s) | Reynolds | f (Colebrook) | f (Swamee-Jain) | Friction head per 100 m (m) | Fittings, K = 2 (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.46 | 24160 | 0.02667 | 0.02681 | 0.55 | 0.02 |
| 2 | 0.92 | 48320 | 0.02374 | 0.02388 | 1.97 | 0.09 |
| 3 | 1.39 | 72481 | 0.02248 | 0.02263 | 4.19 | 0.20 |
| 5 | 2.31 | 120801 | 0.02129 | 0.02144 | 11.03 | 0.54 |
| 8 | 3.70 | 193282 | 0.02051 | 0.02066 | 27.20 | 1.39 |
<!-- friction:end -->

![Friction factor against Reynolds number](figures/friction.png)

The model steps from 64/Re to Colebrook at Re = 2300 with no interpolation, which is why the two
curves meet in a corner rather than blending.

## The pump against the real system

A 45 m shut-off head pump, 10 L/s at best efficiency, 72% there. The system is 12 m of static lift,
180 m of DN80 and 8 velocity heads of fittings. The system curve is not a parabola fitted through two
points: the friction factor is recomputed by Colebrook at every flow, so the curve bends where the
pipe bends it.

<!-- pump:start -->
| Pump speed | Flow (L/s) | Head (m) | Efficiency | Shaft power (kW) | Velocity in DN80 (m/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.7 n | 7.12 | 17.5 | 72% | 1.69 | 1.42 |
| 0.8 n | 9.27 | 21.1 | 70% | 2.72 | 1.84 |
| 0.9 n | 11.23 | 25.1 | 68% | 4.08 | 2.23 |
| 1.0 n | 13.08 | 29.6 | 65% | 5.82 | 2.60 |
| 1.1 n | 14.88 | 34.5 | 63% | 7.97 | 2.96 |
<!-- pump:end -->

The operating point sits 1.31 times the best-efficiency flow: the pipe is easier than the pump wants,
so it runs out past its best point. That is the common way a selection ends up off its BEP without
anyone noticing, and the speed table above shows the same pipe pulled back to 0.7 n lands at 7.1 L/s
and 72%.

## Whether the suction side can feed it

The Limits said there is no NPSH or cavitation model, so a suction-side design is out of scope. It is
in scope now, with the two numbers a pump datasheet carries. What the system offers the impeller eye
is `(p_atm - p_v) / (rho g)` less the static suction lift and the suction line's own losses; what the
pump needs is a parameter, taken as `k q^2` through one rated point, which is the shape most
centrifugal pumps follow. Cavitation starts where the two meet, and that - not the pump curve - is
what sizes a suction line.

A DN20 line, 3 m long, K = 1.5, drawing from a sump 2 m below the pump, feeding a pump rated at
2.0 L/s and 2.0 m of NPSH:

<!-- npsh:start -->
| Flow (L/s) | Suction velocity (m/s) | NPSH available (m) | NPSH required (m) | Margin (m) |
| ---: | ---: | ---: | ---: | ---: |
| 0.50 | 1.44 | 7.52 | 0.12 | +7.40 |
| 1.00 | 2.89 | 5.87 | 0.50 | +5.37 |
| 1.50 | 4.33 | 3.18 | 1.12 | +2.05 |
| 1.74 | 5.02 | 1.51 | 1.51 | -0.00 |
| 2.00 | 5.77 | -0.56 | 2.00 | -2.56 |
| 2.50 | 7.22 | -5.34 | 3.12 | -8.47 |
<!-- npsh:end -->

The static head at 20 C is 10.11 m, and the suction line eats it fast: 5 m/s of suction velocity at
the cavitation flow, where the ordinary rule of thumb for a suction line is 1 to 1.5 m/s. The line
cavitates at 1.74 L/s against a pump rated at 2.0, so it cannot deliver its rating at all. Flooding
the suction - a lift of -0.5 m instead of +2 m - only moves that to 1.99 L/s, which is worth knowing
before anyone spends money on the sump: both the loss and the pump's own requirement grow as `q^2`,
so two and a half metres of static head buys a fifth of a litre per second. The lever that works is
the pipe. At 1.5 L/s the line is already at 4.3 m/s, and a DN32 line at the same flow would be at
1.5 m/s with 0.42 m of loss against 4.93 m.

So the design lesson is the one the Limits entry was hiding: on the suction side the pipe, not the
pump, is the constraint, and a line sized for a sensible velocity clears this by a wide margin.

### The shape of the requirement curve, which is an assumption

The requirement above is one rated point and a `k q^2` through it, and the Limits say it is assumed
rather than measured. The exponent is the assumption, so it is swept, with the rated point fixed:

<!-- npsh_shape:start -->
| exponent | required at half rated | required at rated | required at 1.5x rated | the line cavitates at |
| ---: | ---: | ---: | ---: | ---: |
| 1.0 | 1.00 m | 2.00 m | 3.00 m | 1.71 L/s |
| 1.5 | 0.71 m | 2.00 m | 3.67 m | 1.73 L/s |
| 2.0 | 0.50 m | 2.00 m | 4.50 m | 1.74 L/s |
| 3.0 | 0.25 m | 2.00 m | 6.75 m | 1.76 L/s |
<!-- npsh_shape:end -->

At 1.5 times the rated flow the requirement is 3.00 m on a straight line and 6.75 m on a cubic - a
factor of 2.25, which is the whole difference between a pump curve that rises gently and one that
turns up. The flow where this line cavitates moves by 2%: 1.71 to 1.76 L/s. The reason is that the
margin crosses zero at about 0.87 of the rated flow, and every curve passes through the rated point,
so near it the shape has almost nothing left to say. The exponent would matter for a pump run far
from its rating - a line sized at 1.5 times it, say - and it does not matter for this one.

What this does not do is model cavitation itself. The margin going negative says cavitation starts;
it says nothing about the head drop, the noise, the erosion or the damage curve, and the pump's NPSH
requirement is an assumed parabola through one point rather than a measured curve.

## What a constant temperature costs

Every number above carries water at 20 C, and the Limits never said so. That is an assumption with a
price, and it points two ways: viscosity halves between 20 C and 60 C, so Reynolds number doubles and
the friction factor falls, while the vapour pressure rises twentyfold, which is what a suction line
feels. The properties come from a published table (`fluidlab/water.py`, 0 to 100 C, density and
viscosity from the CRC Handbook's water tables as Wikipedia's water data page gives them), and
`water(t)` hands back a `Fluid` the rest of the package already accepts.

The friction section's DN50 line at 5 L/s, and the NPSH section's suction line at its rated 2 L/s:

<!-- temperature:start -->
| Water (C) | Density (kg/m3) | Viscosity (mPa s) | Reynolds | f | Friction head per 100 m (m) | Against 20 C | Pump flow (L/s) | Suction line cavitates at (L/s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 999.8 | 1.5499 | 78220 | 0.02228 | 11.54 | 1.046 | 12.96 | 1.74 |
| 20 | 998.2 | 1.0050 | 120441 | 0.02129 | 11.03 | 1.000 | 13.08 | 1.74 |
| 40 | 992.2 | 0.6560 | 183409 | 0.02058 | 10.66 | 0.967 | 13.18 | 1.70 |
| 60 | 983.2 | 0.4688 | 254319 | 0.02016 | 10.45 | 0.947 | 13.23 | 1.56 |
| 80 | 971.8 | 0.3635 | 324185 | 0.01992 | 10.32 | 0.935 | 13.26 | 1.17 |
<!-- temperature:end -->

The pressure side is a small error: from 20 C to 80 C the friction head falls 6.5% and the pump's
operating flow rises 1.4%, and cold water costs 4.6% more head than the 20 C number at 5 C. A design
done at 20 C is therefore slightly conservative for a hot line and slightly optimistic for a cold one,
and both are inside the uncertainty of a roughness nobody measures.

The suction side is not small. The line that cavitates at 1.74 L/s at 20 C cavitates at 1.17 L/s at
80 C - a third of its capacity gone - because the vapour pressure it has to beat rises from 2.3 kPa to
48 kPa while the losses it fights fall. A cold-water check on a hot-water pump is the wrong check, and
that is the kind of error a constant-property model hides.

## What a missing fittings database is worth

The Limits say every minor loss is whatever K the caller supplies, and there is no fittings database.
Nobody knows the K of a particular installation to better than a factor of two, so the honest question
is what that uncertainty costs the answer. Sweeping the total on the pump case, 180 m of DN80 with 12 m
of static lift:

<!-- k_sweep:start -->
| total fitting K | flow (L/s) | head (m) | flow against K = 8 |
| ---: | ---: | ---: | ---: |
| 0 | 13.68 | 28.2 | 1.046 |
| 2 | 13.53 | 28.5 | 1.034 |
| 4 | 13.37 | 28.9 | 1.022 |
| 8 | 13.08 | 29.6 | 1.000 |
| 12 | 12.81 | 30.2 | 0.979 |
| 20 | 12.32 | 31.3 | 0.942 |
<!-- k_sweep:end -->

Every fitting in the system together is worth about 10% of the flow: K = 0 gives 13.68 L/s and K = 20
gives 12.32, and both ends of that range are beyond what any real installation would total. The same
sweep at 2 m of static lift gives the same 0.900 ratio - the absolute flow changes, the sensitivity does
not - because the fittings scale with the same velocity head as the pipe friction they sit beside.

So the missing database is a small error on this line, and that is worth knowing before anyone spends a
day counting elbows: the pipe's own friction is doing the work, and a K guessed to within a factor of
two moves the answer by a few percent. On a short line with many fittings that would not be true, and
that is what the sweep is for.

## Demand that reads the pressure, instead of assuming it

The Limits say the network solver takes known demands and does not solve for pressure-dependent
demand. That is the difference between a drawing and a sprinkler: a drawing says 3 L/s, and a
sprinkler delivers `k sqrt(h)` of whatever pressure it actually gets. `network.solve_pdd` iterates the
two together - solve for flows, read the heads, let each emitter draw what its own pressure allows,
solve again - and it converges because an emitter's demand falls as the pressure it causes falls.

One emitter at D rated 3 L/s at 10 m, on the network the other sections use, at two source heads:

<!-- pdd:start -->
| source head | head at D, fixed | draw at D, fixed | head at D, PDD | draw at D, PDD | supply, fixed | supply, PDD |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 m | 12.23 m | 3.000 L/s | 11.95 m | 3.279 L/s | 10.00 L/s | 10.28 L/s |
| 8 m | 5.23 m | 3.000 L/s | 5.86 m | 2.296 L/s | 10.00 L/s | 9.30 L/s |
<!-- pdd:end -->

The fixed-demand model gives the same answer at both heads, because the demand is an input to it. The
emitter draws 3.279 L/s at a 12.2 m head and 2.296 at a 5.2 m one, and the difference runs back through
the network: at the low head the supply falls from 10.00 to 9.30 L/s, the pipes carry less, and the head
at D settles at 5.86 m rather than the 5.23 m the fixed-demand solve reported. Both directions of error
are in that table - the drawing under-states the draw when the pressure is good and over-states it when
the pressure is poor - and neither is visible from a fixed-demand solve.

## What a fast valve closure costs the pipe

The Limits say transients here are quasi-steady: no water hammer, no inertia in the column, no surge.
That is the largest thing missing from a filling or draining calculation, and it is closed form, so it
can be priced. A valve that shuts faster than the pressure wave takes to reach the reservoir and come
back stops the column before any of it can be relieved, and the rise is Joukowsky's `dH = a dv / g`
with the wave speed in the pipe rather than in open water: Korteweg's form slows it by the pipe wall's
own stretch.

The pump case's line, DN100 steel with a 4 mm wall and 180 m long, closed in 50 ms:

<!-- surge:start -->
| Flow (L/s) | Velocity (m/s) | Wave speed (m/s) | Round trip (s) | Head rise (m) | Pressure rise (bar) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2.0 | 0.24 | 1300 | 0.28 | 32.3 | 3.16 |
| 5.0 | 0.61 | 1300 | 0.28 | 80.6 | 7.89 |
| 10.0 | 1.22 | 1300 | 0.28 | 161.3 | 15.78 |
<!-- surge:end -->

The wave speed is 1300 m/s in steel, which is the textbook figure, and 323 m/s in PVC - a polymer pipe
is a much softer spring, and it turns a 5 L/s stop from 80 m of head into 20. The round trip on this
line is 0.28 s, so a 50 ms closure is an instantaneous one and the full Joukowsky rise applies: 7.9 bar
on top of whatever the pump was already making, for a stop from 0.61 m/s. Closing the same valve over
2 s instead takes the rise to 11.2 m, a seventh of it, because the wave is relieved on every trip.

So the surge is not a detail on this line: the pump case's own operating point would put 7.9 bar
through a pipe sized for a few metres of head.

## What the wave does that the bound cannot

The paragraph above used to end by saying nothing here models what happens after the first peak. The
wave is solved now, by method of characteristics on the same 180 m of DN100 steel: the pipe in 80
reaches of 2.25 m, stepped at dx/a = 1.7 ms, the reservoir holding a constant head so it reflects the
wave with its sign inverted, and the valve's flow following the closure schedule.

<!-- hammer:start -->
| Closure (s) | Peak rise (m) | Joukowsky bound (m) | The rule (m) | Rule error | Trough drop (m) | Trough with the vapour limit (m) | Below vapour | Characteristic gap at a limited node (L/s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| 0.02 | 81.3 | 80.6 | 80.6 | -0.9% | 79.2 | 0.24 | yes | 1.717 |
| 0.05 | 81.3 | 80.6 | 80.6 | -0.8% | 79.2 | 0.24 | yes | 0.687 |
| 0.20 | 81.2 | 80.6 | 80.6 | -0.7% | 79.2 | 0.24 | yes | 0.172 |
| 0.50 | 45.0 | 80.6 | 44.7 | -0.7% | 8.4 | 20.93 | no | 0.000 |
| 1.00 | 22.7 | 80.6 | 22.3 | -1.6% | 8.2 | 21.11 | no | 0.000 |
| 2.00 | 11.5 | 80.6 | 11.2 | -3.2% | 7.8 | 21.46 | no | 0.000 |
<!-- hammer:end -->

Three numbers come out of it. The **first peak agrees with the bound**: a 0.02 s closure puts
81.3 m on the valve against Joukowsky's 80.6 m, +0.9%, and the excess is the steady friction head
across the line (0.72 m) that the closed form leaves out. It **rings at 4L/a**: the measured period is
0.554 s against 0.554 s from the closed form, because a reservoir-valve line returns to the same state
after two round trips. And it is **grid-independent**: 20 reaches and 200 give the same peak to
0.02 m, so the number is the model's and not the mesh's.

The scaling rule this package shipped for slow closures - the full rise times 2L/a over the closure
time - survives contact with the solution. It is within 1% for every closure faster than 0.5 s and
underestimates by 1.6% at 1 s and by 3.2% at 2 s, which is the worst case in the table; that is why
it is still what the surge section prints.

What the bound cannot give is the trough. The reflected wave arrives at the valve with the sign
inverted, and on a 0.02 s closure it takes the valve head from 29.3 m to **-49.9 m**: far below vapour
pressure, which is where a real column separates and the Joukowsky arithmetic stops being the answer.
That is the unconstrained solution, and the sixth column reports the same run with `vapour_limit=True`,
which holds the head at vapour pressure wherever the unconstrained one would go below it: the trough
becomes 0.24 m instead of -49.9 m, and the peak does not move, because the peak is set before the
trough. It is a limit and not a cavity model - no cavity volume is tracked, nothing separates, no
collapse shock comes back up the line - and the flag in the last column still says the water is
separating, because the flag is set from the unconstrained solution rather than from what the limit
let through. A cavity model would not open one on this mesh either: the head crosses vapour pressure
inside a single 1.4 ms step, and by the time the discrete solve sees it the flow at that node has
already reversed, so there is no step in which the pipe is still delivering water towards the closed
valve. Close the same valve over 0.5 s and the trough drops 8.4 m instead, staying in the pipe, so the
closure time that keeps the peak inside the pipe's rating is not necessarily the one that keeps the
line intact.

The last column is the size of the inconsistency the limit leaves behind, and it is the one number in
this table that is about the model rather than about the water. At a node held at vapour pressure the
flow keeps whatever value the unconstrained characteristics gave it, so neither relation holds there:
the C+ characteristic would demand one flow for that head and the C- another, and the gap between them
is the flux a cavity model would have to route. On the 0.02 s closure the gap reaches 1.72 L/s against
a steady flow of 5.0 L/s, a third of the line's own flow; at 0.05 s it is 0.69, at 0.2 s 0.17, and it
is zero on the three closures that never reach vapour pressure at all, which is the control that says
the column is measuring the limit and not the arithmetic. So the 0.24 m trough is a statement about
the reported pressure, and a third of the flow at that instant is accounted for by neither
characteristic. That is what a column-separation model would have to resolve, and it is why what is
here is a limit rather than a model.


## A pocket of air at the valve

The wave above is stopped by a rigid valve, and no real valve is that: a high point traps a bubble, a
line is never bled, a valve seats on air. A pocket is a spring at the end of the column, and whether
it protects the pipe or hurts it depends on how stiff it is compared with the water trying to
compress it. `air_pocket_m3` puts one there: the pipe discharges into a gas volume, the valve takes
water out of it, and `p V^n` holds between the initial state and now. Zero is the rigid valve every
other table here uses.

The same 0.02 s closure on the same 180 m of DN100, with the pocket swept from a tenth of a litre to
twenty:

<!-- air_pocket:start -->
| Pocket (L) | Peak rise (m) | Of the rigid peak | Trough (m) | At vapour |
| ---: | ---: | ---: | ---: | :---: |
| 0 | 81.3 | 100% | -49.9 | yes |
| 0.1 | 81.3 | 100% | 0.24 | yes |
| 0.25 | 81.2 | 100% | 0.24 | yes |
| 0.5 | 86.0 | 106% | 1.10 | no |
| 1 | 77.8 | 96% | 5.26 | no |
| 2 | 55.6 | 68% | 9.63 | no |
| 5 | 30.6 | 38% | 21.25 | no |
| 20 | 12.9 | 16% | 29.28 | no |
<!-- air_pocket:end -->

Three things come out of it, and the middle one is the surprise.

**A pocket has to be big enough to do anything.** Below about a third of a litre it is crushed to
vapour pressure inside the first round trip, the model falls back to the vapour limit, and the peak
is the rigid valve's to within 0.1% - while the trough is still on the vapour line, so the line
still separates. A little air is not the same as a little protection.

**There is a worst size, not just a best one.** At half a litre the peak is above the rigid one: the
pocket is stiff enough to reflect the wave like a dead end and soft enough to swallow the water a
dead end refuses, so the ring runs about a compressed mean instead of about the steady head. That is
the case a designer would never find by asking "does a pocket help?", and it is why the pocket is
swept here rather than quoted at one size.

**Above a litre it works, and fast.** Two litres takes the peak to two thirds of the rigid one, five
to a third, twenty to a sixth, and from a litre up the trough is clear of vapour, which is the part
that matters for a line that would otherwise separate. At that size the peak stops being a wave
problem: it is the column's kinetic energy going into the gas, and it is priced in closed form in the
last table below.

Whether the compression is isothermal or adiabatic is not a detail for a pocket that compresses:

<!-- air_pocket_exponent:start -->
| Pocket (L) | Peak rise, isothermal (m) | Peak rise, adiabatic (m) | Adiabatic - isothermal |
| ---: | ---: | ---: | ---: |
| 0.1 | 81.3 | 81.3 | +0.0% |
| 0.25 | 81.2 | 81.2 | +0.0% |
| 0.5 | 86.0 | 81.2 | -5.6% |
| 1 | 77.8 | 79.4 | +2.1% |
| 2 | 55.6 | 62.0 | +11.5% |
| 5 | 30.6 | 35.4 | +15.8% |
| 20 | 12.9 | 15.2 | +17.5% |
<!-- air_pocket_exponent:end -->

The exponent is worth nothing where the pocket bottoms out on vapour, 2% at a litre, 11% at two and
16 to 18% from five up, because a pocket that is doing its job is one that is actually being
compressed. At half a litre it is the difference between a pocket that helps and one that does not:
isothermal, that pocket lifts the peak 6% above the rigid valve; adiabatic, it bottoms out on vapour
and gives the rigid peak back. Nothing here knows which exponent a real pocket follows - it depends on the wall, the
bubble and how fast it all happens - so both are reported and neither is the answer.

### The closed-form check

On a line short enough that the column moves as one mass, the peak is fixed by energy and not by the
wave: the kinetic energy the column brings is spent compressing the gas against the reservoir head,

    rho L A v^2 / 2 = p0 V0 [ln r - (1 - 1/r)],    r = V0 / V   (isothermal)

which is the classical air-chamber formula. `airpocket.energy_peak_m` solves it by bisection. Nine
runs, three line lengths and three pockets, a 1 ms closure:

<!-- air_pocket_energy:start -->
| Line (m) | Pocket (L) | Peak, characteristics (m) | Peak, energy balance (m) | Difference |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 5 | 5.576 | 5.580 | -0.1% |
| 10 | 20 | 2.681 | 2.670 | +0.4% |
| 10 | 50 | 1.676 | 1.662 | +0.8% |
| 20 | 5 | 8.190 | 8.188 | +0.0% |
| 20 | 20 | 3.870 | 3.842 | +0.7% |
| 20 | 50 | 2.405 | 2.376 | +1.3% |
| 40 | 5 | 12.217 | 12.215 | +0.0% |
| 40 | 20 | 5.630 | 5.571 | +1.0% |
| 40 | 50 | 3.473 | 3.411 | +1.8% |
<!-- air_pocket_energy:end -->

The two agree to under 2% everywhere, and the difference grows as the round trip grows against the
pocket's own period, which is where the rigid-column assumption starts to fail. That is the check
that says the boundary is the classical one rather than something that looks plausible: an error in
the gas law, the continuity sign or the characteristic would not land on this formula at nine points
at once.

## Whether a cavity would even open, asked of the mesh

The Limits used to say a discrete cavity model would not open one on this mesh because the head
crosses vapour pressure inside a single time step. That is a claim about one mesh and it is the kind
of sentence that is easy to write and hard to check, so this checks it: the same fast closure at five
meshes a factor of two apart, with the vapour limit off so the head is free to go where the
characteristics put it.

```bash
python3 -c "from fluidlab import hammer; print(hammer.cavity_mesh_markdown(hammer.cavity_mesh_rows()))"
```
```
<!-- cavity_mesh:start -->
| reaches | time step | steps below vapour | longest run | flow at the first one | most flow while below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 6.00 ms | 115 of 241 | 39 | +0.00 L/s | +0.00 L/s |
| 40 | 3.00 ms | 233 of 481 | 79 | +0.00 L/s | +0.00 L/s |
| 80 | 1.50 ms | 467 of 961 | 158 | +0.00 L/s | +0.00 L/s |
| 160 | 0.75 ms | 933 of 1921 | 316 | +0.00 L/s | +0.00 L/s |
| 320 | 0.38 ms | 1865 of 3841 | 631 | +0.00 L/s | +0.00 L/s |
<!-- cavity_mesh:end -->
```

Two things, and the first one contradicts the sentence that was there. The head does not cross vapour
pressure for a step and come back: it spends **half the trace** below it - 39 consecutive steps at
twenty reaches, 631 at three hundred and twenty, 48 to 49% of the run at every mesh, so the share is a
property of the closure and not of the discretisation. What the mesh does not change is the second
column that matters: the flow at the valve is zero at every step below vapour, because the valve is
shut. A cavity model opens on water still arriving at a node that has reached vapour pressure, and
there is no such step anywhere in this sweep.

So the conclusion the Limits drew is right and the reason it gave was wrong, which is worth saying
plainly: the absence of column separation here is not a mesh artifact, it is that the closure ends the
flow before the head arrives at vapour. The unconstrained trough on this line is -318 m, so a model
that let the head go there would be reporting a pressure no water can have; the vapour limit is what
stands in for the cavity, and the mesh sweep says a cavity model would have nothing to open on.

## What the unsteady term does, and what it does not

The Limits say the friction factor is frozen at its steady value, so the decay the wave section shows
is the decay a steady friction model gives. Brunone's unsteady friction is the obvious next step, and
its local-acceleration half is a term in `dV/dt` that folds straight into the characteristic slope as
`B' = B (1 + k)`. `unsteady_k` is that term, and this is what it does:

```bash
python3 -c "from fluidlab import hammer; print(hammer.unsteady_markdown(hammer.unsteady_sweep()))"
```
```
| Brunone k | first peak rise | peak 2 / peak 1 | peak 3 / peak 2 |
| ---: | ---: | ---: | ---: |
| 0.00 | 455.8 m | 0.862 | 0.882 |
| 0.01 | 460.0 m | 0.863 | 0.882 |
| 0.02 | 464.1 m | 0.864 | 0.883 |
| 0.05 | 476.6 m | 0.866 | 0.885 |
```

It raises every peak - 1.8% at k = 0.02, 4.6% at 0.05 - and leaves the decay ratio where it was,
moving it the wrong way in the third figure. That is not an implementation slip: the
local-acceleration term is reactive, so it acts as added inertia on the column and gives back the
energy it stores. What actually damps a real line was said to be the other half of Brunone's term,
the convective part in `a dV/dx`, and Zielke's weighted history of the wall shear; the subsection
below puts the convective half in and measures it, and it is not the carrier.

So the knob is in and the honest reading is that it does not fix the decay, which is worth saying
because the alternative is a coefficient that looks like unsteady friction and quietly raises the
answer.

### The same term, put in the way the paper writes it

Brunone's own form does not fold anything into the slope. It multiplies the friction factor,

```
f = fs [1 + (k D / (|V| V)) (dV/dt - a dV/dx)]
```

so the convective half in `a dV/dx` is in it as well, and the term is dissipative in form rather than
reactive. `unsteady_model="brunone"` is that form: both derivatives from the previous step, the
centred difference for `dV/dx`, and the factor held at zero wherever the expression would make it
negative, because a negative friction factor is not a physical object. Both models, same line, same
closures:

<!-- unsteady_model:start -->
| model | Brunone k | peak rise | peak 2 / peak 1 | peak 3 / peak 2 | ringing period |
| --- | ---: | ---: | ---: | ---: | ---: |
| impedance | 0.00 | 455.80 m | 0.8617 | 0.8818 | 0.480 s |
| impedance | 0.01 | 459.95 m | 0.8626 | 0.8825 | 0.480 s |
| impedance | 0.02 | 464.11 m | 0.8636 | 0.8831 | 0.480 s |
| impedance | 0.05 | 476.58 m | 0.8663 | 0.8850 | 0.480 s |
| brunone | 0.00 | 455.80 m | 0.8617 | 0.8818 | 0.480 s |
| brunone | 0.01 | 455.77 m | 0.8615 | 0.8817 | 0.480 s |
| brunone | 0.02 | 455.75 m | 0.8614 | 0.8816 | 0.480 s |
| brunone | 0.05 | 455.67 m | 0.8610 | 0.8812 | 0.480 s |
<!-- unsteady_model:end -->

Two things follow, and the second one is a correction to this file. The two ways of putting the same
published term into the same solver are not the same model: at k = 0.05 the impedance folding raises
the peak by 20.8 m, 4.6%, while the paper's form moves it by 0.13 m, three hundredths of a percent.
The ringing period is 0.480 s in every row, so neither is changing the wave speed, and the two
disagree about the peak because one adds inertia to the column and the other adds loss to it.

And the convective half does not supply the damping either. The decay ratio moves from 0.8617 to
0.8610 across the whole coefficient range, seven parts in ten thousand, against the impedance form's
0.8663 - which is the wrong way. So what this file said, that the damping lives in the convective part
and in Zielke's history, is half wrong now that the convective part is in and measured. What is left
is Zielke's weighted history of the wall shear, which is still not here, and that is what the Limits
entry says.

## The friction factor, frozen and not

The module docstring said the friction was Darcy-Weisbach "at the local flow" and the Limits said it
was "frozen at its steady value". Both sentences were in the file and only one was true: the
resistance was computed once from the steady flow and used at every node and every step. It is an
option now - `friction="local"` takes the factor at the flow each characteristic is drawn from - and
this is what the choice is worth on the same line, the same closures.

```bash
python3 -c "from fluidlab import hammer; print(hammer.friction_model_markdown(hammer.friction_model_rows()))"
```
<!-- friction-model:start -->
| closure | friction factor | peak rise | trough | peak 2 / peak 1 | peak 3 / peak 2 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5 ms | frozen | 456.69 m | -320.1 m | 0.860 | 0.880 |
| 5 ms | local | 456.66 m | -319.9 m | 0.859 | 0.878 |
| 20 ms | frozen | 455.80 m | -319.8 m | 0.862 | 0.882 |
| 20 ms | local | 455.75 m | -319.5 m | 0.860 | 0.880 |
| 50 ms | frozen | 453.95 m | -319.1 m | 0.866 | 0.885 |
| 50 ms | local | 453.86 m | -318.8 m | 0.864 | 0.882 |
<!-- friction-model:end -->

Almost nothing. The first peak moves by 0.03 to 0.09 m, which is 0.02% of a 456 m rise, and the decay
ratios by 0.002, always in the same direction: taking the factor at the local flow damps a little
more, because the frozen factor is the one for the steady flow while the trace spends its time well
above it. The mechanism is why the difference is so small: the resistance enters as `f |Q| Q`, so a
factor taken at the peak flow is already close to the factor the trace would use on average, and the
line rings about the same mean.

So the sentence that was true is the Limits one, and the docstring was the claim the code did not
produce. It says so now. What is left of the decay gap is the same as before this section: the
convective half of Brunone's term and Zielke's wall-shear history, neither of which is here.

## What a parabola costs when the datasheet has a table

The Limits have said since the first version that the pump curve is a parabola through three points,
not a manufacturer's table. `TablePump` is the table: a handful of measured flows and heads,
interpolated monotonically (Fritsch-Carlson), so it can be handed to `operating_point` wherever a
`Pump` can. The question worth asking is what the parabola costs when the curve it is fitted to is not
one.

A real centrifugal curve droops towards run-out more than a parabola does. So build one: the parabola
plus a `k (q/q_bep)^4` term, which leaves the low-flow end alone and bends the high-flow end down. The
shape is assumed, which is why `k` is swept rather than picked - the answer that matters is how far the
operating point moves, not what one particular curve says. Each row fits the shipped parabola through
three points of the table (shut-off, the best efficiency flow, and 1.5 times it, which is what a
datasheet gives you) and then solves the same system twice.

```bash
python3 -c "from fluidlab import bench; print(bench.md_pump_table(bench.pump_table_case()))"
```

<!-- pump_table:start -->
| curve droop k | fit error at BEP | flow, table | flow, fitted parabola | flow error | shaft power, table | shaft power error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | +0.000 m | 13.08 L/s | 13.08 L/s | +0.02% | 5814 W | +0.07% |
| 0.02 | -1.125 m | 12.62 L/s | 12.44 L/s | -1.43% | 5229 W | -3.92% |
| 0.04 | -2.250 m | 12.24 L/s | 11.88 L/s | -2.97% | 4812 W | -7.51% |
| 0.08 | -4.500 m | 11.66 L/s | 10.95 L/s | -6.07% | 4253 W | -13.47% |
<!-- pump_table:end -->

The first row is the check on the machinery: with `k = 0` the table *is* the parabola, and the two
solutions agree to 0.02% of flow, which is the interpolation error and nothing else. After that the
gap opens with the droop. At a 4% droop the fitted parabola is 2.3 m low at the best efficiency point
and puts the operating flow 3.0% below where the table does; at 8% it is 6.1% below on flow and 13.5%
below on shaft power.

Two things follow. A parabola fitted to three datasheet points is a good model of a curve that is
nearly parabolic and a poor one of a curve that droops, and the direction of the error is the same
either way: it under-reads the flow and under-reads the power, so a motor sized on the fit is sized
small. And the size of the error is the reason `TablePump` exists at all - if the manufacturer gives
you a table, there is no reason to fit anything to it.

## The network

A second fixed-head source is a node whose head is known and whose flow is not, which is the opposite
of every other node, and the solver takes one source. Rather than rebuild it, `solve_extra_sources`
swaps which quantity is unknown: the second source is an injection, and the injection is bisected
until the head it produces is the head it has. The head at a node rises monotonically with what is
injected there, so the bracket always holds the answer, and every solve in the loop is the solver the
package already had.

```bash
python3 -c "import bench; print(bench.md_second_source(bench.two_source_rows()))"
```
```
<!-- second-source:start -->
| second source head | what it does | injection | junction head | A to J | J to B |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4.0 m | absorbs | -0.1750 L/s | 4.14 m | 2.1750 L/s | 0.1750 L/s |
| 7.0 m | supplies | +0.3561 L/s | 6.51 m | 1.6439 L/s | -0.3561 L/s |
| 12.0 m | supplies | +1.0301 L/s | 8.67 m | 0.9699 L/s | -1.0301 L/s |
<!-- second-source:end -->
```

The same network with the second reservoir held at three heads: at 4 m it is below the junction the
first source produces and it absorbs, at 7 m it supplies and the leg between it and the junction
reverses, and at 12 m it is above the primary source and the junction rises to 8.67 m with most of the
demand coming from the new source. The junction head sits between the two source heads in every row,
which is what a passive network does. The check is the line between two reservoirs: with nothing else
on it the injection is `fixed_head_flow` of the head difference, to seven figures.


Six pipes, two loops, 10 L/s drawn across four nodes:

<!-- network:start -->
| Pipe | Flow (L/s) | Velocity (m/s) | Head loss (m) |
| --- | ---: | ---: | ---: |
| S-A | 10.00 | 1.22 | 1.73 |
| A-B | 2.75 | 0.55 | 0.36 |
| B-C | 0.75 | 0.15 | 0.04 |
| C-A | -2.22 | 0.61 | 0.40 |
| A-D | 2.02 | 0.56 | 0.51 |
| C-D | 0.98 | 0.27 | 0.11 |

| Node | Head (m) | Demand (L/s) |
| --- | ---: | ---: |
| S | 0.00 | 0 |
| A | -1.73 | 3 |
| B | -2.08 | 2 |
| C | -2.13 | 2 |
| D | -2.23 | 3 |
<!-- network:end -->

![The looped network, flows and heads](figures/network.png)

The solver reports the two residuals that make a flow distribution a solution - continuity at every
node and head balance round every loop - and both are in the check table below.

## A second reservoir, which the solver cannot hold

The network above has one fixed-head source, and the Limits say the solver assumes that. This is that
assumption priced. A junction takes 6 L/s through a 200 m DN80 main from a 20 m reservoir, and a
second reservoir sits on it through 150 m of DN65. Two fixed heads and one unknown junction head is a
single scalar equation - the flow into the junction falls monotonically as its head rises - so it is
solved here by bisection rather than by the network solver, which has one source slot and no way to
express the second reservoir at all. The comparison is against the only thing the package can do with
this line: put the whole demand on the main from A.

<!-- two_source:start -->
| second reservoir | junction head, both | junction head, one source | error | flow from B | share of demand |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 m | 6.21 m | 16.24 m | +10.03 m | -5.93 L/s | -98.8% |
| 5 m | 8.91 m | 16.24 m | +7.33 m | -4.64 L/s | -77.3% |
| 10 m | 11.81 m | 16.24 m | +4.43 m | -3.07 L/s | -51.1% |
| 15 m | 15.18 m | 16.24 m | +1.06 m | -0.85 L/s | -14.2% |
| 19 m | 18.20 m | 16.24 m | -1.96 m | 1.96 L/s | 32.7% |
<!-- two_source:end -->

Both directions are wrong and they are large. With the second reservoir at ground level it is a sink,
not a source: the junction head collapses to 6.21 m because the main is now passing the demand plus
the 5.93 L/s draining into B, and the single-source model reports 16.24 m, more than ten metres of
head that the line does not have. With the second reservoir at 19 m it is a genuine supply, 1.96 L/s
of the demand, and the model reports a junction head 1.96 m below the true one - the conservative
direction, but still a metre and a half of pump head on a line this short.

The one place the assumption is exact is worth noticing: the single-source answer is right exactly
when the second reservoir's head equals that answer, because that is the head at which the second
reservoir passes no flow. Nothing in the model can find that point, and it moves with the demand.

## Filling and draining

<!-- transient:start -->
| Step (s) | Fill time to 4 m (s) | Points |
| ---: | ---: | ---: |
| 10.00 | 843.0 | 86 |
| 5.00 | 843.0 | 170 |
| 2.50 | 843.0 | 339 |
| 1.25 | 843.0 | 676 |
<!-- transient:end -->

![Tank filling, and a laminar drain against the closed form](figures/tank.png)

The fill integrates the level with the flow the pump and pipe give at that level. The drain is a
separate check: a 0.1 m tank draining through 124 m of 8 mm tube stays below Re = 1000 for the whole
run, which is what makes Hagen-Poiseuille the right law, and the simulated level then has to follow
`h0 exp(-t/tau)` with the tau the pipe's own geometry predicts.

## The page

`docs/index.html` is one self-contained file - the four figures are inlined, so it opens with no
server and no network. `python bench.py` writes it; `tools/screenshot_page.sh` renders the image
below if you want it again.

![The rendered page](results/page.png)

## What was checked

<!-- verification:start -->
| Check | Measured | Unit | How it was measured |
| --- | ---: | --- | --- |
| laminar friction factor against 64/Re | 0 | - | absolute difference, Re = 500 to 2200 |
| Colebrook root, 1/sqrt(f) + 2 log10(e/3.7D + 2.51/(Re sqrt f)) | 8.882e-16 | - | worst residual over 20 (roughness, Re) pairs |
| Swamee-Jain against the Colebrook root | 3.122 | % | worst relative difference; it is only the Newton start |
| operating point: pump head minus system head | 1.645e-09 | m | at the returned flow |
| network continuity at every node | 4.337e-19 | m3/s | flow in minus flow out minus demand |
| network head balance around both loops | 2.116e-11 | m | sum of head changes round the closed loop |
| parallel split against an independent bisection | 3.868e-13 | L/s | two pipes S-T, solver against a bisection on equal head loss |
| tank fill time, RK4 at dt = 10 s against dt = 1.25 s | 4.474e-04 | s | same model, two step sizes |
| tank fill time, Euler at dt = 10 s against RK4 at dt = 1.25 s | 0.1796 | s | what the integrator is worth on the same model |
| tank fill, volume delivered against level rise | 9.422e-07 | % | trapezoid of flow against tank area times level change |
| water-hammer period against 4L/a | 0 | s | valve head peak to peak, 0.02 s closure on 180 m of DN100 steel |
| first peak against Joukowsky a dv/g | 0.861 | % | method of characteristics, 80 reaches, against the closed form |
| first peak, 20 reaches against 200 | 0.0172 | m | the same closure on two grids; dx = L/n and dt = dx/a |
| laminar drain against h = h0 exp(-t/tau) | 1.604e-09 | % | tau from Hagen-Poiseuille, 3000 s of drain at dt = 5 s |
| pocket peak against the air-chamber energy balance | 1.823 | % | nine runs on 10, 20 and 40 m lines, where the column moves as one mass |
| pocket gas law, p V^n against its initial value | 7.886e-16 | - | worst relative spread over every step of every pocket run |
| pocket volume balance, flow integral against volume change | 6.852e-17 | m3 | integral of q_in - q_out against the gas volume it displaced, on the runs that never reach vapour |
| a vanishing pocket against the rigid valve | 0.04203 | m | 0.1 L against no pocket at all, on the same closure |
| water table at 20 C against the shipped WATER_20C | 0.2994 | % | published 20 C viscosity row against the constant the package carries |
<!-- verification:end -->

## Where the switch is a step

`friction_factor` changes law at Reynolds 2300: below it `64/Re`, above it Colebrook. Nothing is
interpolated, so the friction factor jumps as the flow crosses 2300, and a design near the boundary
inherits the jump. On a DN20 pipe, with points either side of both boundaries:

<!-- transition:start -->
| Flow (L/s) | Reynolds | Regime | f, step model | f, blended | Gradient, step (m/m) | Gradient, blended (m/m) |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 0.0228 | 1380 | laminar | 0.04638 | 0.04638 | 0.00049 | 0.00049 |
| 0.0343 | 2070 | laminar | 0.03092 | 0.03092 | 0.00073 | 0.00073 |
| 0.0380 | 2298 | laminar | 0.02785 | 0.02785 | 0.00082 | 0.00082 |
| 0.0381 | 2302 | band | 0.04898 | 0.02785 | 0.00144 | 0.00082 |
| 0.0522 | 3150 | band | 0.04480 | 0.03590 | 0.00247 | 0.00198 |
| 0.0662 | 3996 | band | 0.04204 | 0.04200 | 0.00372 | 0.00372 |
| 0.0663 | 4004 | turbulent | 0.04202 | 0.04202 | 0.00374 | 0.00374 |
| 0.0993 | 6000 | turbulent | 0.03801 | 0.03801 | 0.00759 | 0.00759 |
| 0.1656 | 10000 | turbulent | 0.03399 | 0.03399 | 0.01886 | 0.01886 |
<!-- transition:end -->

Two things are worth reading. The first is the size: 0.1% more flow takes the friction factor from
0.02785 to 0.04898, 76% higher, so the head loss per metre jumps by 76% for a change in flow no
instrument would see. Part of that is the step and part is Colebrook being used below the Reynolds
where it is valid - it is a turbulent correlation and 2300 is not turbulent - which is the honest
description of what a step model does at its own boundary. The second is the band: from 2300 to 4000
the blended column climbs from 0.0279 to the same turbulent value, and outside the band the two
models are identical, so nothing above changes.

`transition="smooth"` is not a transition model, and the Limits say so: a real transition depends on
how disturbed the flow is, not on Reynolds alone, so the blend removes the discontinuity and puts
nothing physical in its place. What it is good for is a design that has to sit in the band - a DN20
instrumentation or dosing line at a few hundredths of a litre per second - where the step model's
answer depends on which side of 2300 the pump curve happens to land. Every other case in this README
is turbulent at 2300 several times over, so the choice does not reach them.

## Where the switch is placed, on a line that sits in the band

The section above says the step model's answer "depends on which side of 2300 the pump curve happens
to land". That is the whole of the sensitivity, and it is measurable rather than arguable: put the
switch at each Reynolds a real transition wanders over and solve a line for its flow at a fixed head.
`fixed_head_flow` does the solve by bisection, which is deliberate - a Newton step taken across the
step in `f` converges to whichever side it happens to land on.

A DN20 line, 30 m long, at two heads: 0.030 m, which sits inside the jump the step makes, and 0.150 m,
which is the control.

```bash
python -c "import bench; print(bench.md_placement(bench.placement_case()))"
```
```
<!-- placement:start -->
| Head (m) | Switch placed at Re | Flow (L/s) | Reynolds | The law it landed in |
| ---: | ---: | ---: | ---: | --- |
| 0.030 | 1500 | 0.0308 | 1858 | turbulent |
| 0.030 | 1800 | 0.0308 | 1858 | turbulent |
| 0.030 | 2000 | 0.0331 | 2000 | laminar |
| 0.030 | 2300 | 0.0381 | 2300 | turbulent |
| 0.030 | 3000 | 0.0466 | 2817 | laminar |
| 0.030 | 4000 | 0.0466 | 2817 | laminar |
| 0.030 | blended | 0.0408 | 2467 | turbulent |
| 0.150 | 1500 | 0.0783 | 4731 | turbulent |
| 0.150 | 1800 | 0.0783 | 4731 | turbulent |
| 0.150 | 2000 | 0.0783 | 4731 | turbulent |
| 0.150 | 2300 | 0.0783 | 4731 | turbulent |
| 0.150 | 3000 | 0.0783 | 4731 | turbulent |
| 0.150 | 4000 | 0.0783 | 4731 | turbulent |
| 0.150 | blended | 0.0783 | 4731 | turbulent |
<!-- placement:end -->
```

At 0.030 m of head the placement decides the answer outright. With the switch at 1500 or 1800 the
line solves turbulent at 1858 and passes 0.0308 L/s; at 2000 it is still turbulent, at 2000, and
passes 0.0331; at 2300, 0.0381; and at 3000 or 4000 the laminar branch can reach the head, so the
solve lands laminar at 2817 and the same pipe passes 0.0466 L/s. That is 51.6% between the lowest and
the highest, on a line whose geometry never changed and whose head never changed - the switch, which
is a modelling choice and not a measurement, is doing all of it. The blended model gives 0.0408 L/s,
inside the spread and equal to none of the step answers, which is the honest picture of a model that
interpolates a transition nobody has characterised.

At 0.150 m the control is flat: every placement, blended or step, gives 0.0783 L/s, because the
operating Reynolds is 4731 and no switch in the band is anywhere near it. That is what makes the
0.030 m row a measurement of the switch rather than of the solver: the same solver, the same pipe,
the same bisection, and the only difference is whether the operating point is inside the jump.

So the Limits sentence has a size now. A line sized to sit in the band - a DN20 dosing or
instrumentation line at a few hundredths of a litre per second - carries 52% of uncertainty in its
flow that no amount of mesh, tolerance or care will remove, because it is not numerical: it is the
friction law's own discontinuity. The way out is not a finer solve but a measured regime, and the
section above is right that the blend only hides the question.

## One temperature per solve, and what a cooling line costs it

The Limits say nothing here models "a temperature that varies along the pipe: one temperature per
solve, applied to every node". A pipe losing heat through a fixed wall conductance settles on an
exponential profile, so the water's temperature is not the arithmetic mean of the ends, and the
friction gradient - which goes as viscosity to a power - is not linear in it either. This is what that
assumption is worth.

```bash
python3 -c "import bench; print(bench.temperature_profile_markdown(bench.temperature_profile_rows()))"
```
```
| line length | outlet temperature | distributed | at the inlet | at the outlet | at the mean of the two |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 m | 72.9 C | 1.682 m | -0.2% | +0.2% | -0.0% |
| 50 m | 52.1 C | 8.499 m | -1.3% | +1.3% | -0.2% |
| 200 m | 24.9 C | 35.126 m | -4.5% | +3.2% | -2.0% |
```

The distributed answer is the sum of `head_loss` over forty slices, each with its own `water(t)`. On a
200 m line cooling from 80 C to 24.9 C the single-temperature solve at the arithmetic mean is 2.0%
low on the friction head. The mean is wrong in the direction that matters, because the friction
gradient is convex in temperature: the cold half of the line costs more per metre than the hot half,
and a mean taken in temperature weights the two equally.

The error is nothing on a short line and only becomes a design number past the cooling length, which
is the honest scope of the assumption - one temperature per solve is fine for the lines the rest of
this package models and wrong for a long hot main. If a single number has to be chosen, the outlet
temperature is the safe one: it over-predicts the head the pump needs by 3.2% where the inlet
temperature under-predicts it by 4.5%.

## The quasi-steady tank, and the size at which that stops being true

The transient model solves the pipe's operating point at each level and integrates the level with the
flow, which assumes the column accelerates as fast as the level changes. The column has its own time
constant, `L A_pipe / (g A_tank)`, and on the bracket's tank it is four milliseconds against a fill
that takes fourteen minutes. On a standpipe it is eleven seconds against a fill that takes one, and
that is the case the assumption does not survive:

<!-- inertia:start -->
| case | tank | pipe | column time constant | quasi-steady fill | with inertia | difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| the bracket's tank | 2000 mm | 60 m | 0.004 s | 842.99 s | 843.49 s | +0.06% |
| a 150 mm tank | 150 mm | 100 m | 1.249 s | 5.82 s | 6.50 s | +11.72% |
| a 50 mm standpipe | 50 mm | 100 m | 11.242 s | 0.65 s | 1.26 s | +94.43% |
<!-- inertia:end -->

The same comparison on the draining side, timed from 4 m down to 50 mm:

<!-- drain:start -->
| case | column time constant | quasi-steady, 4 m to 50 mm | with inertia | difference |
| --- | ---: | ---: | ---: | ---: |
| the bracket's tank | 0.004 s | 6167.00 s | 6157.71 s | -0.15% |
| a 150 mm tank | 1.249 s | 45.50 s | 40.12 s | -11.82% |
| a 50 mm standpipe | 11.242 s | 4.50 s | 5.67 s | +26.00% |
<!-- drain:end -->

Draining carries the same sign rule and one more turn of it. Where the time constant is short against
the drain, the column keeps flowing while the level falls, so inertia makes the drain faster: 0.15% on
the bracket's tank and 12% on a 150 mm one. Where the constant is longer than the drain itself - the
standpipe, 11 s against 4.5 s - the column never gets going and inertia makes it slower, by 26%. Both
are the same physics, and which one you get is the ratio of the time constant to the time the tank
takes, which is the same ratio the fill table turns on.

The direction is always the same - the column lags, so the fill is slower than the quasi-steady model
says - and the size of it is the time constant against the fill time. On the bracket's tank that ratio
is one to two hundred thousand and the answer is right to 0.06%. On a 150 mm tank the constant is
1.25 s and the error is 12%. On a 50 mm standpipe the constant, 11 s, is longer than the fill the
quasi-steady model predicts, so the model is out by 94%: it says 0.65 s and the water takes 1.26 s,
because the column spends the whole fill accelerating.

So the assumption in the Limits is not a property of the model, it is a property of the tank. The
number to check is `L A_pipe / (g A_tank)` against the fill time, and the model carries it as
`fill_inertial`, which is the same integrator with the momentum equation added and the same pump and
loss functions underneath.

## Limits

Steady, incompressible, single-phase water. The filling and draining model is quasi-steady: the
pipe's flow is solved at each level and the level is integrated, so that model has no water hammer and
no inertia in the column. The inertia is priced in the section above, as `fill_inertial`: it costs
0.06% on the bracket's tank, where the column's time constant is 4 ms against a 843 s fill, 12% on a
150 mm tank, and 94% on a 50 mm standpipe, where the column never finishes accelerating. The draining
side is priced the same way, and it needed the same care: time to empty is not a finite number for
either model, because the flow goes laminar as the level falls and the level then decays
exponentially, so the comparison is timed to a stated level. The wave is solved separately, by characteristics, in `fluidlab/hammer.py`:
a reservoir-pipe-valve line with the closure on the valve, which reproduces the Joukowsky peak
(81.3 m against the 80.6 m bound), rings at 4L/a to the closed form, and gives the trough the bound
cannot. What that solution does not have is the dissipative half of unsteady friction - the Darcy-Weisbach
factor is frozen at its steady value, so the decay it shows is the decay a steady friction model
gives, and the section above measures what freezing it is worth by taking it at each node's own flow
instead: 0.02% on the peak and 0.002 on the decay ratio, so the frozen factor is not the gap, and the section above measures what happens when Brunone's local-acceleration term is added:
every peak rises by up to 4.6% and the decay ratio does not move, because that term is reactive. The
convective half is in now, in the form Brunone's paper writes (`unsteady_model="brunone"`), and the
section above measures it: it moves the peak by 0.03% and the decay ratio by seven parts in ten
thousand, so the convective part is not where the damping lives either. What is left is Zielke's
weighted history of the wall shear, which is not here.
It also has no column separation. What it has is a vapour-pressure limit (`vapour_limit=True`, the
sixth column of the table above): the head is held at vapour pressure wherever the unconstrained
solution would go below it, which turns the -49.9 m trough into 0.24 m without moving the peak. That
is a limit on the reported pressure, not a model of what separates - no cavity volume, no collapse
shock, and the flow at a limited node keeps the value the unconstrained characteristics gave it, so
head and flow there solve neither characteristic. The section above now says how much that costs: the
two characteristics demand flows that differ by up to 1.72 L/s on the fastest closure here, a third of
the line's 5.0 L/s, and by nothing at all on the closures that never reach vapour pressure. An air pocket at the valve is a different thing and
is modelled as one (`air_pocket_m3`, the section above): one lumped gas volume with a polytropic
exponent, at the valve and nowhere else, no air distributed along the line, no bubble that travels
with the flow, and no dissolution. Where the gas would expand past vapour pressure the model stops
being a pocket and holds the head at vapour, which is the same limit as above - the pocket table
says which runs hit it. A discrete cavity model would not open one here, and the section above
measures why instead of asserting it: on a fast closure the head at the valve spends half the trace
below vapour pressure - 39 consecutive steps at twenty reaches, 631 at three hundred and twenty, 48 to
49% of the run at every mesh - but the flow at that node is zero at every one of those steps, because
the valve is shut. There is no step in which the pipe is still delivering water towards a node at
vapour pressure, which is what a cavity opens on. The earlier version of this paragraph said the
crossing happened inside a single time step; the mesh sweep shows that is not what the code does, and
the conclusion stands on the flow and not on the timing. That is why what is here is the limit and not
the model. The pump curve's parabola and the missing fittings database are unchanged by any of
this. Minor losses are whatever `K` you supply; there is no fittings
database, and the section above prices that: on the pump case every fitting together is worth about 10%
of the flow, so a K guessed to within a factor of two moves the answer by a few percent. The pump curve is a
parabola through three points, not a manufacturer's table; `TablePump` interpolates a table instead,
and the section above prices the parabola: with a 4% droop at the best efficiency point the fit puts
the operating flow 3.0% low and the shaft power 7.5% low, and at 8% of droop, 6.1% and 13.5%. The suction side has an NPSH check now
(`fluidlab/npsh.py`, the section above): available NPSH from atmospheric and vapour pressure less the
lift and the suction losses, required NPSH as a `k q^2` parabola through one rated point, and the flow
where they meet. That is a margin, not a cavitation model - no head drop, no noise, no erosion, and
the requirement is assumed rather than measured: the exponent of its power law
  is swept in the section above, and at 1.5x rated flow it is worth a factor of 2.25 in what the
  pump needs while moving this line's cavitation flow by 2%, because the margin crosses zero near
  the rated point every shape passes through. The network solver takes one fixed-head source directly; a second one is priced in the section
above (`solve_extra_sources`), which bisects its injection until the head it produces is the head
it has - a line between two reservoirs reproduces `fixed_head_flow` to seven figures. Demands can be fixed or
pressure-dependent: `solve_pdd` iterates an emitter's `k sqrt(h)` against the heads the network
produces, and the section above measures what it costs to ignore - on one emitter rated 3 L/s at 10 m
the fixed-demand model is 9% low at a 15 m source and 24% high at an 8 m one. Properties are those of water at 20 C unless the caller passes another `Fluid`: `fluidlab/water.py`
carries the published density and viscosity table from 0 to 100 C and `water(t)` returns that
fluid, and the section above prices what holding them at 20 C costs - 6.5% of friction head and
1.4% of pump flow across 20 to 80 C, but a third of a suction line's capacity, because the vapour
pressure rises twentyfold while the viscosity falls by half. Nothing here models dissolved gas,
boiling, or a temperature that varies along the pipe: one temperature per solve, applied to every
node. The section above prices the last of those: on a 200 m line cooling from 80 C to 25 C the
single-temperature solve at the arithmetic mean is 2% low on the friction head, nothing on a short
line, and the outlet temperature is the conservative single number if one has to be chosen. The laminar-turbulent switch is a step at
Re = 2300 by default, which is worth a 76% jump in friction factor on a DN20 pipe (measured in the
transition section above); `transition="smooth"` blends the two laws across 2300 to 4000 in log
Reynolds, and that blend is continuous but no more physical than the step, because a real transition
depends on how disturbed the flow is and neither model contains that. `laminar_limit` moves the switch,
and the section above prices where it sits: on a DN20 line whose head falls inside the jump, placing
it anywhere from 1500 to 4000 changes the flow by 51.6%, against 0.000% on the same line at a head well
above the band.

## Layout

```text
fluidlab/        the nine modules
tests/           112 unittest checks
bench.py         every number, figure and table in this README
figures/         regenerated by bench.py
results/         bench.json, regenerated by bench.py
docs/            the rendered page, regenerated by bench.py
```
