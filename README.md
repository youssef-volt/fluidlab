# FluidLab

Size a water pipe two ways - the diameter that gives the velocity you asked for, and the pump that
lands where the pipe actually puts it - then solve the network the pipe belongs to. Every number here
is recomputed by `bench.py`, and every model has a closed-form check beside it.

![Pump curve, system curve and the operating point they share](figures/pump.png)

## Reproduce it

Requires Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
python bench.py                                  # figures, tables, docs/index.html
python -m unittest discover -s tests -v          # 18 checks
```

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

## The network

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
| laminar drain against h = h0 exp(-t/tau) | 1.604e-09 | % | tau from Hagen-Poiseuille, 3000 s of drain at dt = 5 s |
<!-- verification:end -->

## Limits

Steady, incompressible, single-phase water. Transients are quasi-steady: the pipe's flow is solved at
each level and the level is integrated, so there is no water hammer, no inertia in the column, and no
surge. Minor losses are whatever `K` you supply; there is no fittings database. The pump curve is a
parabola through three points, not a manufacturer's table, and there is no NPSH or cavitation model,
so a suction-side design is out of scope. The network solver assumes one fixed-head source and known
demands; it does not solve for pressure-dependent demand. The laminar-turbulent switch is a step at
Re = 2300, not a transition model.

## Layout

```text
fluidlab/        the four modules
tests/           18 unittest checks
bench.py         every number, figure and table in this README
figures/         regenerated by bench.py
results/         bench.json, regenerated by bench.py
docs/            the rendered page, regenerated by bench.py
```
