# Conformal metal: cost to equal error

Conformal (Dey-Mittra) PEC in openEMS, as an operator extension that only changes the
equivalent-circuit values of the cut cells: it runs on every engine, the Metal one included, with no
kernel change. Opt in per metal property (`Conformal` attribute 1) or for all metal
(`OPENEMS_CONFORMAL=1`). Without it, results are bit-identical to the plain build
(`perf/validate.sh`, 26 cases).

All runs: Metal engine, M4 Max, branch `algo/m4max` at 105e97e on `perf/m4max` 01104a8.
Wall times include setup.

## The method

- An edge partly inside metal, free fraction f: C/f and G/f (its voltage is E over the free length).
  Below f = 0.02 the edge is PEC.
- A face partly inside metal, free area a: L·a and R·a, with a floored at 0.2 so the cut cells stay
  stable at a usable timestep.
- Fractions: each edge by 9 points and bisection of each metal crossing (1/2048 of a cell); each
  face as the mean of 8 such lines.
- Timestep: the largest eigenvalue of C⁻¹KᵀL⁻¹K over the nodes within 2 lines of a cut cell, by
  power iteration; dt = 0.85 · 2/√λ. About 0.8 of the plain mesh timestep where the cut cells set
  it, against 0.52 for Rennings' bound on the changed values.
- Edges and faces in a lumped port are left alone.

## Results

### Sphere and off-grid box cavities (closed-form resonances, max error over the lowest modes)

| h (mm) | sphere staircase | sphere conformal | box staircase | box conformal |
|---|---|---|---|---|
| 2   | 7.1e-2  | 1.0e-2 | n/a    | 1.1e-2 |
| 1   | 4.0e-2  | 4.1e-3 | 5.5e-2 | 1.4e-3 |
| 0.5 | 1.96e-2 | 2.3e-3 | n/a    | 3.4e-4 |

Staircase converges at first order. Conformal is second order on the box and between first and
second order on the sphere (the 0.2 face floor). For 1% error the staircase sphere needs h ≈ 0.25 mm,
while conformal gets there at 2 mm: 8x finer in each direction and in time, about 3000x the
cell-steps.

### Round-wire dipole against Hallén method of moments (946.7 MHz ± 0.5%)

| h (mm) | staircase f_res | conformal f_res | staircase wall | conformal wall |
|---|---|---|---|---|
| 0.5   | −14.7% | −0.10% | 4.1 s | 3.9 s |
| 0.25  | −0.25% | −0.32% | 15.5 s | 17.3 s |
| 0.125 | −2.8%  | −0.79% | 131 s | 95 s |

Conformal sits within the reference's own uncertainty at every mesh. Staircase is not monotone: its
wire radius depends on where the mesh lines fall, so 0.25 mm landing close is luck.

### Loretta spring helix (915 MHz, round wire 0.4 mm, Metal engine)

| h (mm) | staircase f_res | conformal f_res | cells | staircase wall | conformal wall (setup) |
|---|---|---|---|---|---|
| 0.5  | 883   | 958   | 1.5 M  | n/a | 14 s (4 s) |
| 0.35 | 916   | 969   | 2.0 M  | n/a | 21 s (6 s) |
| 0.2  | 941   | 977   | 3.2 M  | 31 s | 37 s (11 s) |
| 0.14 | 954   | 980.5 | 5.3 M  | 153 s | 165 s (22 s) |
| 0.1  | 964   | 982.5 | 9.8 M  | 275 s | 305 s (49 s) |
| 0.07 | 970   | n/a   | 18.5 M | 618 s | n/a |

Both converge to about 985 MHz (extrapolated, ± 5 MHz), staircase from far below. Conformal at 0.2 mm
(−0.8%, 37 s) is closer than staircase at 0.07 mm (−1.5%, 618 s): 17x less wall time.
Staircase meshes below 0.2 mm need `loretta_helix.py`'s patch of `Scene.finish`, which otherwise
floors the mesh at 0.2 mm.

Stability: helix runs of 500,000 steps (10x the normal length) with no end criterion decay to
−110 dB with no late growth. Every dipole and helix run logs its energy decay and flags any regrowth.

## Limits

- Cartesian meshes only; cylindrical falls back to staircase with a warning.
- METAL properties only. Conducting sheets (the loretta flex traces) are not covered.
- Setup is CPU work: 49 s of 354 s on the 9.8 M cell helix.
- A metal feature narrower than an eighth of a cell edge may be missed by the fill sampling.

## Reproduce

    perf/physics/sphere.py --shape sphere|box --h 1 [--conformal]
    perf/physics/dipole.py --h 0.5 [--conformal]
    perf/physics/loretta_helix.py --h 0.2 [--conformal] [--long 500000]

Run with `DYLD_LIBRARY_PATH` set inside the job script: macOS strips it from a process started
through `/bin/bash`, so `perf/guard.sh` cannot pass it on.
