# Benchmark log

Metal engine, `benchmark/bench.py` cases, MC/s after the engine's tile trials, median of 3
interleaved runs. "kept" = passed the gate and faster; "dropped" otherwise.

## 0. Baseline engines (master 6890c3a, one run each, machine not yet gated)

| case | size | gpu (Metal) | cpu | multithreaded (default) |
|---|---|---:|---:|---:|
| ideal | S/M/L | 5757 / 6276 / 5202 | 4523 / 4378 / 4532 | 2424 / 3388 / 2849 |
| pml | S/M/L | 4085 / 5309 / 4703 | 1697 / 2492 / 1511 | 513 / 648 / 460 |
| inhomogeneous | S/M/L | 4615 / 4632 / 4634 | 1491 / 2264 / 3056 | 508 / 711 / 892 |
| dispersive | S/M/L | 4368 / 4539 / 4080 | 2390 / 2665 / 3123 | 55 / 62 / 59 |
| antenna | S/M/L | 4106 / 4638 / 4771 | 1547 / 2590 / 2973 | 354 / 445 / 316 |
| cylindrical | S/M/L | 4071 / 5355 / 5647 | 2201 / 4235 / 4380 | 2472 / 3017 / 2592 |

The default engine (`multithreaded`) is 2-70x slower than Metal on this machine: the biggest
win for existing scripts is `engine='gpu'`.

## 1. 32-bit index arithmetic in the Metal kernels — kept

The main update kernels computed node offsets in 64 bit; Apple GPUs have no 64-bit integer
unit. Kernels `cm_*_a32` with 32-bit offsets when 3*nx*ny*nz fits (as HIP's fused kernel does).
Gate: PASS, Metal results identical to baseline in all 26 models, probes identical.
Background load during the run: mean 56 %, max 309 % of a core.

| case | S | M | L |
|---|---|---|---|
| ideal | +12 % | noise (+1 %) | noise (+2 %) |
| pml | +9 % | +4 % | noise |
| inhomogeneous | +14 % | +3 % | noise |
| dispersive | +11 % | +7 % | noise (+3 %) |
| antenna | +13 % | +4 % | noise (+1 %) |
| cylindrical | +4 % | noise (+2 %) | noise |

No case slower. Run: `runs/1215-0029-base-vs-a32.log`.

## 2. Threadgroup shape of the main updates — dropped

`OPENEMS_METAL_TG` variants of one build (c1), 4 cases x S/M, 3 interleaved runs each, against
the default 32x4 (z x y): 32x8, 32x2, 32x4x2 noise everywhere (32x2 -5 % on ideal S); 64x4
+0..4 %, 256x1 -2..+5 %, both inside the spread on all but one point. Not a measurable win,
default kept. Background load during the run: up to ~3 cores at times (macOS services).
Run: `runs/1215-0049-c1-tg.log`.

## 3. Temporal-blocking tiles sized for a 32 MiB cache — kept

Metal reports no system-level cache, so the engine tried tiles for 8-256 MiB and its 0.3 s trials
often kept a poor one on large models. Variant sweep of c1 (`runs/*-c1-cache.log`, 5 cases x
S/M/L): OPENEMS_GPU_CACHE=16 -12..+17 %, **32: noise..+16 %, never slower**, 64: -14..+14 %;
longer trials (OPENEMS_GPU_TRIAL=1) no change. So the Metal backend reports 32 MiB on Apple
"Max"/"Ultra" chips (others unchanged). A/B c1 vs cache32, gate PASS (identical everywhere):

| case | S | M | L |
|---|---|---|---|
| ideal | noise | noise | +17 % |
| pml | noise | noise | +14 % |
| inhomogeneous | noise | +6 % | +15 % |
| dispersive | noise | noise | +12 % |
| antenna | noise | +7 % | +16 % |
| cylindrical | +28 % | +7 % | noise |

Background load: mean 137 %, one burst to 13 cores (another job on the Mac), the interleaving
keeps both sides alike. Run: `runs/1215-0137-c1-vs-cache32.log`.

The coarsening switch (OPENEMS_METAL_COARSEN, default off) rides along in this build, untested yet.

## 4. Several nodes per thread (coarsening) — dropped

A thread updating 2 or 4 consecutive nodes along z, or 2/4/8 along x (register reuse of the
neighbours), variants of cache32 on 4 cases x S/M/L: every variant slower, z2 -5..-17 %, x2
-3..-9 %, z4/x4/x8 -5..-38 %, results identical. The kernels are latency bound: more threads in
flight beat fewer loads per thread. Code removed. Run: `runs/*-cache32-coarsen.log`.
