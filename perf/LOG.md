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

## 5. Cell-model arguments from constant memory — dropped

CM_Field read through a `constant` reference instead of a per-thread copy. Gate PASS, A/B
cache32 vs fconst: noise in all 18 (-2.5..+1.1 %, spreads 0.4-6 %). Reverted.
Run: `runs/1215-0321-cache32-vs-fconst.log` (load not clean: 11 % of samples >2 cores from
desktop apps; a gain of the size that matters would still show).

## Profile (Metal System Trace, fconst, steady state after the tile trials)

`perf/profile.sh`, `perf/profile_summary.py`. Per command buffer (the backend commits one per batch
of timesteps and waits for it):

| model | buffers | mean buffer | GPU busy | gap median / p90 |
|---|---|---|---|---|
| pml L (30 M cells) | 215 | 32.5 ms | 96.4 % | 0.56 / 2.3 ms |
| antenna M (8 M) | 432 | 15.8 ms | 96.6 % | 0.35 / 1.2 ms |

So ~3.5 % of the time the GPU waits for the host between batches (probe readout and encoding);
the rest is inside the kernels. The default counter set of xctrace records only "RT Unit Active",
so no per-kernel bandwidth from the command line (needs an Instruments template with the
"Performance Limiters" counter set). Estimated traffic: a flat sweep moves >= ~76 B per cell and
timestep (V, I, index, read and write), so 7.8 GMC/s on ideal L would be ~590 GB/s, above the
546 GB/s of DRAM: the temporal blocking already serves part of it from the cache. Remaining
levers: bytes per cell (16-bit storage, opt-in), overlap of host work with the GPU (~3.5 %).

## 6. 16-bit field storage (opt-in, not exact) — not viable as is

Emulated in `OPENEMS_METAL_PRECISION` (fields rounded to 16 bit after every update, arithmetic in
float; branch `perf/prec-experiment`), physics checks of the algorithm thread
(`runs/1215-prec-physics.txt`):

| storage | cavity h=2 / 1 mm, freq. error | slab h=0.5 mm, max abs R/T error |
|---|---|---|
| fp32 | 8e-4 / 2e-4 (mesh dispersion only) | 3.3e-3 / 2.6e-3 |
| fp16 | 2.3e-1 / 7.5e-2 | 9.5 / 11 (diverged: currents underflow) |
| fp16, currents x Z0 | 7.8e-2 / 6.8e-2 | 5.7e-2 / 7.6e-2 |
| bf16 | 6.9e-4 / 1.1e-1 | 1.2e-1 / 3.1e-1 |

Engine_Compare (fp16): excitation fields off by up to 10 %. The update adds a small increment to
the stored value every timestep; with 8-11 bit mantissas the increments are rounded away
(stagnation), so the error is 10-100x the mesh's own. A 16-bit layout would need a 32-bit
accumulator per node (no saving) or a reformulation; dropped.

## Reruns

- c1 vs cache32 again (`runs/1215-0434-c1-vs-cache32.log`, 6 % of samples >2 cores, near the
  5 % limit): L +12..+16 % (cylindrical noise), M +5..+8 % on four, cylindrical S +25 %: the same
  as the first run. Tile sizing confirmed.
- Threadgroup 32x8: noise everywhere again. 64x4: +8 % ideal L, +3 % antenna L, else noise, never
  slower (`runs/1215-0445-cache32-tg2.log`); focused rerun on all six cases with 5 repeats follows.
- Threadgroup 64x4, focused (5 repeats, all six cases, `runs/1215-0623-cache32-tg64.log`):
  +0..+7 %, 17 of 18 above 1.0, none below (each within its spread): a small systematic gain;
  made the default (two SIMD groups wide), gated and A/B'd as `tg64`.

## Profile of the real model (loretta flex helix, 7.1 M cells, 4000 timesteps)

`perf/profile.sh cache32 perf/cases/loretta_flex.xml`: steady state 96.2 % GPU busy, 21 ms per
batch, gaps median 0.24 ms. Probes and dumps cost ~4 %, the same as on the benchmarks: sampling the
probes on the device (to run longer batches) could win at most that; not worth its size now.
- A/B cache32 vs tg64 (default 64x4, gate PASS identical, `runs/1215-0723-cache32-vs-tg64.log`):
  again 17 of 18 faster (+0.3..+7 %, mean +2 %), dispersive L -0.7 %; two independent runs agree.
  **Kept.** (load not clean: 25 % of samples >2 cores; interleaved A/B, consistent with the first.)

## Final: unmodified master vs perf/m4max (1872793), clean run (4 % of samples >2 cores)

`runs/1215-0818-base-vs-tg64.log`, all probes identical, Engine_Compare identical to the baseline:

| case | S | M | L |
|---|---|---|---|
| ideal | +12 % | +10 % | +22 % |
| pml | +12 % | +5 % | +18 % |
| inhomogeneous | +16 % | +11 % | +19 % |
| dispersive | +11 % | +8 % | +17 % |
| antenna | +16 % | +12 % | +20 % |
| cylindrical | +40 % | +11 % | +3 % |

Real model (loretta flex helix, 7.1 M cells, 4000 timesteps, whole process, `perf/runs/1215-0830-realcase.txt`):
master GPU 8.3 s (5150 MC/s) -> perf/m4max GPU 7.7 s (5740 MC/s, +11 %); the multithreaded CPU
engine the loretta scripts use today (5 threads): 77 s (387 MC/s), 10x slower than either GPU run.
