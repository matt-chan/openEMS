# Speed work for the Mac Studio (M4 Max)

Hill climbing on the Metal GPU engine (`--engine=gpu`): one change at a time, kept only if it
passes the correctness gate and is measurably faster. Results in [LOG.md](LOG.md).

    perf/build.sh <name>          # build the working tree, install to ~/personal/openEMS/installs/oems-<name>, run ctest
    perf/validate.sh <name>       # correctness gate (below); --arith for a change that rounds differently on purpose
    perf/bench.sh <base> <cand>   # interleaved A/B, Metal engine, 6 cases x S/M/L, 3 runs each

`oems-base` is unmodified master (6890c3a). Dependencies (CSXCAD, fparser, tinyxml) come from
`~/opt/openEMS-native`, which is not touched.

## Correctness gate

1. `python/Tests/Engine_Compare.py` on the build's library: 26 models (UPML, Mur, Lorentz/Debye,
   lumped RLC, conducting sheet, TF/SF, local absorbers, steady state, cylindrical and multi-grid
   meshes, field dumps, SAR); every engine against the basic engine, Metal within 1e-4 of the
   peak, temporal blocking bit-identical to the flat sweep.
2. Metal against the reference backend (the same kernels on the CPU) case by case: exactly the
   deviations of the baseline build (`validation/base.txt`), i.e. the same float results; or, with
   `--arith`, within 1e-5.
3. `bench.sh`: the probes of both builds on the 18 benchmark models, `identical` (bitwise) unless
   the change is `--arith`.

## Benchmark hygiene

`bench.sh` waits until everything but its own processes (idle.sh) stays under one core for 30 s,
logs that load every 5 s during the run (`runs/*.load`) and interleaves both builds, 3 runs each.
A ratio within the spread of the runs or 3 % counts as noise.
