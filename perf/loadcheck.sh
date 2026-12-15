#!/bin/bash
# Was a benchmark run clean? perf/loadcheck.sh runs/<run>.load [max %CPU, 200] [max share of samples, 5 %]
# A run is clean when at most 5 % of the 5 s samples saw more than 2 cores of other load; exit 1 otherwise.
awk -v lim="${2:-200}" -v share="${3:-5}" '$1 ~ /^[0-9]+:/ && NF>=2 {n++; if ($2>lim) h++}
  END {p = n ? 100*h/n : 100; printf "%s: %d of %d samples above %d%% CPU (%.0f%%): %s\n", FILENAME, h, n, lim, p, (p<=share ? "clean" : "NOT CLEAN, repeat"); exit (p>share)}' "$1"
