#!/bin/bash
# WHAM-mirror with the symmetric operator and the gradients of B (symmetric_op = 1, nzfun = 1). 1 rank.
# nphi = 0 and 1: out38 has the last one, out_swim the power summed over both.
# The equilibrium is that of WHAM-mirror.
cd "$(dirname "$0")" && exec ../run_case.sh . -n 1 -i ../WHAM-mirror/eqdsk_wham -- out38 out_swim
