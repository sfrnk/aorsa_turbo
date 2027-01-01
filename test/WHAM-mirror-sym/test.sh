#!/bin/bash
# WHAM-mirror with the symmetric operator and the gradients of B (symmetric_op = 2, nzfun = 1). 1 rank.
# The equilibrium is that of WHAM-mirror.
cd "$(dirname "$0")" && exec ../run_case.sh . -n 1 -i ../WHAM-mirror/eqdsk_wham -- out38
