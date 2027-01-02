#!/bin/bash
# WHAM-mirror with the symmetric operator and the gradients of B (symmetric_op = 1, nzfun = 1). 1 rank.
# Two toroidal modes, nphi = 0 and 1.
# The equilibrium is that of WHAM-mirror.
cd "$(dirname "$0")" && exec ../run_case.sh . -i ../WHAM-mirror/eqdsk_wham
