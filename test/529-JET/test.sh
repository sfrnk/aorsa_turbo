#!/bin/bash
# JET 529 regression: 4 ranks (2x2 process grid), results compared with gold.nc.
cd "$(dirname "$0")" && exec ../run_case.sh . -n 4 -i g_p90753_t51
