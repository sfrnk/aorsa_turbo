#!/bin/bash
# 529-JET at 32x32 with wdot and quasilinear power, Maxwellian species. 4 ranks (2x2 process grid).
cd "$(dirname "$0")" && exec ../run_case.sh . -n 4 -i ../529-JET/g_p90753_t51 -- out38
