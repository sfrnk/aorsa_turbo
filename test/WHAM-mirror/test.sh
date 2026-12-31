#!/bin/bash
# WHAM mirror (eqtype = 'mirror') at 16x32 with wdot and quasilinear power. 4 ranks (2x2 process grid).
cd "$(dirname "$0")" && exec ../run_case.sh . -n 4 -i eqdsk_wham -- out138 out38
