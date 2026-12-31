#!/bin/bash
# 529-JET-ql with deuterium from a synthetic CQL3D file: quasilinear coefficients B, C, E, F.
# 4 ranks (2x2 process grid).
cd "$(dirname "$0")" && exec ../run_case.sh . -n 4 -i ../529-JET/g_p90753_t51 -i cql3d_maxwellian.nc -- out38 out_cql3d.coef1
