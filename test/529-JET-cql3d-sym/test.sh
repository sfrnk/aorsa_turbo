#!/bin/bash
# 529-JET-cql3d at 24x24 with the symmetric operator without gradients of B (symmetric_op = 1, nzfun = 0),
# and with collisions (xnuome, xnuomi). Deuterium has a CQL3D distribution. 1 rank.
cd "$(dirname "$0")" && exec ../run_case.sh . -i ../529-JET/g_p90753_t51 -i ../529-JET-cql3d/cql3d_maxwellian.nc -- out38 out_cql3d.coef1
