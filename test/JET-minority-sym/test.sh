#!/bin/bash
# examples/JET-minority at 24x24 with symmetric_op = 2 (Bessel functions of both modes, solved by iteration),
# gradients of B, and upshift = -1. 4 ranks (2x2 process grid).
cd "$(dirname "$0")" && exec ../run_case.sh . -n 4 -i ../529-JET/g_p90753_t51 -- out38
