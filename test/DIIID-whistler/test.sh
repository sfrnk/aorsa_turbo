#!/bin/bash
# DIIID whistler regression: serial run with two toroidal modes, outputs compared with gold files.
cd "$(dirname "$0")" && exec ../run_case.sh . -n 1 -- out138 out38 rho out_swim
