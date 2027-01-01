#!/bin/bash
# 529-JET-ql at 16x16 with the toroidal field reversed (F > 0). 1 rank.
cd "$(dirname "$0")" && exec ../run_case.sh . -i g_reversed -- out38
