#!/bin/bash
# Shared driver for the regression cases in test/<case>/.
#
# usage: run_case.sh <case-dir> [-n nprocs] [-r rtol] [-a atol] [--] file ...
#
# Runs xaorsa2d in a scratch directory <case-dir>/run (recreated each time,
# git-ignored) so the tracked inputs and gold files are never touched, then
# compares each listed output file against <case-dir>/gold-<file> using
# test/compare.py. If test/<file>.layout exists it is used to compare quantity
# by quantity; -r and -a apply only to files without one. Exits nonzero if the
# run fails or any comparison fails.
#
# options: -i file   extra input file to copy from <case-dir> (repeatable)
# env: XAORSA  path to the executable (default: <repo>/xaorsa2d)
#      RUNDIR  scratch directory name inside <case-dir> (default: run)
#      MPIRUN  launcher (default: mpirun)
#      GRID    process grid instead of the one in aorsa2d.in. GRID=1x1 with
#              OMP_NUM_THREADS=10 tests the threads and the solver for one rank

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
xaorsa=${XAORSA:-$repo/xaorsa2d}
mpirun=${MPIRUN:-mpirun}

# Let Open MPI start more ranks than cores (CI machines have few): version 4
# reads the first variable, version 5 the second. Other MPIs ignore both.
export OMPI_MCA_rmaps_base_oversubscribe=${OMPI_MCA_rmaps_base_oversubscribe:-1}
export PRTE_MCA_rmaps_default_mapping_policy=${PRTE_MCA_rmaps_default_mapping_policy:-:oversubscribe}

# Shared memory between the ranks. Open MPI 4 otherwise takes 0.2 s to look for a network.
export OMPI_MCA_pml=${OMPI_MCA_pml:-ob1}

# One BLAS thread per rank. OpenBLAS otherwise starts one per core in every rank.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}

casedir=$(cd "$1" && pwd) || exit 2
shift
nprocs=1; rtol=1e-6; atol=1e-12; extra=()
while [ $# -gt 0 ]; do
  case $1 in
    -n) nprocs=$2; shift 2 ;;
    -r) rtol=$2;   shift 2 ;;
    -a) atol=$2;   shift 2 ;;
    -i) extra+=("$2"); shift 2 ;;
    --) shift; break ;;
    *)  break ;;
  esac
done
outputs=("$@")
[ ${#outputs[@]} -gt 0 ] || { echo "run_case: no output files to compare" >&2; exit 2; }
[ -x "$xaorsa" ] || { echo "run_case: $xaorsa not found, run make first" >&2; exit 2; }

name=$(basename "$casedir")
run=$casedir/${RUNDIR:-run}
rm -rf "$run" && mkdir "$run" || exit 2

# inputs: the namelist, tables, font file and any eqdsk (gNNNNNN.NNNNN)
for f in "$casedir"/aorsa2d.in "$casedir"/ZTABLE.TXT "$casedir"/Ztable \
         "$casedir"/grfont.dat "$casedir"/g[0-9]*; do
  [ -e "$f" ] && cp "$f" "$run"/
done
for f in ${extra[@]+"${extra[@]}"}; do
  [ -e "$casedir/$f" ] || { echo "run_case: missing input $casedir/$f" >&2; exit 2; }
  cp "$casedir/$f" "$run"/
done

if [ -n "${GRID:-}" ]; then
  sed -E "s/^( *nprow *= *)[0-9]+/\1${GRID%x*}/; s/^( *npcol *= *)[0-9]+/\1${GRID#*x}/" "$casedir/aorsa2d.in" > "$run/aorsa2d.in"
  nprocs=$(( ${GRID%x*} * ${GRID#*x} ))
fi

echo "== $name: $nprocs proc(s) in $run"
( cd "$run" && "$mpirun" -n "$nprocs" "$xaorsa" > logfile 2>&1 )
status=$?
if [ $status -ne 0 ]; then
  echo "FAIL $name: xaorsa2d exited with status $status; tail of $run/logfile:"
  tail -n 15 "$run/logfile"
  exit 1
fi

fail=0
for out in "${outputs[@]}"; do
  if [ ! -f "$run/$out" ]; then
    echo "FAIL $name: $out was not produced"; fail=1; continue
  fi
  if [ -f "$here/$out.layout" ]; then
    tol=(--layout "$here/$out.layout")
  else
    tol=(--rtol "$rtol" --atol "$atol")
  fi
  python3 "$here/compare.py" "${tol[@]}" "$run/$out" "$casedir/gold-$out" || fail=1
done

[ $fail -eq 0 ] && echo "PASS $name" || echo "FAIL $name"
exit $fail
