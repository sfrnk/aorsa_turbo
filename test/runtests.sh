#!/bin/bash
# Run the regression cases; exit nonzero if any case fails.
top=$(cd "$(dirname "$0")" && pwd)
rc=0
python3 "$top/check_inputs.py" || rc=1
for t in DIIID-whistler DIIID-helicon WHAM-mirror WHAM-mirror-sym 529-JET-ql 529-JET-cql3d 529-JET-reversed \
  JET-minority-sym 529-JET-cql3d-sym 529-JET; do
  "$top/$t/test.sh" || rc=1
done
exit $rc
