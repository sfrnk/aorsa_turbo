#!/bin/bash
# Run the regression cases; exit nonzero if any case fails.
top=$(cd "$(dirname "$0")" && pwd)
rc=0
for t in DIIID-whistler DIIID-helicon WHAM-mirror 529-JET-ql 529-JET-cql3d 529-JET; do
  "$top/test/$t/test.sh" || rc=1
done
exit $rc
