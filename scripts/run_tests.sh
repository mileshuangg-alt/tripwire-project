#!/bin/sh
# Run the test directories in the locked uv environment, one pytest process each.
#   sh scripts/run_tests.sh                    all three directories
#   sh scripts/run_tests.sh pxr/tests          chosen directories or files
# Every target runs even if an earlier one fails; the exit status is 1 if any of them failed.
cd "$(dirname "$0")/.." || exit 1
[ "$#" -gt 0 ] || set -- gui_backend/tests pxr/tests cyp/tests
status=0
for target in "$@"; do
    echo "== $target"
    uv run --frozen python -I -m pytest "$target" -q -p no:cacheprovider -p no:warnings \
        --continue-on-collection-errors || status=1
done
exit $status
