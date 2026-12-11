#!/bin/bash
# check.sh OLD NEW OUT [q|s|all] [jobs] [case ...]
# Runs the cases with two tidk binaries into OUT/old and OUT/new and compares them (compare.py).
# Exit 0 if every case is the same. The s tier runs one case at a time by default, so its
# times (compare.py --times) are comparable.
set -u
[ $# -lt 3 ] && { sed -n '2,5p' "$0"; exit 2; }
G=$(dirname "$(readlink -f "$0")")
OLD=$1; NEW=$2; OUT=$3; SEL=${4:-q}; J=${5:-}; shift $(( $# < 5 ? $# : 5 ))
[ -z "$J" ] && { [ "$SEL" = s ] && J=1 || J=8; }
"$G/run.sh" "$OLD" "$OUT/old" "$SEL" "$J" "$@" || exit 2
"$G/run.sh" "$NEW" "$OUT/new" "$SEL" "$J" "$@" || exit 2
python3 "$G/compare.py" "$OUT/old" "$OUT/new" $( [ "$SEL" = s ] && echo --times )
