#!/bin/bash
# run.sh BIN OUT [q|s|all] [jobs] [case ...]
# Runs the cases in cases.txt with BIN, each in its own empty directory OUT/<case>/, keeping
# stdout, stderr, the exit status and every file written; OUT/<case>.time has wall seconds,
# max RSS (KB), user and system seconds. Without case names, runs the tier given (q by default).
# The input files are in $TIDK_CORPUS (default: corpus/ next to this script; see make_corpus.py).
set -u
[ $# -lt 2 ] && { sed -n '2,7p' "$0"; exit 2; }
BIN0=$(readlink -f "$1"); OUT=$2; SEL=${3:-q}; J=${4:-8}; shift $(( $# < 4 ? $# : 4 )); ONLY="$*"
G=$(dirname "$(readlink -f "$0")")
C=$(readlink -f "${TIDK_CORPUS:-$G/corpus}")
[ -x "$BIN0" ] || { echo "run.sh: no binary at $1" >&2; exit 2; }
[ -d "$C" ] || { echo "run.sh: no corpus at $C (set TIDK_CORPUS, or run make_corpus.py)" >&2; exit 2; }
mkdir -p "$OUT/.bin" "$OUT/.xdg/tidk"; OUT=$(readlink -f "$OUT")
# the same binary name in every run, and `find` reads the clade database from the repo
ln -sf "$BIN0" "$OUT/.bin/tidk"
cp "$G/../../clades/curated.csv" "$OUT/.xdg/tidk/tidk_database.csv"
export C OUT BIN=$OUT/.bin/tidk XDG_DATA_HOME=$OUT/.xdg
run_case() { # name args
  local n=$1; shift; rm -rf "$OUT/$n"; mkdir -p "$OUT/$n"; cd "$OUT/$n" || exit 1
  eval "/usr/bin/time -f '%e %M %U %S' -o $OUT/$n.time $BIN $*" > stdout 2> stderr; echo $? > exit
}
export -f run_case
grep -v '^#' "$G/cases.txt" | grep -v '^$' | while IFS='|' read -r sel name args; do
  [ -n "$ONLY" ] && { [[ " $ONLY " == *" $name "* ]] || continue; }
  [ -z "$ONLY" ] && [ "$SEL" != all ] && [ "$sel" != "$SEL" ] && continue
  printf '%s\0%s\0' "$name" "$args"
done | xargs -0 -n 2 -P "$J" bash -c 'run_case "$0" $1'
