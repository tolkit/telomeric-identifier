#!/bin/bash
# fuzz.sh OLD NEW KIND FROM TO [WORKDIR]
# Differential fuzzing: generates input for each seed FROM..TO (gen_KIND.py), runs both tidk
# binaries with several settings and prints a line for each seed and setting where stdout, stderr,
# the exit status or any output file differ. KIND: explore, search, ends (also runs length) or caps.
# tidk's version in the JSON summaries is ignored. For explore, runs whose stderr has the same
# lines in another order (verbose output) are counted rather than listed.
# WORKDIR (default: a new temporary directory) is left behind with the last seed's files.
set -u
[ $# -lt 5 ] && { sed -n '2,8p' "$0"; exit 2; }
OLD=$(readlink -f "$1"); NEW=$(readlink -f "$2"); KIND=$3; FROM=$4; TO=$5
F=$(dirname "$(readlink -f "$0")")
D=${6:-$(mktemp -d "${TMPDIR:-/tmp}/tidk_fuzz.XXXXXX")}; mkdir -p "$D"; cd "$D" || exit 2
declare -A BIN=([old]=$OLD [new]=$NEW)
same() {
  sed -i -E 's/"tidk_version": "[^"]*"/"tidk_version": "V"/' o_old/*.json o_new/*.json 2> /dev/null
  cmp -s old.out new.out && cmp -s old.err new.err && diff -r o_old o_new > /dev/null
}
reordered=0
for s in $(seq "$FROM" "$TO"); do
  case $KIND in
  explore)
    python3 "$F/gen_explore.py" in.fa "$s" 6
    for cfg in "-m 1 -x 20 -t 0" "-m 2 -x 18 -t 3 --exact" "-l 17 -t 0" "-l 6 -t 0 --exact" "-m 5 -x 12 -t 1"; do
      for v in old new; do
        ${BIN[$v]} explore $cfg --distance 0.5 -v in.fa > $v.out 2> $v.err; echo $? >> $v.out; sort $v.err > $v.serr
      done
      cmp -s old.out new.out || echo "STDOUT seed $s: explore $cfg"
      cmp -s old.serr new.serr || echo "STDERR seed $s: explore $cfg"
      cmp -s old.serr new.serr && ! cmp -s old.err new.err && reordered=$((reordered + 1))
    done ;;
  search)
    read -r m w < <(python3 "$F/gen_search.py" in.fa "$s")
    for e in tsv bedgraph; do
      for v in old new; do
        rm -rf o_$v; mkdir o_$v
        ${BIN[$v]} search -s "$m" -w "$w" -e $e -o x -d o_$v in.fa > $v.out 2> $v.err; echo $? >> $v.out
      done
      same || echo "DIFF seed $s: search -s $m -w $w -e $e"
    done ;;
  ends)
    read -r u1 u2 u3 < <(python3 "$F/gen_ends.py" in.fa "$s")
    for args in "-s $u1" "-s $u2 --exact" "-s $u3" "" "--exact" "-s $u1 -w 300 --min-length 20 --max-offset 50"; do
      for v in old new; do
        rm -rf o_$v; mkdir o_$v
        (cd o_$v && ${BIN[$v]} ends $args -o x --min-length 20 ../in.fa > ../$v.out 2> ../$v.err; echo $? >> ../$v.out)
      done
      same || echo "DIFF seed $s: ends $args"
      ex=; [[ "$args" == *exact* ]] && ex=--exact
      for v in old new; do
        rm -rf o_$v; mkdir o_$v
        (cd o_$v && ${BIN[$v]} length -s "$u1" $ex -o x --min-length 20 ../in.fa > ../$v.out 2> ../$v.err; echo $? >> ../$v.out)
      done
      same || echo "DIFF seed $s: length -s $u1 $ex"
    done ;;
  caps)
    W=$(( (s % 4 + 1) * 1500 ))
    python3 "$F/gen_caps.py" in.fa reads.fa "$s" $W
    for args in "-w $W --min-sequence-length 0 --bait $W --reads ../reads.fa --" \
                "-w $W --min-sequence-length 0 -s TTAGG --interior 2 --max-period 500" \
                "-w $W --min-sequence-length 0 --reads ../reads.fa --"; do
      for v in old new; do
        rm -rf o_$v; mkdir o_$v
        (cd o_$v && ${BIN[$v]} caps -o x $args ../in.fa > ../$v.out 2> ../$v.err; echo $? >> ../$v.out)
      done
      same || echo "DIFF seed $s: caps $args"
    done ;;
  *) echo "fuzz.sh: KIND is explore, search, ends or caps" >&2; exit 2 ;;
  esac
done
[ "$KIND" = explore ] && echo "explore: $reordered runs with the same stderr lines in another order"
echo "seeds $FROM-$TO done ($KIND); work in $D"
