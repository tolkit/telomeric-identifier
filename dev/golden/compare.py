#!/usr/bin/env python3
"""compare.py A B [--times]: byte-compare each case directory of A (run.sh output) with B's.

Every file is compared: stdout, stderr, exit and what tidk wrote. Normalised first: tidk's version
(in --version, the JSON summaries and --log files), the Date line of --log files, panic locations
and thread ids, and the named exceptions below. Prints each difference with the bytes around it,
then a count; exits 1 if there are any. --times also lists wall time and memory per case from the
.time files, A against B.
"""
import os
import re
import sys

# cases whose stderr line order varies from run to run (verbose output from records read in parallel)
UNORDERED_STDERR = {"e15"}
# verbose stderr from a range of kmer lengths: lines in any order within each length's group
GROUPED_STDERR = {"e18", "e19", "e20", "e23"}
# files whose record order varied in 0.3.3 (overhang reads taken in thread order): compared as sorted records
UNORDERED_FASTA = (".caps.overhang.fa",)


def norm(case, path, data):
    data = re.sub(rb'"tidk_version": "[^"]*"', b'"tidk_version": "V"', data)
    data = re.sub(rb"tidk version: [^\n]*", b"tidk version: V", data)
    if os.path.basename(path) == "stdout":
        data = re.sub(rb"\Atidk \d+\.\d+\.\d+\S*\n\Z", b"tidk V\n", data)
    if path.endswith(UNORDERED_FASTA):
        recs = data.rstrip(b"\n").split(b"\n>")
        data = b"\n>".join(sorted(r.lstrip(b">") for r in recs)) + b"\n"
    if path.endswith(".log"):
        data = re.sub(rb"Date: [^\n]*", b"Date: X", data)
    if os.path.basename(path) == "stderr":
        data = re.sub(rb"panicked at [^\n]*?:\d+:\d+:", b"panicked at LOC:", data)
        data = re.sub(rb"thread '([^']*)' \(\d+\)", rb"thread '\1' (TID)", data)
        if case in GROUPED_STDERR:
            groups, cur = [], []
            for line in data.split(b"\n"):
                if line.startswith((b"[+]", b"thread", b"note:")):
                    groups.append(b"\n".join(sorted(cur)))
                    cur = []
                    groups.append(line)
                else:
                    cur.append(line)
            groups.append(b"\n".join(sorted(cur)))
            data = b"\n".join(groups)
        if case in UNORDERED_STDERR:
            data = b"\n".join(sorted(data.split(b"\n")))
    return data


def files(d):
    return {os.path.relpath(os.path.join(r, f), d) for r, _, fs in os.walk(d) for f in fs}


def times(d, case):
    try:
        wall, rss = open(os.path.join(d, case + ".time")).read().split()[-4:-2]
        return float(wall), int(rss) / 1024
    except (OSError, ValueError):
        return None


def main():
    args = [a for a in sys.argv[1:] if a != "--times"]
    if len(args) != 2:
        sys.exit(__doc__)
    A, B = args
    bad = n = 0
    cases = sorted(c for c in os.listdir(A) if not c.startswith(".") and os.path.isdir(os.path.join(A, c)))
    for case in cases:
        pa, pb = os.path.join(A, case), os.path.join(B, case)
        if not os.path.isdir(pb):
            print(f"{case}: missing in {B}")
            bad += 1
            continue
        n += 1
        fa, fb = files(pa), files(pb)
        if fa != fb:
            print(f"{case}: files differ: only A {sorted(fa - fb)} only B {sorted(fb - fa)}")
            bad += 1
        for f in sorted(fa & fb):
            x = norm(case, f, open(os.path.join(pa, f), "rb").read())
            y = norm(case, f, open(os.path.join(pb, f), "rb").read())
            if x != y:
                bad += 1
                i = next((k for k in range(min(len(x), len(y))) if x[k] != y[k]), min(len(x), len(y)))
                print(f"{case}/{f}: differs at byte {i} (sizes {len(x)} vs {len(y)}): "
                      f"A {x[max(0, i - 60):i + 60]!r}\n    B {y[max(0, i - 60):i + 60]!r}")
    if "--times" in sys.argv:
        print(f"\n{'case':<16}{'A s':>9}{'B s':>9}{'A/B':>7}{'A MB':>9}{'B MB':>9}")
        for case in cases:
            ta, tb = times(A, case), times(B, case)
            if ta and tb:
                ratio = f"{ta[0] / tb[0]:.1f}" if tb[0] > 0 else "-"
                print(f"{case:<16}{ta[0]:>9.2f}{tb[0]:>9.2f}{ratio:>7}{ta[1]:>9.0f}{tb[1]:>9.0f}")
    print(f"{n} cases compared, {bad} differences")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
