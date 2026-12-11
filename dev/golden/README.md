# Golden tests

These scripts check that a change to tidk keeps its output the same. They run 245 cases with two
tidk binaries, typically the last release and a new build, and compare everything each run
produces byte for byte: stdout, stderr, the exit status and every file written. Every release
since 0.4.0 was checked this way. The cases cover each subcommand and its options, help and
version text, plain, gzip and BGZF input, odd but valid FASTA, and malformed, truncated and
corrupt input, where the error messages and exit status are compared as well.

## The input files

The cases read about 45 files (770 MB) from a corpus directory, `$C` in `cases.txt`. Build it once
with any tidk binary:

```bash
python3 dev/golden/make_corpus.py CORPUS_DIR --tidk path/to/tidk
export TIDK_CORPUS=CORPUS_DIR   # or put it at dev/golden/corpus (ignored by git)
```

Most of the files are made by the script with fixed seeds. Five are Darwin Tree of Life data (two
assemblies and three sets of HiFi reads); the docstring of `make_corpus.py` says what they are, and
the options point to other copies. Compressed files can come out with different bytes from
another zlib, so compare two binaries on the same corpus rather than against outputs made from
another copy of it.

## Running

```bash
dev/golden/check.sh OLD_TIDK NEW_TIDK OUT [q|s|all] [jobs] [case ...]
```

This runs the cases with both binaries into `OUT/old` and `OUT/new`, then lists each difference
with the bytes around it and ends with a count (exit 0 when there are none). The quick tier (`q`,
231 cases) takes a few minutes on four cores. The slow tier (`s`, 14 cases on whole assemblies and
read sets) runs one case at a time and adds a table of wall time and memory per case, so it serves
as the benchmark too. Give it a few cores and 16 GB, as an LSF job on the farm. `run.sh` runs one
binary alone, and `compare.py A B` compares any two runs.

Some differences are expected, e.g. when a change was meant to alter output or an error message.
Check each one and write it down in the CHANGELOG. `compare.py` already allows for the cases whose
stderr order varies with threads (`UNORDERED_STDERR`, `GROUPED_STDERR`) and for overhang reads,
which 0.3.3 wrote in thread order.

## Fuzzing

```bash
dev/golden/fuzz/fuzz.sh OLD_TIDK NEW_TIDK explore|search|ends|caps FROM TO [WORKDIR]
```

For each seed from FROM to TO, this generates input with `gen_KIND.py` (random telomeres, units,
error rates, soft-masking, short and empty sequences), runs both binaries with several settings
and prints a line for each run whose output differs. `ends` runs `length` as well.

## Adding a case

Add a line `tier|name|arguments` to `cases.txt`, using `$C/` for corpus files. Each case runs in
its own empty directory. When a bug is fixed, add a case that would have caught it.
