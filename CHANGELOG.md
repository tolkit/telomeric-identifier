# Changelog

## 0.6.0 (Pseudognaphalium)

`tidk caps` finds tandem arrays with mmsat and counts telomere variants together, so its output
changes. Other subcommands give the same output as 0.5.1: 234 of the 245 golden cases are
unchanged, and the 11 that differ are all `caps` cases.

### Changed

- `tidk caps` finds tandem arrays with [mmsat](https://crates.io/crates/mmsat) 0.4 in place of its
  own finder, so `caps` output changes. mmsat's satellite, short-period (1-50 bp) and
  diverged-copy detectors run on each window and read overhang. caps keeps its own families
  (shared k-mers, telomere variants in the telomere family), its class rule and `--max-period`
  limit (above 2 kb an array needs three copies, so the longest period is a third of the window).
  Three rules are new:
  - arrays of the diverged-copy detector must repeat at their period more than chance gives.
    On random sequence of 80-90% AT, mmsat 0.4 called arrays across whole 20 kb windows, and this
    rule removes all of them.
  - where arrays of different detectors overlap by more than half, the longest is kept.
  - an array that may run on past the edge of the window (less than a period from it) needs 1.9
    copies in the window rather than three. A 5.7 kb unit in 5-6 copies at fly chromosome ends
    shows 2-2.5 copies in a 20 kb window.

- `tidk caps` counts every family holding the telomeric repeat as the telomere (family 0) when
  it chooses each window's top family, for the class and end pairing, and in
  `caps.families.tsv`'s `ends_top`. This covers telomeres interrupted by insertions or carried in
  longer units, which otherwise fall into several families, none top at half the ends.

  On the 599 assemblies of the comparative telomere set (no reads), 546 keep their class.
  - `telomeric` calls go from 46 to 60; 45 of the 46 stay, and most of the new ones are
    controls (species with telomerase).
  - New `terminal_satellite` calls number 24, against 4 lost, many of them flies. There, the old
    finder's long-period arrays (1-5 kb) were short satellites seen at long lags, or ran past the
    true array ends. So their windows were top at fewer ends, or hid the real unit.
  - The median end-window tandem cover falls from 0.66 to 0.59, as array ends are now where the
    copies stop.

  In species without a telomere, caps discovers a unit at the ends, and "telomeric" then means
  families holding that unit. Two flies cross the class threshold this way, at exactly half the
  ends.

- mmft 0.9.0 (was 0.6.2), which brings mm-io 0.2.1 and newer gzip decoders (flate2 1.1.11,
  zlib-rs 0.6.10). Output is the same as 0.5.1's in all 245 golden cases. Building from source
  needs Rust 1.88 or later, as mmft does from 0.8.

### Fixed

- Dependencies with security advisories are updated (in Cargo.lock only): rustls 0.23.49,
  rustls-webpki 0.103.17, ring 0.17.14, idna 1.1.0, bytes 1.12.2 and tokio 1.55.1, used only by
  `tidk build` to download the clade database, and rand 0.8.8 (through rust-bio).

## 0.5.1 (Henriettella)

Output is the same as 0.5.0 (all 245 golden cases). The Linux binaries now run on older systems.

### Fixed

- The Linux release binary needed OpenSSL 3 (`libssl.so.3`) and glibc 2.34, so it didn't run on
  older systems such as Ubuntu 20.04 (#36). OpenSSL was only used by `tidk build`, to download the
  clade database; it now uses rustls, with certificates from the system and Mozilla's bundled roots,
  so no build needs OpenSSL. A static Linux binary (`x86_64-unknown-linux-musl`, using mimalloc)
  is released as well, and runs whatever the glibc.
- `tidk build` gives an error, rather than a panic, when it can't set up HTTPS (e.g. `SSL_CERT_FILE`
  names a missing file).

### Changed

- Building tidk no longer needs OpenSSL or CMake (an unused `cmake` dependency is removed), so the
  bioconda recipe can drop `openssl` and `cmake`.

## 0.5.0 (Maianthemum)

tidk reads its input with [mmft](https://crates.io/crates/mmft) in every subcommand. For the same
well-formed input and arguments, output is the same as 0.4.0's (stdout, stderr, exit status and
every output file, apart from the version in JSON), except that `ends` leaves out empty sequences.
Checked on 245 test cases and 548 runs on 52 Darwin Tree of Life assemblies (with reads for 10,
and INSDC bgzip copies for 10). Unusual or malformed input is handled differently (see Changed).

### Performance

Median wall time against 0.4.0, on 4 threads:

- 52 assemblies (plain gzip): `ends` 1.9x faster, `explore` 2.0x, `caps` 1.2-1.6x, `search`
  1.3-1.7x, `find` 1.4x.
- The bgzip copies of 10 of them, with their `.fai` and `.gzi`: `ends` 19x, `explore` 23x, `caps`
  5.0x, `search` 2.0x.
- 100,000 HiFi reads for each of 10 species: `length` 1.5-1.8x, `caps --reads` 1.3x, `explore`
  1.2x. With every core busy, `explore` on plain-gzip reads can be about 10% slower, as gzip
  decoded on several threads takes more CPU in all.
- `search` and `find` used at most 337 MB (592 MB in 0.4.0). Small runs use more than before,
  about 100-150 MB, for read-ahead.

How:

- `tidk ends`, `tidk explore` and `tidk caps` read only the parts of each sequence they use: the
  ends (and for `caps`, the interior windows). For plain FASTA and bgzip (BGZF), they use the
  `.fai` (and `.gzi`) next to the file, as Tree of Life releases have, or build an index in memory.
- Plain gzip is decoded on several threads, in every subcommand.
- `tidk search` and `tidk find` count windows as the sequence is read, so memory no longer grows
  with the longest chromosome.

### Added

- FASTQ and GenBank/EMBL input, and zstd compression, in every subcommand (e.g. `tidk length` on
  FASTQ reads, `tidk caps --reads reads.fq.gz`).
- Compression is detected from the content, not the `.gz` extension, so a plain FASTA named `.gz`
  or a gzipped one without the extension is read.

### Changed

- Empty sequences are left out of `tidk ends`. They were reported with both ends absent.
- Records after a bare `>` line are read. rust-bio's reader stopped there without an error.
- Blank lines before the first record are skipped. They were an error.
- Characters in FASTA sequence lines that aren't printable ASCII (spaces, tabs, non-ASCII) are not
  bases, as in samtools: they are skipped, so lengths and coordinates count bases only. 0.4.0
  dropped whitespace at line ends, kept other whitespace and non-ASCII characters as sequence, and
  stopped with an error on input that wasn't UTF-8.
- Malformed or corrupt input gives mmft's error messages, which say what is wrong and where, and can
  fail at a different point. `explore` and `length` exit with an error (1) where they panicked
  (101).
- `tidk caps --reads`: a read file that can't be read is an error. Reading used to stop at the
  first bad record, without one.
- `tidk search` and `tidk find` with `--window 0` give an error, not a panic. `tidk explore
  --distance` above 1 explores whole sequences, not a panic.
- A `.fai` no older than the FASTA is trusted. One that doesn't describe the file is an error when
  a read lands outside its sequence. An older one is ignored with a warning.
- Data after the last gzip member that isn't gzip is ignored with a warning, as gzip does. It was
  an error.
- Library: `tidk::open_fasta` returns `tidk::input::Records`. The `fasta` module,
  `open_fasta_reader` and the `zlib-rs` feature are removed.

## 0.4.0

Output is the same as 0.3.3 for the same input and arguments (stdout, stderr, exit status and every
output file, including errors on malformed FASTA and corrupt gzip), except as listed under Fixed and
Changed. Checked on 245 test cases, randomised tests of each subcommand, and 548 runs on 52 Darwin
Tree of Life assemblies of 26 taxonomic groups (with reads for 10, and INSDC bgzip copies for 10).

### Performance

Wall time against 0.3.3 on a 381 Mb bgzip assembly: `explore` 20x faster, `find` 14x, `search` 7x,
`caps` 2.4-3.9x, `ends` 2.5x. On a 920 Mb plain-gzip assembly: `explore` 11x, `caps` 1.7-3x,
`ends` 1.4x (plain gzip is inflated on one thread). Across 52 assemblies the median was 10.6x for
`explore`, 5x for `find`, 4x for `search` and 1.7-2.5x for `caps`.

- FASTA is read by tidk's own reader (rust-bio's record and error behaviour) on a separate thread;
  bgzip (BGZF) input is inflated in parallel.
- `tidk explore` reads the input once for all kmer lengths, rather than once per length.
- `tidk search` and `tidk find` count windows in parallel with SIMD substring search.
- Repeat runs (`explore`, `ends`, `length`, `caps`) are found without allocating per candidate run.
- `tidk caps`: faster tandem array finding and shared-sequence search; arrays are found while the
  input is still being read; reads are anchored in parallel batches.

### Added

- A `zlib-rs` cargo feature: inflates plain gzip about 25% faster. Output from valid input is the
  same, but corrupt gzip can fail at a different point, with a different error, so it is off by default.

### Changed

- `tidk caps --reads` took read hits in thread order, so which 50 overhang reads per end were kept,
  and the order of `.caps.overhang.fa`, could change between runs. Reads are now taken in input
  order, which is what 0.3.3 gave with `-t 1`.
- In error-tolerant runs, a tie between two bases more common than the seed's at a position of the
  run's consensus was broken by hash map order, so results could change from run to run; the lower
  base now wins. Rare, but not only in `explore`: a run whose consensus changes can be kept or left
  out of a telomere. In the tests, 8 of 654,813 copies in `explore` on one set of HiFi reads, and
  one `ends` telomere in 52 assemblies, which 0.3.3 called 2,926 bp in 9 of 12 runs and 3,675 bp in 3
  (now always 3,675 bp).

### Fixed

- `tidk explore` without `--length`, `--minimum` or `--maximum` failed with "the following required
  arguments were not provided", so the declared defaults (5 to 12) could not be used; nor could
  `--minimum` or `--maximum` alone. They now explore 5 to 12, `--minimum` to 12, or 5 to `--maximum`,
  with the same output as giving both. `--length` still takes precedence. `-l` without a value
  panicked; it now explores 5 to 12 as well.
- `tidk explore` on a pipe or process substitution (e.g. `<(zcat genome.fa.gz)`) with a range of
  lengths read the input once per length, so lengths after the first found nothing. The input is
  now read once for all lengths.

## 0.3.3

### Fixed

- `tidk caps`: chance arrays of 0.5-2 kb periods. Arrays of periods above 2 kb needed matched
  positions to make up 5% of the array; shorter ones did not, and in repeat-rich sequence chance
  k-mer matches up to a period apart chained into arrays across much of a window. The 5% rule now
  applies above 500 bp. In 40 assemblies, 966 of 1,274 arrays of 500-2,000 bp periods were no more
  self-identical at their period than at other lags; the rule removes 944 of them and 2 of the 308
  that were. How many were reported also depended on `--max-period` (lags that could give no array
  took candidate slots from them), which it now barely does. In 603 assemblies, 587 keep their
  class, but the median interior tandem cover of 453 fly, spider and other telomerase-loss
  assemblies falls from 0.20 to 0.01 (ends: 0.81 to 0.74), and interior windows whose top family
  has a 0.5-2 kb period from 7,484 to 1,534. Tandem cover and families of these periods from 0.3.1
  and 0.3.2 should be rerun.
- `tidk caps`: `--max-period` is now the longest period that can be found. An array of a unit above
  2 kb needs three copies in the window, so no period above a third of `--window` was ever
  reported: 6,666 bp at the default 20 kb window, not the 10 kb the 0.3.2 notes, the README and
  the JSON gave (in 603 assemblies the longest was 6,605 bp). `--max-period` now defaults to a
  third of the window, at most 10,000, and a larger value is lowered to that with a warning; the
  `max_period` in the JSON is that limit. Units of 7-10 kb need `-w 30000` or more. Lags up to the
  value given (10 kb by default) are still examined as candidate periods.
- `tidk caps`: `top_family_period_at_max` (and its warning) is set when the top family's period is
  within 5% of that limit. It was compared with the 10 kb `--max-period`, so at the default window
  it could never be set. The warning says whether to raise `--window` or `--max-period`.

## 0.3.2

### Changed

- `tidk caps` finds tandem arrays of long units. `--max-period` defaults to 10,000 bp (was 2,000):
  fly chromosome ends carry arrays of 2-6 kb units, which the old limit reported at a shorter lag
  below 2 kb or missed. (With the default 20 kb window the longest period found is 6,666 bp, not
  10 kb: see 0.3.3.) Above 2 kb, an array needs at least three copies, matched positions at most
  2 kb apart and making up at least 5% of the array, so that dispersed repeats and chance k-mer
  matches in repeat-rich sequence are not taken for long arrays. In 402 Diptera assemblies, interior
  windows keep their tandem cover (median 0.20, against 0.23 at 2 kb). (Most of that
  cover was chance arrays of 0.5-2 kb periods: see 0.3.3.)
- `tidk caps`: arrays of units above 2 kb also count as sequence shared between ends (only
  shorter arrays are masked before looking for shared sequence), so ends carrying long-unit
  arrays at fewer than half the ends are still `shared_complex`.

### Added

- `tidk caps`: `top_family_period_at_max` in the JSON summary (and a warning) when the top family's
  period is within 5% of `--max-period`, as its unit may then be longer than the limit.

## 0.3.1

### Added

- `tidk caps`: what is at the chromosome ends, with or without a canonical telomere. Per end
  and interior window: telomere call, tandem arrays from a built-in finder grouped into
  families across the assembly, shared non-tandem sequence, assembly gaps near the tip; per
  assembly: class (`telomeric`, `terminal_satellite`, `shared_complex`, `none`), whether the
  two ends of each sequence share their top family, and segments copied from the tip between
  ends. With `--reads`, long reads past each end (open/closed), the repeats their overhangs
  carry, and read depth near the tip; reads that diverge from the assembly before the tip
  are not counted. Use the default window for the class and `-w 100000` for end pairing and
  tip copies.
  Without `--unit`, the unit discovered at the ends must have a G run (GG/CC), so AT-rich
  microsatellites are not taken as the telomere.
- `tidk find --min-species N` (`-m`): only search repeats found in at least N species of the clade
  (also applies to `--print`). The database has a new `Species count` column; rows without one
  count as one species, and older tidk versions ignore the column.

### Changed

- Clade database (`clades/curated.csv`, fetched by `tidk build`): rebuilt from the confident calls
  of the ToL-wide tidk 0.3.0 run (2,650 species, 206 orders, 301 order-repeat rows, up from 52
  orders). One row per order and repeat. Old entries kept only for orders with no new call
  (Symphypleona); old calls that disagree were dropped (e.g. Crassiclitellata AAGGAC, now AACCCT).
- `tidk find -c`: each repeat in a clade is searched once, and the clade list has no duplicates
  wherever they sit in the database.

## 0.3.0

### Breaking changes

- `tidk explore` output has new column names and a new column order:
  `canonical_repeat_unit`, `copies`, `copies_as_unit`, `copies_as_revcomp`.
  `copies` replaces `count_repeat_runs_gt_<threshold>`. It is the number of copies of the
  unit in runs longer than `--threshold`.
- `tidk explore` now allows sequencing errors (substitutions and indels) within repeat runs by
  default. Use `--exact` for the previous behaviour, where any error breaks a run.
  `-e`/`--error-tolerant` is still accepted and does nothing.
- Counts from `tidk explore` are not comparable with earlier versions (see Fixed).

### Added

- `tidk length`: measures telomere lengths from long reads, from telomeres at read ends. It
  reports both the whole telomere, including telomere variant repeats (TVRs), and the canonical
  tract at its outer edge, which matches Telogator2's per-read lengths on HG002. Telomeres are
  extended over degraded read ends. Lengths are
  summarised separately for G-rich and C-rich telomeres, and only for reads that span the whole
  telomere.
- `tidk ends`: calls a telomere at both ends of each sequence (`present`, `wrong_strand`,
  `not_terminal` or `absent`) and reports which sequences are telomere-to-telomere, as TSV, BED
  and a JSON summary. The repeat unit is given with `--string`, or discovered from the sequence
  ends.
- `copies_as_unit` and `copies_as_revcomp` columns in `tidk explore`: copies reading as the
  canonical unit (e.g. `CCCTAA` for `AACCCT`) and as its reverse complement (`TTAGGG`). `NA` for
  units that are a rotation of their own reverse complement.
- A warning when one of the top five units has under 10% of its copies on one strand. In reads
  this usually means strand-specific basecalling errors, as seen for telomeres in older ONT data.
- `benchmarks/accuracy`: the paper's error simulation, with an optional indel error model, for
  comparing tidk versions.

### Changed

- `tidk explore` collapses rotations, reverse complements and exact multimers (e.g.
  `AAACCCTAAACCCT`) into one primitive canonical unit, instead of reporting multimers as
  separate rows.
- Runs of the same unit found at several kmer lengths in a `--minimum`/`--maximum` range are
  merged, so each telomere is counted once.
- The final aggregation step in `tidk explore` is linear instead of quadratic in the number of
  candidate repeats.
- Error-tolerant runs are extended both ways from their seed, so a repeat is measured the same
  whichever strand it reads on.
- Refactored how `tidk plot` groups records by sequence, and the removal of overlapping matches
  in `tidk search`/`tidk find`.

### Fixed

- The first run on each chromosome arm in `tidk explore` started at position 0, which inflated
  counts and let non-telomeric repeats through. In the paper's error simulations, the true
  repeat is now the top unit in 17/21 conditions with `--exact` (7/21 before) and 21/21 by
  default.
- `tidk explore` aggregation could count some runs twice and drop others.
- Runs on the right-hand chromosome arm now use whole-sequence coordinates.
