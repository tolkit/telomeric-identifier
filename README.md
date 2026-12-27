[<img alt="github" src="https://img.shields.io/badge/github-tolkit/tidk-8da0cb?style=for-the-badge&labelColor=555555&logo=github" height="20">](https://github.com/tolkit/telomeric-identifier)
[<img alt="crates.io" src="https://img.shields.io/crates/v/tidk.svg?style=for-the-badge&color=fc8d62&logo=rust" height="20">](https://crates.io/crates/tidk)
[<img alt="bioconda" src="https://img.shields.io/badge/bioconda-tidk-44A833?style=for-the-badge&labelColor=555555&logo=Anaconda" height="20">](https://bioconda.github.io/recipes/tidk/README.html)
[![DOI](https://zenodo.org/badge/DOI/tidk%20citation.svg)](https://doi.org/10.1093/bioinformatics/btaf049)


# A Telomere Identification toolKit (`tidk`)

`tidk` is a toolkit to identify and visualise telomeric repeats for the Darwin Tree of Life genomes. `tidk` works especially well on chromosomal genomes, but can also work on PacBio HiFi reads as well (see <a href="https://github.com/tolkit/a-telomeric-repeat-database">the telomeric repeat database</a> for many examples). There are a few modules in the tool, which may be useful to anyone investigating telomeric repeat sequences in a genome.

1. `explore` - tries to find the telomeric repeat unit in the genome.
2. `find` and `search` are essentially the same. They identify a repeat sequence in windows across the genome. `find` uses an in-built table of telomeric repeats, in `search` you supply your own.
3. `plot` does what is says on the tin, and plots the csv output of `find` or `search` as an SVG.
4. `build` builds the telomeric repeat database and saves on your local machine for use in `tidk find`.
5. `ends` calls telomeres at both ends of each sequence, for telomere-to-telomere (T2T) assessment of an assembly.
6. `length` measures telomere lengths from long reads (PacBio HiFi or ONT).

## Install

The easiest way to install is through conda, with conda-forge as well as bioconda (without it,
conda can quietly install an old version, such as 0.2.41):

```bash
conda install -c conda-forge -c bioconda tidk
```

Otherwise download a binary from the [releases page](https://github.com/tolkit/telomeric-identifier/releases)
(macOS, Linux, Windows). On Linux, the `x86_64-unknown-linux-musl` build is a static binary that
runs on any distribution; the `x86_64-unknown-linux-gnu` build needs glibc 2.34 or later (e.g. Ubuntu
22.04 or RHEL 9).

Or build it with <a href="https://www.rust-lang.org/tools/install">Rust</a>: `cargo install tidk`,
or from a clone of this repo, `cargo install --path=.`. Either puts `tidk` in `~/.cargo/bin`.

## Usage

Below is some usage guidance. From 0.2.3 onwards there have been breaking changes to the CLI interface. They will be pointed out below, and in the release changelog.

### Input

Every subcommand reads FASTA, FASTQ or GenBank/EMBL, plain or compressed with gzip, bgzip or zstd. The format and compression are detected from the content, not the file name. Input is read with [mmft](https://crates.io/crates/mmft), which decodes gzip on several threads. `ends`, `explore` and `caps` need only part of each sequence, so they read plain FASTA and bgzip through the `.fai` (and `.gzi`) next to the file if there is one (`samtools faidx` or `mmft faidx` makes them), or else through an index built in memory. Spaces, tabs and other characters that aren't printable ASCII in sequence lines are skipped, as samtools skips them.

### Build

Before using `tidk find`, you will need to fetch the data using `tidk build`. You can do this from version 0.2.6 onwards.

### Explore 

`tidk explore` will attempt to find the simple telomeric repeat unit in the genome provided. It will report this repeat in its canonical form (e.g. TTAGG -> AACCT). A simple TSV is printed to STDOUT. Use the `distance` parameter to search only in a proportion of the chromosome arms. The default is 1% of the length of the chromosome either side, but feel free to change this. In particular with raw reads (PacBio), I'd recommend setting the distance flag to 0.5 (`--distance 0.5` or `--distance=0.5`), to process the full length of each read.

The output has a row per canonical repeat unit with the number of copies found in runs longer than `--threshold` (the `copies` column; before 0.3.0 this was named `count_repeat_runs_gt_<threshold>`), split into copies reading as the unit (e.g. `CCCTAA` for `AACCCT`) and copies reading as its reverse complement (`TTAGGG`). A real telomeric repeat reads both ways round, at both ends of a chromosome or across both strands in reads. A strong one-sided bias in reads usually comes from strand-specific basecalling errors (common for telomeres in older ONT data), and `explore` prints a warning for such units among the top five. Units that are a rotation of their own reverse complement have `NA` for both.

Since version 0.3.0, runs of a repeat may contain sequencing errors (substitutions and indels), so raw reads and noisy assemblies still give the true repeat unit. In simulations it is recovered at up to 10% error (see `benchmarks/accuracy`). Use `--exact` for the previous behaviour, where any error breaks a run. `-e`/`--error-tolerant` is still accepted and does nothing.

For example:
`tidk explore fastas/iyBomHort1_1.20210303.curated_primary.fa > out.tsv` searches the genome for repeats from length 5 to length 12 (the default `--minimum` and `--maximum`) on the <a href="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/905/332/935/GCA_905332935.1_iyBomHort1.1/"><i>Bombus hortorum</i> genome</a>.

```
Use a range of kmer sizes to find potential telomeric repeats.
Explores lengths --minimum to --maximum (5 to 12 by default), or a single --length.

Usage: tidk explore [OPTIONS] <FASTA>

Arguments:
  <FASTA>  The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd

Options:
  -l, --length [<LENGTH>]        Length of substring, instead of a range from --minimum to --maximum
  -m, --minimum [<MINIMUM>]      Minimum length of substring [default: 5]
  -x, --maximum [<MAXIMUM>]      Maximum length of substring [default: 12]
  -t, --threshold [<THRESHOLD>]  Positions of repeats are only reported if they occur sequentially in a greater number than the threshold [default: 100]
      --distance [<DISTANCE>]    The distance from the end of the chromosome as a proportion of chromosome length. Must range from 0-0.5. [default: 0.01]
      --exact                    Only count runs of exactly identical repeats, as before version 0.3.0. By default runs may contain sequencing errors (substitutions and indels).
  -v, --verbose                  Print verbose output.
      --log                      Output a log file.
  -h, --help                     Print help
  -V, --version                  Print version
```

### Ends

`tidk ends` checks both ends of each sequence in an assembly for a telomere, and reports which sequences are telomere-to-telomere (T2T). Give the repeat unit with `--string` (any rotation or orientation), or leave it out to discover it from the sequence ends with the `explore` algorithm.

For each end, `tidk ends` searches a window (`--window`, default 10kb) for runs of the repeat that are at least `--min-length` bp long (default 200), allowing sequencing errors unless `--exact` is given. Each end gets one of these statuses:

- `present`: a telomere within `--max-offset` bp of the end (default 1000), on the expected strand. That is C-rich (e.g. `CCCTAA`) reading along the sequence at its start, and G-rich (`TTAGGG`) at its end.
- `wrong_strand`: a telomere at the end, but on the other strand. Often a misjoin or an inverted end.
- `not_terminal`: a telomere on the expected strand, but further than `--max-offset` from the end, so there is sequence beyond it to check.
- `absent`: none of the above.

Only `present` ends count towards T2T. Three files are written:

- `<output>.ends.tsv`: every end with its status, telomere coordinates, length, distance from the end and strand. `window_limited` is `true` when the telomere reaches the inner edge of the window, so it may be longer than reported.
- `<output>.ends.bed`: the telomeres found (0-based, half open), named by end and status.
- `<output>.ends.json`: a summary (T2T, one end, no ends, and the flagged ends) for pipelines and reports.

For example:
`tidk ends --min-sequence-length 1000000 -o ilManJurt1 ilManJurt1.1.fa.gz` calls telomeres on the chromosomes of the meadow brown (*Maniola jurtina*) assembly, skipping unplaced scaffolds.

Only the ends of each sequence are read from plain FASTA and bgzip files (see [Input](#input)).

```
Call telomeres at both ends of each sequence, for telomere-to-telomere (T2T) assessment of an assembly.

Usage: tidk ends [OPTIONS] --output <OUTPUT> <FASTA>

Arguments:
  <FASTA>  The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd

Options:
  -s, --string [<STRING>]
          The telomeric repeat unit, in any rotation or orientation. Discovered from the sequence ends if not given.
  -w, --window [<WINDOW>]
          Length of sequence to search at each end, in bp [default: 10000]
      --min-length [<MIN_LENGTH>]
          Minimum telomere length to call, in bp [default: 200]
      --max-offset [<MAX_OFFSET>]
          Maximum distance of a telomere from the sequence end, in bp. Telomeres further in are flagged as not_terminal [default: 1000]
      --min-sequence-length [<MIN_SEQUENCE_LENGTH>]
          Skip sequences shorter than this, in bp (e.g. unplaced scaffolds) [default: 0]
      --exact
          Only count runs of exactly identical repeats. By default runs may contain sequencing errors (substitutions and indels).
  -o, --output <OUTPUT>
          Output filename prefix
  -d, --dir [<DIR>]
          Output directory to write files to [default: .]
  -h, --help
          Print help
  -V, --version
          Print version
```

### Length

`tidk length` measures telomere lengths from long reads, using reads that reach a chromosome end. The repeat unit must be given with `--string`; use `tidk explore` on the reads to find it if needed.

A read from a chromosome start begins with the telomere, reading C-rich (e.g. `CCCTAA`). A read from a chromosome end finishes with it, reading G-rich (`TTAGGG`). Telomeres at a read end within `--max-offset` bp (default 200) and at least `--min-length` bp long (default 200) are measured. Read ends are often degraded, so a telomere starting up to 2kb from the read end is also measured, and extended to the read end, if at least 20% of the positions in between start an exact copy of the unit. A telomere on the other strand (G-rich at a read start, or C-rich at a read end) is reported as `wrong_strand` and left out of the lengths: it can come from chimeric reads, interstitial repeats or basecalling artefacts.

A telomere is `anchored` when the read has non-telomeric sequence inward of it, and no more telomeric repeat on the same strand further in. Only anchored telomeres are used for the length summary. Otherwise the read may start or end within the telomere, or the telomere may be interrupted (e.g. by telomeric retrotransposons in some insects), so the length is a lower bound.

Two lengths are reported for each telomere:

- `telomere_length`: the whole telomere, found with error-tolerant runs. This includes most of the telomere variant repeats (TVRs) at its inner edge.
- `canonical_length`: the canonical tract at the outer edge, made of exact copies of the unit, before the TVRs. It is measured inward from the read end in windows of 20 copies of the unit, and ends where under 80% of a window's positions start an exact copy, for two windows in a row. Degraded repeat at the read end counts as part of the tract. `tvr_length` is the rest of the telomere.

On HG002 reads, `canonical_length` matches the per-read lengths from [Telogator2](https://github.com/zstephens/telogator2), which measures the canonical tract: median difference +1bp (ONT) and -40bp (HiFi). `telomere_length` is about 1kb longer, roughly the TVR length.

Lengths are summarised separately for G-rich and C-rich telomeres, as one strand can be basecalled much worse than the other (e.g. the G-rich strand in older ONT data). A warning is printed if one strand has under 10% of the telomeric reads. Two files are written:

- `<output>.length.tsv`: every telomere found at a read end, with its strand, status, `telomere_length`, `canonical_length`, `tvr_length` and whether it is anchored.
- `<output>.length.json`: for each strand, the number of reads and the median, mean, 10th and 90th percentile and maximum of anchored `telomere_length` and `canonical_length`.

Lengths have been compared with Telogator2 on human reads, but not with non-sequencing methods or other species, so treat them as estimates. The distributions can be wide and bimodal, so look at the per-read lengths rather than only the medians.

```
Measure telomere lengths from long reads (PacBio HiFi or ONT), using telomeres at read ends.

Usage: tidk length [OPTIONS] --string <STRING> --output <OUTPUT> <FASTA>

Arguments:
  <FASTA>  The input reads: FASTA or FASTQ; plain, gzip, bgzip or zstd

Options:
  -s, --string <STRING>            The telomeric repeat unit, in any rotation or orientation. Find it with `tidk explore` if unknown.
      --min-length [<MIN_LENGTH>]  Minimum telomere length to call, in bp [default: 200]
      --max-offset [<MAX_OFFSET>]  Maximum distance of a telomere from the read end, in bp (e.g. for untrimmed adapters) [default: 200]
      --exact                      Only count runs of exactly identical repeats. By default runs may contain sequencing errors (substitutions and indels).
  -o, --output <OUTPUT>            Output filename prefix
  -d, --dir [<DIR>]                Output directory to write files to [default: .]
  -h, --help                       Print help
  -V, --version                    Print version
```

### Caps

`tidk caps` describes what is at the chromosome ends of an assembly, with or without a canonical telomere: for lineages that lost telomerase (e.g. flies, spiders), and as a check on telomeric ones. Each sequence gets a window at both ends, read from the tip inwards so all ends are comparable, and `--interior` windows (default 3) as a baseline. The program finds:

- Telomere calls at each end, as in `tidk ends`, if the unit is given with `--string` or can be discovered.
- End-enriched tandem repeats. [mmsat](https://crates.io/crates/mmsat) finds the arrays in every window with its three detectors: satellites (k-mer recurrence), short periods (1-50 bp) and arrays of few or diverged copies. Arrays from the last of these are kept only if they repeat at their period more than chance would give, since in AT-rich sequence that detector can call chance similarity an array. Where arrays overlap, the longest is kept. caps then groups the arrays into families across the assembly by shared k-mers, free of rotation and strand. Families holding the telomeric repeat (telomeres interrupted by insertions, or carried in longer units) count together as the telomere, family 0, when choosing each window's top family. The assembly is classed `telomeric` or `terminal_satellite` when one family is top at ≥ half the ends, covers ≥ 20% of those windows and is ≥ 2× as frequent at ends as in the interior.
- Shared non-tandem sequence between ends (e.g. retrotransposon arrays), with tandem arrays masked; `shared_complex` when ≥ half the ends share ≥ 2kb with ≥ 2 other ends, at ≥ 2× the interior rate and no tandem cap.
- End pairing: whether the two ends of each sequence share their top family, against random pairing.
- Segments copied from the tip between ends: non-tandem sequence collinear from both tips (≥ 5kb of shared 16-mers at ≥ 50% density, roughly ≥ 97% identity), counted in non-tandem coordinates so tandem arrays of different length in the two copies do not break it. This is the footprint of break-induced replication or ALT-like copying of one end onto another.
- Assembly gaps (runs of ≥ 10 Ns) near the tip: the tip is then a separately placed contig.
- Reads past the ends (`--reads`, HiFi or ONT from the same individual). Reads are anchored to the terminal `--bait` bp of each end (default 30kb) by k-mers unique to one end, without alignment. A read placed over the tip must match the bait between the tip and its anchor nearest the tip; reads that leave it first, from the other haplotype or chimeric, are counted as `diverged_reads` and not as tip reads, as they would otherwise be extrapolated to false overhangs. Each end is `open` (most tip reads run ≥ 1kb past the tip), `closed`, `mixed` or `no_reads`; up to 50 overhangs per end go through the same tandem finder and families as the windows. Read depth 2-3kb inside the tip is flagged `low_coverage` below a quarter of the median over ends. Assemblies often trim telomeres, so telomeric ends can look open too: what matters is what the overhangs carry (the telomere in Lepidoptera, a satellite in some flies), not whether there are any.

Longest period. An array of a unit above 2kb needs three copies in the window, so the longest period that can be found is a third of `--window`. `--max-period` defaults to that, up to 10kb: 6,666 bp at the default 20kb window, and 10kb from `-w 30000`. A larger `--max-period` is lowered to a third of the window, with a warning, so the `max_period` in the JSON is always the longest period that can be found. Longer units are missed or reported at a shorter lag. A top family within 5% of the limit sets `top_family_period_at_max` (with a warning): rerun with a larger window, or a larger `--max-period` if that is the limit.

Window size. Run the default 20kb window for the class and the end families: the class needs the top family to cover 20% of the window, so at `-w 100000` a telomere of a few kb is missed (all 36 assemblies classed `telomeric` at 20kb in a 600-assembly test fell to `none`) and terminal satellites are lost too. Add a second run at `-w 100000` for end pairing and segments copied from the tip, which can run tens of kb inwards (up to ~100kb between bird microchromosome ends). Shared non-tandem sequence is uninformative at 100kb, as interior windows then share as much as ends. Use `--include`/`--exclude` to choose the chromosomes.

Files written:

- `<output>.caps.tsv`: every window with its telomere call, tandem cover, top family (period, cover, orientation towards the tip, consensus), shared-sequence partners, gaps and tip copies (partners, extent from the tip).
- `<output>.caps.families.tsv`: families at ends, with the ends where each is top and its interior fraction. Telomeric families other than 0 show where they are present; the ends where any of them is top are counted under family 0.
- `<output>.caps.json`: the class and summary (top family, end pairing, sharing, tip copies, gaps, and with `--reads` the end states and overhang families).
- With `--reads`: `<output>.caps.reads.tsv` (per end: tip reads, overhangs, state, depth, overhang family, diverged reads) and `<output>.caps.overhang.fa`.

For example:
`tidk caps --include '^SUPER_' --exclude unloc --reads reads1.fa.gz reads2.fa.gz -t 8 -o qqXysAcer qqXysAcer1.1.fa.gz` describes the chromosome ends of a crab spider assembly, with HiFi reads.

```
Characterise what is at chromosome ends, with or without a canonical telomere: telomere calls, end-enriched tandem repeat families, and their orientation.

Usage: tidk caps [OPTIONS] --output <OUTPUT> <FASTA>

Arguments:
  <FASTA>  The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd

Options:
  -s, --string [<STRING>]
          The telomeric repeat unit, in any rotation or orientation. Discovered from the sequence ends if not given.
  -w, --window [<WINDOW>]
          Length of each end and interior window, in bp. Keep the default for the class; use 100000 in a second run for end pairing and segments copied from the tip [default: 20000]
      --interior [<INTERIOR>]
          Interior windows per sequence, evenly spaced, as a baseline for the ends [default: 3]
      --include [<REGEX>]
          Only use sequences whose ID matches this regular expression (e.g. '^SUPER_' for Tree of Life chromosomes)
      --exclude [<REGEX>]
          Skip sequences whose ID matches this regular expression (e.g. 'unloc')
      --reads <READS>...
          Long reads (HiFi or ONT; FASTA or FASTQ, may be compressed) from the same individual: do reads run past each assembly end, and what tandem repeat do the overhangs carry?
      --bait [<BAIT>]
          With --reads, length of each end used to anchor reads, in bp [default: 30000]
  -t, --threads [<THREADS>]
          Threads to use (0: all available) [default: 0]
      --max-period [<MAX_PERIOD>]
          Longest tandem repeat period to look for, in bp. Above 2 kb an array needs three copies in the window, so the default is a third of --window, at most 10000 (6666 at the default window), and a larger value is lowered to a third of the window. A top family within 5% of the limit is flagged (top_family_period_at_max): its unit may be longer
      --min-sequence-length [<MIN_SEQUENCE_LENGTH>]
          Skip sequences shorter than this, in bp (e.g. unplaced scaffolds) [default: 1000000]
  -o, --output <OUTPUT>
          Output filename prefix
  -d, --dir [<DIR>]
          Output directory to write files to [default: .]
  -h, --help
          Print help
  -V, --version
          Print version
```

### Find

`tidk find` will take an input clade, and match the known or putative telomeric repeat for that clade (or repeats plural) and search the genome. The clades are orders, and the repeats come from a curated database ([`clades/curated.csv`](clades/curated.csv)), built from the confident calls of a tidk 0.3.0 run over 3,422 Darwin Tree of Life genomes: the telomere at chromosome ends and/or encoded by the telomerase RNA template. Each repeat is searched once, however many species in the order carry it. Run `tidk build` to fetch the latest version.

```
Supply the name of a clade your organsim belongs to, and this submodule will find all telomeric repeat matches for that clade.

Usage: tidk find [OPTIONS] [FASTA]

Arguments:
  [FASTA]  The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd

Options:
  -w, --window [<WINDOW>]  Window size to calculate telomeric repeat counts in [default: 10000]
  -c, --clade <CLADE>      The clade of organism to identify telomeres in [possible values: Crassiclitellata, Hirudinida, Phyllodocida, Polychaeta, Sabellida, Spionida, Terebellida, Eucoccidiorida, Balanomorpha, Blattodea, Coleoptera, Dermaptera, Entomobryomorpha, Hemiptera, Hymenoptera, Julida, Lepidoptera, Lithobiomorpha, Megaloptera, Neuroptera, Odonata, Orthoptera, Plecoptera, Polydesmida, Psocodea, Scorpiones, Strepsiptera, Symphypleona, Thecostraca, Trichoptera, Trombidiformes, Zygentoma, Dothideales, Leotiales, Lichinales, Mycosphaerellales, Onygenales, Teloschistales, Umbilicariales, Agaricales, Boletales, Gomphales, Russulales, Cheilostomatida, Chaetopeltidales, Chlamydomonadales, Chlorellales, Pseudoscourfieldiales, Sphaeropleales, Accipitriformes, Amphioxiformes, Anguilliformes, Anseriformes, Anura, Aplousobranchia, Argentiniformes, Artiodactyla, Aulopiformes, Beryciformes, Blenniiformes, Caprimulgiformes, Carangiformes, Carcharhiniformes, Carnivora, Charadriiformes, Chiroptera, Ciconiiformes, Clupeiformes, Columbiformes, Coraciiformes, Cypriniformes, Eulipotyphla, Falconiformes, Gadiformes, Galliformes, Gobiiformes, Gruiformes, Labriformes, Lagomorpha, Lamniformes, Mugiliformes, Osmeriformes, Otidiformes, Passeriformes, Pelecaniformes, Perciformes, Petromyzontiformes, Phaethontiformes, Phlebobranchia, Piciformes, Pleuronectiformes, Podicipediformes, Procellariiformes, Psittaciformes, Rajiformes, Rodentia, Salmoniformes, Scombriformes, Spariformes, Squamata, Stolidobranchia, Stomiiformes, Strigiformes, Suliformes, Syngnathiformes, Uranoscopiformes, Zeiformes, Actiniaria, Anthoathecata, Corallimorpharia, Leptothecata, Scleractinia, Scleralcyonacea, Amphilepidida, Aspidochirotida, Camarodonta, Comatulida, Forcipulatida, Paxillosida, Spatangoida, Valvatida, Isochrysidales, Bivalvia, Cardiida, Chitonida, Galeommatida, Gastropoda, Littorinimorpha, Myida, Mytilida, Nudibranchia, Ostreida, Pectinida, Sepiida, Stylommatophora, Systellommatophora, Trochida, Venerida, Mortierellales, Rhabditida, Heteronemertea, Leucosolenida, Tethyida, Tetractinellida, Alismatales, Andreaeales, Apiales, Aquifoliales, Asparagales, Asterales, Aulacomniales, Blasiales, Boraginales, Brassicales, Bryales, Buxales, Caryophyllales, Celastrales, Commelinales, Cornales, Dicranales, Dioscoreales, Dipsacales, Encalyptales, Equisetales, Ericales, Fabales, Fagales, Fossombroniales, Funariales, Gentianales, Geraniales, Grimmiales, Hedwigiales, Hookeriales, Hypnales, Jungermanniales, Lamiales, Liliales, Lunulariales, Lycopodiales, Malpighiales, Malvales, Marchantiales, Myrtales, Nymphaeales, Oedipodiales, Orthotrichales, Oxalidales, Pleuroziales, Poales, Polytrichales, Porellales, Pottiales, Proteales, Pseudoditrichales, Ptilidiales, Radulales, Ranunculales, Rosales, Sapindales, Saxifragales, Solanales, Sphagnales, Splachnales, Vitales, Cryptomonadales]
  -o, --output <OUTPUT>    Output filename for the TSVs (without extension)
  -d, --dir <DIR>          Output directory to write files to
  -m, --min-species <N>    Only search repeats found in at least this many species of the clade (database rows without a count are one species) [default: 1]
  -p, --print              Print a table of clades, along with their telomeric sequences
      --log                Output a log file
  -h, --help               Print help
  -V, --version            Print version
```

### Search

`tidk search` will search the genome for an input string. If you know the telomeric repeat of your sequenced organism, this will find it and return counts of occurence in windows across the genome.

```
Search the input genome with a specific telomeric repeat search string.

Usage: tidk search [OPTIONS] --string <STRING> --output <OUTPUT> --dir <DIR> <FASTA>

Arguments:
  <FASTA>  The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd

Options:
  -s, --string <STRING>          The DNA string to query the genome with
  -w, --window [<WINDOW>]        Window size to calculate telomeric repeat counts in [default: 10000]
  -o, --output <OUTPUT>          Output filename for the TSVs (without extension)
  -d, --dir <DIR>                Output directory to write files to
  -e, --extension [<EXTENSION>]  The extension, defining the output type of the file [default: tsv] [possible values: tsv, bedgraph]
      --log                      Output a log file
  -h, --help                     Print help
  -V, --version                  Print version
```

### Plot

`tidk plot` will plot the output of `tidk search`.

```
SVG plot of TSV generated from tidk search.

Usage: tidk plot [OPTIONS] --tsv <TSV>

Options:
  -t, --tsv <TSV>                     The input TSV file
      --height [<HEIGHT>]             The height of subplots (px). [default: 200]
  -w, --width [<WIDTH>]               The width of plot (px) [default: 1000]
  -o, --output [<OUTPUT>]             Output filename for the SVG (without extension) [default: tidk-plot]
      --fontsize [<FONT_SIZE>]        The font size of the axis labels in the plot [default: 12]
      --strokewidth [<STROKE_WIDTH>]  The stroke width of the line graph in the plot [default: 2]
  -h, --help                          Print help
  -V, --version                       Print version
```

As an example on the ol' Square Spot Rustic <i>Xestia xanthographa</i>:

```bash
tidk find -c lepidoptera -o Xes fastas/ilXesXant1_1.20201023.curated_primary.fa

tidk plot -t finder/Xes_telomeric_repeat_windows.tsv -o ilXes --height 120 -w 800
```

`-h` is `--help`, so the subplot height needs the long form, `--height`.

To plot `tidk` results onto the chromosomes of an assembly, alongside BUSCO synteny, see [ChromSyn](https://github.com/slimsuite/chromsyn).

## Cite

If you use this software please cite:

Max R Brown, Pablo Gonzalez de La Rosa, Mark Blaxter, tidk: a toolkit to rapidly identify telomeric repeats from genomic datasets, Bioinformatics, 2025;, btaf049, https://doi.org/10.1093/bioinformatics/btaf049


## [Cited by](https://scholar.google.com/scholar?cites=2410970761109098762&as_sdt=2005&sciodt=0,5&hl=en):

- Schell, Tilman, Carola Greve, and Lars Podsiadlowski. "Establishing genome sequencing and assembly for non-model and emerging model organisms: a brief guide." Frontiers in Zoology 22.1 (2025): 7.
- Kon, Tetsuo, et al. "Chromosome-level genome assembly of the doctor fish (Garra rufa)." Scientific Data 12.1 (2025): 1-14.
- Ryan, Kara, et al. "New Genome Assemblies for Poeciliidae: A Foundation for Adaptation Studies." Genome Biology and Evolution 17.6 (2025): evaf111.
- de Mattos, Jacqueline S., et al. "The first chromosome-scale genome assembly of a microcyclic rust, Puccinia silphii." BMC genomics 26.1 (2025): 390.
- Heaven, Thomas, et al. "Chromosome-level Assemblies of Three Candidatus Liberibacter solanacearum Vectors: Dyspersa apicalis (Förster, 1848), Dyspersa pallida (Burckhardt, 1986), and Trioza urticae (Linnaeus, 1758)(Hemiptera: Psylloidea)." Genome Biology and Evolution 17.6 (2025): evaf116.
- Kurbessoian, Tania, et al. "In host evolution of Exophiala dermatitidis in cystic fibrosis lung micro-environment." **G3**  (2023) 13(8):jkad126. doi: [10.1093/g3journal/jkad126](https://doi.org/10.1093/g3journal/jkad126)
- Yin, Denghua, et al. "Gapless genome assembly of East Asian finless porpoise." **Scientific Data** 9.1 (2022): 765.
- Leonard, Guy, et al. "A genome sequence assembly of the phototactic and optogenetic model fungus Blastocladiella emersonii reveals a diversified nucleotide-cyclase repertoire." **Genome Biology and Evolution** 14.12 (2022): evac157.
- Edwards, Richard J., et al. "A phased chromosome-level genome and full mitochondrial sequence for the dikaryotic myrtle rust pathogen, Austropuccinia psidii." **BioRxiv** (2022): 2022-04.

