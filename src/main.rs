use anyhow::Result;
use clap::{arg, builder::ArgPredicate, crate_version, value_parser, Arg, Command};
use std::path::PathBuf;
use tidk::{
    build, caps, clades::get_clades, ends, explore, finder, length, plot, search, SubCommand,
};

#[cfg(target_env = "musl")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() -> Result<()> {
    // command line options
    let matches = Command::new("tidk")
        .version(crate_version!())
        .propagate_version(true)
        .arg_required_else_help(true)
        .author("Max Brown <max.carter-brown@aru.ac.uk>")
        .about("A Telomere Identification Toolkit.")
        .subcommand(
            Command::new("build")
                .about("Build the reference database of telomeric repeat sequences. This is required for the 'find' subcommand.")
        )
        .subcommand(
            Command::new("find")
                .about("Supply the name of a clade your organsim belongs to, and this submodule will find all telomeric repeat matches for that clade.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .help("The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd")
                        .required_unless_present("print")
                )
                .arg(
                    // no longer required.
                    arg!(-w --window [WINDOW] "Window size to calculate telomeric repeat counts in")
                        .value_parser(value_parser!(usize))
                        .default_value("10000")
                )
                .arg(
                    arg!(-c --clade <CLADE> "The clade of organism to identify telomeres in")
                        .required_unless_present("print")
                        .value_parser(get_clades().unwrap_or_else(|_| -> Vec<_> {
                            eprintln!("Warning! No clades found in the database. Run 'tidk build' to fetch the latest data.\n");
                            vec![]
                        }))
                )
                .arg(
                    arg!(-o --output <OUTPUT> "Output filename for the TSVs (without extension)")
                        .value_parser(value_parser!(PathBuf))
                        .required_unless_present("print")
                )
                .arg(
                    arg!(-d --dir <DIR> "Output directory to write files to")
                        .required_unless_present("print")
                        .value_parser(value_parser!(PathBuf))
                )
                .arg(
                    arg!(-m --"min-species" <N> "Only search repeats found in at least this many species of the clade (database rows without a count are one species)")
                        .id("min_species")
                        .value_parser(clap::value_parser!(u64).range(1..))
                        .default_value("1")
                )
                .arg(
                    arg!(-p --print "Print a table of clades, along with their telomeric sequences")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    arg!(--log "Output a log file")
                        .action(clap::ArgAction::SetTrue)
                )
        )
        .subcommand(
            Command::new("explore")
                .about("Use a range of kmer sizes to find potential telomeric repeats.\nExplores lengths --minimum to --maximum (5 to 12 by default), or a single --length.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                        .help("The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd")
                )
                .arg(
                    arg!(-l --length [LENGTH] "Length of substring, instead of a range from --minimum to --maximum")
                        .default_value_if("minimum", ArgPredicate::IsPresent, Some("0"))
                        .value_parser(value_parser!(usize))
                )
                .arg(
                    arg!(-m --minimum [MINIMUM] "Minimum length of substring")
                        .value_parser(value_parser!(usize))
                        .default_value("5")
                )
                .arg(
                    arg!(-x --maximum [MAXIMUM] "Maximum length of substring")
                        .value_parser(value_parser!(usize))
                        .default_value("12")
                )
                .arg(
                    arg!(-t --threshold [THRESHOLD] "Positions of repeats are only reported if they occur sequentially in a greater number than the threshold")
                        .value_parser(value_parser!(i32))
                        .default_value("100")
                )
                .arg(
                    arg!(--distance [DISTANCE] "The distance from the end of the chromosome as a proportion of chromosome length. Must range from 0-0.5.")
                        .value_parser(value_parser!(f64))
                        .default_value("0.01")
                )
                .arg(
                    arg!(--exact "Only count runs of exactly identical repeats, as before version 0.3.0. By default runs may contain sequencing errors (substitutions and indels).")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    // the default since 0.3.0, kept so existing scripts still run
                    Arg::new("error-tolerant")
                        .short('e')
                        .long("error-tolerant")
                        .hide(true)
                        .conflicts_with("exact")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    arg!(-v --verbose "Print verbose output.")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    arg!(--log "Output a log file.")
                        .action(clap::ArgAction::SetTrue)
                )
        )
        .subcommand(
            Command::new("ends")
                .about("Call telomeres at both ends of each sequence, for telomere-to-telomere (T2T) assessment of an assembly.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                        .help("The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd")
                )
                .arg(
                    arg!(-s --string [STRING] "The telomeric repeat unit, in any rotation or orientation. Discovered from the sequence ends if not given.")
                )
                .arg(
                    arg!(-w --window [WINDOW] "Length of sequence to search at each end, in bp")
                        .value_parser(value_parser!(usize))
                        .default_value("10000")
                )
                .arg(
                    arg!(--"min-length" [MIN_LENGTH] "Minimum telomere length to call, in bp")
                        .value_parser(value_parser!(usize))
                        .default_value("200")
                )
                .arg(
                    arg!(--"max-offset" [MAX_OFFSET] "Maximum distance of a telomere from the sequence end, in bp. Telomeres further in are flagged as not_terminal")
                        .value_parser(value_parser!(usize))
                        .default_value("1000")
                )
                .arg(
                    arg!(--"min-sequence-length" [MIN_SEQUENCE_LENGTH] "Skip sequences shorter than this, in bp (e.g. unplaced scaffolds)")
                        .value_parser(value_parser!(usize))
                        .default_value("0")
                )
                .arg(
                    arg!(--exact "Only count runs of exactly identical repeats. By default runs may contain sequencing errors (substitutions and indels).")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    arg!(-o --output <OUTPUT> "Output filename prefix")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                )
                .arg(
                    arg!(-d --dir [DIR] "Output directory to write files to")
                        .value_parser(value_parser!(PathBuf))
                        .default_value(".")
                )
        )
        .subcommand(
            Command::new("caps")
                .about("Characterise what is at chromosome ends, with or without a canonical telomere: telomere calls, end-enriched tandem repeat families, and their orientation.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                        .help("The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd")
                )
                .arg(
                    arg!(-s --string [STRING] "The telomeric repeat unit, in any rotation or orientation. Discovered from the sequence ends if not given.")
                )
                .arg(
                    arg!(-w --window [WINDOW] "Length of each end and interior window, in bp. Keep the default for the class; use 100000 in a second run for end pairing and segments copied from the tip")
                        .value_parser(value_parser!(usize))
                        .default_value("20000")
                )
                .arg(
                    arg!(--interior [INTERIOR] "Interior windows per sequence, evenly spaced, as a baseline for the ends")
                        .value_parser(value_parser!(usize))
                        .default_value("3")
                )
                .arg(
                    arg!(--include [REGEX] "Only use sequences whose ID matches this regular expression (e.g. '^SUPER_' for Tree of Life chromosomes)")
                )
                .arg(
                    arg!(--exclude [REGEX] "Skip sequences whose ID matches this regular expression (e.g. 'unloc')")
                )
                .arg(
                    Arg::new("reads")
                        .long("reads")
                        .value_name("READS")
                        .num_args(1..)
                        .value_parser(value_parser!(PathBuf))
                        .help("Long reads (HiFi or ONT; FASTA or FASTQ, may be compressed) from the same individual: do reads run past each assembly end, and what tandem repeat do the overhangs carry?")
                )
                .arg(
                    arg!(--bait [BAIT] "With --reads, length of each end used to anchor reads, in bp")
                        .value_parser(value_parser!(usize))
                        .default_value("30000")
                )
                .arg(
                    arg!(-t --threads [THREADS] "Threads to use (0: all available)")
                        .value_parser(value_parser!(usize))
                        .default_value("0")
                )
                .arg(
                    arg!(--"max-period" [MAX_PERIOD] "Longest tandem repeat period to look for, in bp. Above 2 kb an array needs three copies in the window, so the default is a third of --window, at most 10000 (6666 at the default window), and a larger value is lowered to a third of the window. A top family within 5% of the limit is flagged (top_family_period_at_max): its unit may be longer")
                        .value_parser(value_parser!(usize))
                )
                .arg(
                    arg!(--"min-sequence-length" [MIN_SEQUENCE_LENGTH] "Skip sequences shorter than this, in bp (e.g. unplaced scaffolds)")
                        .value_parser(value_parser!(usize))
                        .default_value("1000000")
                )
                .arg(
                    arg!(-o --output <OUTPUT> "Output filename prefix")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                )
                .arg(
                    arg!(-d --dir [DIR] "Output directory to write files to")
                        .value_parser(value_parser!(PathBuf))
                        .default_value(".")
                )
        )
        .subcommand(
            Command::new("length")
                .about("Measure telomere lengths from long reads (PacBio HiFi or ONT), using telomeres at read ends.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                        .help("The input reads: FASTA or FASTQ; plain, gzip, bgzip or zstd")
                )
                .arg(
                    arg!(-s --string <STRING> "The telomeric repeat unit, in any rotation or orientation. Find it with `tidk explore` if unknown.")
                        .required(true)
                )
                .arg(
                    arg!(--"min-length" [MIN_LENGTH] "Minimum telomere length to call, in bp")
                        .value_parser(value_parser!(usize))
                        .default_value("200")
                )
                .arg(
                    arg!(--"max-offset" [MAX_OFFSET] "Maximum distance of a telomere from the read end, in bp (e.g. for untrimmed adapters)")
                        .value_parser(value_parser!(usize))
                        .default_value("200")
                )
                .arg(
                    arg!(--exact "Only count runs of exactly identical repeats. By default runs may contain sequencing errors (substitutions and indels).")
                        .action(clap::ArgAction::SetTrue)
                )
                .arg(
                    arg!(-o --output <OUTPUT> "Output filename prefix")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                )
                .arg(
                    arg!(-d --dir [DIR] "Output directory to write files to")
                        .value_parser(value_parser!(PathBuf))
                        .default_value(".")
                )
        )
        .subcommand(
            Command::new("search")
                .about("Search the input genome with a specific telomeric repeat search string.")
                .arg(
                    Arg::new("fasta")
                        .value_name("FASTA")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                        .help("The input sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, bgzip or zstd")
                )
                .arg(
                    arg!(-s --string <STRING> "The DNA string to query the genome with")
                        .required(true)
                )
                .arg(
                    arg!(-w --window [WINDOW] "Window size to calculate telomeric repeat counts in")
                        .value_parser(value_parser!(usize))
                        .default_value("10000")
                )
                .arg(
                    arg!(-o --output <OUTPUT> "Output filename for the TSVs (without extension)")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                )
                .arg(
                    arg!(-d --dir <DIR> "Output directory to write files to")
                        .required(true)
                        .value_parser(value_parser!(PathBuf))
                )
                .arg(
                    arg!(-e --extension [EXTENSION] "The extension, defining the output type of the file")
                        .default_value("tsv")
                        .value_parser(["tsv", "bedgraph"])
                )
                .arg(
                    arg!(--log "Output a log file")
                        .action(clap::ArgAction::SetTrue)
                )
        )
        .subcommand(
            Command::new("plot")
                .about("SVG plot of TSV generated from tidk search.")
                // output file name
                .arg(
                    arg!(-t --tsv <TSV> "The input TSV file")
                        .value_parser(value_parser!(PathBuf))
                        .required(true)
                )
                .arg(
                    arg!(--height [HEIGHT] "The height of subplots (px).")
                        .value_parser(value_parser!(i32))
                        .default_value("200")
                )
                .arg(
                    arg!(-w --width [WIDTH] "The width of plot (px)")
                        .value_parser(value_parser!(i32))
                        .default_value("1000")
                )
                .arg(
                    arg!(-o --output [OUTPUT] "Output filename for the SVG (without extension)")
                        .value_parser(value_parser!(PathBuf))
                        .default_value("tidk-plot")
                )
                .arg(
                    arg!(--fontsize [FONT_SIZE] "The font size of the axis labels in the plot")
                        .value_parser(value_parser!(i32))
                        .default_value("12")
                )
                .arg(
                    arg!(--strokewidth [STROKE_WIDTH] "The stroke width of the line graph in the plot")
                        .value_parser(value_parser!(i32))
                        .default_value("2")
                )
            )
        .get_matches();

    // feed command line options to each main function
    match matches.subcommand() {
        Some(("find", matches)) => {
            finder::finder(matches, SubCommand::Find)?;
        }
        Some(("explore", matches)) => {
            explore::explore(matches, SubCommand::Explore)?;
        }
        Some(("search", matches)) => {
            search::search(matches, SubCommand::Search)?;
        }
        Some(("ends", matches)) => {
            ends::ends(matches)?;
        }
        Some(("caps", matches)) => {
            caps::caps(matches)?;
        }
        Some(("length", matches)) => {
            length::length(matches)?;
        }
        Some(("plot", matches)) => {
            plot::plot(matches)?;
        }
        Some(("build", _)) => {
            build::fetch_and_save_data()?;
        }
        _ => {
            unreachable!()
        }
    }

    Ok(())
}
