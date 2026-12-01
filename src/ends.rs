use crate::explore::{self, Orientation};
use crate::utils;
use anyhow::{anyhow, bail, Result};
use clap::crate_version;
use rayon::prelude::*;
use std::fs::{create_dir_all, File};
use std::io::{LineWriter, Write};
use std::path::{Path, PathBuf};

/// Runs of the unit closer together than this (bp) are merged into one telomere.
const MERGE_GAP: usize = 100;
// when discovering the unit, explore the end windows over these kmer
// lengths, counting runs of more than this many copies.
const DISCOVERY_MINIMUM: usize = 5;
const DISCOVERY_MAXIMUM: usize = 12;
const DISCOVERY_THRESHOLD: usize = 20;
// as in `tidk explore`, warn if the discovered unit is this strand biased
pub(crate) const STRAND_BIAS_WARNING: f64 = 0.1;

/// Which end of a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Start,
    End,
}

impl Side {
    pub(crate) fn name(&self) -> &'static str {
        match self {
            Side::Start => "start",
            Side::End => "end",
        }
    }

    /// The strand of a telomere that reads along the sequence at this end.
    /// The G-rich strand runs 5' to 3' towards the chromosome end, so it
    /// reads along the sequence at the end, and the C-rich strand at the start.
    fn expected_strand(&self) -> Strand {
        match self {
            Side::Start => Strand::CRich,
            Side::End => Strand::GRich,
        }
    }
}

/// Which strand of the telomere reads along the sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Strand {
    GRich,
    CRich,
    /// The unit has as many Cs as Gs, so there is no way to tell.
    Unknown,
}

impl Strand {
    pub(crate) fn name(&self) -> &'static str {
        match self {
            Strand::GRich => "G-rich",
            Strand::CRich => "C-rich",
            Strand::Unknown => "NA",
        }
    }
}

/// The call for one end of a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Status {
    Present,
    Absent,
    /// A telomere is present, but the wrong strand reads along the sequence.
    /// Often a misjoin or an inverted end, so it doesn't count towards T2T.
    WrongStrand,
    /// A telomere on the expected strand, but further than `--max-offset`
    /// from the end, so there is sequence beyond it to check. Doesn't count
    /// towards T2T.
    NotTerminal,
}

impl Status {
    pub(crate) fn name(&self) -> &'static str {
        match self {
            Status::Present => "present",
            Status::Absent => "absent",
            Status::WrongStrand => "wrong_strand",
            Status::NotTerminal => "not_terminal",
        }
    }
}

/// A telomere found at one end of a sequence, in sequence coordinates.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Telomere {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) strand: Strand,
    /// The telomere reaches the inner edge of the search window, so it may
    /// be longer than reported.
    pub(crate) window_limited: bool,
}

#[derive(Debug, PartialEq, Eq)]
pub(crate) struct EndCall {
    pub(crate) status: Status,
    pub(crate) telomere: Option<Telomere>,
}

/// Both end calls for a sequence.
struct SequenceEnds {
    id: String,
    length: usize,
    start: EndCall,
    end: EndCall,
}

impl SequenceEnds {
    fn count(&self, status: Status) -> usize {
        [&self.start, &self.end]
            .iter()
            .filter(|c| c.status == status)
            .count()
    }
}

/// The ends of one sequence, kept in memory instead of the whole sequence.
struct EndWindows {
    id: String,
    length: usize,
    start: Vec<u8>,
    end: Vec<u8>,
}

/// Settings for calling telomeres.
pub(crate) struct EndsConfig {
    /// The primitive canonical repeat unit.
    pub(crate) unit: String,
    pub(crate) min_length: usize,
    pub(crate) max_offset: usize,
    pub(crate) error_tolerant: bool,
}

/// The entry point for `tidk ends`.
pub fn ends(matches: &clap::ArgMatches) -> Result<()> {
    let input_fasta = matches
        .get_one::<PathBuf>("fasta")
        .expect("errored by clap");
    let string = matches.get_one::<String>("string");
    let window = *matches
        .get_one::<usize>("window")
        .expect("defaulted by clap");
    let min_length = *matches
        .get_one::<usize>("min-length")
        .expect("defaulted by clap");
    let max_offset = *matches
        .get_one::<usize>("max-offset")
        .expect("defaulted by clap");
    let min_sequence_length = *matches
        .get_one::<usize>("min-sequence-length")
        .expect("defaulted by clap");
    let error_tolerant = !matches.get_flag("exact");
    let output = matches
        .get_one::<PathBuf>("output")
        .expect("errored by clap");
    let outdir = matches
        .get_one::<PathBuf>("dir")
        .expect("defaulted by clap");

    if min_length > window {
        bail!("--min-length ({min_length}) can't be longer than --window ({window}).");
    }

    let records = read_end_windows(input_fasta, window, min_sequence_length)?;
    if records.is_empty() {
        bail!("No sequences of at least {min_sequence_length}bp in the input.");
    }

    let unit = match string {
        Some(s) => parse_unit(s)?,
        None => discover_unit(&records, error_tolerant)?,
    };
    eprintln!(
        "[+]\tCalling telomeres with repeat unit {unit} at both ends of {} sequences",
        records.len()
    );

    let config = EndsConfig {
        unit: unit.clone(),
        min_length,
        max_offset,
        error_tolerant,
    };
    let calls: Vec<SequenceEnds> = records
        .par_iter()
        .map(|r| SequenceEnds {
            id: r.id.clone(),
            length: r.length,
            start: call_end(&r.start, Side::Start, 0, &config),
            end: call_end(&r.end, Side::End, r.length - r.end.len(), &config),
        })
        .collect();

    create_dir_all(outdir)?;
    let prefix = format!("{}/{}", outdir.display(), output.display());
    write_tsv(&calls, &format!("{prefix}.ends.tsv"))?;
    write_bed(&calls, &format!("{prefix}.ends.bed"))?;
    write_summary(&calls, &config, window, &format!("{prefix}.ends.json"))?;
    eprintln!("[+]\tWritten {prefix}.ends.tsv, .bed and .json");

    print_summary(&calls);

    Ok(())
}

/// Most threads to read with (BGZF inflation and window reads).
const READ_THREADS: usize = 8;

/// The windows at both ends of every non-empty sequence of at least
/// `min_sequence_length` bp, in file order, uppercased.
///
/// Plain FASTA and BGZF are read through an index, so only the ends are
/// read: the `.fai` (and `.gzi`) next to the file if they are no older than
/// it, or else an index built in memory. Plain gzip and zstd can't be
/// indexed, nor can FASTQ, GenBank/EMBL or FASTA that samtools couldn't
/// index (lines of uneven length, repeated names), so these are read
/// through instead.
fn read_end_windows(
    path: &Path,
    window: usize,
    min_sequence_length: usize,
) -> Result<Vec<EndWindows>> {
    let threads = rayon::current_num_threads().clamp(1, READ_THREADS);
    let ends = |id: &[u8], length: usize, start: &[u8], end: &[u8]| -> Result<EndWindows> {
        let id = String::from_utf8_lossy(id).into_owned();
        // mmft counts spaces and tabs in sequence lines as bases, so
        // lengths and coordinates would be off: fail rather than call
        // telomeres on them
        if start.iter().chain(end).any(|b| b.is_ascii_whitespace()) {
            bail!(
                "Sequence {id} in {} has spaces or tabs in its sequence lines. Remove them (e.g. with `tr -d ' \\t'`) and run again.",
                path.display()
            );
        }
        Ok(EndWindows {
            id,
            length,
            start: start.to_ascii_uppercase(),
            end: end.to_ascii_uppercase(),
        })
    };
    let wanted = |length: usize| length > 0 && length >= min_sequence_length;

    // Even with 40,000 10 kb contigs (so the windows are the whole genome,
    // twice), reading them through an index beats reading the file through,
    // as does building an index in memory for BGZF without a .fai. Window
    // reads run on at most `threads` threads: on every core of a large node
    // they were 2.4x slower.
    if let Some(index) = mmft::Indexed::open_or_build(path, threads)? {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        return pool.install(|| {
            index
                .fai
                .entries
                .par_iter()
                .filter(|e| wanted(e.len as usize))
                .map_init(
                    || (index.fetcher(), Vec::new(), Vec::new()),
                    |(fetcher, start, end), e| {
                        let fetcher = fetcher.as_mut().map_err(|err| anyhow!("{err:#}"))?;
                        let length = e.len as usize;
                        let w = window.min(length) as u64;
                        start.clear();
                        end.clear();
                        fetcher.fetch(e, 0, w, start)?;
                        fetcher.fetch(e, e.len - w, e.len, end)?;
                        ends(&e.name, length, start, end)
                    },
                )
                .collect()
        });
    }

    // read through, keeping only the first `window` bases of each sequence
    // and a rolling buffer of its last ones, so memory doesn't grow with the
    // length of a chromosome
    let mut reader = mmft::open_with_threads(path, threads)?;
    let mut records = Vec::new();
    let (mut head, mut bases, mut start, mut tail) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    loop {
        start.clear();
        tail.clear();
        let mut length = 0;
        let more = reader.next_streaming(&mut head, |chunk| {
            bases.clear();
            mmft::seq::strip_newlines(chunk, &mut bases);
            length += bases.len();
            if start.len() < window {
                let take = (window - start.len()).min(bases.len());
                start.extend_from_slice(&bases[..take]);
            }
            tail.extend_from_slice(&bases);
            if tail.len() > 2 * window {
                tail.drain(..tail.len() - window);
            }
            Ok(())
        })?;
        if !more {
            break;
        }
        if !wanted(length) {
            continue;
        }
        let w = window.min(length);
        records.push(ends(
            mmft::id_of(&head),
            length,
            &start[..w],
            &tail[tail.len() - w..],
        )?);
    }
    Ok(records)
}

/// The primitive canonical unit of a repeat given on the command line.
pub(crate) fn parse_unit(string: &str) -> Result<String> {
    let s = string.to_ascii_uppercase();
    if s.is_empty() || !s.bytes().all(|b| b"ACGT".contains(&b)) {
        bail!("--string must only contain A, C, G and T, but was {s}.");
    }
    Ok(utils::primitive_telomere_unit(&s))
}

/// Find the most abundant candidate telomeric repeat unit in the end windows.
fn discover_unit(records: &[EndWindows], error_tolerant: bool) -> Result<String> {
    eprintln!(
        "[+]\tNo --string given, discovering the telomeric repeat unit from the sequence ends"
    );
    let windows: Vec<(String, &[u8])> = records
        .iter()
        .flat_map(|r| {
            [
                (format!("{}:start", r.id), r.start.as_slice()),
                (format!("{}:end", r.id), r.end.as_slice()),
            ]
        })
        .collect();
    let Some((unit, minor)) = explore::top_unit(
        &windows,
        DISCOVERY_MINIMUM,
        DISCOVERY_MAXIMUM,
        DISCOVERY_THRESHOLD,
        error_tolerant,
    )?
    else {
        bail!(
            "No candidate telomeric repeat found at the sequence ends. Supply one with --string."
        );
    };
    eprintln!("[+]\tMost abundant repeat unit at the sequence ends: {unit}. Use --string if this is not the telomeric repeat.");
    if let Some(p) = minor {
        if p < STRAND_BIAS_WARNING {
            eprintln!(
                "[!]\t{unit}: only {:.1}% of copies are on the minor strand. Telomeres should read C-rich at sequence starts and G-rich at ends, so this may not be the telomeric repeat.",
                p * 100.0
            );
        }
    }
    Ok(unit)
}

/// The strand the unit reads as, in its canonical orientation.
fn unit_strand(unit: &str) -> Strand {
    let c = unit.bytes().filter(|&b| b == b'C').count();
    let g = unit.bytes().filter(|&b| b == b'G').count();
    match c.cmp(&g) {
        std::cmp::Ordering::Greater => Strand::CRich,
        std::cmp::Ordering::Less => Strand::GRich,
        std::cmp::Ordering::Equal => Strand::Unknown,
    }
}

/// The strand a run reads as, given its orientation relative to the unit.
fn run_strand(orientation: Orientation, unit_strand: Strand) -> Strand {
    match (orientation, unit_strand) {
        (Orientation::Either, _) | (_, Strand::Unknown) => Strand::Unknown,
        (Orientation::Unit, s) => s,
        (Orientation::Revcomp, Strand::CRich) => Strand::GRich,
        (Orientation::Revcomp, Strand::GRich) => Strand::CRich,
    }
}

/// A stretch of telomeric repeat: (start, end, strand).
pub(crate) type Block = (usize, usize, Strand);

/// Runs of the unit in a window, merged where they are less than
/// [`MERGE_GAP`] apart, as (start, end, strand) sorted by start. A block's
/// strand is the one covering most of it.
pub(crate) fn telomere_blocks(window: &[u8], config: &EndsConfig) -> Vec<Block> {
    let unit_strand = unit_strand(&config.unit);
    let unit = config.unit.as_bytes();
    // A run's unit has the unit's length, so for a unit of A, C, G and T it
    // reduces to the unit (utils::primitive_telomere_unit) exactly when it
    // is a rotation of the unit or of its reverse complement, and reads as
    // the unit (explore::orientation) when it is a rotation of the unit.
    let acgt = !unit.is_empty() && unit.iter().all(|b| b"ACGT".contains(b));
    let rotations =
        |u: &[u8]| -> Vec<Vec<u8>> { (0..u.len()).map(|r| [&u[r..], &u[..r]].concat()).collect() };
    let revcomp = utils::reverse_complement(&config.unit);
    let (of_unit, of_revcomp) = if acgt {
        (rotations(unit), rotations(revcomp.as_bytes()))
    } else {
        (Vec::new(), Vec::new())
    };
    let either = acgt && utils::string_rotation(&config.unit, &revcomp);
    let mut runs: Vec<(usize, usize, Strand)> = Vec::new();
    explore::scan_runs(
        window,
        unit.len(),
        config.error_tolerant,
        |start, end, sequence| {
            let orientation = if acgt {
                let is_unit = of_unit.iter().any(|r| r.as_slice() == sequence);
                if !is_unit && !of_revcomp.iter().any(|r| r.as_slice() == sequence) {
                    return;
                }
                if either {
                    explore::Orientation::Either
                } else if is_unit {
                    explore::Orientation::Unit
                } else {
                    explore::Orientation::Revcomp
                }
            } else {
                let sequence = String::from_utf8_lossy(sequence);
                if utils::primitive_telomere_unit(&sequence) != config.unit {
                    return;
                }
                explore::orientation(&sequence, &config.unit)
            };
            runs.push((start, end, run_strand(orientation, unit_strand)));
        },
    );
    runs.sort_unstable_by_key(|r| r.0);

    let strands = [Strand::GRich, Strand::CRich, Strand::Unknown];
    let index = |s: Strand| strands.iter().position(|&x| x == s).unwrap();
    let majority = |bp: [usize; 3]| strands[(0..3).max_by_key(|&i| bp[i]).unwrap()];

    let mut blocks = Vec::new();
    // (start, end, bp covered by each strand)
    let mut current: Option<(usize, usize, [usize; 3])> = None;
    for (start, end, strand) in runs {
        match current.as_mut() {
            Some((_, ce, bp)) if start <= *ce + MERGE_GAP => {
                *ce = (*ce).max(end);
                bp[index(strand)] += end - start;
            }
            _ => {
                if let Some((cs, ce, bp)) = current {
                    blocks.push((cs, ce, majority(bp)));
                }
                let mut bp = [0; 3];
                bp[index(strand)] = end - start;
                current = Some((start, end, bp));
            }
        }
    }
    if let Some((cs, ce, bp)) = current {
        blocks.push((cs, ce, majority(bp)));
    }
    blocks
}

/// Call the telomere at one end of a sequence, from the window at that end.
/// `window_start` is the position of the window in the sequence.
pub(crate) fn call_end(
    window: &[u8],
    side: Side,
    window_start: usize,
    config: &EndsConfig,
) -> EndCall {
    // runs are found in chunks of the unit length from the start of the
    // window, so at the end side, trim the window so chunks finish exactly
    // at the sequence end
    let trim = match side {
        Side::Start => 0,
        Side::End => window.len() % config.unit.len(),
    };
    let blocks: Vec<Block> = telomere_blocks(&window[trim..], config)
        .into_iter()
        .map(|(start, end, strand)| (start + trim, end + trim, strand))
        .collect();
    classify_end(&blocks, window.len(), side, window_start, config)
}

/// Call the telomere at one end of a sequence from the telomeric blocks in a
/// window of `window_len` bp at that end, which starts at `window_start` in
/// the sequence.
pub(crate) fn classify_end(
    blocks: &[Block],
    window_len: usize,
    side: Side,
    window_start: usize,
    config: &EndsConfig,
) -> EndCall {
    // distance of a block from the end of the sequence it should be at
    let offset = |&(start, end, _): &Block| match side {
        Side::Start => start,
        Side::End => window_len - end,
    };
    let on_expected_strand =
        |strand: Strand| strand == Strand::Unknown || strand == side.expected_strand();
    let blocks: Vec<_> = blocks
        .iter()
        .filter(|b| b.1 - b.0 >= config.min_length)
        .collect();
    // the longest block close enough to the end, else the closest block on
    // the expected strand further in. A block further in on the wrong strand
    // is more likely interstitial than a telomere, so is ignored.
    let terminal = blocks
        .iter()
        .filter(|b| offset(b) <= config.max_offset)
        .max_by_key(|b| b.1 - b.0);
    let (status, &&(start, end, strand)) = match terminal {
        Some(b) if on_expected_strand(b.2) => (Status::Present, b),
        Some(b) => (Status::WrongStrand, b),
        None => match blocks
            .iter()
            .filter(|b| on_expected_strand(b.2))
            .min_by_key(|b| offset(b))
        {
            Some(b) => (Status::NotTerminal, b),
            None => {
                return EndCall {
                    status: Status::Absent,
                    telomere: None,
                }
            }
        },
    };

    let window_limited = match side {
        Side::Start => end + MERGE_GAP >= window_len,
        Side::End => start <= MERGE_GAP,
    };
    EndCall {
        status,
        telomere: Some(Telomere {
            start: window_start + start,
            end: window_start + end,
            strand,
            window_limited,
        }),
    }
}

fn write_tsv(calls: &[SequenceEnds], path: &str) -> Result<()> {
    let mut f = LineWriter::new(File::create(path)?);
    writeln!(
        f,
        "id\tsequence_length\tside\tstatus\ttelomere_start\ttelomere_end\ttelomere_length\toffset\tstrand\twindow_limited"
    )?;
    for c in calls {
        for (side, call) in [(Side::Start, &c.start), (Side::End, &c.end)] {
            let fields = match &call.telomere {
                Some(t) => {
                    let offset = match side {
                        Side::Start => t.start,
                        Side::End => c.length - t.end,
                    };
                    format!(
                        "{}\t{}\t{}\t{}\t{}\t{}",
                        t.start,
                        t.end,
                        t.end - t.start,
                        offset,
                        t.strand.name(),
                        t.window_limited
                    )
                }
                None => "NA\tNA\tNA\tNA\tNA\tNA".to_string(),
            };
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{fields}",
                c.id,
                c.length,
                side.name(),
                call.status.name()
            )?;
        }
    }
    Ok(())
}

/// Telomeres found, as BED (0-based, half open), named by end and status.
fn write_bed(calls: &[SequenceEnds], path: &str) -> Result<()> {
    let mut f = LineWriter::new(File::create(path)?);
    for c in calls {
        for (side, call) in [(Side::Start, &c.start), (Side::End, &c.end)] {
            if let Some(t) = &call.telomere {
                writeln!(
                    f,
                    "{}\t{}\t{}\t{}_{}",
                    c.id,
                    t.start,
                    t.end,
                    side.name(),
                    call.status.name()
                )?;
            }
        }
    }
    Ok(())
}

fn write_summary(
    calls: &[SequenceEnds],
    config: &EndsConfig,
    window: usize,
    path: &str,
) -> Result<()> {
    let with = |n: usize| {
        calls
            .iter()
            .filter(|c| c.count(Status::Present) == n)
            .count()
    };
    let flagged = |status: Status| {
        flagged_ends(calls, status)
            .map(|(c, side, offset)| serde_json::json!({"id": c.id, "side": side.name(), "offset": offset}))
            .collect::<Vec<_>>()
    };
    let summary = serde_json::json!({
        "tidk_version": crate_version!(),
        "unit": config.unit,
        "window": window,
        "min_length": config.min_length,
        "max_offset": config.max_offset,
        "error_tolerant": config.error_tolerant,
        "sequences": calls.len(),
        "t2t": with(2),
        "one_end": with(1),
        "no_ends": with(0),
        "t2t_ids": calls
            .iter()
            .filter(|c| c.count(Status::Present) == 2)
            .map(|c| &c.id)
            .collect::<Vec<_>>(),
        "wrong_strand": flagged(Status::WrongStrand),
        "not_terminal": flagged(Status::NotTerminal),
    });
    let mut f = File::create(path)?;
    serde_json::to_writer_pretty(&mut f, &summary)?;
    writeln!(f)?;
    Ok(())
}

fn print_summary(calls: &[SequenceEnds]) {
    let with = |n: usize| {
        calls
            .iter()
            .filter(|c| c.count(Status::Present) == n)
            .count()
    };
    eprintln!(
        "[+]\tT2T: {}/{} sequences. One telomere: {}. No telomeres: {}.",
        with(2),
        calls.len(),
        with(1),
        with(0)
    );
    for (c, side, _) in flagged_ends(calls, Status::WrongStrand) {
        eprintln!(
            "[!]\t{} {}: telomere on the wrong strand, possibly a misjoin or an inverted end.",
            c.id,
            side.name()
        );
    }
    for (c, side, offset) in flagged_ends(calls, Status::NotTerminal) {
        eprintln!(
            "[!]\t{} {}: telomere {offset}bp from the end, check the sequence beyond it.",
            c.id,
            side.name()
        );
    }
}

/// Ends with a given status, with the distance of the telomere from the end.
fn flagged_ends(
    calls: &[SequenceEnds],
    status: Status,
) -> impl Iterator<Item = (&SequenceEnds, Side, usize)> {
    calls.iter().flat_map(move |c| {
        [(Side::Start, &c.start), (Side::End, &c.end)]
            .into_iter()
            .filter(move |(_, call)| call.status == status)
            .filter_map(move |(side, call)| {
                let t = call.telomere.as_ref()?;
                let offset = match side {
                    Side::Start => t.start,
                    Side::End => c.length - t.end,
                };
                Some((c, side, offset))
            })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config(unit: &str) -> EndsConfig {
        EndsConfig {
            unit: unit.into(),
            min_length: 500,
            max_offset: 1000,
            error_tolerant: true,
        }
    }

    /// a small deterministic pseudo random sequence
    fn random_seq(len: usize, mut state: u64) -> String {
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 62) as usize] as char
            })
            .collect()
    }

    #[test]
    fn test_unit_strand() {
        assert_eq!(unit_strand("AACCCT"), Strand::CRich);
        assert_eq!(unit_strand("TTAGGG"), Strand::GRich);
        assert_eq!(unit_strand("AATT"), Strand::Unknown);
    }

    #[test]
    fn test_start_telomere() {
        let seq = format!("{}{}", "CCCTAA".repeat(200), random_seq(5000, 1));
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::Present);
        let t = call.telomere.unwrap();
        assert_eq!(
            (t.start, t.strand, t.window_limited),
            (0, Strand::CRich, false)
        );
        assert!(t.end >= 1194);
    }

    #[test]
    fn test_end_telomere_coordinates() {
        let window = format!("{}{}", random_seq(5000, 2), "TTAGGG".repeat(200));
        let call = call_end(window.as_bytes(), Side::End, 100_000, &config("AACCCT"));
        assert_eq!(call.status, Status::Present);
        let t = call.telomere.unwrap();
        assert_eq!(t.end, 106_200);
        assert_eq!(t.strand, Strand::GRich);
    }

    #[test]
    fn test_wrong_strand() {
        // G-rich at the start of a sequence
        let seq = format!("{}{}", "TTAGGG".repeat(200), random_seq(5000, 3));
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::WrongStrand);
    }

    #[test]
    fn test_not_terminal_when_too_far_from_end() {
        let seq = format!(
            "{}{}{}",
            random_seq(2000, 4),
            "CCCTAA".repeat(200),
            random_seq(2000, 8)
        );
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::NotTerminal);
        // runs are found in chunks, so the start is only known to within a unit
        let start = call.telomere.unwrap().start;
        assert!((1994..=2000).contains(&start), "{start}");
    }

    #[test]
    fn test_inner_block_on_wrong_strand_is_absent() {
        let seq = format!(
            "{}{}{}",
            random_seq(2000, 9),
            "TTAGGG".repeat(200),
            random_seq(2000, 10)
        );
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::Absent);
    }

    #[test]
    fn test_terminal_preferred_over_longer_inner_block() {
        let seq = format!(
            "{}{}{}",
            "CCCTAA".repeat(100),
            random_seq(2000, 11),
            "CCCTAA".repeat(500)
        );
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::Present);
        assert_eq!(call.telomere.unwrap().start, 0);
    }

    #[test]
    fn test_absent_when_too_short() {
        let seq = format!("{}{}", "CCCTAA".repeat(50), random_seq(5000, 5));
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::Absent);
    }

    #[test]
    fn test_other_repeats_ignored() {
        let seq = format!("{}{}", "CCTAA".repeat(300), random_seq(5000, 6));
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert_eq!(call.status, Status::Absent);
    }

    #[test]
    fn test_blocks_merge_across_small_gaps() {
        let seq = format!(
            "{}{}{}",
            "CCCTAA".repeat(100),
            random_seq(50, 7),
            "CCCTAA".repeat(100)
        );
        let blocks = telomere_blocks(seq.as_bytes(), &config("AACCCT"));
        assert_eq!(blocks.len(), 1);
        assert_eq!(blocks[0].2, Strand::CRich);
    }

    #[test]
    fn test_window_limited() {
        let seq = "CCCTAA".repeat(1000);
        let call = call_end(seq.as_bytes(), Side::Start, 0, &config("AACCCT"));
        assert!(call.telomere.unwrap().window_limited);
    }
}
