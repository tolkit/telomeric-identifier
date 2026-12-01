use crate::{clades, input, utils, SubCommand};
use anyhow::{bail, Context, Result};
use std::fs::{create_dir_all, File};
use std::io::LineWriter;
use std::io::Write;
use std::path::PathBuf;
use std::process;

/// The entry point for `tidk find`.
///
/// Finder uses the clade specific telomere sequence and queries against the genome.
pub fn finder(matches: &clap::ArgMatches, sc: SubCommand) -> Result<()> {
    // print table of telomeric sequences
    let min_species = *matches
        .get_one::<u64>("min_species")
        .expect("errored by clap") as usize;
    if matches.get_flag("print") {
        clades::print_table(min_species)?;
        process::exit(1);
    }

    let input_fasta: PathBuf = matches
        .get_one::<PathBuf>("fasta")
        .expect("errored by clap")
        .clone();
    let reader = input::open(&input_fasta)?;

    let clade = matches
        .get_one::<String>("clade")
        .expect("errored by clap")
        .clone();

    let clade_info = clades::return_telomere_sequence(clade.clone(), min_species)?;
    if clade_info.length == 0 {
        bail!(
            "No telomeric repeat of {clade} is found in at least {min_species} species. Lower --min-species."
        );
    }

    if clade_info.length == 1 {
        eprintln!(
            "[+]\tSearching genome for a single telomeric repeat: {}",
            clade_info
                .seq
                .get(0)
                .context("Could not get the first element of `seq`.")?
        );
    } else if clade_info.length > 1 {
        eprintln!(
            "[+]\tSearching genome for {} telomeric repeats:",
            clade_info.length
        );
        for telomeric_repeat in 0..clade_info.length {
            eprintln!(
                "[+]\t\t{}",
                clade_info.seq.get(telomeric_repeat).context(format!(
                    "Could not get the {telomeric_repeat} element of `seq`."
                ))?
            );
        }
    }

    let window_size: usize = *matches.get_one::<usize>("window").expect("errored by clap");
    let outdir = matches.get_one::<PathBuf>("dir").expect("errored by clap");
    let output = matches
        .get_one::<PathBuf>("output")
        .expect("errored by clap");

    // create directory for output
    create_dir_all(outdir)?;

    // create file
    let file_name = format!(
        "{}/{}{}",
        outdir.display(),
        output.display(),
        "_telomeric_repeat_windows.tsv"
    );
    let finder_file = File::create(file_name)?;
    let mut finder_file = LineWriter::new(finder_file);
    // add headers
    writeln!(
        finder_file,
        "id\twindow\tforward_repeat_number\treverse_repeat_number\ttelomeric_repeat"
    )?;

    // the repeats and their reverse complements
    let telomeric_repeat = clade_info.seq.get_inner();
    let repeats = (0..clade_info.length)
        .map(|i| {
            let forward = telomeric_repeat.get(i).context(format!(
                "Could not get the telomeric repeat with index: {i}."
            ))?;
            Ok((forward.clone(), utils::reverse_complement(forward)))
        })
        .collect::<Result<Vec<_>>>()?;

    // count the windows of each sequence as it is read, and write them
    // (a repeat at a time) when it has been
    let mut counts = WindowCounts::new(repeats, window_size);
    input::window_batches(
        reader,
        &input_fasta,
        window_size,
        |id, offset, bases, last| {
            counts.add(bases)?;
            if last {
                counts.write(&mut finder_file, id, offset + bases.len())?;
                eprintln!("[+]\tChromosome {id} processed");
            }
            Ok(())
        },
    )?;
    eprintln!("[+]\tFinished searching genome.");

    // optional log file
    sc.log(matches)?;

    Ok(())
}

/// Counts of each repeat (and its reverse complement) in the windows of a
/// sequence, added a batch of whole windows at a time.
struct WindowCounts {
    repeats: Vec<(String, String)>,
    window_size: usize,
    counts: Vec<Vec<(usize, usize)>>,
}

impl WindowCounts {
    fn new(repeats: Vec<(String, String)>, window_size: usize) -> Self {
        let counts = vec![Vec::new(); repeats.len()];
        WindowCounts {
            repeats,
            window_size,
            counts,
        }
    }

    /// Counts the windows of the next bases of the sequence.
    fn add(&mut self, bases: &[u8]) -> Result<()> {
        for ((forward, reverse), counts) in self.repeats.iter().zip(&mut self.counts) {
            counts.extend(utils::window_counts_any(
                bases,
                self.window_size,
                forward,
                reverse,
            )?);
        }
        Ok(())
    }

    /// Writes a line per window of sequence `id` (`length` bp), all those of
    /// one repeat before the next's, and starts again.
    fn write<T: std::io::Write>(&mut self, file: &mut T, id: &str, length: usize) -> Result<()> {
        for ((forward, _), counts) in self.repeats.iter().zip(&mut self.counts) {
            for (i, (forward_repeat_number, reverse_repeat_number)) in counts.drain(..).enumerate()
            {
                let end = ((i + 1) * self.window_size).min(length);
                writeln!(
                    file,
                    "{id}\t{end}\t{forward_repeat_number}\t{reverse_repeat_number}\t{forward}"
                )?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::WindowCounts;
    use crate::clades::{Seq, TelomereSeq};

    // the output for a whole sequence, as text
    fn calc_windows(id: &str, seq: &[u8], ts: TelomereSeq, ws: usize) -> String {
        let repeats = ts
            .seq
            .get_inner()
            .iter()
            .map(|f| (f.clone(), crate::utils::reverse_complement(f)))
            .collect();
        let mut counts = WindowCounts::new(repeats, ws);
        counts.add(seq).unwrap();
        let mut out = Vec::new();
        counts.write(&mut out, id, seq.len()).unwrap();
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn test_search_1() {
        let apiales = TelomereSeq {
            clade: "Apiales".to_string(),
            seq: Seq(vec!["AAACCCT".to_string()]),
            length: 1,
        };

        let windows_calculation = calc_windows(
            "test1",
            b"AAACCCTAAACCCTAAACCCTTGAGAGAGGGGGTGTGGGGAGGGGTTGAGAAACCCT",
            apiales,
            20,
        );

        let rows: Vec<&str> = windows_calculation.lines().collect();

        // three in first window
        assert_eq!(rows[0], "test1\t20\t2\t0\tAAACCCT");
        // none in second
        assert_eq!(rows[1], "test1\t40\t0\t0\tAAACCCT");
        // two in third
        assert_eq!(rows[2], "test1\t57\t1\t0\tAAACCCT");
    }

    /// Two repeats: all the windows of the first, then the second's.
    #[test]
    fn repeats_in_turn() {
        let ts = TelomereSeq {
            clade: "x".to_string(),
            seq: Seq(vec!["TTAGG".to_string(), "TTTAGGG".to_string()]),
            length: 2,
        };
        let out = calc_windows("s", b"TTAGGTTAGGTTTAGGGcccta", ts, 10);
        let rows: Vec<&str> = out.lines().collect();
        assert_eq!(
            rows,
            [
                "s\t10\t2\t0\tTTAGG",
                "s\t20\t1\t0\tTTAGG",
                "s\t22\t0\t0\tTTAGG",
                "s\t10\t0\t0\tTTTAGGG",
                "s\t20\t1\t0\tTTTAGGG",
                "s\t22\t0\t0\tTTTAGGG",
            ]
        );
    }
}
