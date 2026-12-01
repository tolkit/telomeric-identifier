use crate::{input, utils, SubCommand};
use anyhow::Result;
use std::fs::{create_dir_all, File};
use std::io::LineWriter;
use std::io::Write;
use std::path::PathBuf;

/// The entry point for `tidk search`.
pub fn search(matches: &clap::ArgMatches, sc: SubCommand) -> Result<()> {
    let input_fasta = matches
        .get_one::<PathBuf>("fasta")
        .expect("errored by clap");
    let reader = input::open(input_fasta)?;

    let telomeric_repeat = matches
        .get_one::<String>("string")
        .expect("errored by clap");
    let extension = matches
        .get_one::<String>("extension")
        .expect("defaulted by clap");
    eprintln!("[+]\tSearching genome for telomeric repeat: {telomeric_repeat}");

    let window_size = *matches
        .get_one::<usize>("window")
        .expect("defaulted by clap");
    let outdir = matches
        .get_one::<PathBuf>("dir")
        .expect("defaulted by clap");
    let output = matches
        .get_one::<PathBuf>("output")
        .expect("errored by clap");

    // create directory for output
    create_dir_all(outdir)?;

    // create file
    let file_name = format!(
        "{}/{}{}{}",
        outdir.display(),
        output.display(),
        "_telomeric_repeat_windows.",
        extension
    );
    let search_file = File::create(file_name)?;
    let mut search_file = LineWriter::new(search_file);

    // add headers if extension/file type is a csv
    if extension == "tsv" {
        writeln!(
            search_file,
            "id\twindow\tforward_repeat_number\treverse_repeat_number\ttelomeric_repeat"
        )?;
    }

    // count the windows of each sequence as it is read
    let forward = telomeric_repeat.to_uppercase();
    let reverse = utils::reverse_complement(&forward).to_uppercase();
    input::window_batches(
        reader,
        input_fasta,
        window_size,
        |id, offset, bases, last| {
            write_window_counts(
                &mut search_file,
                id,
                offset,
                bases,
                &forward,
                &reverse,
                window_size,
                extension,
            )?;
            if last {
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

/// Count occurrences of the (uppercase) repeat and its reverse complement in
/// each window of `bases`, which start `offset` bp into sequence `id`, and
/// write a line per window.
#[allow(clippy::too_many_arguments)]
fn write_window_counts<T: std::io::Write>(
    file: &mut T,
    id: &str,
    offset: usize,
    bases: &[u8],
    forward: &str,
    reverse: &str,
    window_size: usize,
    extension: &str,
) -> Result<()> {
    let counts = utils::window_counts_any(bases, window_size, forward, reverse)?;
    for (i, (forward_repeat_number, reverse_repeat_number)) in counts.into_iter().enumerate() {
        let start = offset + i * window_size;
        let end = (start + window_size).min(offset + bases.len());
        if extension == "tsv" {
            writeln!(
                file,
                "{id}\t{end}\t{forward_repeat_number}\t{reverse_repeat_number}\t{forward}"
            )?;
        } else {
            // for bedgraph only four columns, and sum the forward & reverse for convenience
            writeln!(
                file,
                "{}\t{}\t{}\t{}",
                id,
                start,
                end,
                forward_repeat_number + reverse_repeat_number,
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::write_window_counts;

    // the output for a whole sequence, as text
    fn calc_windows(id: &str, seq: &[u8], repeat: &str, ws: usize) -> String {
        let mut out = Vec::new();
        let forward = repeat.to_uppercase();
        let reverse = crate::utils::reverse_complement(&forward).to_uppercase();
        write_window_counts(&mut out, id, 0, seq, &forward, &reverse, ws, "tsv").unwrap();
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn test_search_1() {
        let windows_calculation = calc_windows(
            "test1",
            b"TTAGGTTAGGTTAGGCAGCATCACACTGATCATCTGATTAGGTTAGGTTAGG",
            "TTAGG",
            20,
        );

        let rows: Vec<&str> = windows_calculation.lines().collect();

        // three in first window
        assert_eq!(rows[0], "test1\t20\t3\t0\tTTAGG");
        // none in second
        assert_eq!(rows[1], "test1\t40\t0\t0\tTTAGG");
        // two in third
        assert_eq!(rows[2], "test1\t52\t2\t0\tTTAGG");
    }

    /// Batches of whole windows give the same lines as the whole sequence.
    #[test]
    fn batches_as_whole() {
        let seq: Vec<u8> = (0..1003).map(|i| b"TTAGGcctaaN"[(i * 7) % 11]).collect();
        let whole = calc_windows("s", &seq, "ttagg", 10);
        let mut out = Vec::new();
        for (i, part) in seq.chunks(100).enumerate() {
            write_window_counts(&mut out, "s", i * 100, part, "TTAGG", "CCTAA", 10, "tsv").unwrap();
        }
        assert_eq!(String::from_utf8(out).unwrap(), whole);
    }
}
