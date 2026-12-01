//! Sequence input, read with [mmft](https://crates.io/crates/mmft): FASTA,
//! FASTQ or GenBank/EMBL, plain or compressed (gzip, bgzip or zstd).
//!
//! Subcommands that need only part of each sequence ([`regions`]) read
//! plain FASTA and bgzip through an index: the `.fai` (and `.gzi`) next to
//! the file if they are no older than it, or else an index built in memory.
//! Everything else is read through, with gzip decoded on several threads.

use anyhow::{anyhow, bail, Result};
use rayon::prelude::*;
use std::path::{Path, PathBuf};

/// Most threads to read with (gzip and bgzip inflation, indexed reads).
/// Indexed reads on every core of a large node were 2.4x slower than on 8,
/// and one reader can't take inflated data much faster than that.
const READ_THREADS: usize = 8;

/// Threads to read with: the thread pool's, at most [`READ_THREADS`].
pub(crate) fn read_threads() -> usize {
    rayon::current_num_threads().clamp(1, READ_THREADS)
}

/// Bases handed on at a time by [`window_batches`] (few in tests, so that
/// sequences take several batches).
#[cfg(not(test))]
const BATCH_BASES: usize = 32 << 20;
#[cfg(test)]
const BATCH_BASES: usize = 64;

/// A sequence record.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Record {
    id: String,
    desc: Option<String>,
    seq: Vec<u8>,
}

impl Record {
    /// A record from its parts.
    pub fn with_attrs(id: &str, desc: Option<&str>, seq: &[u8]) -> Self {
        Record {
            id: id.to_owned(),
            desc: desc.map(|d| d.to_owned()),
            seq: seq.to_vec(),
        }
    }

    /// The ID: the header up to the first space or tab.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// The rest of the header, if any.
    pub fn desc(&self) -> Option<&str> {
        self.desc.as_deref()
    }

    /// The sequence, as in the file (case and all), without line breaks.
    pub fn seq(&self) -> &[u8] {
        &self.seq
    }
}

/// Fails if `bases` has spaces, tabs or form feeds. mmft reads them as
/// bases (samtools doesn't), so lengths and coordinates would be off
/// without any error.
pub(crate) fn check_bases(id: &str, bases: &[u8], path: &Path) -> Result<()> {
    if memchr::memchr3(b' ', b'\t', b'\x0c', bases).is_some() {
        bail!(
            "Sequence {id} in {} has spaces or tabs in its sequence lines. Remove them (e.g. with `sed '/^>/!s/[[:space:]]//g'`) and run again.",
            path.display()
        );
    }
    Ok(())
}

/// The ID in a header, as a string.
fn id_string(head: &[u8]) -> String {
    String::from_utf8_lossy(mmft::id_of(head)).into_owned()
}

/// Whole records in file order, each with its sequence in memory. A record
/// that can't be read is an error, after which there are no more.
pub struct Records {
    reader: mmft::Reader,
    path: PathBuf,
    failed: bool,
}

/// Opens `path` to read with mmft, on [`read_threads`] threads.
pub(crate) fn open(path: &Path) -> Result<mmft::Reader> {
    mmft::open_with_threads(path, read_threads())
}

/// Opens `path` to read its records in order ([`Records`]).
pub fn records(path: &Path) -> Result<Records> {
    Ok(Records {
        reader: open(path)?,
        path: path.to_owned(),
        failed: false,
    })
}

impl Iterator for Records {
    type Item = Result<Record>;

    fn next(&mut self) -> Option<Result<Record>> {
        if self.failed {
            return None;
        }
        let record = match self.reader.next() {
            Ok(None) => return None,
            Ok(Some(r)) => {
                let id = String::from_utf8_lossy(r.id()).into_owned();
                let desc = r.desc().map(|d| String::from_utf8_lossy(d).into_owned());
                let seq = r.bases().into_owned();
                check_bases(&id, &seq, &self.path).map(|()| Record { id, desc, seq })
            }
            Err(e) => Err(e),
        };
        self.failed = record.is_err();
        Some(record)
    }
}

/// Parts of a sequence: its ID, its length, and the bases of the regions
/// asked for (case as in the file), in the order asked.
#[derive(Debug)]
pub(crate) struct Regions {
    pub id: String,
    pub length: usize,
    pub seqs: Vec<Vec<u8>>,
}

/// A sequence in an index, its ID, and the regions wanted of it.
type Wanted<'a> = (&'a mmft::Entry, String, Vec<(usize, usize)>);

/// Bases fetched at a time through an index by [`each_region`] (few in
/// tests, so that there are several fetches).
#[cfg(not(test))]
const FETCH_BASES: usize = 64 << 20;
#[cfg(test)]
const FETCH_BASES: usize = 100;

/// Calls `each`, in file order, with the regions `want(id, length)` gives
/// for each sequence (0-based, end exclusive, within the sequence); `None`
/// skips the sequence.
///
/// With `indexed`, plain FASTA and bgzip are read through an index (on disk
/// or built in memory), so only the regions are read, about [`FETCH_BASES`]
/// at a time on at most [`READ_THREADS`] threads. Building an index in
/// memory reads a bgzip file through once, so this pays when the regions are
/// a small part of the input. Otherwise each sequence is read whole, and
/// `each` called as it is read.
pub(crate) fn each_region<W, F>(path: &Path, indexed: bool, want: W, mut each: F) -> Result<()>
where
    W: Fn(&str, usize) -> Option<Vec<(usize, usize)>> + Sync,
    F: FnMut(Regions) -> Result<()>,
{
    let threads = read_threads();
    let index = match indexed {
        true => mmft::Indexed::open_or_build(path, threads)?,
        false => None,
    };
    if let Some(index) = index {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        // the sequences wanted, and how much of each
        let wanted: Vec<Wanted> = index
            .fai
            .entries
            .iter()
            .filter_map(|e| {
                let id = String::from_utf8_lossy(&e.name).into_owned();
                want(&id, e.len as usize).map(|w| (e, id, w))
            })
            .collect();
        let mut rest = &wanted[..];
        while !rest.is_empty() {
            // the next sequences, up to about FETCH_BASES of regions
            let (mut n, mut bases) = (0, 0);
            while n < rest.len() && (n == 0 || bases < FETCH_BASES) {
                bases += rest[n].2.iter().map(|(from, to)| to - from).sum::<usize>();
                n += 1;
            }
            let (batch, later) = rest.split_at(n);
            rest = later;
            let fetched: Vec<Regions> = pool.install(|| {
                batch
                    .par_iter()
                    .map_init(
                        || index.fetcher(),
                        |fetcher, (e, id, regions)| -> Result<Regions> {
                            let fetcher = fetcher.as_mut().map_err(|err| anyhow!("{err:#}"))?;
                            let mut seqs = Vec::with_capacity(regions.len());
                            for &(from, to) in regions {
                                let mut s = Vec::with_capacity(to - from);
                                fetcher.fetch(e, from as u64, to as u64, &mut s)?;
                                check_bases(id, &s, path)?;
                                seqs.push(s);
                            }
                            Ok(Regions {
                                id: id.clone(),
                                length: e.len as usize,
                                seqs,
                            })
                        },
                    )
                    .collect::<Result<_>>()
            })?;
            for r in fetched {
                each(r)?;
            }
        }
        return Ok(());
    }

    let mut reader = mmft::open_with_threads(path, threads)?;
    let (mut head, mut bases) = (Vec::new(), Vec::new());
    loop {
        bases.clear();
        let more = reader.next_streaming(&mut head, |chunk| {
            mmft::seq::strip_newlines(chunk, &mut bases);
            Ok(())
        })?;
        if !more {
            return Ok(());
        }
        let id = id_string(&head);
        let Some(wanted) = want(&id, bases.len()) else {
            continue;
        };
        let mut seqs = Vec::with_capacity(wanted.len());
        for (from, to) in wanted {
            let s = &bases[from..to];
            check_bases(&id, s, path)?;
            seqs.push(s.to_vec());
        }
        each(Regions {
            id,
            length: bases.len(),
            seqs,
        })?;
    }
}

/// [`each_region`], collected.
#[allow(dead_code)]
pub(crate) fn regions<W>(path: &Path, indexed: bool, want: W) -> Result<Vec<Regions>>
where
    W: Fn(&str, usize) -> Option<Vec<(usize, usize)>> + Sync,
{
    let mut all = Vec::new();
    each_region(path, indexed, want, |r| {
        all.push(r);
        Ok(())
    })?;
    Ok(all)
}

/// Streams the bases of each sequence of `reader` (opened from `path`) in
/// file order, for counting in
/// windows of `window` bp, without holding a whole sequence in memory:
/// `each(id, offset, bases, last)` gets whole windows at a time (about
/// [`BATCH_BASES`] at once), from `offset` bp into the sequence. The last
/// call for a sequence (`last`) has what is left, possibly nothing, and
/// ends in a part window if the length isn't a multiple of `window`.
pub(crate) fn window_batches<F>(
    mut reader: mmft::Reader,
    path: &Path,
    window: usize,
    mut each: F,
) -> Result<()>
where
    F: FnMut(&str, usize, &[u8], bool) -> Result<()>,
{
    if window == 0 {
        bail!("The window size must be at least 1.");
    }
    let batch = (BATCH_BASES / window).max(1) * window;
    let (mut head, mut bases) = (Vec::new(), Vec::new());
    while let Some(format) = reader.next_header(&mut head)? {
        let id = id_string(&head);
        bases.clear();
        let mut offset = 0;
        let more = reader.stream_seq(format, |chunk| {
            mmft::seq::strip_newlines(chunk, &mut bases);
            if bases.len() >= batch {
                let whole = bases.len() / window * window;
                check_bases(&id, &bases[..whole], path)?;
                each(&id, offset, &bases[..whole], false)?;
                offset += whole;
                bases.drain(..whole);
            }
            Ok(())
        })?;
        check_bases(&id, &bases, path)?;
        each(&id, offset, &bases, true)?;
        if !more {
            break;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn file(name: &str, content: &[u8]) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("tidk-input-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        std::fs::File::create(&path)
            .unwrap()
            .write_all(content)
            .unwrap();
        path
    }

    #[test]
    fn records_in_order() {
        let p = file("r.fa", b">a desc here\nACGT\nac\n>b\n\n>c\nNN\r\nGG\r\n");
        let r: Vec<Record> = records(&p).unwrap().map(|r| r.unwrap()).collect();
        assert_eq!(r.len(), 3);
        assert_eq!(
            (r[0].id(), r[0].desc(), r[0].seq()),
            ("a", Some("desc here"), &b"ACGTac"[..])
        );
        assert_eq!((r[1].id(), r[1].seq()), ("b", &b""[..]));
        assert_eq!((r[2].id(), r[2].seq()), ("c", &b"NNGG"[..]));
    }

    #[test]
    fn spaces_are_an_error() {
        let p = file("s.fa", b">a\nACGT \nACGT\n");
        let e = records(&p).unwrap().next().unwrap().unwrap_err();
        assert!(e.to_string().contains("spaces or tabs"), "{e}");
        let e = window_batches(open(&p).unwrap(), &p, 3, |_, _, _, _| Ok(())).unwrap_err();
        assert!(e.to_string().contains("spaces or tabs"), "{e}");
    }

    /// Indexed and read-through regions agree, and batches cover each
    /// sequence in whole windows.
    #[test]
    fn regions_and_batches() {
        let mut fa = Vec::new();
        let mut seqs = Vec::new();
        for (i, n) in [1usize, 59, 60, 61, 250, 1000].into_iter().enumerate() {
            let s: Vec<u8> = (0..n).map(|j| b"ACGTacgtN"[(i * 7 + j * 13) % 9]).collect();
            fa.extend_from_slice(format!(">s{i} x\n").as_bytes());
            for line in s.chunks(60) {
                fa.extend_from_slice(line);
                fa.push(b'\n');
            }
            seqs.push(s);
        }
        let plain = file("x.fa", &fa);
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(&fa).unwrap();
        let gzipped = file("x.fa.gz", &gz.finish().unwrap());
        let want =
            |_: &str, len: usize| (len > 1).then(|| vec![(0, len / 3), (len / 2, len), (1, 2)]);
        for (p, indexed) in [(&plain, true), (&plain, false), (&gzipped, true)] {
            let got = regions(p, indexed, want).unwrap();
            let expect: Vec<_> = seqs
                .iter()
                .enumerate()
                .filter(|(_, s)| s.len() > 1)
                .collect();
            assert_eq!(got.len(), expect.len());
            for (r, (i, s)) in got.iter().zip(expect) {
                assert_eq!(
                    (r.id.as_str(), r.length),
                    (format!("s{i}").as_str(), s.len())
                );
                let n = s.len();
                assert_eq!(
                    r.seqs,
                    vec![s[..n / 3].to_vec(), s[n / 2..].to_vec(), s[1..2].to_vec()]
                );
            }
            for window in [1, 7, 60, 2000] {
                let mut got: Vec<(String, Vec<u8>)> = Vec::new();
                window_batches(open(p).unwrap(), p, window, |id, offset, bases, last| {
                    if offset == 0 {
                        got.push((id.to_owned(), Vec::new()));
                    }
                    let cur = got.last_mut().unwrap();
                    assert_eq!(cur.1.len(), offset);
                    assert!(last || bases.len() % window == 0);
                    cur.1.extend_from_slice(bases);
                    Ok(())
                })
                .unwrap();
                let expect: Vec<(String, Vec<u8>)> = seqs
                    .iter()
                    .enumerate()
                    .map(|(i, s)| (format!("s{i}"), s.clone()))
                    .collect();
                assert_eq!(got, expect);
            }
        }
    }
}
