//! Tandem arrays for `tidk caps`, found by [mmsat](https://crates.io/crates/mmsat).
//!
//! mmsat runs three detectors on each sequence: its satellite engine (k-mer
//! recurrence; arrays of 1 kb or more, in three copies or more), a
//! short-period detector (periods of 1-50 bp, scored as Tandem Repeats Finder
//! scores them) and a neighbour-copy detector (arrays of few or diverged
//! copies, after FasTAN). caps keeps their arrays by four rules of its own:
//!
//! - above [`LONG_PERIOD`] an array needs [`MIN_COPIES_LONG`] copies, as two
//!   copies of a repeat in tandem are not a satellite, unless it may run on
//!   past an edge of the window (no room for another copy between it and the
//!   edge), where [`MIN_COPIES`] are enough: a 5.7 kb unit in 5-6 copies at
//!   fly chromosome ends shows 2-2.5 copies in a 20 kb window. The longest
//!   period found is a third of the window either way ([`longest_period`]);
//! - an array of the neighbour-copy detector must repeat at its period more
//!   than by chance ([`periodic`]): in AT-rich sequence that detector aligns
//!   chance similarity into arrays across whole windows. On random sequence
//!   of 80-90% AT, mmsat 0.4 called 25 such arrays of 1.3-20 kb (copy
//!   identity 0.59-0.79), none of which passes; planted arrays with copies up
//!   to 30% diverged all pass;
//! - arrays of different detectors can overlap (a microsatellite inside a
//!   satellite monomer): the longest are kept first, and an array overlapping
//!   those kept by more than [`MAX_OVERLAP`] of its length is dropped;
//! - arrays shorter than [`MIN_ARRAY_LENGTH`] are dropped.
//!
//! Each sequence is searched on its own, so the arrays of a window never
//! depend on the other windows. mmsat's own families are not used: caps
//! groups arrays by their k-mers ([`Array::kmers`], [`Array::repeated`]),
//! which also places read overhangs in the assembly's families and keeps
//! telomere variants with the telomere.

use std::collections::HashSet;
use std::hash::BuildHasherDefault;

/// A set of k-mer codes, with a fast hash (nothing depends on its order).
pub(crate) type CodeSet = HashSet<u32, BuildHasherDefault<crate::anchor::KmerHasher>>;

/// k-mer length for comparing arrays (families, telomeric units).
pub(crate) const FAMILY_K: usize = 8;
/// Arrays shorter than this are not kept.
const MIN_ARRAY_LENGTH: usize = 40;
/// Arrays need at least this many copies (mmsat's neighbour-copy detector
/// asks for as many).
const MIN_COPIES: f64 = 1.9;
/// Above this period, arrays need [`MIN_COPIES_LONG`] copies: two copies of a
/// dispersed repeat a few kb apart otherwise pass as a long-period array.
pub(crate) const LONG_PERIOD: usize = 2000;
const MIN_COPIES_LONG: f64 = 3.0;
/// An array overlapping longer ones by more than this fraction of its length
/// is dropped.
const MAX_OVERLAP: f64 = 0.5;
/// [`periodic`]: the density one period back must exceed the density at 1.5
/// periods (where copies don't line up) by this much, and be at least
/// [`MIN_RATIO`] times it. Calibrated on mmsat 0.4's neighbour-copy arrays:
/// the 25 chance arrays in random sequence of 80-90% AT, its calls in the
/// random flanks of planted arrays, and random sequence of 80% and 90% AT at
/// periods of 300, 2,000 and 6,666 bp exceeded by at most 0.0071 (ratio 1.13
/// there); planted arrays with copies 30% diverged by 0.0126 or more (ratio
/// 3.6 or more), 25% diverged by 0.0236 or more.
const MIN_EXCESS: f64 = 0.01;
const MIN_RATIO: f64 = 2.0;

/// The fraction of the positions of `region` whose [`FAMILY_K`]-mer occurs
/// `lag` back, within `t` either way (the shift an indel may cause).
fn lag_density(codes: &[Option<u32>], lag: usize, t: usize) -> f64 {
    let (mut hits, mut n) = (0usize, 0usize);
    for (i, &c) in codes.iter().enumerate() {
        if c.is_none() || i + t < lag {
            continue;
        }
        n += 1;
        // earlier positions i - lag - t ..= i - lag + t
        let (lo, hi) = (i.saturating_sub(lag + t), (i + t + 1 - lag).min(i));
        if codes[lo..hi].contains(&c) {
            hits += 1;
        }
    }
    hits as f64 / n.max(1) as f64
}

/// Does `region` repeat at `period` more than its composition gives by
/// chance? Its [`lag_density`] at the period, against that at 1.5 periods
/// (both within period/50): chance matches are as frequent at either lag,
/// however AT-rich the sequence (in 90% AT, 0.06 at 2 kb and 0.17 at 6.7 kb),
/// while copies 70% identical add over 0.01 at the period alone.
fn periodic(region: &[u8], period: usize) -> bool {
    let codes = kmer_codes(region, FAMILY_K);
    let t = (period / 50).max(1);
    let at = lag_density(&codes, period, t);
    let control = lag_density(&codes, period + period / 2, t);
    at - control >= MIN_EXCESS && at >= MIN_RATIO * control
}

/// The copies an array of period `d` needs.
fn min_copies(d: usize) -> f64 {
    if d > LONG_PERIOD {
        MIN_COPIES_LONG
    } else {
        MIN_COPIES
    }
}

/// The longest period an array can have in a sequence of `window` bp when
/// periods up to `max_period` are searched: the array must fit its copies in
/// the window, so above [`LONG_PERIOD`] this is a third of the window (6,666
/// bp in 20 kb), whatever `max_period` is.
pub(crate) fn longest_period(max_period: usize, window: usize) -> usize {
    let long = (window as f64 / MIN_COPIES_LONG) as usize;
    let by_window = if long > LONG_PERIOD {
        long
    } else {
        ((window as f64 / MIN_COPIES) as usize).min(LONG_PERIOD)
    };
    max_period.min(by_window)
}

/// One tandem array, in sequence coordinates (0-based, half open).
#[derive(Debug, Clone)]
pub(crate) struct Array {
    pub(crate) start: usize,
    pub(crate) end: usize,
    /// mmsat's period: the median length of the copies inside the array.
    pub(crate) period: usize,
    /// mmsat's consensus monomer, as read in the sequence.
    pub(crate) consensus: Vec<u8>,
    /// [`FAMILY_K`]-mers of the consensus in tandem, as read. The consensus
    /// averages out divergence between copies, so arrays of one family share
    /// most of these wherever they are; but indels blur the consensus of long
    /// units, hence also `repeated`.
    pub(crate) kmers: CodeSet,
    /// [`FAMILY_K`]-mers seen at least twice in the array, as read.
    pub(crate) repeated: CodeSet,
}

impl Array {
    pub(crate) fn len(&self) -> usize {
        self.end - self.start
    }
}

fn base_code(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// 2-bit codes of the k-mer starting at each position (None if it has an N).
pub(crate) fn kmer_codes(seq: &[u8], k: usize) -> Vec<Option<u32>> {
    let mask = if k == 16 {
        u32::MAX
    } else {
        (1u32 << (2 * k)) - 1
    };
    let mut out = vec![None; seq.len().saturating_sub(k - 1)];
    let mut code = 0u32;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        match base_code(b) {
            Some(c) => {
                code = ((code << 2) | c) & mask;
                valid += 1;
            }
            None => valid = 0,
        }
        if i + 1 >= k && valid >= k {
            out[i + 1 - k] = Some(code);
        }
    }
    out
}

/// Reverse complement of a 2-bit k-mer code.
pub(crate) fn revcomp_code(mut code: u32, k: usize) -> u32 {
    let mut rc = 0u32;
    for _ in 0..k {
        rc = (rc << 2) | (3 - (code & 3));
        code >>= 2;
    }
    rc
}

/// The lesser of a k-mer code and its reverse complement.
pub(crate) fn canonical_code(code: u32, k: usize) -> u32 {
    code.min(revcomp_code(code, k))
}

/// Tandem arrays in `seq` with periods up to `max_period` (sorted by start),
/// found by mmsat and kept by the rules in the module docs.
pub(crate) fn find_arrays(seq: &[u8], max_period: usize) -> Vec<Array> {
    if seq.is_empty() {
        return Vec::new();
    }
    let params = mmsat::Params {
        max_period: max_period.min(u32::MAX as usize) as u32,
        diverged: Some(mmsat::DivergedParams {
            max_period,
            ..mmsat::DivergedParams::default()
        }),
        keep_copies: false,
        ..mmsat::Params::default()
    };
    let report = mmsat::find_arrays(&[mmsat::Sequence::from_ascii("seq", seq)], &params);
    let longest = longest_period(max_period, seq.len());
    let mut found: Vec<&mmsat::Array> = report
        .arrays
        .iter()
        .filter(|a| {
            let (len, period) = (a.end - a.start, a.period() as usize);
            // no room for another copy between the array and an edge: it may
            // run on past it, so its copies there are not all in view
            let open = a.start < period || seq.len() - a.end < period;
            let copies = if open { MIN_COPIES } else { min_copies(period) };
            len >= MIN_ARRAY_LENGTH
                && period > 0
                && period <= longest
                && len as f64 >= copies * period as f64
                && (a.detector != mmsat::Detector::Diverged
                    || periodic(&seq[a.start..a.end], period))
        })
        .collect();
    // the longest first; ties by position, then period, so the choice never
    // depends on mmsat's order
    found.sort_by_key(|a| (std::cmp::Reverse(a.end - a.start), a.start, a.period()));
    let mut chosen: Vec<&mmsat::Array> = Vec::new();
    for a in found {
        let overlap: usize = chosen
            .iter()
            .map(|c| c.end.min(a.end).saturating_sub(c.start.max(a.start)))
            .sum();
        if overlap as f64 <= MAX_OVERLAP * (a.end - a.start) as f64 {
            chosen.push(a);
        }
    }
    chosen.sort_by_key(|a| (a.start, a.end));
    chosen
        .into_iter()
        .map(|a| {
            let consensus = a.consensus_seq();
            Array {
                start: a.start,
                end: a.end,
                period: a.period() as usize,
                kmers: unit_kmers(&consensus),
                consensus: consensus.into_bytes(),
                repeated: repeated_kmers(&seq[a.start..a.end]),
            }
        })
        .collect()
}

/// [`FAMILY_K`]-mers occurring at least twice in a region.
fn repeated_kmers(region: &[u8]) -> CodeSet {
    const _: () = assert!(2 * FAMILY_K <= 32);
    let mut seen = vec![0u64; (1usize << (2 * FAMILY_K)).div_ceil(64)];
    let mut repeated = CodeSet::default();
    for c in kmer_codes(region, FAMILY_K).into_iter().flatten() {
        let (word, bit) = ((c >> 6) as usize, c & 63);
        if seen[word] >> bit & 1 == 1 {
            repeated.insert(c);
        } else {
            seen[word] |= 1 << bit;
        }
    }
    repeated
}

/// [`FAMILY_K`]-mers of a unit repeated in tandem, e.g. a telomeric unit.
pub(crate) fn unit_kmers(unit: &str) -> CodeSet {
    let copies = FAMILY_K.div_ceil(unit.len().max(1)) + 2;
    kmer_codes(unit.repeat(copies).as_bytes(), FAMILY_K)
        .into_iter()
        .flatten()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_seq(len: usize, mut state: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    /// `copies` copies of `unit`, each base substituted with probability `div`.
    fn diverged(unit: &[u8], copies: usize, div: f64, mut state: u64) -> Vec<u8> {
        let mut out = Vec::new();
        for _ in 0..copies {
            for &b in unit {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let r = (state >> 11) as f64 / (1u64 << 53) as f64;
                out.push(if r < div {
                    b"ACGT"[((state >> 3) % 4) as usize]
                } else {
                    b
                });
            }
        }
        out
    }

    /// Random sequence with `at` of its bases A or T.
    fn at_rich(len: usize, at: f64, mut state: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let r = (state >> 11) as f64 / (1u64 << 53) as f64;
                if r < at / 2.0 {
                    b'A'
                } else if r < at {
                    b'T'
                } else if r < at + (1.0 - at) / 2.0 {
                    b'C'
                } else {
                    b'G'
                }
            })
            .collect()
    }

    fn periods(arrays: &[Array]) -> Vec<(usize, usize)> {
        arrays.iter().map(|a| (a.period, a.len())).collect()
    }

    #[test]
    fn test_kmer_codes_and_revcomp() {
        let codes = kmer_codes(b"ACGTNACGTA", 4);
        assert_eq!(codes[0], Some(0b00011011));
        assert_eq!(codes[1], None);
        assert_eq!(codes[5], Some(0b00011011));
        // ACGT is its own reverse complement
        assert_eq!(revcomp_code(0b00011011, 4), 0b00011011);
        // AAAA -> TTTT
        assert_eq!(revcomp_code(0, 4), 0b11111111);
    }

    #[test]
    fn test_finds_satellite_in_random_sequence() {
        let unit = random_seq(176, 1);
        let mut seq = random_seq(3000, 2);
        seq.extend(diverged(&unit, 20, 0.08, 3));
        seq.extend(random_seq(3000, 4));
        let arrays = find_arrays(&seq, 2000);
        let a = arrays.iter().max_by_key(|a| a.len()).unwrap();
        assert!(a.period.abs_diff(176) <= 3, "period {}", a.period);
        assert!(a.start.abs_diff(3000) < 200 && a.end.abs_diff(3000 + 176 * 20) < 200);
        assert_eq!(a.consensus.len().abs_diff(176), 0, "consensus {}", a.consensus.len());
    }

    #[test]
    fn test_long_unit_needs_three_copies() {
        // a 2,150 bp unit in 8 diverged copies is an array at its period
        let unit = random_seq(2150, 11);
        let mut seq = random_seq(1000, 12);
        seq.extend(diverged(&unit, 8, 0.05, 13));
        seq.extend(random_seq(1000, 14));
        let arrays = find_arrays(&seq, 10_000);
        let a = arrays.iter().max_by_key(|a| a.len()).unwrap();
        assert!(a.period.abs_diff(2150) <= 43, "period {}", a.period);
        // two copies of a 3 kb dispersed repeat 6 kb apart are not
        let element = random_seq(3000, 15);
        let mut seq = random_seq(2000, 16);
        seq.extend(diverged(&element, 1, 0.02, 17));
        seq.extend(random_seq(3000, 18));
        seq.extend(diverged(&element, 1, 0.02, 19));
        seq.extend(random_seq(2000, 20));
        let arrays = find_arrays(&seq, 10_000);
        assert!(arrays.iter().all(|a| a.period < 2000), "{:?}", periods(&arrays));
        // nor are two adjacent copies of a 3 kb unit inside the window
        let mut seq = random_seq(4000, 21);
        seq.extend(diverged(&element, 2, 0.02, 22));
        seq.extend(random_seq(4000, 23));
        let arrays = find_arrays(&seq, 10_000);
        assert!(arrays.iter().all(|a| a.period < 2000), "{:?}", periods(&arrays));
    }

    #[test]
    fn test_long_unit_running_off_the_window() {
        // a 5.7 kb unit in 2.5 copies reaching the edge of a 20 kb window (as
        // at fly chromosome ends, where the array runs on inwards) is kept
        let unit = random_seq(5700, 80);
        let mut seq = random_seq(5750, 81);
        seq.extend(diverged(&unit, 3, 0.01, 82));
        seq.truncate(20_000);
        let arrays = find_arrays(&seq, 10_000);
        assert!(
            arrays.iter().any(|a| a.period.abs_diff(5700) <= 114 && a.end > 19_000),
            "{:?}",
            periods(&arrays)
        );
        // but never above a third of the window
        let unit = random_seq(8000, 83);
        let seq = diverged(&unit, 3, 0.01, 84);
        let arrays = find_arrays(&seq[..20_000], 10_000);
        assert!(arrays.iter().all(|a| a.period <= 6666), "{:?}", periods(&arrays));
    }

    #[test]
    fn test_no_chance_arrays_in_at_rich_sequence() {
        // AT-rich sequence (as in fly genomes) has chance similarity at any
        // lag; it must not make long arrays, of any period (mmsat 0.4's
        // neighbour-copy detector called whole-window arrays in seeds 44 and
        // 45 at 80% AT)
        for (at, seeds) in [(0.8, 40..46), (0.9, 40..43)] {
            let seqs: Vec<Vec<u8>> = seeds.map(|s| at_rich(20_000, at, s)).collect();
            for max_period in [2000, 10_000] {
                for (i, seq) in seqs.iter().enumerate() {
                    let arrays = find_arrays(seq, max_period);
                    assert!(
                        arrays.iter().all(|a| a.period <= 500 && a.len() < 1000),
                        "AT {at}, seq {i}, max period {max_period}: {:?}",
                        periods(&arrays)
                    );
                }
            }
        }
    }

    #[test]
    fn test_periodic() {
        // copies 25% diverged repeat at their period, in any background
        for at in [0.5, 0.8, 0.9] {
            for (period, copies) in [(150, 20), (600, 8), (3000, 4)] {
                let arr = diverged(&at_rich(period, at, 70), copies, 0.25, 71);
                assert!(periodic(&arr, period), "AT {at}, period {period}");
            }
        }
        // random sequence doesn't, however AT-rich, at any period
        for at in [0.5, 0.8, 0.9] {
            let bg = at_rich(20_000, at, 72);
            for period in [50, 300, 2000, 6666] {
                assert!(!periodic(&bg, period), "AT {at}, period {period}");
            }
        }
        // a perfect array: every position after the first copy
        let codes = kmer_codes(&b"ACGTTGCAAT".repeat(30), FAMILY_K);
        assert!(lag_density(&codes, 10, 1) > 0.95);
    }

    #[test]
    fn test_finds_diverged_long_unit() {
        // a 1,200 bp unit in 6 copies 85% identical is an array
        let unit = random_seq(1200, 50);
        let mut seq = at_rich(4000, 0.8, 51);
        seq.extend(diverged(&unit, 6, 0.15, 52));
        seq.extend(at_rich(4000, 0.8, 53));
        for max_period in [2000, 6666, 10_000] {
            let arrays = find_arrays(&seq, max_period);
            let long: Vec<_> = arrays.iter().filter(|a| a.period > 500).collect();
            assert_eq!(long.len(), 1, "max period {max_period}: {:?}", periods(&arrays));
            assert!(long[0].period.abs_diff(1200) <= 24);
            assert!(long[0].start.abs_diff(4000) < 300 && long[0].end.abs_diff(11_200) < 300);
        }
    }

    #[test]
    fn test_longest_period_is_a_third_of_the_window() {
        assert_eq!(longest_period(10_000, 20_000), 6666);
        assert_eq!(longest_period(10_000, 30_000), 10_000);
        assert_eq!(longest_period(10_000, 100_000), 10_000);
        assert_eq!(longest_period(2000, 20_000), 2000);
        // short windows: two copies of a unit up to 2 kb
        assert_eq!(longest_period(10_000, 5000), 2000);
        assert_eq!(longest_period(10_000, 1900), 1000);
        // a 20 kb window of one unit: found well below the limit, never above it
        for (period, found) in [(5000, true), (7000, false), (9000, false)] {
            let seq = diverged(&random_seq(period, 31), 20_000 / period + 1, 0.02, 32);
            let arrays = find_arrays(&seq[..20_000], 10_000);
            let long = arrays
                .iter()
                .any(|a| a.period.abs_diff(period) <= period / 50);
            assert_eq!(long, found, "period {period}: {:?}", periods(&arrays));
            assert!(arrays
                .iter()
                .all(|a| a.period <= longest_period(10_000, 20_000)));
        }
    }

    #[test]
    fn test_finds_telomere_and_microsatellite() {
        let mut seq = b"CCCTAA".repeat(300);
        seq.extend(random_seq(2000, 5));
        seq.extend(b"AT".repeat(50));
        seq.extend(random_seq(2000, 6));
        let arrays = find_arrays(&seq, 2000);
        assert_eq!(arrays[0].period, 6, "{:?}", periods(&arrays));
        assert!(arrays[0].len() >= 1790);
        assert!(arrays.iter().any(|a| a.period == 2 && a.len() >= 90), "{:?}", periods(&arrays));
    }

    #[test]
    fn test_no_arrays_in_random_sequence() {
        let arrays = find_arrays(&random_seq(20_000, 7), 2000);
        let bp: usize = arrays.iter().map(|a| a.len()).sum();
        assert!(bp < 500, "{bp} bp of arrays in random sequence");
    }

    #[test]
    fn test_long_period() {
        let unit = random_seq(1200, 8);
        let mut seq = random_seq(1000, 9);
        seq.extend(diverged(&unit, 5, 0.05, 10));
        let arrays = find_arrays(&seq, 2000);
        assert!(
            arrays
                .iter()
                .any(|a| a.period.abs_diff(1200) <= 24 && a.len() > 4000),
            "{:?}",
            periods(&arrays)
        );
    }

    #[test]
    fn test_arrays_do_not_overlap_by_more_than_half() {
        // a microsatellite inside each copy of a satellite unit: the
        // satellite is kept, and nothing overlaps it by more than half
        let mut unit = random_seq(300, 60);
        unit.splice(100..100, b"CA".repeat(20));
        let mut seq = random_seq(2000, 61);
        seq.extend(diverged(&unit, 12, 0.03, 62));
        seq.extend(random_seq(2000, 63));
        let arrays = find_arrays(&seq, 2000);
        let top = arrays.iter().max_by_key(|a| a.len()).unwrap();
        assert!(top.period.abs_diff(340) <= 7, "{:?}", periods(&arrays));
        for (i, a) in arrays.iter().enumerate() {
            for b in &arrays[i + 1..] {
                let o = a.end.min(b.end).saturating_sub(a.start.max(b.start));
                assert!(o as f64 <= MAX_OVERLAP * a.len().min(b.len()) as f64);
            }
        }
    }

    #[test]
    fn test_family_kmers_shared_between_copies() {
        let unit = random_seq(150, 11);
        let a = find_arrays(&diverged(&unit, 10, 0.05, 12), 2000);
        let b = find_arrays(&diverged(&unit, 10, 0.05, 13), 2000);
        let (ka, kb) = (&a[0].repeated, &b[0].repeated);
        let shared = ka.intersection(kb).count() as f64;
        assert!(shared / (ka.len() + kb.len()) as f64 * 2.0 > 0.5);
        let (ka, kb) = (&a[0].kmers, &b[0].kmers);
        let shared = ka.intersection(kb).count() as f64;
        assert!(shared / (ka.len() + kb.len()) as f64 * 2.0 > 0.5);
    }
}
