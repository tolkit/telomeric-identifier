use bio::pattern_matching::bom::BOM;
// I'd like to use shift_and, but may have to wait until next public release
// of rust-bio (or hard code it here...)
// see https://github.com/rust-bio/rust-bio/blob/master/src/pattern_matching/shift_and.rs
use bio::pattern_matching::kmp::KMP;
use lexical_sort::{natural_lexical_cmp, StringSort};
use std::cmp::min;

/// This does the hard lifting in `tidk search` and `tidk find`
/// take input putative telomeric repeat (motif) and search against
/// a dna sequence. Optimised for motif length.
#[derive(Debug)]
pub struct Motifs {
    pub indexes: Vec<usize>,
    pub length: usize,
}

/// Find all the occurrences of a motif in a DNA string.
pub fn find_motifs(motif: &str, string: &str) -> Motifs {
    let motif_length = motif.len();

    let matches = if motif_length < 65 {
        let matcher = KMP::new(motif.as_bytes());
        matcher.find_all(string.as_bytes()).collect::<Vec<usize>>()
    } else {
        let matcher = BOM::new(motif.as_bytes());
        matcher.find_all(string.as_bytes()).collect::<Vec<usize>>()
    };

    Motifs {
        indexes: matches.to_owned(),
        length: matches.len(),
    }
}

/// Occurrences of `forward` and `reverse` in each `window_size` bp window of
/// `seq`, counted as [`find_motifs`] then [`remove_overlapping_indexes`]
/// count them: the leftmost occurrence, then the next starting after it, and
/// so on. Windows are counted in parallel.
///
/// The motifs must be non-empty; ASCII letters in windows are uppercased
/// before counting. Panics, as `chunks` does, if `window_size` is 0.
pub(crate) fn window_counts(
    seq: &[u8],
    window_size: usize,
    forward: &[u8],
    reverse: &[u8],
) -> Vec<(usize, usize)> {
    use rayon::prelude::*;
    use std::borrow::Cow;
    // as `chunks` would, before any work
    let _ = seq.chunks(window_size);
    let forward = memchr::memmem::Finder::new(forward);
    let reverse = memchr::memmem::Finder::new(reverse);
    seq.par_chunks(window_size)
        .with_min_len(16)
        .map(|w| {
            // uppercase a window at a time, so soft-masked sequence isn't copied whole
            let w: Cow<[u8]> = if w.iter().any(u8::is_ascii_lowercase) {
                Cow::Owned(w.to_ascii_uppercase())
            } else {
                Cow::Borrowed(w)
            };
            (forward.find_iter(&w).count(), reverse.find_iter(&w).count())
        })
        .collect()
}

/// [`window_counts`] for any sequence and motifs: bytes that aren't ASCII
/// letters never match an ASCII motif. If the motif is empty or not ASCII,
/// each window is counted as UTF-8 text (an error if a window isn't),
/// uppercased as text, with [`find_motifs`] and
/// [`remove_overlapping_indexes`]. Both strands' overlaps are removed at the
/// forward motif's length.
pub(crate) fn window_counts_any(
    seq: &[u8],
    window_size: usize,
    forward: &str,
    reverse: &str,
) -> anyhow::Result<Vec<(usize, usize)>> {
    if !forward.is_empty() && forward.is_ascii() {
        return Ok(window_counts(
            seq,
            window_size,
            forward.as_bytes(),
            reverse.as_bytes(),
        ));
    }
    seq.chunks(window_size)
        .map(|window| {
            let upper = std::str::from_utf8(window)?.to_uppercase();
            let count = |motif: &str| {
                remove_overlapping_indexes(find_motifs(motif, &upper).indexes, forward.len()).len()
            };
            Ok((count(forward), count(reverse)))
        })
        .collect()
}

/// Calculate the reverse complement of a telomeric repeat.
pub fn reverse_complement(dna: &str) -> String {
    let dna_chars = dna.chars();
    let mut revcomp = Vec::new();

    for base in dna_chars {
        revcomp.push(switch_base(base))
    }
    revcomp.as_mut_slice().reverse();
    revcomp.into_iter().collect()
}

/// Switch complementary bases in a DNA string.
fn switch_base(c: char) -> char {
    match c {
        'A' => 'T',
        'C' => 'G',
        'T' => 'A',
        'G' => 'C',
        'N' => 'N',
        _ => 'N',
    }
}

pub fn remove_overlapping_indexes(mut idx: Vec<usize>, pattern_len: usize) -> Vec<usize> {
    if idx.is_empty() {
        return idx;
    }
    idx.sort_unstable();
    let mut out = Vec::with_capacity(idx.len());
    let mut last = idx[0];
    out.push(last);
    for &x in idx.iter().skip(1) {
        if x >= last + pattern_len {
            out.push(x);
            last = x;
        }
    }
    out
}

/// A string rotation algorithm.
/// see [here](https://github.com/rrbonham96/rust-ctci/blob/a2540532b098a06c29f2a5f06f54fc5717fd7669/src/arrays_and_strings/is_rotation.rs).
/// When there is an error/snp in the telomeric sequence, it causes a shift in the
/// repeat that is returned in 'explore' subcommand. This info can be leveraged to
/// count consecutive sequences...
pub fn string_rotation(s1: &str, s2: &str) -> bool {
    if s1.len() == s2.len() {
        let mut s2 = s2.to_string();
        s2.push_str(&s2.clone());
        return s2.contains(s1);
    }
    false
}

/// Booth's algorithm for the lexicographically minimal
/// rotation of a string. Should give us a canonical rotation
/// given a rotated string.
/// Taken from [here](https://github.com/zimpha/algorithmic-library/blob/61e897983314033615bcd278d22a754bfc3c3f22/rust/src/strings/mod.rs)
fn minimal_rotation<T: Ord>(s: &[T]) -> usize {
    let n = s.len();
    let mut i = 0;
    let mut j = 1;
    loop {
        let mut k = 0;
        let mut ci = &s[i % n];
        let mut cj = &s[j % n];
        while k < n {
            ci = &s[(i + k) % n];
            cj = &s[(j + k) % n];
            if ci != cj {
                break;
            }
            k += 1
        }
        if k == n {
            return min(i, j);
        }
        if ci > cj {
            i += k + 1;
            i += (i == j) as usize;
        } else {
            j += k + 1;
            j += (i == j) as usize;
        }
    }
}

/// A wrapper for `minimal_rotation` which gives us a string back
/// we have two sequences we *know* are string rotations of one another
/// or string rotations of the reverse complement
/// so find the lexographically minimal version of a string/its reverse complement.
pub fn lms(telomeric_repeat1: &str, telomeric_repeat2: &str) -> String {
    let is_rotation = string_rotation(telomeric_repeat1, telomeric_repeat2);
    let is_reverse_rotation =
        string_rotation(telomeric_repeat1, &reverse_complement(telomeric_repeat2));
    let is_second_reverse_rotation =
        string_rotation(&reverse_complement(telomeric_repeat1), telomeric_repeat2);
    assert!(is_rotation || is_reverse_rotation || is_second_reverse_rotation);
    lex_min(telomeric_repeat1)
}

/// Given a string (of DNA) return the lexicographical minimal representation
/// accounting for both forward & reverse complement.
/// I guess it will kind of be similar to the above function
/// except we will expose this as public.
pub fn lex_min(dna_string: &str) -> String {
    // revcomp
    let dna_string_r = reverse_complement(dna_string);
    // index for forward and reverse
    let index_f = minimal_rotation(dna_string.as_bytes());
    let index_r = minimal_rotation(dna_string_r.as_bytes());
    // create the substrings
    // starts
    let start_f = &dna_string[index_f..];
    let start_r = &dna_string_r[index_r..];
    // ends
    let end_f = &dna_string[0..index_f];
    let end_r = &dna_string_r[0..index_r];
    // string
    let lms_f = format!("{start_f}{end_f}");
    let lms_r = format!("{start_r}{end_r}");
    let mut strings = [&lms_f, &lms_r];
    strings.string_sort_unstable(natural_lexical_cmp);
    strings[0].to_string()
}

/// Return the smallest exact period of s (bytes).
/// If no smaller exact period exists, returns s.len().
pub fn smallest_period_bytes(s: &[u8]) -> usize {
    let n = s.len();
    if n == 0 {
        return 0;
    }

    for p in 1..=n {
        if n % p != 0 {
            continue;
        }
        if (0..n).all(|i| s[i] == s[i % p]) {
            return p;
        }
    }
    n
}

/// Reduce a putative repeat unit to its primitive unit:
/// - canonicalise for rotation + reverse-complement (lex_min)
/// - then reduce to the smallest exact period
/// - then canonicalise again (so primitive is canonical too)
pub fn primitive_telomere_unit(s: &str) -> String {
    let canon = lex_min(s);
    let p = smallest_period_bytes(canon.as_bytes());
    if p == 0 {
        return canon;
    }
    let prim = &canon[..p];
    lex_min(prim)
}

#[cfg(test)]
mod tests {

    use super::*;

    const DNA_STRING: &str = "AAACCCTTG";
    const REVCOMP_DNA_STRING: &str = "CAAGGGTTT";

    // reverse complement test
    #[test]
    fn revcomp1() {
        let revcomp = reverse_complement(DNA_STRING);
        assert_eq!(revcomp, REVCOMP_DNA_STRING)
    }

    // string rotation tests

    // define a few strings here,
    // which are all string rotations
    // or string rotations of a reverse
    // complement

    // the canonical string rotation of
    // TTAGG
    const CANONICAL: &str = "AACCT";

    // what you see in the literature
    const T1: &str = "TTAGG";
    // rotate once right
    const T2: &str = "TAGGT";
    // rotate twice
    const T3: &str = "AGGTT";
    // rotate twice & reverse complement
    const T4: &str = "AACCT";

    #[test]
    fn test_string_rotation1() {
        let is_rotation = string_rotation(T1, T2);
        assert!(is_rotation)
    }
    #[test]
    fn string_rotation2() {
        let is_rotation = string_rotation(T1, T3);
        assert!(is_rotation)
    }
    #[test]
    fn string_rotation3_fail() {
        let is_rotation = string_rotation(T1, T4);
        assert!(!is_rotation)
    }
    #[test]
    fn lex_min1() {
        let lmin = lex_min(T1);
        assert_eq!(lmin, CANONICAL)
    }
    #[test]
    fn lex_min2() {
        let lmin = lex_min(T2);
        assert_eq!(lmin, CANONICAL)
    }

    // motifs
    // 7*AACCT with one deletion
    const HAYSTACK: &str = "AACCTAACCTAACCTAACCTAACCTAACCTAACTAACCT";
    const EXPECTED: &[usize] = &[0, 5, 10, 15, 20, 25, 34];

    #[test]
    fn motifs1() {
        let motifs = find_motifs(CANONICAL, HAYSTACK);
        assert_eq!(motifs.indexes, EXPECTED)
    }

    #[test]
    fn primitive_unit_decomposes_exact_multiples() {
        assert_eq!(primitive_telomere_unit("AAACCCTAAACCCT"), "AAACCCT"); // 2×
        assert_eq!(primitive_telomere_unit("AAACCCTAAACCCTAAACCCT"), "AAACCCT");
        // 3×
    }

    #[test]
    fn primitive_unit_does_not_decompose_non_exact() {
        // Not an exact 7-mer repeat because of the missing 'A'
        assert_eq!(
            primitive_telomere_unit("AAACCCTAACCCT"),
            lex_min("AAACCCTAACCCT")
        );
    }
}
