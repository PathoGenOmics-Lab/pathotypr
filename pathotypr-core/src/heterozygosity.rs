//! Two alleles at one locus, found without a panel.
//!
//! A panel of lineage markers sees a mixture only where the two strains carry
//! different alleles at one of its markers. Two strains of the same sublineage
//! differ nowhere in the panel: measured on a 70/30 mixture of two Beijing
//! strains (ERR221628), the panel's 4962 markers hold about 0.21 of the ~185
//! positions where those strains differ, so there is nothing for
//! [`crate::mixture`] to find and the sample reads as a single lineage.
//!
//! This module asks the same question of the whole genome instead. Every
//! position of the reference is a locus, and a locus read with two alleles at
//! shares that are neither of the two extremes is what two populations look
//! like. It needs no alignment and no variant calling: a read carrying a
//! variant at the middle of a window produces the reference's k-mer for that
//! window with its middle base changed, so putting the middle base back finds
//! the locus.
//!
//! Three things keep sequencing error out of the answer:
//!
//! - Only k-mers the reference holds **once** are indexed. A window the
//!   reference carries twice pools the reads of two loci, which is two alleles
//!   at one locus by construction. This is also what keeps most of the pe/ppe
//!   families out, as they are repetitive.
//! - A locus needs real depth before it is read at all.
//! - The share carrying the minor allele has to clear [`MIN_MINOR_PERCENT`].
//!   At 180-fold depth a 1% per-base error rate puts under one erroneous read
//!   on a given base; nine of them is what 5% takes, which that rate does not
//!   reach, while a strain at a tenth of the sample puts eighteen there.

use std::sync::atomic::{AtomicU32, Ordering};

use log::info;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::errors::{AppError, AppResult};

/// FASTQ quality scores are written as the score plus this.
const PHRED_OFFSET: u8 = 33;

/// Reads carrying the minor allele below this share of a locus are error, not
/// a population.
///
/// This scan's own floor, deliberately not the panel's
/// [`crate::mixture::MIN_SUBTHRESHOLD_PERCENT`]. The panel can afford a floor
/// of one percent because no single marker decides anything there: what rules
/// a lineage in or out is the share of the reads at all of that lineage's loci
/// together. This scan has no such aggregate to fall back on. It judges each
/// locus on its own and then counts the loci, so a floor low enough to let
/// error through lets it through once per locus, and the count is the verdict.
///
/// It was written as an alias of the panel's constant, and when that one went
/// from five percent to one for the panel's sake this floor followed it
/// unnoticed. Measured on the pure strain ERR221633 at 116-fold depth: 144
/// loci read with two alleles at a floor of one percent against 138 at five,
/// the six extra sitting between 3.8 and 4.9 percent on exactly five reads of
/// the minor allele. Every figure [`MIN_LOCI`] is calibrated on was measured
/// at five percent, so that is what this is.
pub const MIN_MINOR_PERCENT: f32 = 5.0;

/// And below this many, however large the share. A locus read five times, four
/// of them one way, is a share of 20% on nothing.
pub const MIN_MINOR_READS: u32 = 5;

/// The base that decides a locus has to be called this well, on the Phred
/// scale: one error in a hundred.
///
/// Without this the scan answers the same on a pure strain as on a mixture.
/// Measured on two pure strains sequenced on the same platform as the
/// mixtures (ERR221633 and ERR221646): 2607 and 2570 loci read with two
/// alleles, against 2810 and 2791 in the 70/30 mixtures. The shares sat just
/// over the floor, around 7%, which is what a low-quality base looks like and
/// not what a strain at a third of the sample looks like. Poisson error at
/// that depth cannot reach five reads on one base; miscalled ones can, and
/// they come with the quality score that says so.
pub const MIN_BASE_QUALITY: u8 = 20;

/// Reads at a locus above this multiple of the sample's own median depth say
/// the window is not the single copy the reference says it is.
///
/// Two copies of a region that differ at a base put both of their reads on one
/// window, which is two alleles at one locus however pure the sample. Measured
/// on a pure strain (ERR221633): the loci it reads with two alleles at a
/// quarter or more sit at a median depth of 269 against the 140 of a real
/// 70/30 mixture, which is the two copies showing.
pub const MAX_DEPTH_FACTOR: f32 = 1.25;

/// Loci needed before the two alleles are called a second strain rather than
/// the noise of one.
///
/// Measured on five mixtures made in vitro from two clinical isolates each and
/// the pure strains they were made from, all on one platform at a comparable
/// depth: 343, 352, 559, 1169 and 2073 loci against 138 and 142. Two hundred
/// and fifty sits between them, closer to the pure strains than to the thinnest
/// mixture on purpose, since calling a pure strain mixed is the worse mistake.
///
/// Every one of those figures comes from reads carrying their own per-base
/// qualities. Two of the mixtures were first measured on the same reads served
/// with the qualities flattened to one value, which left [`MIN_BASE_QUALITY`]
/// nothing to filter and read 2812 and 4325 loci where the real qualities read
/// 559 and 2073. A count from such a file says nothing about this threshold.
///
/// The depth cap and the quality of the deciding base are what make this
/// possible. Without them a pure strain reads 2607 loci, which no threshold
/// separates from a mixture.
///
/// Only the count is the test. The lineage of the second strain is not: the
/// mixtures this finds and the panel cannot are precisely those where no
/// marker tells the two strains apart, so there is nothing to name them with.
/// What it reports besides the count is the share the minor allele sits at,
/// which estimates how much of the sample that strain is: measured at 26.3%,
/// 26.9%, 30.6% and 35.5% on the four 70/30 mixtures and 7.3% on the 90/10
/// one. The flattened qualities cost this too, reading the 70/30 mixture at
/// 13.5% where its real reads say 35.5%, since the loci that error alone put
/// just over the floor pull the median down.
///
/// Seven samples is a thin calibration. A shallower run is worth re-measuring
/// on, where a minor strain at a tenth of the sample puts fewer reads on a
/// locus than [`MIN_MINOR_READS`] asks for and this scan stops reaching it.
pub const MIN_LOCI: usize = 250;

/// Loci the scan has to have read before its silence means anything.
///
/// A wrong reference, a sample too shallow to clear [`MIN_MINOR_READS`]
/// anywhere, or a reference shorter than the window all leave the scan with
/// nothing read, and a count of zero then says only that nobody looked. Far
/// below what a real run examines, which is in the millions.
pub const MIN_EXAMINED: usize = 10_000;

/// The reference's own k-mers, in both orientations, for every window it holds
/// exactly once.
pub struct ReferenceKmers {
    /// k-mer code to the 0-based position of the window's middle base.
    index: FxHashMap<u64, u32>,
    kmer_len: usize,
    /// Windows the reference holds exactly once, which is how many loci this
    /// scan can read at all.
    unique_windows: usize,
    /// Length of the reference, for reporting what share was examined.
    reference_len: usize,
}

impl ReferenceKmers {
    pub fn unique_windows(&self) -> usize {
        self.unique_windows
    }

    pub fn reference_len(&self) -> usize {
        self.reference_len
    }
}

/// 2 bits per base, the first base of the window in the highest bits. Our own
/// layout rather than the k-mer iterator's, because the middle base has to be
/// replaced, and that needs the bit it sits at to be known.
fn base_code(base: u8) -> Option<u64> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The reverse complement of a code: the bases in reverse order, each one
/// swapped for its partner, which 2-bit coding does by flipping both bits.
fn reverse_complement_code(code: u64, kmer_len: usize) -> u64 {
    let mut rc = 0u64;
    for i in 0..kmer_len {
        let base = (code >> (2 * i)) & 0b11;
        rc = (rc << 2) | (base ^ 0b11);
    }
    rc
}

/// Whether a window of this length has a middle base at all.
///
/// The index holds both orientations of a window pointing at one position,
/// which only holds with an odd length: the base at `k / 2` of a reverse
/// complement is the base at `k - 1 - k / 2` of the forward form, and those
/// are the same base only when `k` is odd. With an even length the reads of
/// the minus strand place their allele one base along, so every real locus
/// splits in two, each at half its share: measured on a real mixed sample,
/// 380 loci at k = 31 against 610 at k = 30.
pub fn has_middle_base(kmer_len: usize) -> bool {
    kmer_len % 2 == 1
}

/// The bit offset of the window's middle base.
fn middle_shift(kmer_len: usize) -> u32 {
    // The first base sits in the highest bits, so the base at index i is at
    // 2 * (kmer_len - 1 - i).
    2 * (kmer_len - 1 - kmer_len / 2) as u32
}

/// The same code with its middle base replaced.
fn with_middle(code: u64, kmer_len: usize, base: u64) -> u64 {
    let shift = middle_shift(kmer_len);
    (code & !(0b11 << shift)) | (base << shift)
}

/// Indexes every window the reference holds exactly once, in both
/// orientations.
///
/// A window it holds twice is dropped from both: reads of the two loci are
/// counted together, and two alleles at one locus is exactly what this scan
/// looks for, so a repeat would answer yes everywhere it occurs.
pub fn index_reference(reference: &str, kmer_len: usize) -> ReferenceKmers {
    debug_assert!(
        has_middle_base(kmer_len),
        "the scan needs an odd k: see has_middle_base"
    );
    let bases = reference.as_bytes();
    let mut first_seen: FxHashMap<u64, u32> = FxHashMap::default();
    let mut repeated: Vec<u64> = Vec::new();

    let mut code = 0u64;
    let mut valid = 0usize;
    let mask = if kmer_len >= 32 { u64::MAX } else { (1u64 << (2 * kmer_len)) - 1 };
    for (i, &base) in bases.iter().enumerate() {
        match base_code(base) {
            Some(bits) => {
                code = ((code << 2) | bits) & mask;
                valid += 1;
            }
            // An N breaks the run: no window spanning it can be read.
            None => {
                valid = 0;
                continue;
            }
        }
        if valid < kmer_len {
            continue;
        }
        let middle = (i + 1 - kmer_len) + kmer_len / 2;
        for form in [code, reverse_complement_code(code, kmer_len)] {
            match first_seen.insert(form, middle as u32) {
                // A palindrome is its own reverse complement, so the same
                // window meeting itself is not a repeat.
                Some(previous) if previous as usize == middle => {}
                Some(_) => repeated.push(form),
                None => {}
            }
        }
    }

    for form in repeated {
        first_seen.remove(&form);
    }
    // Both orientations of a window are indexed, so the windows it can read
    // are half the entries, give or take the palindromes.
    let unique_windows = first_seen.len() / 2;
    ReferenceKmers {
        index: first_seen,
        kmer_len,
        unique_windows,
        reference_len: bases.len(),
    }
}

/// Reads per locus, split by whether they carry the reference's own base.
pub struct AlleleCounts {
    reference: Vec<AtomicU32>,
    alternate: Vec<AtomicU32>,
}

impl AlleleCounts {
    fn new(len: usize) -> Self {
        Self {
            reference: (0..len).map(|_| AtomicU32::new(0)).collect(),
            alternate: (0..len).map(|_| AtomicU32::new(0)).collect(),
        }
    }
}

/// Counts both alleles of every readable locus over a sample's reads.
pub fn scan_fastq(
    fastqs: &[String],
    reference: &ReferenceKmers,
    cancel_token: &Option<crate::errors::CancellationToken>,
) -> AppResult<AlleleCounts> {
    let counts = AlleleCounts::new(reference.reference_len);
    let kmer_len = reference.kmer_len;
    let mask = if kmer_len >= 32 { u64::MAX } else { (1u64 << (2 * kmer_len)) - 1 };
    const BATCH: usize = 8192;

    info!("  Scanning the whole genome for loci read with two alleles...");
    for path in fastqs {
        let mut reader = needletail::parse_fastx_file(path)
            .map_err(|e| AppError::Generic(format!("Could not open '{}': {}", path, e)))?;
        // The quality string travels with the read: the base this scan reads
        // is the middle of each window, and a miscalled one is the whole
        // difference between a mixture and a pure strain.
        let mut batch: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(BATCH);
        loop {
            batch.clear();
            while batch.len() < BATCH {
                match reader.next() {
                    Some(Ok(record)) => {
                        let quality = record.qual().map(<[u8]>::to_vec).unwrap_or_default();
                        batch.push((record.seq().to_vec(), quality))
                    }
                    Some(Err(e)) => {
                        return Err(AppError::Generic(format!(
                            "Invalid FASTQ record in '{}': {}",
                            path, e
                        )))
                    }
                    None => break,
                }
            }
            if batch.is_empty() {
                break;
            }
            if let Some(token) = cancel_token {
                if token.is_cancelled() {
                    return Err(AppError::Cancelled);
                }
            }
            batch.par_iter().for_each(|(read, quality)| {
                let mut code = 0u64;
                let mut valid = 0usize;
                for (i, &base) in read.iter().enumerate() {
                    match base_code(base) {
                        Some(bits) => {
                            code = ((code << 2) | bits) & mask;
                            valid += 1;
                        }
                        None => {
                            valid = 0;
                            continue;
                        }
                    }
                    if valid < kmer_len {
                        continue;
                    }
                    // The middle base of this window is the one that says
                    // which allele the read carries, so a badly called one
                    // decides nothing. A record with no quality at all cannot
                    // clear that bar either: FASTA read through this path used
                    // to skip the filter altogether, and without it a clonal
                    // sample reports about 2,607 loci rather than 138.
                    let middle = (i + 1 - kmer_len) + kmer_len / 2;
                    if quality
                        .get(middle)
                        .is_none_or(|q| q.saturating_sub(PHRED_OFFSET) < MIN_BASE_QUALITY)
                    {
                        continue;
                    }
                    // The window as read: the reference's own base at the
                    // middle, if the index knows it.
                    if let Some(&locus) = reference.index.get(&code) {
                        counts.reference[locus as usize].fetch_add(1, Ordering::Relaxed);
                        continue;
                    }
                    // Otherwise, put each other base at the middle: the one
                    // the reference carries finds the locus, and the read is
                    // then carrying a variant there.
                    let read_middle = (code >> middle_shift(kmer_len)) & 0b11;
                    for base in 0..4u64 {
                        if base == read_middle {
                            continue;
                        }
                        let candidate = with_middle(code, kmer_len, base);
                        if let Some(&locus) = reference.index.get(&candidate) {
                            counts.alternate[locus as usize].fetch_add(1, Ordering::Relaxed);
                            break;
                        }
                    }
                }
            });
        }
    }
    Ok(counts)
}

/// What the scan found: how many loci it could read, how many of those hold
/// two alleles, and the share the minor allele sits at across them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Heterozygosity {
    /// Loci read deeply enough to have an opinion.
    pub examined: usize,
    /// Of those, the ones holding two alleles at shares neither extreme.
    pub loci: usize,
    /// The middle of the minor allele's share across those loci, which
    /// estimates how much of the sample the second population is.
    ///
    /// It reads low when the two strains are far apart. A window holding two
    /// of their differences inside its 31 bases matches neither the
    /// reference's form nor a single substitution of it, so those reads are
    /// lost and the minor allele looks thinner than it is: measured at 13.5%
    /// on a 70/30 mixture of two lineages, against 26.9% and 30.6% on two
    /// 70/30 mixtures within one sublineage, which is the case this scan is
    /// here for. The count does not depend on it.
    pub median_percent: Option<f32>,
    /// The sample's own median depth over the loci it read, which is what the
    /// cap on a single-copy window is taken from.
    pub median_depth: u32,
}

impl Heterozygosity {
    /// Whether this is a second strain rather than the noise of one.
    ///
    /// False where the scan read too little to have an opinion, so ask
    /// [`Self::could_look`] before reading a `false` as "one strain".
    pub fn is_mixed(&self) -> bool {
        self.could_look() && self.loci >= MIN_LOCI
    }

    /// Whether enough of the genome was read for the answer to mean anything.
    pub fn could_look(&self) -> bool {
        self.examined >= MIN_EXAMINED
    }
}

impl std::fmt::Display for Heterozygosity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "two_allele_loci={}(examined={},depth={}",
            self.loci, self.examined, self.median_depth
        )?;
        if let Some(percent) = self.median_percent {
            write!(f, ",{:.1}%", percent)?;
        }
        f.write_str(")")
    }
}

/// One locus read with two alleles, for the table.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Locus {
    /// 0-based position of the base in the reference.
    pub position: usize,
    pub reference: u32,
    pub alternate: u32,
    /// The minor allele's share of the reads at this locus.
    pub percent: f32,
    /// Whether this locus counts towards the verdict: deep enough to be read,
    /// not so deep that it is two copies of its window, and the minor allele
    /// holding enough of it to be a population. The ones that do not count
    /// are listed all the same, because that is what makes the count
    /// checkable.
    pub counted: bool,
}

/// Reduces the per-locus counts to the numbers worth reporting, and the loci
/// behind them.
///
/// The loci are listed because the count on its own cannot be checked: a
/// strain at a third of the sample puts its loci at a third, while what is
/// left of sequencing error and of reads from somewhere else piles up lower
/// down, and only the shares show which of the two a sample holds.
pub fn summarise(counts: &AlleleCounts, min_depth: u32) -> (Heterozygosity, Vec<Locus>) {
    // The sample's own depth, over every locus it read: the cap on how deep a
    // single-copy window can be has to come from the sample, not from a
    // number, since depth is whatever the run gave.
    let mut depths: Vec<u32> = counts
        .reference
        .iter()
        .zip(counts.alternate.iter())
        .map(|(r, a)| r.load(Ordering::Relaxed) + a.load(Ordering::Relaxed))
        .filter(|depth| *depth >= min_depth.max(1))
        .collect();
    depths.sort_unstable();
    let median_depth = depths.get(depths.len() / 2).copied().unwrap_or(0);
    let max_depth = (median_depth as f32 * MAX_DEPTH_FACTOR) as u32;
    drop(depths);

    let mut loci: Vec<Locus> = Vec::new();
    let mut shares: Vec<f32> = Vec::new();
    let mut examined = 0usize;
    for (position, (reference, alternate)) in
        counts.reference.iter().zip(counts.alternate.iter()).enumerate()
    {
        let reference = reference.load(Ordering::Relaxed);
        let alternate = alternate.load(Ordering::Relaxed);
        let depth = reference + alternate;
        if depth < min_depth.max(1) {
            continue;
        }
        examined += 1;
        if alternate < MIN_MINOR_READS || reference < MIN_MINOR_READS {
            continue;
        }
        let minor = alternate.min(reference) as f32 / depth as f32 * 100.0;
        if minor < MIN_MINOR_PERCENT {
            continue;
        }
        let counted = max_depth == 0 || depth <= max_depth;
        if counted {
            shares.push(minor);
        }
        loci.push(Locus { position, reference, alternate, percent: minor, counted });
    }
    shares.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median_percent = (!shares.is_empty()).then(|| {
        let mid = shares.len() / 2;
        if shares.len() % 2 == 0 {
            (shares[mid - 1] + shares[mid]) / 2.0
        } else {
            shares[mid]
        }
    });
    (Heterozygosity { examined, loci: shares.len(), median_percent, median_depth }, loci)
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    /// Pseudo-random reference: a periodic one holds every window many times
    /// over, and the scan drops every window it holds twice.
    fn reference(len: usize) -> String {
        let mut state = 0x2026_1228u64;
        (0..len)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ["A", "C", "G", "T"][(state >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn the_middle_base_sits_where_it_is_replaced() {
        let k = 31;
        let seq = reference(k);
        let bases = seq.as_bytes();
        let mut code = 0u64;
        for &base in bases {
            code = (code << 2) | base_code(base).unwrap();
        }
        let middle = (code >> middle_shift(k)) & 0b11;
        assert_eq!(middle, base_code(bases[k / 2]).unwrap(), "the middle of the window");
        for base in 0..4u64 {
            let swapped = with_middle(code, k, base);
            assert_eq!((swapped >> middle_shift(k)) & 0b11, base);
            // Nothing else moves.
            assert_eq!(
                swapped & !(0b11 << middle_shift(k)),
                code & !(0b11 << middle_shift(k))
            );
        }
    }

    #[test]
    fn a_reverse_complement_is_its_own_reverse_complement_twice_over() {
        let k = 31;
        let seq = reference(k);
        let mut code = 0u64;
        for &base in seq.as_bytes() {
            code = (code << 2) | base_code(base).unwrap();
        }
        assert_eq!(reverse_complement_code(reverse_complement_code(code, k), k), code);
    }

    #[test]
    fn a_window_the_reference_holds_twice_is_not_indexed() {
        let k = 31;
        let unique = reference(200);
        let repeat = &unique[0..60];
        let doubled = format!("{}{}", unique, repeat);
        let plain = index_reference(&unique, k);
        let with_repeat = index_reference(&doubled, k);
        assert!(
            with_repeat.unique_windows() < plain.unique_windows() + 30,
            "the repeated windows were dropped from both of their copies"
        );
    }

    /// Reads built from two sequences that differ at one base, mixed at a
    /// known share, must show exactly that locus with exactly that share.
    #[test]
    fn two_sequences_differing_at_one_base_give_one_locus_at_their_share() {
        let k = 31;
        let seq = reference(400);
        let locus = 200;
        let mut variant: Vec<u8> = seq.as_bytes().to_vec();
        variant[locus] = match variant[locus] {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let variant = String::from_utf8(variant).unwrap();
        let index = index_reference(&seq, k);

        // 70 reads of the reference and 30 of the variant, each covering the
        // whole sequence, written to a FASTQ the scan reads back.
        let dir = std::env::temp_dir().join(format!("pathotypr-het-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("mix.fastq");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            for (n, sequence) in [(70, &seq), (30, &variant)] {
                for i in 0..n {
                    writeln!(out, "@r{}_{}", sequence.len(), i).unwrap();
                    writeln!(out, "{}", sequence).unwrap();
                    writeln!(out, "+").unwrap();
                    writeln!(out, "{}", "I".repeat(sequence.len())).unwrap();
                }
            }
        }
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, _) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();

        assert_eq!(found.loci, 1, "one locus differs, and only one");
        let percent = found.median_percent.expect("a locus was found");
        assert!((percent - 30.0).abs() < 0.001, "the minor share was {}", percent);
        assert!(found.examined > 300, "most of the sequence was read: {}", found.examined);
    }

    /// The same mixture, with the variant reads calling that base badly: the
    /// locus is then decided by nothing, which is what drowned a pure strain
    /// in two thousand loci before the quality of the deciding base counted.
    /// A strain at a tenth of the sample is the case the panel reaches when a
    /// marker tells the strains apart and this scan reaches when none does, so
    /// a locus at a tenth has to count. It did not while loci under a quarter
    /// were dropped, which is what hid the 90/10 mixture ERR221649 from this
    /// scan while the panel saw it at 9.4%.
    #[test]
    fn a_locus_at_a_tenth_of_the_reads_is_counted() {
        let k = 31;
        let seq = reference(400);
        let locus = 150;
        let mut variant: Vec<u8> = seq.as_bytes().to_vec();
        variant[locus] = if variant[locus] == b'A' { b'G' } else { b'A' };
        let variant = String::from_utf8(variant).unwrap();
        let dir = std::env::temp_dir().join(format!("pathotypr-het-tenth-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("tenth.fastq");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            let quality = "I".repeat(seq.len());
            for (n, sequence) in [(90, &seq), (10, &variant)] {
                for i in 0..n {
                    writeln!(out, "@r{}_{}\n{}\n+\n{}", n, i, sequence, quality).unwrap();
                }
            }
        }
        let index = index_reference(&seq, k);
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, loci) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(found.loci, 1);
        assert!((found.median_percent.unwrap() - 10.0).abs() < 0.001);
        assert!(loci[0].counted, "a tenth is a population, not a trace");
    }

    #[test]
    fn a_badly_called_middle_base_decides_nothing() {
        let k = 31;
        let seq = reference(400);
        let locus = 200;
        let mut variant: Vec<u8> = seq.as_bytes().to_vec();
        variant[locus] = if variant[locus] == b'A' { b'G' } else { b'A' };
        let variant = String::from_utf8(variant).unwrap();
        let dir = std::env::temp_dir().join(format!("pathotypr-het-q-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lowq.fastq");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            let good = "I".repeat(seq.len());
            // Phred 2 at the variant, Phred 40 everywhere else.
            let mut bad: Vec<u8> = good.clone().into_bytes();
            bad[locus] = b'#';
            let bad = String::from_utf8(bad).unwrap();
            for i in 0..70 {
                writeln!(out, "@ref{}\n{}\n+\n{}", i, seq, good).unwrap();
            }
            for i in 0..30 {
                writeln!(out, "@alt{}\n{}\n+\n{}", i, variant, bad).unwrap();
            }
        }
        let index = index_reference(&seq, k);
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, _) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(found.loci, 0, "the variant reads call that base at Phred 2");
    }

    #[test]
    fn reads_of_one_sequence_show_no_locus_with_two_alleles() {
        let k = 31;
        let seq = reference(400);
        let index = index_reference(&seq, k);
        let dir = std::env::temp_dir().join(format!("pathotypr-het-pure-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("pure.fastq");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            for i in 0..100 {
                writeln!(out, "@r{}\n{}\n+\n{}", i, seq, "I".repeat(seq.len())).unwrap();
            }
        }
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, _) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(found.loci, 0);
        assert_eq!(found.median_percent, None);
        assert!(!found.is_mixed());
    }

    /// Half of a real library is read from the minus strand, and the index
    /// holds both orientations of a window pointing at one position. With an
    /// odd k that is one base; the test fixes it, because with an even k it is
    /// two and every locus splits in two at half its share.
    #[test]
    fn reads_of_the_minus_strand_place_the_locus_where_it_is() {
        let k = 31;
        let seq = reference(400);
        let locus = 200;
        let mut variant: Vec<u8> = seq.as_bytes().to_vec();
        variant[locus] = if variant[locus] == b'A' { b'G' } else { b'A' };
        let variant = String::from_utf8(variant).unwrap();
        let index = index_reference(&seq, k);

        let flip = |s: &str| -> String {
            s.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    _ => 'A',
                })
                .collect()
        };
        let dir = std::env::temp_dir().join(format!("pathotypr-minus-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("minus.fastq");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            for (n, sequence) in [(70, flip(&seq)), (30, flip(&variant))] {
                for i in 0..n {
                    writeln!(out, "@r{}\n{}\n+\n{}", i, sequence, "I".repeat(sequence.len()))
                        .unwrap();
                }
            }
        }
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, loci) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();

        assert_eq!(found.loci, 1, "one locus differs, read from the other strand");
        assert_eq!(loci.iter().filter(|l| l.counted).count(), 1);
        assert_eq!(
            loci.iter().find(|l| l.counted).map(|l| l.position),
            Some(locus),
            "the locus sits where the difference is"
        );
        let percent = found.median_percent.expect("a locus was found");
        assert!((percent - 30.0).abs() < 0.001, "the minor share was {}", percent);
    }

    /// An even window has two middle bases, so it has none: the scan refuses
    /// such a k rather than reporting twice the loci at half the share.
    #[test]
    fn an_even_window_has_no_middle_base() {
        assert!(has_middle_base(31));
        assert!(has_middle_base(21));
        assert!(!has_middle_base(30));
        assert!(!has_middle_base(2));
    }

    /// Without a quality string nothing can clear the bar the middle base has
    /// to clear, so the read decides nothing. Read as FASTA through this path,
    /// a clonal sample used to report thousands of loci.
    #[test]
    fn a_read_with_no_quality_decides_nothing() {
        let k = 31;
        let seq = reference(400);
        let locus = 200;
        let mut variant: Vec<u8> = seq.as_bytes().to_vec();
        variant[locus] = if variant[locus] == b'A' { b'G' } else { b'A' };
        let variant = String::from_utf8(variant).unwrap();
        let index = index_reference(&seq, k);

        let dir = std::env::temp_dir().join(format!("pathotypr-noqual-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("mix.fasta");
        {
            use std::io::Write;
            let mut out = std::fs::File::create(&path).unwrap();
            for (n, sequence) in [(70, &seq), (30, &variant)] {
                for i in 0..n {
                    writeln!(out, ">r{}\n{}", i, sequence).unwrap();
                }
            }
        }
        let counts =
            scan_fastq(&[path.to_string_lossy().into_owned()], &index, &None).unwrap();
        let (found, _) = summarise(&counts, 10);
        std::fs::remove_dir_all(&dir).ok();

        assert_eq!(found.examined, 0, "no base was called well enough to count");
        assert_eq!(found.loci, 0);
    }

    /// Reading nothing is not reading one strain: a wrong reference or a
    /// sample too shallow leaves the scan with no opinion, and the verdict has
    /// to say so rather than agree with a clean pure sample.
    #[test]
    fn a_scan_that_read_almost_nothing_has_no_opinion() {
        let nothing = Heterozygosity { examined: 0, loci: 0, median_percent: None, median_depth: 0 };
        assert!(!nothing.could_look());
        assert!(!nothing.is_mixed());

        // Even a count over the threshold means nothing without the genome
        // behind it, which is what tells this apart from a real run.
        let shallow = Heterozygosity {
            examined: MIN_EXAMINED - 1,
            loci: MIN_LOCI + 10,
            median_percent: Some(30.0),
            median_depth: 4,
        };
        assert!(!shallow.could_look());
        assert!(!shallow.is_mixed());

        let real = Heterozygosity {
            examined: 4_000_000,
            loci: MIN_LOCI + 10,
            median_percent: Some(30.0),
            median_depth: 27,
        };
        assert!(real.could_look());
        assert!(real.is_mixed());
    }

    /// The floor this scan judges a locus by is its own, and lowering the
    /// panel's must not lower it. A locus whose minor allele sits between the
    /// two floors is error to this scan however the panel reads its markers.
    #[test]
    fn the_scan_keeps_its_own_floor_when_the_panel_lowers_its_own() {
        assert!(
            crate::mixture::MIN_SUBTHRESHOLD_PERCENT < MIN_MINOR_PERCENT,
            "this test says something only while the panel's floor is the lower \
             of the two; if they are equal again, the scan is following the panel"
        );

        let counts = AlleleCounts::new(8);
        let put = |at: usize, reference: u32, alternate: u32| {
            counts.reference[at].store(reference, Ordering::Relaxed);
            counts.alternate[at].store(alternate, Ordering::Relaxed);
        };
        // Five loci of one allele, so the sample's median depth is 126 and the
        // cap on a single-copy window is 157: neither locus below is near it.
        for at in 0..5 {
            put(at, 126, 0);
        }
        // Five reads of the minor allele either way, which clears
        // MIN_MINOR_READS, at shares that straddle the two floors.
        put(5, 120, 5); // 4.00%: over the panel's floor, under this scan's
        put(6, 119, 9); // 7.03%: over both

        let (_, loci) = summarise(&counts, 10);
        let at = |position: usize| loci.iter().find(|l| l.position == position);

        assert!(
            at(5).is_none(),
            "a minor allele at 4% is error to this scan, and it was listed: {:?}",
            at(5)
        );
        let over = at(6).expect("a minor allele at 7% is a population, and it was not listed");
        assert!(over.counted);
        assert!((over.percent - 7.03).abs() < 0.01, "share read as {}", over.percent);
    }
}
