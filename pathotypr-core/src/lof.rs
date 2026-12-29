//! Loss of function in a gene, read from anchors, without aligning anything.
//!
//! The third edition of the WHO catalogue states part of its evidence as a rule rather
//! than as variants: any frameshift, premature stop, start loss or deletion in one of 15
//! genes, graded on the gene and not on the change. A marker panel holds single variants,
//! so [`crate::classify`] can only call the ones somebody already catalogued. About a
//! quarter of random frameshifts land on such a row; the rest are invisible to it.
//!
//! This reads the rule itself. It uses the same idea the marker anchors already rest on:
//! a k-mer unique in the reference locates a position in a genome without an alignment.
//! `markers.rs` builds two anchors per substitution marker, the flank before the variant
//! and the flank after it, and reads an allele by counting bases from one of them. It
//! leaves indels out, because with an indel the allele's length is what is in question.
//! But the length is the answer, and a pair of anchors gives it.
//!
//! Each gene is read two ways:
//!
//! * **Distance.** Anchors along the coding sequence. Their separation in the query
//!   against their separation in the reference says how many bases the gene gained or
//!   lost, and the total modulo three says whether the reading frame survives. This works
//!   even when the gene is too changed to be read whole, and it localises the change.
//! * **Sequence.** The two anchors flanking the gene bracket the coding sequence itself.
//!   Translating it catches what no length can see: a premature stop and a lost start
//!   codon, both of which the rule counts as loss of function.
//!
//! The verdict is the translation where it can be read and the distance otherwise. Where
//! the two disagree about length and the anchors covered the gene end to end, the anchors
//! win: they read the gene, while the translation may have read past a flank. Where the
//! anchors saw no change there is nothing left to stand on, and the row says `conflict`.
//!
//! Nothing here is claimed about a gene that was not read. A gene split across contigs, a
//! run of N, or a stretch of unread anchors all come out as `undetermined`, never as
//! "unchanged".
//!
//! # Assemblies and reads
//!
//! An assembly goes through [`analyse_genome`], which is everything above. Reads go
//! through [`analyse_reads`], which asks the same question per pair of anchors, because an
//! anchor occurs in as many reads as the coverage is deep and only an anchor found exactly
//! once can be placed. A FASTQ handed to the assembly input is refused at its first
//! record rather than answered with a table of `undetermined`.
//!
//! The read path sees less, and says so: with no coding sequence to translate, a premature
//! stop and a lost start codon are invisible, and a gene whose length is intact comes out
//! as `length_only_no_change`, never `no_length_change`.
//!
//! It also refuses more. A consensus only weighs the votes that exist, and the allele that
//! carries an indel does not vote against a pair, it stops voting for it, because the indel
//! broke the anchor. A few reads of a clean copy then give a short pair a unanimous zero
//! while the pair that skips the broken anchor measures the change. Hence: the widest
//! settled pair wins rather than the narrowest, a pair that spans another has to agree
//! with it, an anchor read twice in one read casts no vote, and a gene whose reads say the
//! sample holds more than one copy of it is not concluded on at all.

use clap::Parser;
use log::{debug, info, warn};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

use crate::classify::reverse_complement_sequence;
use crate::errors::{check_cancelled, AppError, AppResult, CancellationToken};

// ---------------------------------------------------------------------------
// Arguments
// ---------------------------------------------------------------------------

#[derive(Parser, Debug)]
pub struct Args {
    /// Reference FASTA the gene coordinates refer to.
    #[arg(short = 'r', long = "reference")]
    pub ref_fasta: String,

    /// TSV of genes to read: gene, start, end, strand, drug, grade.
    #[arg(short = 'g', long = "genes")]
    pub genes: String,

    /// TSV listing samples: sample_name<TAB>fasta_path.
    #[arg(short = 'l', long = "input-list", required_unless_present_any = ["fasta_files", "reads", "reads_list"])]
    pub tsv_genomes: Option<String>,

    /// FASTA files to analyse.
    #[arg(long = "input-files", short = 'i', num_args = 1.., required_unless_present_any = ["tsv_genomes", "reads", "reads_list"])]
    pub fasta_files: Option<Vec<String>>,

    /// Prefix for the output files.
    #[arg(short = 'o', long = "output-prefix")]
    pub ofile: String,

    /// Anchor length.
    #[arg(long, default_value_t = 21)]
    pub kmer_size: usize,

    /// Bases between consecutive anchors inside a gene.
    #[arg(long, default_value_t = 30)]
    pub step: usize,

    /// Fraction of a gene's anchors that must be read before the distance is believed.
    #[arg(long, default_value_t = 0.5)]
    pub min_read: f64,

    /// Number of threads for reading genomes in parallel.
    #[arg(short = 't', long = "threads")]
    pub num_cpu: Option<usize>,

    /// FASTQ files of one sample, read instead of an assembly. Pass R1 and R2 together.
    #[arg(short = 'q', long = "reads", num_args = 1..)]
    pub reads: Option<Vec<String>>,

    /// TSV listing read samples: sample_name<TAB>R1[<TAB>R2].
    #[arg(long = "reads-list")]
    pub reads_list: Option<String>,

    /// Reads that must span a pair of anchors before their answer is used.
    #[arg(long, default_value_t = 5)]
    pub min_reads: u32,

    /// Share of those reads that must say the same thing.
    #[arg(long, default_value_t = 0.6)]
    pub min_share: f64,

    /// Cancellation token for stopping the task (GUI only, not CLI).
    #[arg(skip)]
    pub cancel_token: Option<CancellationToken>,
}

/// Genomes read at once before their rows are written, so a run over thousands of
/// assemblies does not hold all of them in memory at the same time.
const GENOME_CHUNK: usize = 64;

/// Reads scanned per batch. The batch is what sits in memory, not the file.
const READ_BATCH: usize = 50_000;

// ---------------------------------------------------------------------------
// Types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Gene {
    pub name: String,
    pub start: usize, // 1-based, inclusive
    pub end: usize,   // 1-based, inclusive
    pub reverse: bool,
    pub drug: String,
    pub grade: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    NoLengthChange,
    NoLengthChangePartial,
    LengthOnlyNoChange,
    InFrameIndel,
    Frameshift,
    PrematureStop,
    StartLost,
    NoStopCodon,
    GeneDeleted,
    Conflict,
    Undetermined,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::NoLengthChange => "no_length_change",
            Verdict::NoLengthChangePartial => "no_length_change_partial",
            Verdict::LengthOnlyNoChange => "length_only_no_change",
            Verdict::InFrameIndel => "in_frame_indel",
            Verdict::Frameshift => "frameshift",
            Verdict::PrematureStop => "premature_stop",
            Verdict::StartLost => "start_lost",
            Verdict::NoStopCodon => "no_stop_codon",
            Verdict::GeneDeleted => "gene_deleted",
            Verdict::Conflict => "conflict",
            Verdict::Undetermined => "undetermined",
        }
    }

    /// Whether this verdict is a loss of function the WHO rule covers.
    pub fn is_loss_of_function(self) -> bool {
        matches!(
            self,
            Verdict::Frameshift
                | Verdict::PrematureStop
                | Verdict::StartLost
                | Verdict::NoStopCodon
                | Verdict::GeneDeleted
        )
    }
}

/// Where one anchor was found in a query genome.
#[derive(Clone, Copy, Debug)]
struct Hit {
    contig: usize,
    pos: usize, // 1-based start of the k-mer in that contig
    forward: bool,
}

/// An anchor of the reference: its slot in the sequence table and where it starts.
#[derive(Clone, Copy, Debug)]
struct Anchor {
    slot: usize,
    pos: usize, // 1-based start in the reference
}

const STOPS: [&[u8]; 3] = [b"TAA", b"TAG", b"TGA"];
const STARTS: [&[u8]; 6] = [b"ATG", b"GTG", b"TTG", b"CTG", b"ATT", b"ATC"];

// ---------------------------------------------------------------------------
// Reading inputs
// ---------------------------------------------------------------------------

/// Reads the gene table. Column order is free; the header names the columns.
pub fn read_genes(path: &str) -> AppResult<Vec<Gene>> {
    let file = File::open(path)?;
    let mut lines = BufReader::new(file).lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| AppError::Generic(format!("'{}' is empty", path)))?;
    let cols: Vec<&str> = header.trim_end().split('\t').collect();
    let at = |name: &str| -> AppResult<usize> {
        cols.iter()
            .position(|c| c.eq_ignore_ascii_case(name))
            .ok_or_else(|| AppError::Generic(format!("'{}' has no '{}' column", path, name)))
    };
    let (i_gene, i_start, i_end, i_strand) = (at("gene")?, at("start")?, at("end")?, at("strand")?);
    let i_drug = at("drug").ok();
    let i_grade = at("grade").ok();

    let mut genes = Vec::new();
    for line in lines {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.trim_end().split('\t').collect();
        if f.len() <= i_strand {
            warn!("Skipping short line in {}: {}", path, line);
            continue;
        }
        let start: usize = f[i_start].trim().parse().map_err(|_| {
            AppError::Generic(format!("'{}' is not a position in {}", f[i_start], path))
        })?;
        let end: usize = f[i_end].trim().parse().map_err(|_| {
            AppError::Generic(format!("'{}' is not a position in {}", f[i_end], path))
        })?;
        if end <= start {
            return Err(AppError::Generic(format!(
                "gene {} ends at {} but starts at {}",
                f[i_gene], end, start
            )));
        }
        genes.push(Gene {
            name: f[i_gene].to_string(),
            start,
            end,
            reverse: f[i_strand].trim() == "-",
            drug: i_drug.and_then(|i| f.get(i)).unwrap_or(&"").to_string(),
            grade: i_grade
                .and_then(|i| f.get(i))
                .and_then(|g| g.trim().parse().ok())
                .unwrap_or(0),
        });
    }
    if genes.is_empty() {
        return Err(AppError::NotEnoughData(format!(
            "no genes read from '{}'",
            path
        )));
    }
    Ok(genes)
}

/// Every record of a FASTA file, with names made unique.
///
/// Two contigs of the same name happen, in concatenated assemblies and from some
/// assemblers. Keying them by name keeps one of them, and a hit found in the first is
/// then read out of the second: the wrong bases, translated without a word of warning.
pub fn read_contigs(path: &str) -> AppResult<Vec<(String, Vec<u8>)>> {
    let mut reader = needletail::parse_fastx_file(path)
        .map_err(|e| AppError::Generic(format!("Failed to open FASTA file {}: {}", path, e)))?;
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    let mut seen: FxHashMap<String, usize> = FxHashMap::default();
    while let Some(record) = reader.next() {
        let record =
            record.map_err(|e| AppError::Generic(format!("Bad record in {}: {}", path, e)))?;
        // Reads are refused at the first record, before millions of them are held in
        // memory. This reads a gene out of one sequence, and a read is a fragment: an
        // anchor would be found in as many reads as the coverage is deep, which the
        // "found exactly once" rule drops, so every gene would come out undetermined and
        // look like an answer. See the note in the module documentation.
        if out.is_empty() && record.qual().is_some() {
            return Err(AppError::Generic(format!(
                "'{}' holds sequencing reads, and this reads a gene out of assembled \
                 sequence. Assemble the reads first, or use `split-fastq` for the marker \
                 panel, which is what reads can answer.",
                path
            )));
        }
        let id = String::from_utf8_lossy(record.id());
        let base = id.split_whitespace().next().unwrap_or("").to_string();
        let base = if base.is_empty() {
            format!("unnamed{}", out.len() + 1)
        } else {
            base
        };
        let n = seen.entry(base.clone()).or_insert(0);
        *n += 1;
        let name = if *n == 1 {
            base
        } else {
            format!("{}#{}", base, n)
        };
        out.push((name, record.seq().to_ascii_uppercase()));
    }
    if out.is_empty() {
        return Err(AppError::NotEnoughData(format!(
            "no sequence in '{}'",
            path
        )));
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Anchors
// ---------------------------------------------------------------------------

/// A candidate for delimiting one end of a gene.
#[derive(Clone, Copy, Debug)]
struct Flank {
    slot: usize,
    pos: usize, // 1-based start in the reference
}

struct Anchors {
    /// The canonical 2-bit code of each anchor; a slot is an index into this.
    codes: Vec<u64>,
    /// Whether the reference-strand k-mer is the canonical one of the pair.
    canonical_is_forward: Vec<bool>,
    /// Inner anchors of each gene, in reference order.
    inner: Vec<Vec<Anchor>>,
    /// Flanking candidates of each gene, nearest usable first.
    flanks: Vec<[Vec<Flank>; 2]>,
}

// ---------------------------------------------------------------------------
// k-mers as numbers
// ---------------------------------------------------------------------------
//
// A gene table can hold every coding sequence of the genome, and then the anchors run to
// tens of thousands and the candidates considered to millions. Hashing 21 byte slices for
// each of those, and allocating a vector per candidate, is what made the first version
// spend seconds before it had read a single genome. Two bits per base turns an anchor into
// a u64 that a rolling window updates in a few instructions, and the whole reference is
// counted in one pass.
//
// k is capped at 32 because that is what fits.

/// The largest k these codes can hold.
pub const MAX_K: usize = 32;

#[inline]
fn base_code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The forward and reverse complement codes of one k-mer, or None if it is not all ACGT.
fn encode(kmer: &[u8]) -> Option<(u64, u64)> {
    if kmer.is_empty() || kmer.len() > MAX_K {
        return None;
    }
    let (mut fwd, mut rev) = (0u64, 0u64);
    for (i, &b) in kmer.iter().enumerate() {
        let c = base_code(b)?;
        fwd = (fwd << 2) | c;
        rev |= (3 - c) << (2 * i);
    }
    Some((fwd, rev))
}

/// The smaller of the two codes, and whether that is the forward one.
#[inline]
fn canonical(fwd: u64, rev: u64) -> (u64, bool) {
    if fwd <= rev {
        (fwd, true)
    } else {
        (rev, false)
    }
}

/// Calls `f(position, forward, reverse)` for every k-mer of `seq`, 1-based positions.
///
/// A base that is not ACGT breaks the window: the next k-mer starts after it, which is
/// what should happen, since a k-mer with an N in it is not a sequence anybody read.
fn for_each_kmer(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64, u64)) {
    if seq.len() < k || k == 0 || k > MAX_K {
        return;
    }
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let top = 2 * (k as u32 - 1);
    let (mut fwd, mut rev, mut filled) = (0u64, 0u64, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        match base_code(b) {
            None => {
                filled = 0;
                fwd = 0;
                rev = 0;
                continue;
            }
            Some(c) => {
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << top);
                filled += 1;
                if filled >= k {
                    f(i + 2 - k, fwd, rev);
                }
            }
        }
    }
}

/// How often each canonical k-mer occurs, counted up to two.
///
/// Two is as far as it needs to go: an anchor is kept only when it occurs once, and
/// anything above that is equally useless. Saturating keeps the map to one byte a key.
///
/// With `only`, just those k-mers are counted. A handful of genes ask about a few thousand
/// k-mers, and counting every one of the genome's four million to answer that is most of
/// the run; a gene table covering the whole genome asks about so many that the set itself
/// would be the expensive part, and then counting everything is cheaper.
fn count_canonical(seq: &[u8], k: usize, only: Option<&FxHashSet<u64>>) -> FxHashMap<u64, u8> {
    let room = match only {
        Some(set) => set.len(),
        None => seq.len().min(8_000_000),
    };
    let mut counts: FxHashMap<u64, u8> =
        FxHashMap::with_capacity_and_hasher(room, Default::default());
    for_each_kmer(seq, k, |_, fwd, rev| {
        let (canon, _) = canonical(fwd, rev);
        if only.is_some_and(|set| !set.contains(&canon)) {
            return;
        }
        let n = counts.entry(canon).or_insert(0);
        *n = n.saturating_add(1).min(2);
    });
    counts
}

/// Every position a gene could take an anchor at, in the order they are tried.
fn candidate_positions(g: &Gene, k: usize, step: usize, reference_len: usize) -> Vec<usize> {
    let flank_search = 400usize;
    let mut out: Vec<usize> = Vec::new();
    let last = g.end.saturating_sub(k) + 1;
    let mut p = g.start;
    while p <= last {
        out.push(p);
        p += step;
    }
    if last > g.start && out.last() != Some(&last) {
        out.push(last);
    }
    for off in 0..flank_search {
        if let Some(v) = g.start.checked_sub(k + off) {
            if v >= 1 {
                out.push(v);
            }
        }
        let v = g.end + 1 + off;
        if v + k - 1 <= reference_len {
            out.push(v);
        }
    }
    let mut j = 0usize;
    while j < k {
        out.push(g.start + j);
        if let Some(v) = (g.end + 1).checked_sub(k + j) {
            if v >= 1 {
                out.push(v);
            }
        }
        j += 3;
    }
    out
}

/// Lays anchors along each gene and on both sides of it.
///
/// An anchor the reference carries more than once says nothing about which copy was read,
/// so only unique ones are kept, which is the rule `AnchorIndex` applies in `markers.rs`.
/// A k-mer that is its own reverse complement is dropped as well: it can be found, but not
/// which strand it was found on, and the strand is what the distances are measured along.
/// That needs an even k to happen at all.
///
/// Each side keeps several flanking candidates, because one is not enough: an ordinary
/// lineage SNP, or a change at the start of the neighbouring gene, breaks the nearest one.
/// Candidates inside the gene come next after the outside one with no gap. They need no
/// marker to trim by, so they are the only safe way through a gap that cannot be pinned,
/// and there are several because one substitution in a gene's first 21 bases would
/// otherwise take the whole set out. They stay behind the outside anchor because a change
/// to the start codon, one of the things being looked for, breaks them.
fn build_anchors(reference: &[u8], genes: &[Gene], k: usize, step: usize) -> Anchors {
    let flank_search = 400usize;
    let flank_keep = 5usize;
    // The near candidates sit one after another and stop 84 bases out, so a deletion that
    // takes the gene and a little more than that leaves no flank to read it by, and the
    // row says nothing about a gene that is plainly gone. These few, spread over the rest
    // of the search, are only ever reached when every near one is missing.
    let flank_far = 3usize;
    let far_apart = 100usize;

    // Ask only about the k-mers the genes can reach, unless there are so many that
    // collecting them costs more than counting the genome outright.
    const INTEREST_CAP: usize = 400_000;
    let mut interest: Option<FxHashSet<u64>> = Some(FxHashSet::default());
    'collect: for g in genes {
        for p in candidate_positions(g, k, step, reference.len()) {
            if p == 0 || p + k - 1 > reference.len() {
                continue;
            }
            if let Some((fwd, rev)) = encode(&reference[p - 1..p - 1 + k]) {
                let set = interest.as_mut().expect("still collecting");
                set.insert(canonical(fwd, rev).0);
                if set.len() > INTEREST_CAP {
                    interest = None;
                    break 'collect;
                }
            }
        }
    }
    debug!(
        "Counting {} k-mers of the reference.",
        match &interest {
            Some(set) => format!("{} wanted", set.len()),
            None => "all".to_string(),
        }
    );
    let counts = count_canonical(reference, k, interest.as_ref());
    drop(interest);
    let at = |p: usize| -> &[u8] {
        // p is 1-based; the k bases starting there, or an empty slice
        if p == 0 || p + k - 1 > reference.len() {
            &[]
        } else {
            &reference[p - 1..p - 1 + k]
        }
    };
    // The code of a usable anchor at this position: present, all ACGT, unique in the
    // reference, and not its own reverse complement.
    let usable = |p: usize| -> Option<(u64, bool)> {
        let (fwd, rev) = encode(at(p))?;
        if fwd == rev {
            return None;
        }
        let (canon, canon_is_fwd) = canonical(fwd, rev);
        match counts.get(&canon) {
            Some(1) => Some((canon, canon_is_fwd)),
            _ => None,
        }
    };

    let mut codes: Vec<u64> = Vec::new();
    let mut canonical_is_forward: Vec<bool> = Vec::new();
    let mut slot_of: FxHashMap<u64, usize> = FxHashMap::default();
    let slot_for = |canon: u64,
                    canon_is_fwd: bool,
                    codes: &mut Vec<u64>,
                    canonical_is_forward: &mut Vec<bool>,
                    slot_of: &mut FxHashMap<u64, usize>|
     -> usize {
        // One slot per distinct k-mer. A boundary anchor is also an inner anchor, and two
        // slots for one k-mer would mean only the last of them ever saw its hits. Two
        // genes may share one as well, where they overlap.
        if let Some(&i) = slot_of.get(&canon) {
            return i;
        }
        let i = codes.len();
        codes.push(canon);
        canonical_is_forward.push(canon_is_fwd);
        slot_of.insert(canon, i);
        i
    };

    let mut inner: Vec<Vec<Anchor>> = Vec::with_capacity(genes.len());
    let mut flanks: Vec<[Vec<Flank>; 2]> = Vec::with_capacity(genes.len());
    for g in genes {
        // --- anchors along the coding sequence
        let mut gene_inner: Vec<Anchor> = Vec::new();
        let last = g.end.saturating_sub(k) + 1;
        let mut p = g.start;
        let mut positions: Vec<usize> = Vec::new();
        while p <= last {
            positions.push(p);
            p += step;
        }
        if last > g.start && positions.last() != Some(&last) {
            positions.push(last);
        }
        for &p in &positions {
            if let Some((canon, fwd)) = usable(p) {
                let slot = slot_for(
                    canon,
                    fwd,
                    &mut codes,
                    &mut canonical_is_forward,
                    &mut slot_of,
                );
                gene_inner.push(Anchor { slot, pos: p });
            }
        }
        inner.push(gene_inner);

        // --- anchors outside each end, nearest first, never overlapping each other
        let mut sides: [Vec<Flank>; 2] = [Vec::new(), Vec::new()];
        for (side, kept) in sides.iter_mut().enumerate() {
            for off in 0..flank_search {
                if kept.len() >= flank_keep + flank_far {
                    break;
                }
                let p = if side == 0 {
                    match g.start.checked_sub(k + off) {
                        Some(v) if v >= 1 => v,
                        _ => break,
                    }
                } else {
                    let v = g.end + 1 + off;
                    if v + k - 1 > reference.len() {
                        break;
                    }
                    v
                };
                if let Some(last) = kept.last() {
                    let apart = if kept.len() < flank_keep {
                        k
                    } else {
                        far_apart
                    };
                    if last.pos.abs_diff(p) < apart {
                        continue;
                    }
                }
                if let Some((canon, fwd)) = usable(p) {
                    let slot = slot_for(
                        canon,
                        fwd,
                        &mut codes,
                        &mut canonical_is_forward,
                        &mut slot_of,
                    );
                    kept.push(Flank { slot, pos: p });
                }
            }
        }
        // --- boundary anchors inside the gene, next in line on each side
        for (side, kept) in sides.iter_mut().enumerate() {
            let mut added = 0usize;
            let mut j = 0usize;
            while j < k {
                let p = if side == 0 {
                    g.start + j
                } else {
                    match (g.end + 1).checked_sub(k + j) {
                        Some(v) if v >= 1 => v,
                        _ => {
                            j += 3;
                            continue;
                        }
                    }
                };
                if let Some((canon, fwd)) = usable(p) {
                    let slot = slot_for(
                        canon,
                        fwd,
                        &mut codes,
                        &mut canonical_is_forward,
                        &mut slot_of,
                    );
                    let where_ = (1 + added).min(kept.len());
                    kept.insert(where_, Flank { slot, pos: p });
                    added += 1;
                }
                j += 3;
            }
        }
        flanks.push(sides);
    }
    Anchors {
        codes,
        canonical_is_forward,
        inner,
        flanks,
    }
}

/// The anchors, ready to be looked up k-mer by k-mer.
///
/// Nearly every k-mer of a genome is not an anchor: a few hundred thousand anchors against
/// four million positions. Asking the hash map about each of them costs a cache miss
/// almost every time, so a bitset of a couple of megabytes answers first. A clear bit
/// means no anchor, for certain; a set bit sends the few survivors to the map. The sieve
/// fits in cache, so the map is reached about once in a hundred positions.
struct Lookup<'a> {
    sieve: Vec<u64>,
    bits: u32,
    index: FxHashMap<u64, u32>,
    anchors: &'a Anchors,
}

/// Mixes a code before it is used as an address.
///
/// The low bits of a code are its last bases, and those are far from evenly spread in a
/// genome, so using them raw would pile the anchors into a few corners of the sieve.
#[inline]
fn scramble(code: u64) -> u64 {
    code.wrapping_mul(0x9E37_79B9_7F4A_7C15)
}

impl<'a> Lookup<'a> {
    fn new(anchors: &'a Anchors) -> Self {
        // About 32 bits of sieve per anchor, between 8 KiB and 8 MiB.
        let bits = (anchors
            .codes
            .len()
            .max(256)
            .next_power_of_two()
            .trailing_zeros()
            + 5)
        .clamp(13, 26);
        let mut sieve = vec![0u64; 1usize << (bits - 6)];
        let mut index: FxHashMap<u64, u32> =
            FxHashMap::with_capacity_and_hasher(anchors.codes.len(), Default::default());
        for (i, &code) in anchors.codes.iter().enumerate() {
            index.insert(code, i as u32);
            let at = (scramble(code) >> (64 - bits)) as usize;
            sieve[at >> 6] |= 1u64 << (at & 63);
        }
        Lookup {
            sieve,
            bits,
            index,
            anchors,
        }
    }

    #[inline]
    fn slot_of(&self, canon: u64) -> Option<usize> {
        let at = (scramble(canon) >> (64 - self.bits)) as usize;
        if self.sieve[at >> 6] & (1u64 << (at & 63)) == 0 {
            return None;
        }
        self.index.get(&canon).map(|&s| s as usize)
    }
}

/// What was found at one anchor: how often, and where the first one was.
///
/// Only an anchor found exactly once can be used, so there is nothing to gain from keeping
/// the rest. Counting instead of collecting turns one allocation per anchor, hundreds of
/// thousands of them per genome, into a single vector.
#[derive(Clone, Copy, Default)]
struct Found {
    count: u32,
    first: Option<Hit>,
}

impl Found {
    /// The one place this anchor was found, if it was found in exactly one.
    #[inline]
    fn once(&self) -> Option<Hit> {
        if self.count == 1 {
            self.first
        } else {
            None
        }
    }
}

/// Where each anchor sits in this genome.
fn scan_genome(contigs: &[(String, Vec<u8>)], anchors: &Anchors, k: usize) -> Vec<Found> {
    let lookup = Lookup::new(anchors);
    let mut hits: Vec<Found> = vec![Found::default(); anchors.codes.len()];
    for (ci, (_, seq)) in contigs.iter().enumerate() {
        for_each_kmer(seq, k, |pos, fwd, rev| {
            let (canon, canon_is_fwd) = canonical(fwd, rev);
            if let Some(slot) = lookup.slot_of(canon) {
                // Same strand when the query's k-mer and the anchor's are both the
                // canonical one of their pair, or neither is.
                let forward = canon_is_fwd == lookup.anchors.canonical_is_forward[slot];
                let found = &mut hits[slot];
                found.count = found.count.saturating_add(1);
                if found.first.is_none() {
                    found.first = Some(Hit {
                        contig: ci,
                        pos,
                        forward,
                    });
                }
            }
        });
    }
    hits
}

// ---------------------------------------------------------------------------
// Reading one gene out of a genome
// ---------------------------------------------------------------------------

/// The bases between two flanking anchors, oriented as the gene reads.
///
/// A flanking anchor may sit some bases away from the gene. Those bases are cut off by
/// finding the reference bases that sit beside the gene, never by counting: counting is
/// wrong as soon as the gap itself holds an indel, and on real assemblies the 133 base gap
/// beside fbiC loses 62 bases in several lineages. The marker is the whole gap or the
/// candidate is refused, because a shorter piece can match the repeat instead of the
/// boundary and cut the gene in the wrong place.
#[allow(clippy::too_many_arguments)]
fn gene_sequence(
    contigs: &[(String, Vec<u8>)],
    k: usize,
    left: Hit,
    right: Hit,
    reverse_gene: bool,
    left_gap: isize,
    right_gap: isize,
    left_marker: &[u8],
    right_marker: &[u8],
) -> Result<Vec<u8>, &'static str> {
    if left.contig != right.contig {
        return Err("flanks_on_different_contigs");
    }
    if left.forward != right.forward {
        return Err("flanks_on_different_strands");
    }
    let seq = &contigs[left.contig].1;
    let (mut a, mut b);
    if left.forward {
        a = left.pos - 1 + k;
        b = right.pos - 1;
        if left_gap < 0 {
            a = a.saturating_sub(left_gap.unsigned_abs());
        }
        if right_gap < 0 {
            b += right_gap.unsigned_abs();
        }
    } else {
        a = right.pos - 1 + k;
        b = left.pos - 1;
        if right_gap < 0 {
            a = a.saturating_sub(right_gap.unsigned_abs());
        }
        if left_gap < 0 {
            b += left_gap.unsigned_abs();
        }
    }
    if b <= a || b > seq.len() {
        return Err("flanks_overlap");
    }
    let mut region: Vec<u8> = if left.forward {
        seq[a..b].to_vec()
    } else {
        reverse_complement_sequence(&String::from_utf8_lossy(&seq[a..b])).into_bytes()
    };

    if left_gap > 0 {
        match once(&region, left_marker) {
            Some(at) => region = region[at + left_marker.len()..].to_vec(),
            None => return Err("left_gap_unresolved"),
        }
    }
    if right_gap > 0 {
        match once(&region, right_marker) {
            Some(at) => region.truncate(at),
            None => return Err("right_gap_unresolved"),
        }
    }
    if reverse_gene {
        region = reverse_complement_sequence(&String::from_utf8_lossy(&region)).into_bytes();
    }
    Ok(region)
}

/// The bases between the inner edges of two flanking anchors, as the query holds them.
///
/// `gene_sequence` cuts the gene out of that stretch, and to do it it needs the reference
/// bases that sit beside the gene. This only measures the stretch, which is all that a
/// deletion needs: the gene is not in there if there is no room for it.
fn span_between(k: usize, left: Hit, right: Hit) -> Option<usize> {
    if left.contig != right.contig || left.forward != right.forward {
        return None;
    }
    let (a, b) = if left.forward {
        (left.pos - 1 + k, right.pos - 1)
    } else {
        (right.pos - 1 + k, left.pos - 1)
    };
    b.checked_sub(a)
}

/// What can be left of a coding sequence and still be one.
///
/// The threshold has to be relative, or a short gene read perfectly is called deleted. The
/// translation and the deletion both ask it, so that "almost gone" means one thing.
fn stub(ref_len: usize) -> usize {
    30.min(ref_len / 3)
}

/// Where `needle` sits in `hay`, but only when it sits there exactly once.
fn once(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > hay.len() {
        return None;
    }
    let mut found = None;
    for i in 0..=hay.len() - needle.len() {
        if &hay[i..i + needle.len()] == needle {
            if found.is_some() {
                return None;
            }
            found = Some(i);
        }
    }
    found
}

/// The longest stretch of consecutive anchors that was not read.
///
/// The run that reaches the last anchor counts too. Missing that is how a contig ending
/// inside a gene came out as "the length did not change".
pub fn longest_unread_run(total: usize, read: &FxHashSet<usize>) -> usize {
    let (mut best, mut run) = (0usize, 0usize);
    for i in 0..total {
        if read.contains(&i) {
            best = best.max(run);
            run = 0;
        } else {
            run += 1;
        }
    }
    best.max(run)
}

/// What the translated coding sequence says. `seq` reads 5' to 3'.
pub fn classify_protein(seq: &[u8], ref_len: usize) -> (Verdict, Vec<String>) {
    // An assembly gap is not a sequence. NNN is neither a stop nor a start, so a run of
    // them translates quietly and the gene is declared intact over bases nobody read.
    let bad = seq
        .iter()
        .filter(|b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count();
    if bad > 0 {
        return (
            Verdict::Undetermined,
            vec![format!("{} bases are not ACGT", bad)],
        );
    }
    if seq.len() < stub(ref_len) {
        return (
            Verdict::GeneDeleted,
            vec!["coding sequence almost gone".into()],
        );
    }
    let delta = seq.len() as isize - ref_len as isize;
    if delta % 3 != 0 {
        return (
            Verdict::Frameshift,
            vec![format!("length {:+}, not a multiple of three", delta)],
        );
    }
    // chunks_exact over as_chunks: the codon length is the point being made here, and
    // as_chunks needs a newer compiler than this crate asks for.
    #[allow(clippy::chunks_exact_to_as_chunks)]
    let codons: Vec<&[u8]> = seq.chunks_exact(3).collect();
    if codons.is_empty() {
        return (Verdict::Undetermined, vec!["no codons".into()]);
    }
    if !STARTS.contains(&codons[0]) {
        return (
            Verdict::StartLost,
            vec![format!(
                "start codon {}",
                String::from_utf8_lossy(codons[0])
            )],
        );
    }
    match codons.iter().position(|c| STOPS.contains(c)) {
        None => (
            Verdict::NoStopCodon,
            vec!["runs past the end without a stop".into()],
        ),
        Some(at) if at < codons.len() - 1 => (
            Verdict::PrematureStop,
            vec![format!("stop at codon {} of {}", at + 1, codons.len())],
        ),
        Some(_) => {
            if delta != 0 {
                (Verdict::InFrameIndel, vec![format!("length {:+}", delta)])
            } else {
                (Verdict::NoLengthChange, Vec::new())
            }
        }
    }
}

// ---------------------------------------------------------------------------
// One row of the answer
// ---------------------------------------------------------------------------

pub struct Row {
    pub genome: String,
    /// Whether this row was read from an assembly or from reads. They answer different
    /// questions, so a table must never leave it to be guessed.
    pub from_reads: bool,
    pub gene: String,
    pub drug: String,
    pub grade: u8,
    pub anchors_read: usize,
    pub anchors_total: usize,
    pub net_change: isize,
    pub distance: Verdict,
    pub protein: Verdict,
    pub verdict: Verdict,
    pub notes: Vec<String>,
}

pub struct Segment {
    pub genome: String,
    pub gene: String,
    pub from: usize,
    pub to: usize,
    pub delta: isize,
}

// ---------------------------------------------------------------------------
// From reads
// ---------------------------------------------------------------------------
//
// An assembly holds each locus once, which is what lets an anchor found once be placed.
// Reads do not: an anchor turns up in as many of them as the coverage is deep. So the
// question is asked per pair of anchors instead of per anchor. Two consecutive anchors sit
// about `--step` bases apart, so both of them and the bases between them fit inside one
// short read, and that read says how many bases are there. Many reads say it, and their
// consensus is the answer.
//
// This sees less than the assembly path does. There is no coding sequence to translate, so
// a premature stop or a lost start codon is invisible, and an indel too large for one read
// to span is invisible too. What it does see is the frameshifts that fit, which is most of
// them.

/// Which anchor pair of which gene, as one number.
type PairId = u32;

/// How many reads said each length change, for one pair of anchors.
#[derive(Clone, Default)]
struct PairVotes {
    /// Length change, and the reads that said so. Kept small: a pair rarely sees more
    /// than two or three different answers, so a vector beats a map.
    votes: Vec<(i32, u32)>,
    /// Reads carrying one of the two anchors but not both, which is what a change too
    /// large for a read to span looks like, or an anchor read out of order.
    half: u32,
    /// Reads carrying one of the anchors twice. A tandem duplication does not change the
    /// distance between two different anchors, only between an anchor and itself, so it
    /// is invisible to a pair and this count is the only trace it leaves.
    doubled: u32,
}

impl PairVotes {
    fn add(&mut self, delta: i32) {
        match self.votes.iter_mut().find(|(d, _)| *d == delta) {
            Some((_, n)) => *n += 1,
            None => self.votes.push((delta, 1)),
        }
    }

    fn merge(&mut self, other: &PairVotes) {
        for (d, n) in &other.votes {
            match self.votes.iter_mut().find(|(e, _)| e == d) {
                Some((_, m)) => *m += n,
                None => self.votes.push((*d, *n)),
            }
        }
        self.half += other.half;
        self.doubled += other.doubled;
    }

    fn depth(&self) -> u32 {
        self.votes.iter().map(|(_, n)| n).sum()
    }

    /// The length change the reads agree on, if enough of them agree.
    fn consensus(&self, min_reads: u32, min_share: f64) -> Option<i32> {
        let depth = self.depth();
        if depth < min_reads {
            return None;
        }
        let (delta, best) = self.votes.iter().copied().max_by_key(|(_, n)| *n)?;
        if f64::from(best) / f64::from(depth) >= min_share {
            Some(delta)
        } else {
            None
        }
    }
}

/// The anchor pairs of every gene, and where each anchor takes part.
struct Pairs {
    /// (gene, index of the first anchor of the pair, bases between them in the reference)
    of: Vec<(usize, usize, usize)>,
    /// For each anchor slot, the pairs it belongs to and whether it is their left end.
    by_slot: FxHashMap<u32, Vec<(PairId, bool)>>,
    /// The pairs of each gene. Walking every pair once per gene is fine for fifteen genes
    /// and is four thousand times four hundred thousand for a whole genome.
    by_gene: Vec<Vec<PairId>>,
}

/// How many anchors a pair may skip over.
///
/// An indel usually sits inside an anchor rather than in the nine bases between two, and
/// that anchor is then in no read at all. The pair to measure is the one that skips it, so
/// pairs are built over short skips as well. Three is as far as it goes: at a step of 30
/// bases, four anchors apart is already 120, and the pair plus an anchor has to fit inside
/// one read.
const MAX_SKIP: usize = 3;

impl Pairs {
    fn new(anchors: &Anchors) -> Self {
        let mut of = Vec::new();
        let mut by_slot: FxHashMap<u32, Vec<(PairId, bool)>> = FxHashMap::default();
        for (gi, inner) in anchors.inner.iter().enumerate() {
            for i in 0..inner.len() {
                for skip in 1..=MAX_SKIP {
                    let Some(right) = inner.get(i + skip) else {
                        break;
                    };
                    let id = of.len() as PairId;
                    of.push((gi, i, right.pos - inner[i].pos));
                    by_slot
                        .entry(inner[i].slot as u32)
                        .or_default()
                        .push((id, true));
                    by_slot
                        .entry(right.slot as u32)
                        .or_default()
                        .push((id, false));
                }
            }
        }
        let mut by_gene: Vec<Vec<PairId>> = vec![Vec::new(); anchors.inner.len()];
        for (id, &(gene, _, _)) in of.iter().enumerate() {
            by_gene[gene].push(id as PairId);
        }
        Pairs {
            of,
            by_slot,
            by_gene,
        }
    }

    /// How many anchors this pair spans.
    fn skip(&self, id: PairId, anchors: &Anchors) -> usize {
        let (gi, i, span) = self.of[id as usize];
        let inner = &anchors.inner[gi];
        (1..=MAX_SKIP)
            .find(|s| inner.get(i + s).map(|a| a.pos - inner[i].pos) == Some(span))
            .unwrap_or(1)
    }
}

/// One read's worth of anchor hits: slot, where in the read, and on which strand.
type ReadHits = Vec<(u32, usize, bool)>;

/// Where a batch of reads puts its votes.
///
/// A handful of genes make a few hundred pairs, and then a vector indexed by pair is the
/// fastest thing there is. A gene table covering a whole genome makes hundreds of
/// thousands, and a vector of all of them per rayon partition was 12 MB a piece and 2.3 GB
/// in all, for a batch that only touches a few of them.
enum Tally {
    Dense(Vec<PairVotes>),
    Sparse(FxHashMap<PairId, PairVotes>),
}

/// Above this many pairs, a batch keeps only the ones it saw.
const DENSE_PAIR_LIMIT: usize = 50_000;

impl Tally {
    fn new(pairs: usize) -> Self {
        if pairs <= DENSE_PAIR_LIMIT {
            Tally::Dense(vec![PairVotes::default(); pairs])
        } else {
            Tally::Sparse(FxHashMap::default())
        }
    }

    #[inline]
    fn at(&mut self, id: PairId) -> &mut PairVotes {
        match self {
            Tally::Dense(v) => &mut v[id as usize],
            Tally::Sparse(m) => m.entry(id).or_default(),
        }
    }

    fn merge_into(self, votes: &mut [PairVotes]) {
        match self {
            Tally::Dense(v) => {
                for (x, y) in votes.iter_mut().zip(v.iter()) {
                    x.merge(y);
                }
            }
            Tally::Sparse(m) => {
                for (id, v) in m {
                    votes[id as usize].merge(&v);
                }
            }
        }
    }

    fn absorb(&mut self, other: Tally) {
        match (self, other) {
            (Tally::Dense(a), Tally::Dense(b)) => {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    x.merge(y);
                }
            }
            (Tally::Sparse(a), Tally::Sparse(b)) => {
                for (id, v) in b {
                    a.entry(id).or_default().merge(&v);
                }
            }
            // Both come from Tally::new with the same count, so the kinds always match.
            _ => unreachable!("tallies of different kinds"),
        }
    }
}

/// Adds what one read says about the pairs it spans.
///
/// An anchor found twice in the same read says nothing about which copy is which, exactly
/// as an anchor found twice in a genome does, so it is dropped. Keeping it let one read
/// cast two votes for the same pair, one of them measured against the wrong copy, which
/// is how a tandem duplication came out as no change at all.
fn vote_from_read(hits: &ReadHits, pairs: &Pairs, votes: &mut Tally) {
    let mut repeated: FxHashSet<u32> = FxHashSet::default();
    let mut seen_once: FxHashSet<u32> = FxHashSet::default();
    for &(slot, _, _) in hits {
        if !seen_once.insert(slot) {
            repeated.insert(slot);
        }
    }
    for &slot in &repeated {
        if let Some(member) = pairs.by_slot.get(&slot) {
            for &(id, _) in member {
                votes.at(id).doubled += 1;
            }
        }
    }
    for (ai, &(slot_a, pos_a, fwd_a)) in hits.iter().enumerate() {
        if repeated.contains(&slot_a) {
            continue;
        }
        let Some(member_a) = pairs.by_slot.get(&slot_a) else {
            continue;
        };
        for &(id, a_is_left) in member_a {
            // Find the other end of this pair in the same read.
            let other = hits.iter().enumerate().find(|(bi, &(slot_b, _, _))| {
                *bi != ai
                    && !repeated.contains(&slot_b)
                    && pairs.by_slot.get(&slot_b).is_some_and(|m| {
                        m.iter()
                            .any(|&(j, b_is_left)| j == id && b_is_left != a_is_left)
                    })
            });
            match other {
                None => {
                    if a_is_left {
                        votes.at(id).half += 1;
                    }
                }
                Some((_, &(_, pos_b, fwd_b))) => {
                    if !a_is_left || fwd_a != fwd_b {
                        continue; // counted once, from the left end, and only in one piece
                    }
                    let seen = if fwd_a {
                        pos_b as isize - pos_a as isize
                    } else {
                        pos_a as isize - pos_b as isize
                    };
                    if seen <= 0 {
                        // The right end before the left one: a rearrangement or a repeat,
                        // and no measurement. It is counted rather than dropped, so a gene
                        // full of them does not look like a gene nobody read.
                        votes.at(id).half += 1;
                        continue;
                    }
                    let expected = pairs.of[id as usize].2 as isize;
                    votes.at(id).add((seen - expected) as i32);
                }
            }
        }
    }
}

/// Reads every gene of one sample, from reads rather than from an assembly.
#[allow(clippy::too_many_arguments)]
fn analyse_reads(
    name: &str,
    paths: &[String],
    genes: &[Gene],
    anchors: &Anchors,
    pairs: &Pairs,
    k: usize,
    min_reads: u32,
    min_share: f64,
) -> AppResult<(Vec<Row>, Vec<Segment>)> {
    let lookup = Lookup::new(anchors);
    let mut votes: Vec<PairVotes> = vec![PairVotes::default(); pairs.of.len()];
    let mut reads = 0u64;
    let mut bases = 0u64;

    for path in paths {
        let mut reader = needletail::parse_fastx_file(path)
            .map_err(|e| AppError::Generic(format!("Failed to open {}: {}", path, e)))?;
        let mut first = true;
        // Reads are streamed in batches: a batch is scanned in parallel, its votes are
        // merged, and the reads are dropped. Nothing holds the file.
        let mut batch: Vec<Vec<u8>> = Vec::with_capacity(READ_BATCH);
        loop {
            batch.clear();
            while batch.len() < READ_BATCH {
                match reader.next() {
                    None => break,
                    Some(record) => {
                        let record = record.map_err(|e| {
                            AppError::Generic(format!("Bad record in {}: {}", path, e))
                        })?;
                        if first {
                            first = false;
                            // The mirror of the FASTQ refused on the assembly input: an
                            // assembly handed to --reads is seen once per locus, every
                            // pair falls under --min-reads, and the table comes back as
                            // undetermined throughout, which looks like an answer.
                            if record.qual().is_none() {
                                return Err(AppError::Generic(format!(
                                    "'{}' holds assembled sequence, not reads. Pass it with \
                                     --input-files, which reads a gene out of an assembly.",
                                    path
                                )));
                            }
                        }
                        batch.push(record.seq().to_ascii_uppercase());
                    }
                }
            }
            if batch.is_empty() {
                break;
            }
            reads += batch.len() as u64;
            bases += batch.iter().map(|r| r.len() as u64).sum::<u64>();
            // One map per rayon partition, not one vector per partition: a gene table
            // covering a whole genome has hundreds of thousands of pairs, and a vector of
            // all of them per partition was 12 MB a piece and 2.3 GB in all. A batch of
            // reads only ever touches a few of those pairs.
            let partial = batch
                .par_iter()
                .fold(
                    || (Tally::new(pairs.of.len()), Vec::new()),
                    |(mut acc, mut hits), read| {
                        hits.clear();
                        for_each_kmer(read, k, |pos, fwd, rev| {
                            let (canon, canon_is_fwd) = canonical(fwd, rev);
                            if let Some(slot) = lookup.slot_of(canon) {
                                let forward =
                                    canon_is_fwd == lookup.anchors.canonical_is_forward[slot];
                                hits.push((slot as u32, pos, forward));
                            }
                        });
                        if hits.len() > 1 {
                            vote_from_read(&hits, pairs, &mut acc);
                        } else if let Some(&(slot, _, _)) = hits.first() {
                            if let Some(member) = pairs.by_slot.get(&slot) {
                                for &(id, is_left) in member {
                                    if is_left {
                                        acc.at(id).half += 1;
                                    }
                                }
                            }
                        }
                        (acc, hits)
                    },
                )
                .map(|(acc, _)| acc)
                .reduce(
                    || Tally::new(pairs.of.len()),
                    |mut a, b| {
                        a.absorb(b);
                        a
                    },
                );
            partial.merge_into(&mut votes);
        }
    }
    debug!("{}: {} reads, {} bases", name, reads, bases);

    // Depth over the pairs of neighbouring anchors only, so it is the same measurement as
    // the per gene depth below. Pairs that skip an anchor are shallower by construction,
    // because a read has to reach further to span them, and mixing them in made the
    // sample look a third thinner than its genes and every deep gene look doubled.
    let mut depths: Vec<u32> = pairs
        .of
        .iter()
        .enumerate()
        .filter(|&(id, _)| pairs.skip(id as PairId, anchors) == 1)
        .map(|(id, _)| votes[id].depth())
        .collect();
    depths.sort_unstable();
    let median_depth = depths.get(depths.len() / 2).copied().unwrap_or(0);

    let mut rows = Vec::with_capacity(genes.len());
    let mut segments = Vec::new();
    for (gi, g) in genes.iter().enumerate() {
        // Pairs of this gene, by their first anchor and how far they reach.
        let mut by_start: FxHashMap<usize, Vec<(usize, PairId)>> = FxHashMap::default();
        let mut spanned = 0u32;
        let mut depth_pairs = 0usize;
        let mut mine_doubled = 0u32;
        let mut split_pairs = 0usize;
        for &id in &pairs.by_gene[gi] {
            let i = pairs.of[id as usize].1;
            let skip = pairs.skip(id, anchors);
            let v = &votes[id as usize];
            if skip == 1 {
                spanned += v.depth();
                depth_pairs += 1;
                mine_doubled = mine_doubled.max(v.doubled);
            }
            // A pair with reads enough and no agreement among them: the sample holds two
            // alleles of this stretch. A second copy of the gene elsewhere does that, and
            // so does a mixed infection, and either way a clean copy can answer for a
            // changed one, so nothing here should be read as "intact".
            if v.depth() >= min_reads && v.consensus(min_reads, min_share).is_none() {
                split_pairs += 1;
            }
            by_start.entry(i).or_default().push((skip, id));
        }
        for v in by_start.values_mut() {
            v.sort_unstable();
        }

        // Walk the gene from anchor to anchor, taking the shortest pair the reads settled.
        // An anchor broken by the very change being looked for is in no read at all, so
        // the walk steps over it on a pair that spans it.
        let count = anchors.inner[gi].len();
        let total = count.saturating_sub(1);
        let mut measured = 0usize;
        let mut net: isize = 0;
        let mut notes: Vec<String> = Vec::new();
        let mut at = 0usize;
        let mut disagreed = 0usize;
        while at + 1 < count {
            // Every pair that starts here and that the reads settled, shortest first.
            let settled: Vec<(usize, PairId, i32)> = by_start
                .get(&at)
                .map(|options| {
                    options
                        .iter()
                        .filter_map(|&(skip, id)| {
                            votes[id as usize]
                                .consensus(min_reads, min_share)
                                .map(|delta| (skip, id, delta))
                        })
                        .collect()
                })
                .unwrap_or_default();

            // A pair that spans another one has to agree with it. When they do not, the
            // reads are telling two stories about the same stretch and neither can be
            // believed. This is not a corner case: when an indel sits inside an anchor,
            // which is where most of them sit, the reads carrying it do not vote against
            // the short pair, they stop voting for it, so a handful of reads of the other
            // allele give the short pair a clean and unanimous zero while the pair that
            // skips the broken anchor measures the indel. Five such reads in a sample of
            // twelve hundred used to turn a frameshift into "no change", with the row
            // still claiming every pair was measured.
            let deltas_differ = settled
                .iter()
                .any(|&(_, _, d)| d != settled.first().map(|&(_, _, f)| f).unwrap_or(d));
            if deltas_differ {
                disagreed += 1;
                let what: Vec<String> = settled
                    .iter()
                    .map(|&(skip, _, d)| format!("{:+} over {}", d, skip))
                    .collect();
                notes.push(format!(
                    "pairs disagree at anchor {}: {}",
                    at + 1,
                    what.join(", ")
                ));
                at += 1;
                continue;
            }
            // The widest pair, not the narrowest: when the anchors in between are missing
            // because the change broke them, it is the only one the reads can measure.
            match settled.last().copied() {
                None => at += 1,
                Some((skip, id, delta)) => {
                    measured += skip;
                    if delta != 0 {
                        net += delta as isize;
                        let (_, i, _) = pairs.of[id as usize];
                        segments.push(Segment {
                            genome: name.to_string(),
                            gene: g.name.clone(),
                            from: anchors.inner[gi][i].pos,
                            to: anchors.inner[gi][i + skip].pos,
                            delta: delta as isize,
                        });
                    }
                    at += skip;
                }
            }
        }
        let gene_depth = if depth_pairs == 0 {
            0
        } else {
            spanned / depth_pairs as u32
        };
        let doubled: u32 = mine_doubled;
        let verdict = if total == 0 {
            notes.push("no anchor pair on this gene".into());
            Verdict::Undetermined
        } else if measured == 0 {
            if median_depth >= min_reads && gene_depth == 0 {
                // Every anchor of this gene is absent while the sample is covered, and
                // from reads that has two causes which cannot be told apart: the gene is
                // gone, or it is there and so changed that no anchor of the reference
                // survives in it. A gene peppered with one substitution every 15 bases
                // looks exactly like a deleted one, and calling that a loss of function
                // would be a resistance call on a gene that is present and whole. So the
                // row says what was seen and leaves the verdict open.
                notes.push(
                    "no anchor of this gene is in any read while the sample is covered: \
                     missing, or present and unrecognisable"
                        .into(),
                );
                Verdict::Undetermined
            } else {
                notes.push(format!(
                    "{} of {} pairs read deeply enough",
                    measured, total
                ));
                Verdict::Undetermined
            }
        } else if net != 0 && net % 3 != 0 {
            Verdict::Frameshift
        } else if net != 0 {
            Verdict::InFrameIndel
        } else if disagreed > 0 {
            Verdict::Conflict
        } else if doubled >= min_reads {
            // Reads that carry one anchor of this gene twice. A tandem duplication leaves
            // the distance between two different anchors alone, so no pair can measure it,
            // and without this the gene would read as unchanged.
            notes.push(format!(
                "{} reads carry an anchor of this gene twice: a repeat or a tandem duplication",
                doubled
            ));
            Verdict::Undetermined
        } else if split_pairs > 0 {
            notes.push(format!(
                "{} pairs are read deeply and disagree: two alleles of this gene in the sample",
                split_pairs
            ));
            Verdict::Undetermined
        } else if median_depth >= min_reads && gene_depth >= 2 * median_depth {
            // Twice as deep as the sample is a second copy of this gene somewhere, and
            // then a clean copy can answer for a changed one. Twice, not half again:
            // coverage swings by a third between genes for reasons of its own.
            notes.push(format!(
                "depth {} against {} in the sample: more than one copy of this gene",
                gene_depth, median_depth
            ));
            Verdict::Undetermined
        } else if measured < total {
            // A gap in the walk is a stretch of the gene nobody measured, and that is
            // where a change hides: an insertion the size of IS6110, or a deletion of a
            // couple of hundred bases, breaks more anchors in a row than a pair can skip,
            // so no pair measures it and the rest of the gene reads as unchanged. Calling
            // that "no length change, partially" reads as "the length is intact", which
            // is the one thing it does not say.
            notes.push(format!("{} of {} pairs settled", measured, total));
            Verdict::Undetermined
        } else {
            // Never `no_length_change` from reads. The length is intact, and that is all
            // this can say: there is no coding sequence to translate, so a premature stop
            // or a lost start codon would look exactly like this. Saying "no change"
            // would promise a check that did not happen.
            Verdict::LengthOnlyNoChange
        };
        notes.push(format!(
            "depth {} at pairs, {} in the sample",
            gene_depth, median_depth
        ));
        let lof = verdict.is_loss_of_function() && (g.grade == 1 || g.grade == 2);
        rows.push(Row {
            genome: name.to_string(),
            from_reads: true,
            gene: g.name.clone(),
            drug: g.drug.clone(),
            grade: g.grade,
            anchors_read: measured,
            anchors_total: total,
            net_change: net,
            distance: verdict,
            // There is no coding sequence to read out of reads, so the protein column
            // says so rather than leaving a blank that could be mistaken for a result.
            protein: Verdict::Undetermined,
            verdict,
            notes,
        });
        let _ = lof;
    }
    Ok((rows, segments))
}

/// Reads every gene of one genome.
#[allow(clippy::too_many_arguments)]
fn analyse_genome(
    name: &str,
    contigs: &[(String, Vec<u8>)],
    reference: &[u8],
    genes: &[Gene],
    anchors: &Anchors,
    ref_cds: &[Vec<u8>],
    k: usize,
    min_read: f64,
) -> (Vec<Row>, Vec<Segment>) {
    let hits = scan_genome(contigs, anchors, k);
    let read_once = |slot: usize| -> Option<Hit> { hits[slot].once() };

    let mut rows = Vec::with_capacity(genes.len());
    let mut segments = Vec::new();
    for (gi, g) in genes.iter().enumerate() {
        let mut notes: Vec<String> = Vec::new();

        // --- 1. distance between consecutive inner anchors
        let inner = &anchors.inner[gi];
        let total = inner.len();
        let mut read: Vec<(usize, Hit)> = Vec::new(); // (index into inner, hit)
        for (i, a) in inner.iter().enumerate() {
            if let Some(h) = read_once(a.slot) {
                read.push((i, h));
            }
        }
        let mut net: isize = 0;
        let mut broke_inside = false;
        for w in read.windows(2) {
            let (ia, ha) = w[0];
            let (ib, hb) = w[1];
            if ha.contig != hb.contig {
                push_once(&mut notes, "contig_break");
                broke_inside = true;
                continue;
            }
            if ha.forward != hb.forward {
                push_once(&mut notes, "strand_mix");
                broke_inside = true;
                continue;
            }
            let gap: isize = if ha.forward {
                hb.pos as isize - ha.pos as isize
            } else {
                ha.pos as isize - hb.pos as isize
            };
            if gap <= 0 {
                push_once(&mut notes, "reordered");
                broke_inside = true;
                continue;
            }
            let expected = inner[ib].pos as isize - inner[ia].pos as isize;
            let delta = gap - expected;
            if delta != 0 {
                net += delta;
                segments.push(Segment {
                    genome: name.to_string(),
                    gene: g.name.clone(),
                    from: inner[ia].pos,
                    to: inner[ib].pos,
                    delta,
                });
            }
        }
        let read_set: FxHashSet<usize> = read.iter().map(|(i, _)| *i).collect();
        let missing_run = longest_unread_run(total, &read_set);
        let frac = if total == 0 {
            0.0
        } else {
            read.len() as f64 / total as f64
        };
        let distance = if total == 0 || frac < min_read {
            Verdict::Undetermined
        } else if net != 0 && net % 3 != 0 {
            Verdict::Frameshift
        } else if net != 0 {
            Verdict::InFrameIndel
        } else if missing_run >= 3 {
            // Anchors missing while the ones around them agree on the length is not a
            // deleted gene: a deleted gene shows up as a length change or as too few
            // anchors to read at all. It is substitutions, a run of N, or a repeat
            // elsewhere, so the honest answer is that this stretch was not read.
            notes.push(format!("{} anchors in a row not read", missing_run));
            Verdict::Undetermined
        } else if broke_inside {
            Verdict::NoLengthChangePartial
        } else {
            Verdict::NoLengthChange
        };

        // --- 2. the coding sequence between the flanking anchors
        let mut protein = Verdict::Undetermined;
        let mut prot_delta: Option<isize> = None;
        let mut why = "";
        let mut tried = 0usize;
        // A deletion that takes the gene and a base or two beyond it leaves none of the
        // reference bases beside the gene to cut on, so the sequence cannot be delimited
        // and every flank pair is refused. What the flanks still say is that the stretch
        // they hold has collapsed, and that is the rule this command exists for.
        let mut collapsed: Option<(usize, usize)> = None;
        'outer: for (li, lf) in anchors.flanks[gi][0].iter().enumerate() {
            let lh = match read_once(lf.slot) {
                Some(h) => h,
                None => continue,
            };
            for (ri, rf) in anchors.flanks[gi][1].iter().enumerate() {
                let rh = match read_once(rf.slot) {
                    Some(h) => h,
                    None => continue,
                };
                tried += 1;
                let left_gap = g.start as isize - (lf.pos + k) as isize;
                let right_gap = rf.pos as isize - 1 - g.end as isize;
                let left_marker = if left_gap > 0 {
                    &reference[g.start - 1 - left_gap as usize..g.start - 1]
                } else {
                    &[][..]
                };
                let right_marker = if right_gap > 0 {
                    &reference[g.end..g.end + right_gap as usize]
                } else {
                    &[][..]
                };
                match gene_sequence(
                    contigs,
                    k,
                    lh,
                    rh,
                    g.reverse,
                    left_gap,
                    right_gap,
                    left_marker,
                    right_marker,
                ) {
                    Err(e) => {
                        why = e;
                        // Only when no anchor of the gene itself was read: a gene that is
                        // there but changed beyond recognition reads the same way to the
                        // anchors, and it is the bases between the flanks, not the missing
                        // anchors, that tell the two apart.
                        if left_gap >= 0 && right_gap >= 0 && read.is_empty() {
                            if let Some(span) = span_between(k, lh, rh) {
                                let in_reference =
                                    left_gap as usize + ref_cds[gi].len() + right_gap as usize;
                                // Those bases are all that is left of the gene and of the
                                // two gaps beside it, so the gene keeps at most `span` of
                                // its own: when there is no room there for a third of it,
                                // it is not in its place.
                                if span * 3 < ref_cds[gi].len() {
                                    collapsed = Some((span, in_reference));
                                }
                            }
                        }
                        continue;
                    }
                    Ok(cds) => {
                        let (v, extra) = classify_protein(&cds, ref_cds[gi].len());
                        protein = v;
                        prot_delta = Some(cds.len() as isize - ref_cds[gi].len() as isize);
                        notes.extend(extra);
                        if li > 0 || ri > 0 {
                            notes.push(format!("read with flank anchors {}/{}", li, ri));
                        }
                        if left_gap != 0 || right_gap != 0 {
                            notes.push(format!("flanks {}/{} bases out", left_gap, right_gap));
                        }
                        break 'outer;
                    }
                }
            }
        }
        if protein == Verdict::Undetermined && prot_delta.is_none() {
            match collapsed {
                Some((span, in_reference)) => {
                    protein = Verdict::GeneDeleted;
                    notes.push(format!(
                        "coding sequence gone: {} bases between the flanking anchors where \
                         the reference has {}",
                        span, in_reference
                    ));
                }
                None => notes.push(if !why.is_empty() {
                    why.to_string()
                } else if tried == 0 {
                    "no flank anchor pair read".to_string()
                } else {
                    "flanks unusable".to_string()
                }),
            }
        }
        // A gene whose two flanks sit on different contigs is cut in two. The inner
        // anchors of each piece agree among themselves and say nothing about the cut, so
        // "the length did not change" would be a claim about a gene never read.
        let split_gene = protein == Verdict::Undetermined
            && (why == "flanks_on_different_contigs"
                || why == "flanks_on_different_strands"
                || notes.iter().any(|n| n == "contig_break"));

        // --- 3. the verdict
        // The two readings must agree on the length when the inner anchors cover the gene
        // end to end. When every one of them was read, nothing inside the gene changed
        // length, so a translation that says otherwise is reading something else.
        let conflict = protein != Verdict::Undetermined
            && prot_delta.is_some()
            && read.len() == total
            && total > 1
            && prot_delta != Some(net);
        let verdict = if conflict {
            notes.push(format!(
                "anchors say {:+}, sequence says {:+}",
                net,
                prot_delta.unwrap_or(0)
            ));
            // The anchors read the gene itself and the translation may have read past a
            // flank, so when the anchors did see a length change, that is the part to
            // keep. When they saw none there is nothing left to stand on.
            if net != 0 {
                distance
            } else {
                Verdict::Conflict
            }
        } else if protein != Verdict::Undetermined {
            protein
        } else if matches!(
            distance,
            Verdict::Frameshift | Verdict::InFrameIndel | Verdict::GeneDeleted
        ) {
            distance // the length alone settles these
        } else if distance == Verdict::NoLengthChange && !split_gene {
            Verdict::LengthOnlyNoChange // length intact, protein not checked
        } else {
            Verdict::Undetermined
        };

        rows.push(Row {
            genome: name.to_string(),
            from_reads: false,
            gene: g.name.clone(),
            drug: g.drug.clone(),
            grade: g.grade,
            anchors_read: read.len(),
            anchors_total: total,
            net_change: net,
            distance,
            protein,
            verdict,
            notes,
        });
    }
    (rows, segments)
}

fn push_once(notes: &mut Vec<String>, what: &str) {
    if !notes.iter().any(|n| n == what) {
        notes.push(what.to_string());
    }
}

// ---------------------------------------------------------------------------
// Running it
// ---------------------------------------------------------------------------

fn genome_name(path: &str) -> String {
    let file = std::path::Path::new(path)
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| path.to_string());
    let mut name = file.as_str();
    for ext in [".gz", ".fasta", ".fa", ".fna", ".fas", ".fastq", ".fq"] {
        if let Some(stripped) = name.strip_suffix(ext) {
            name = stripped;
        }
    }
    name.to_string()
}

/// The name one sample of reads takes from its files.
///
/// Read files come in pairs called `_1` and `_2`, or `_R1` and `_R2`, and the two are one
/// sample: without this the row is named after whichever file was passed first. Assemblies
/// are not pairs, so `genome_name` leaves those tails alone and `-i isolate_1.fasta
/// isolate_2.fasta` keeps two rows called `isolate_1` and `isolate_2` instead of calling
/// both of them `isolate`.
fn read_sample_name(path: &str) -> String {
    let name = genome_name(path);
    for tail in ["_1", "_2", "_R1", "_R2"] {
        if let Some(stripped) = name.strip_suffix(tail) {
            return stripped.to_string();
        }
    }
    name
}

fn read_genome_list(path: &str) -> AppResult<Vec<(String, String)>> {
    let file = File::open(path)?;
    let mut out = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.trim_end().split('\t');
        let name = f.next().unwrap_or("").to_string();
        match f.next() {
            Some(p) if !name.is_empty() => out.push((name, p.to_string())),
            _ => warn!("Skipping line without a path in {}: {}", path, line),
        }
    }
    if out.is_empty() {
        return Err(AppError::NotEnoughData(format!(
            "no genomes listed in '{}'",
            path
        )));
    }
    Ok(out)
}

/// Reads the sample sheet of a read run: name, then the files of that sample.
fn read_sample_list(path: &str) -> AppResult<Vec<(String, Vec<String>)>> {
    let file = File::open(path)?;
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.trim_end().split('\t');
        let name = f.next().unwrap_or("").to_string();
        let files: Vec<String> = f.filter(|s| !s.is_empty()).map(String::from).collect();
        if name.is_empty() || files.is_empty() {
            warn!(
                "Skipping line without a name and a path in {}: {}",
                path, line
            );
            continue;
        }
        out.push((name, files));
    }
    if out.is_empty() {
        return Err(AppError::NotEnoughData(format!(
            "no read samples listed in '{}'",
            path
        )));
    }
    Ok(out)
}

pub fn run(args: Args) -> AppResult<()> {
    crate::common::configure_thread_pool(args.num_cpu);
    if args.kmer_size < 11 || args.kmer_size > MAX_K {
        return Err(AppError::Generic(format!(
            "--kmer-size {} is out of range; use 11 to {}. Below 11 an anchor is not \
             unique in a genome, and above {} it no longer fits in the two-bit code.",
            args.kmer_size, MAX_K, MAX_K
        )));
    }
    if args.step == 0 {
        return Err(AppError::Generic("--step must be 1 or more".into()));
    }
    if !(0.0..=1.0).contains(&args.min_read) {
        return Err(AppError::Generic(
            "--min-read is a fraction between 0 and 1".into(),
        ));
    }
    let k = args.kmer_size;

    info!("Reading the reference and the gene table...");
    let reference: Vec<u8> = read_contigs(&args.ref_fasta)?
        .into_iter()
        .flat_map(|(_, s)| s)
        .collect();
    let genes = read_genes(&args.genes)?;
    for g in &genes {
        if g.end > reference.len() {
            return Err(AppError::Generic(format!(
                "gene {} ends at {} but the reference is {} bases",
                g.name,
                g.end,
                reference.len()
            )));
        }
    }
    let ref_cds: Vec<Vec<u8>> = genes
        .iter()
        .map(|g| {
            let s = &reference[g.start - 1..g.end];
            if g.reverse {
                reverse_complement_sequence(&String::from_utf8_lossy(s)).into_bytes()
            } else {
                s.to_vec()
            }
        })
        .collect();

    info!("Laying anchors over {} genes...", genes.len());
    let anchors = build_anchors(&reference, &genes, k, args.step);
    let inner_total: usize = anchors.inner.iter().map(|v| v.len()).sum();
    let without_flanks: Vec<&str> = genes
        .iter()
        .enumerate()
        .filter(|(i, _)| anchors.flanks[*i][0].is_empty() || anchors.flanks[*i][1].is_empty())
        .map(|(_, g)| g.name.as_str())
        .collect();
    info!(
        "{} anchors of {} bases, one every {}, and flanking anchors for {} of {} genes.",
        inner_total,
        k,
        args.step,
        genes.len() - without_flanks.len(),
        genes.len()
    );
    if !without_flanks.is_empty() {
        warn!(
            "No unique flanking anchor for: {}. Those genes can only be read by length.",
            without_flanks.join(", ")
        );
    }
    if inner_total == 0 {
        return Err(AppError::NotEnoughData(
            "no unique anchor could be laid on any gene; is the reference the right one?".into(),
        ));
    }

    // One sample is one row of the list: its name, and the files its reads are in.
    let read_samples: Vec<(String, Vec<String>)> = match (&args.reads, &args.reads_list) {
        (_, Some(list)) => read_sample_list(list)?,
        (Some(files), None) => {
            if files.is_empty() {
                return Err(AppError::Generic("--reads needs a file".into()));
            }
            vec![(read_sample_name(&files[0]), files.clone())]
        }
        (None, None) => Vec::new(),
    };
    let genomes: Vec<(String, String)> = match (&args.tsv_genomes, &args.fasta_files) {
        (Some(list), _) => read_genome_list(list)?,
        (None, Some(files)) => files.iter().map(|p| (genome_name(p), p.clone())).collect(),
        (None, None) => Vec::new(),
    };
    if genomes.is_empty() && read_samples.is_empty() {
        return Err(AppError::Generic("no assemblies and no reads given".into()));
    }
    if args.min_reads == 0 {
        return Err(AppError::Generic(
            "--min-reads must be 1 or more; a pair measured by no read says nothing".into(),
        ));
    }
    if args.reads.is_some() && args.reads_list.is_some() {
        warn!("--reads-list is used and --reads is ignored.");
    }
    if args.fasta_files.is_some() && args.tsv_genomes.is_some() {
        warn!("--input-list is used and --input-files is ignored.");
    }
    if !(0.5..=1.0).contains(&args.min_share) {
        return Err(AppError::Generic(
            "--min-share is a share above a half, up to 1".into(),
        ));
    }

    let base = args
        .ofile
        .strip_suffix(".tsv")
        .unwrap_or(&args.ofile)
        .to_string();
    let rows_path = format!("{}_lof.tsv", base);
    let segs_path = format!("{}_lof_segments.tsv", base);
    // Both files are created before the genomes are read, so an output named after an
    // input destroys it. The gene table is the one to lose: nothing else holds it.
    let inputs = [args.ref_fasta.as_str(), args.genes.as_str()]
        .into_iter()
        .chain(args.tsv_genomes.as_deref())
        .chain(args.fasta_files.iter().flatten().map(String::as_str))
        .chain(args.reads_list.as_deref())
        .chain(args.reads.iter().flatten().map(String::as_str))
        .chain(genomes.iter().map(|(_, p)| p.as_str()))
        .chain(
            read_samples
                .iter()
                .flat_map(|(_, f)| f.iter().map(String::as_str)),
        );
    crate::common::refuse_output_over_input(inputs, &[rows_path.clone(), segs_path.clone()])?;
    info!("Writing {} and {}", rows_path, segs_path);
    let mut rows_out = BufWriter::new(File::create(&rows_path)?);
    let mut segs_out = BufWriter::new(File::create(&segs_path)?);
    writeln!(
        rows_out,
        "genome\tgene\tdrug\tgrade\tanchors_read\tanchors_total\tnet_change\t\
         distance_says\tprotein_says\tverdict\tresistant_by_rule\tread_from\tnotes"
    )?;
    writeln!(segs_out, "genome\tgene\tfrom\tto\tdelta")?;

    // Genomes are independent of each other, and with thousands of them the reading is
    // the whole run. They go in chunks, so a large batch does not hold every genome in
    // memory at once, and the rows come out in the order the genomes were given, not in
    // the order the threads happened to finish.
    let mut called = 0usize;
    for chunk in genomes.chunks(GENOME_CHUNK) {
        check_cancelled(&args.cancel_token)?;
        let done: AppResult<Vec<(Vec<Row>, Vec<Segment>)>> = chunk
            .par_iter()
            .map(|(name, path)| {
                debug!("Reading {}", path);
                let contigs = read_contigs(path)?;
                Ok(analyse_genome(
                    name,
                    &contigs,
                    &reference,
                    &genes,
                    &anchors,
                    &ref_cds,
                    k,
                    args.min_read,
                ))
            })
            .collect();
        for (rows, segments) in done? {
            for r in &rows {
                let lof = r.verdict.is_loss_of_function() && (r.grade == 1 || r.grade == 2);
                if lof {
                    called += 1;
                }
                writeln!(
                    rows_out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    r.genome,
                    r.gene,
                    r.drug,
                    r.grade,
                    r.anchors_read,
                    r.anchors_total,
                    r.net_change,
                    r.distance.as_str(),
                    r.protein.as_str(),
                    r.verdict.as_str(),
                    if lof { "yes" } else { "no" },
                    if r.from_reads { "reads" } else { "assembly" },
                    if r.notes.is_empty() {
                        ".".to_string()
                    } else {
                        r.notes.join("; ")
                    }
                )?;
            }
            for s in &segments {
                writeln!(
                    segs_out,
                    "{}\t{}\t{}\t{}\t{}",
                    s.genome, s.gene, s.from, s.to, s.delta
                )?;
            }
        }
    }
    if !read_samples.is_empty() {
        let pairs = Pairs::new(&anchors);
        info!(
            "Reading {} sample(s) of reads over {} anchor pairs.",
            read_samples.len(),
            pairs.of.len()
        );
        for (name, paths) in &read_samples {
            check_cancelled(&args.cancel_token)?;
            let (rows, segments) = analyse_reads(
                name,
                paths,
                &genes,
                &anchors,
                &pairs,
                k,
                args.min_reads,
                args.min_share,
            )?;
            for r in &rows {
                let lof = r.verdict.is_loss_of_function() && (r.grade == 1 || r.grade == 2);
                if lof {
                    called += 1;
                }
                writeln!(
                    rows_out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    r.genome,
                    r.gene,
                    r.drug,
                    r.grade,
                    r.anchors_read,
                    r.anchors_total,
                    r.net_change,
                    r.distance.as_str(),
                    r.protein.as_str(),
                    r.verdict.as_str(),
                    if lof { "yes" } else { "no" },
                    if r.from_reads { "reads" } else { "assembly" },
                    if r.notes.is_empty() {
                        ".".to_string()
                    } else {
                        r.notes.join("; ")
                    }
                )?;
            }
            for s in &segments {
                writeln!(
                    segs_out,
                    "{}\t{}\t{}\t{}\t{}",
                    s.genome, s.gene, s.from, s.to, s.delta
                )?;
            }
        }
    }
    rows_out.flush()?;
    segs_out.flush()?;
    info!(
        "Done. {} gene and genome pairs reported as a loss of function the catalogue grades 1 or 2.",
        called
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn set(items: &[usize]) -> FxHashSet<usize> {
        items.iter().copied().collect()
    }

    /// What one pair was told, or nothing said about it.
    fn at_pair(votes: &mut Tally, id: usize) -> PairVotes {
        votes.at(id as PairId).clone()
    }

    #[test]
    fn unread_run_at_the_end_is_counted() {
        // A contig ending inside a gene leaves the last anchors unread, and that run used
        // to be dropped, which reported the length as unchanged.
        let all: Vec<usize> = (0..21).collect();
        assert_eq!(longest_unread_run(21, &set(&all)), 0);
        assert_eq!(longest_unread_run(21, &set(&all[..13])), 8);
        assert_eq!(longest_unread_run(21, &set(&all[3..])), 3);
        assert_eq!(longest_unread_run(21, &set(&[])), 21);
        let middle: Vec<usize> = all
            .iter()
            .copied()
            .filter(|i| !(5..9).contains(i))
            .collect();
        assert_eq!(longest_unread_run(21, &set(&middle)), 4);
    }

    fn gene_of(len_codons: usize) -> Vec<u8> {
        let mut s = b"ATG".to_vec();
        for _ in 0..len_codons {
            s.extend_from_slice(b"GCA");
        }
        s.extend_from_slice(b"TAA");
        s
    }

    /// A coding sequence of varied codons, so its own k-mers are unique.
    ///
    /// A gene of one repeated codon has no unique anchor anywhere inside it, which is true
    /// of the real repeats too but makes a poor subject for a test about anchors.
    fn varied_gene(len_codons: usize, seed: &mut u64) -> Vec<u8> {
        let mut next = || {
            *seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (*seed >> 33) as usize
        };
        let mut s = b"ATG".to_vec();
        let pool: &[u8] = b"TCAGACTGGCCATTCAAGGTGTCCGAAGCTTGCAACGGTAC";
        let codons: Vec<&[u8]> = (0..pool.len() / 3)
            .map(|i| &pool[i * 3..i * 3 + 3])
            .filter(|c| !STOPS.contains(c))
            .collect();
        for _ in 0..len_codons {
            s.extend_from_slice(codons[next() % codons.len()]);
        }
        s.extend_from_slice(b"TAA");
        s
    }

    #[test]
    fn protein_verdicts() {
        let g = gene_of(50);
        let n = g.len();
        assert_eq!(classify_protein(&g, n).0, Verdict::NoLengthChange);

        let mut one_short = g.clone();
        one_short.remove(60);
        assert_eq!(classify_protein(&one_short, n).0, Verdict::Frameshift);

        let mut three_short = g.clone();
        three_short.drain(60..63);
        assert_eq!(classify_protein(&three_short, n).0, Verdict::InFrameIndel);

        let mut no_start = g.clone();
        no_start[..3].copy_from_slice(b"ACC");
        assert_eq!(classify_protein(&no_start, n).0, Verdict::StartLost);

        let mut early = g.clone();
        early[30..33].copy_from_slice(b"TAA");
        assert_eq!(classify_protein(&early, n).0, Verdict::PrematureStop);

        let mut no_stop = g.clone();
        let last = no_stop.len() - 3;
        no_stop[last..].copy_from_slice(b"GCA");
        assert_eq!(classify_protein(&no_stop, n).0, Verdict::NoStopCodon);
    }

    #[test]
    fn n_is_not_a_base() {
        // An assembly gap translated as if it were sequence declared the gene intact over
        // bases nobody read.
        let g = gene_of(50);
        let n = g.len();
        let mut gap = g.clone();
        gap[30..39].copy_from_slice(b"NNNNNNNNN");
        assert_eq!(classify_protein(&gap, n).0, Verdict::Undetermined);
    }

    #[test]
    fn a_short_gene_is_not_called_deleted() {
        // The "almost gone" threshold has to be relative, or a short gene read perfectly
        // comes out as deleted.
        assert_eq!(classify_protein(b"ATGGCATAA", 9).0, Verdict::NoLengthChange);
    }

    #[test]
    fn votes_need_depth_and_agreement() {
        let mut v = PairVotes::default();
        for _ in 0..4 {
            v.add(-1);
        }
        assert_eq!(v.consensus(5, 0.6), None, "four reads are not five");
        v.add(-1);
        assert_eq!(v.consensus(5, 0.6), Some(-1));
        for _ in 0..4 {
            v.add(0);
        }
        // Five against four is not a consensus at six tenths.
        assert_eq!(v.consensus(5, 0.6), None);
        for _ in 0..6 {
            v.add(-1);
        }
        assert_eq!(v.consensus(5, 0.6), Some(-1));
    }

    #[test]
    fn votes_merge_without_losing_any() {
        let (mut a, mut b) = (PairVotes::default(), PairVotes::default());
        a.add(-1);
        a.add(-1);
        a.half += 2;
        b.add(-1);
        b.add(3);
        b.half += 1;
        a.merge(&b);
        assert_eq!(a.depth(), 4);
        assert_eq!(a.half, 3);
        assert_eq!(a.consensus(4, 0.6), Some(-1));
    }

    #[test]
    fn pairs_skip_over_anchors_the_change_broke() {
        // An indel usually sits inside an anchor, and that anchor is then in no read at
        // all, so a pair that spans it is the only one that can measure the change.
        let (reference, genes) = toy();
        let anchors = build_anchors(&reference, &genes, 21, 30);
        let pairs = Pairs::new(&anchors);
        let n = anchors.inner[0].len();
        assert!(n > 4, "the toy gene should carry a few anchors");
        let from_first: Vec<usize> = pairs
            .of
            .iter()
            .enumerate()
            .filter(|(_, &(gene, i, _))| gene == 0 && i == 0)
            .map(|(id, _)| pairs.skip(id as PairId, &anchors))
            .collect();
        assert_eq!(
            from_first,
            vec![1, 2, 3],
            "one pair per skip, up to MAX_SKIP"
        );
    }

    #[test]
    fn a_read_measures_the_bases_between_two_anchors() {
        let (reference, genes) = toy();
        let anchors = build_anchors(&reference, &genes, 21, 30);
        let pairs = Pairs::new(&anchors);
        let (a, b) = (
            anchors.inner[0][0].slot as u32,
            anchors.inner[0][1].slot as u32,
        );
        let gap = anchors.inner[0][1].pos - anchors.inner[0][0].pos;

        // Both anchors in one read, the expected distance apart: no change.
        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(
            &vec![(a, 10, true), (b, 10 + gap, true)],
            &pairs,
            &mut votes,
        );
        let id = pairs
            .of
            .iter()
            .position(|&(g, i, s)| g == 0 && i == 0 && s == gap)
            .unwrap();
        assert_eq!(at_pair(&mut votes, id).consensus(1, 0.6), Some(0));

        // One base closer: a deletion of one.
        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(&vec![(a, 10, true), (b, 9 + gap, true)], &pairs, &mut votes);
        assert_eq!(at_pair(&mut votes, id).consensus(1, 0.6), Some(-1));

        // The same read seen from the other strand says the same thing.
        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(
            &vec![(b, 10, false), (a, 9 + gap, false)],
            &pairs,
            &mut votes,
        );
        assert_eq!(at_pair(&mut votes, id).consensus(1, 0.6), Some(-1));

        // Anchors on different strands of the same read are not a measurement.
        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(
            &vec![(a, 10, true), (b, 10 + gap, false)],
            &pairs,
            &mut votes,
        );
        assert_eq!(at_pair(&mut votes, id).consensus(1, 0.6), None);

        // Only one end in the read: counted as a read that could not span the pair.
        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(&vec![(a, 10, true)], &pairs, &mut votes);
        assert_eq!(at_pair(&mut votes, id).depth(), 0);
        assert_eq!(at_pair(&mut votes, id).half, 1);
    }

    #[test]
    fn a_repeated_anchor_in_one_read_casts_no_vote() {
        // Kept, one read voted twice for the same pair, once against the wrong copy, and
        // a tandem duplication came out as no change at all. It is counted instead, which
        // is the only trace a duplication leaves on a pair of different anchors.
        let (reference, genes) = toy();
        let anchors = build_anchors(&reference, &genes, 21, 30);
        let pairs = Pairs::new(&anchors);
        let (a, b) = (
            anchors.inner[0][0].slot as u32,
            anchors.inner[0][1].slot as u32,
        );
        let gap = anchors.inner[0][1].pos - anchors.inner[0][0].pos;
        let id = pairs
            .of
            .iter()
            .position(|&(g, i, s)| g == 0 && i == 0 && s == gap)
            .unwrap();

        let mut votes = Tally::new(pairs.of.len());
        vote_from_read(
            &vec![(a, 10, true), (b, 10 + gap, true), (a, 10 + gap + 40, true)],
            &pairs,
            &mut votes,
        );
        let v = at_pair(&mut votes, id);
        assert_eq!(v.depth(), 0, "a repeated anchor must not measure anything");
        assert_eq!(v.doubled, 1, "but it must be counted");
    }

    #[test]
    fn pairs_that_disagree_are_not_settled_by_the_shortest() {
        // The hole the review found: when an indel sits inside an anchor, the reads that
        // carry it stop voting for the short pairs instead of voting against them, so a
        // few reads of a clean copy give a short pair a unanimous zero while the pair
        // that skips the broken anchor measures the indel. Taking the shortest settled
        // pair turned a frameshift into "no change" on five reads in twelve hundred.
        let (reference, genes) = toy();
        let anchors = build_anchors(&reference, &genes, 21, 30);
        let pairs = Pairs::new(&anchors);
        let inner = &anchors.inner[0];
        let short = pairs
            .of
            .iter()
            .position(|&(g, i, s)| g == 0 && i == 0 && s == inner[1].pos - inner[0].pos)
            .unwrap();
        let long = pairs
            .of
            .iter()
            .position(|&(g, i, s)| g == 0 && i == 0 && s == inner[2].pos - inner[0].pos)
            .unwrap();
        // The short pair says nothing changed, the long one says a base is missing.
        let mut votes = vec![PairVotes::default(); pairs.of.len()];
        for _ in 0..6 {
            votes[short].add(0);
            votes[long].add(-1);
        }
        let settled: Vec<i32> = [short, long]
            .iter()
            .filter_map(|&id| votes[id].consensus(5, 0.6))
            .collect();
        assert_eq!(settled, vec![0, -1], "both are settled, and they disagree");
        assert_ne!(
            settled[0], settled[1],
            "so the walk must refuse the stretch rather than take the first"
        );
    }

    #[test]
    fn reads_are_refused_at_the_first_record() {
        // Accepted, a FASTQ answers every gene with "undetermined", which looks like an
        // answer and is not one, after holding millions of reads in memory to get there.
        let dir = std::env::temp_dir().join(format!("lof_reads_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("reads.fastq");
        std::fs::write(
            &fq,
            "@r1\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n",
        )
        .unwrap();
        let err = read_contigs(fq.to_str().unwrap()).unwrap_err().to_string();
        assert!(err.contains("sequencing reads"), "{}", err);
        let fa = dir.join("one.fasta");
        std::fs::write(&fa, ">c1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
        assert_eq!(read_contigs(fa.to_str().unwrap()).unwrap().len(), 1);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn once_means_exactly_once() {
        assert_eq!(once(b"AACCGGTT", b"CCGG"), Some(2));
        assert_eq!(once(b"AACCGGTTCCGG", b"CCGG"), None);
        assert_eq!(once(b"AACCGGTT", b"TTTT"), None);
        assert_eq!(once(b"AACC", b""), None);
    }

    /// A reference with one forward gene and one reverse gene, far enough apart to anchor.
    fn toy() -> (Vec<u8>, Vec<Gene>) {
        let mut rng: u64 = 0x2026_1229;
        let mut base = || {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[((rng >> 33) % 4) as usize]
        };
        let mut seq: Vec<u8> = (0..600).map(|_| base()).collect();
        let fwd_start = seq.len() + 1;
        let mut gene_seed = 0x5EED_1234u64;
        let mut fwd = varied_gene(60, &mut gene_seed);
        seq.append(&mut fwd);
        let fwd_end = seq.len();
        seq.extend((0..400).map(|_| base()));
        let rev_start = seq.len() + 1;
        let rev = varied_gene(60, &mut gene_seed);
        let rev_len = rev.len();
        seq.extend(reverse_complement_sequence(&String::from_utf8_lossy(&rev)).into_bytes());
        let rev_end = rev_start + rev_len - 1;
        seq.extend((0..600).map(|_| base()));
        let genes = vec![
            Gene {
                name: "fwd".into(),
                start: fwd_start,
                end: fwd_end,
                reverse: false,
                drug: "INH".into(),
                grade: 1,
            },
            Gene {
                name: "rev".into(),
                start: rev_start,
                end: rev_end,
                reverse: true,
                drug: "PZA".into(),
                grade: 1,
            },
        ];
        (seq, genes)
    }

    fn verdicts(reference: &[u8], genes: &[Gene], contigs: &[(String, Vec<u8>)]) -> Vec<Verdict> {
        let k = 21;
        let anchors = build_anchors(reference, genes, k, 30);
        let ref_cds: Vec<Vec<u8>> = genes
            .iter()
            .map(|g| {
                let s = &reference[g.start - 1..g.end];
                if g.reverse {
                    reverse_complement_sequence(&String::from_utf8_lossy(s)).into_bytes()
                } else {
                    s.to_vec()
                }
            })
            .collect();
        let (rows, _) = analyse_genome("t", contigs, reference, genes, &anchors, &ref_cds, k, 0.5);
        rows.into_iter().map(|r| r.verdict).collect()
    }

    #[test]
    fn counting_wanted_k_mers_agrees_with_counting_all_of_them() {
        // build_anchors asks about a few thousand k-mers when the gene table is small and
        // counts the whole genome when it is not. The two paths have to agree, or a large
        // gene table would quietly get different anchors from a small one.
        let (reference, genes) = toy();
        let k = 21;
        let all = count_canonical(&reference, k, None);
        let mut wanted: FxHashSet<u64> = FxHashSet::default();
        for g in &genes {
            for p in candidate_positions(g, k, 30, reference.len()) {
                if p + k - 1 <= reference.len() {
                    if let Some((f, r)) = encode(&reference[p - 1..p - 1 + k]) {
                        wanted.insert(canonical(f, r).0);
                    }
                }
            }
        }
        let some = count_canonical(&reference, k, Some(&wanted));
        assert!(!wanted.is_empty());
        for code in &wanted {
            assert_eq!(all.get(code), some.get(code), "code {} differs", code);
        }
        assert!(some.len() <= all.len());
    }

    #[test]
    fn a_k_mer_that_is_its_own_reverse_complement_is_dropped() {
        // It can be found but not placed on a strand, and the distances are measured
        // along strands. Only an even k can produce one.
        for palindrome in [b"ACGT".as_slice(), b"AACCGGTT", b"ACGTACGT", b"AT"] {
            let (fwd, rev) = encode(palindrome).unwrap();
            assert_eq!(
                fwd,
                rev,
                "{} is its own reverse complement",
                String::from_utf8_lossy(palindrome)
            );
        }
        for plain in [b"AAAACCCC".as_slice(), b"ACGTACGTA", b"AAAC"] {
            let (fwd, rev) = encode(plain).unwrap();
            assert_ne!(fwd, rev, "{} is not", String::from_utf8_lossy(plain));
        }
    }

    #[test]
    fn codes_round_trip_and_refuse_what_they_cannot_hold() {
        assert!(encode(b"ACGTACGTACGTACGTACGTACGTACGTACGT").is_some()); // 32, the limit
        assert!(encode(b"ACGTACGTACGTACGTACGTACGTACGTACGTA").is_none()); // 33
        assert!(encode(b"ACGTN").is_none());
        assert!(encode(b"").is_none());
        let (fwd, rev) = encode(b"AAACCCGGGTTTAAACCCGGG").unwrap();
        let (canon, is_fwd) = canonical(fwd, rev);
        assert_eq!(canon, fwd.min(rev));
        assert_eq!(is_fwd, fwd <= rev);
    }

    #[test]
    fn the_window_skips_over_an_n_and_starts_again() {
        let seq = b"ACGTACGTACGTNACGTACGTACGT";
        let mut seen: Vec<usize> = Vec::new();
        for_each_kmer(seq, 12, |pos, _, _| seen.push(pos));
        // 12-mers before the N: one, at position 1. After it: one, at position 14.
        assert_eq!(seen, vec![1, 14]);
    }

    #[test]
    fn the_reference_itself_is_unchanged() {
        let (reference, genes) = toy();
        let got = verdicts(&reference, &genes, &[("c1".into(), reference.clone())]);
        assert_eq!(got, vec![Verdict::NoLengthChange, Verdict::NoLengthChange]);
    }

    #[test]
    fn a_reverse_complemented_contig_reads_the_same() {
        // A contig may come in either orientation, and a gene may be on either strand.
        // Both at once has to come out the same as neither.
        let (reference, genes) = toy();
        let rc = reverse_complement_sequence(&String::from_utf8_lossy(&reference)).into_bytes();
        let got = verdicts(&reference, &genes, &[("c1".into(), rc)]);
        assert_eq!(got, vec![Verdict::NoLengthChange, Verdict::NoLengthChange]);
    }

    #[test]
    fn one_base_deleted_is_a_frameshift_on_either_strand() {
        let (reference, genes) = toy();
        for gi in 0..2 {
            let cut = (genes[gi].start + genes[gi].end) / 2;
            let mut q = reference.clone();
            q.remove(cut - 1);
            let got = verdicts(&reference, &genes, &[("c1".into(), q)]);
            assert_eq!(got[gi], Verdict::Frameshift, "gene {}", genes[gi].name);
            assert_eq!(got[1 - gi], Verdict::NoLengthChange);
        }
    }

    #[test]
    fn three_bases_deleted_stay_in_frame() {
        // A whole codon, boundary to boundary: deleting three bases across two codons can
        // put a stop at the join, which is a premature stop and the right answer, but not
        // what this test is about.
        let (reference, genes) = toy();
        let codon = 20;
        let cut = genes[0].start + 3 * codon;
        let mut q = reference.clone();
        q.drain(cut - 1..cut + 2);
        let got = verdicts(&reference, &genes, &[("c1".into(), q)]);
        assert_eq!(got[0], Verdict::InFrameIndel);
    }

    #[test]
    fn a_gene_cut_between_contigs_is_undetermined() {
        // The anchors inside each piece agree with each other and say nothing about the
        // cut. Reporting "unchanged" there is a claim about a gene that was never read.
        let (reference, genes) = toy();
        let cut = (genes[0].start + genes[0].end) / 2;
        let contigs = vec![
            ("c1".to_string(), reference[..cut].to_vec()),
            ("c2".to_string(), reference[cut..].to_vec()),
        ];
        let got = verdicts(&reference, &genes, &contigs);
        assert_eq!(got[0], Verdict::Undetermined);
        assert_eq!(got[1], Verdict::NoLengthChange);
    }

    #[test]
    fn a_gene_deleted_with_the_bases_beside_it_is_still_deleted() {
        // The rule the command exists for is "the gene is gone", and a real deletion does
        // not stop at the first and the last base of a coding sequence. When it takes a
        // little more, no reference base is left beside the gene to cut the sequence on,
        // and before this the row said undetermined with nothing called.
        // How far beyond the gene the deletion can reach and still be called: the
        // flanking anchors stop 84 bases out, and what is left between the two of them
        // has to be too little to hold a third of this gene, which is a short one.
        let (reference, genes) = toy();
        for over in [0usize, 1, 10, 50] {
            let g = &genes[0];
            let mut q = reference[..g.start - 1 - over].to_vec();
            q.extend_from_slice(&reference[g.end + over..]);
            let got = verdicts(&reference, &genes, &[("c1".into(), q)]);
            assert_eq!(
                got[0],
                Verdict::GeneDeleted,
                "{} bases of each side too",
                over
            );
            assert_eq!(got[1], Verdict::NoLengthChange);
        }
    }

    #[test]
    fn a_gene_nobody_recognises_is_not_called_deleted() {
        // A gene changed beyond recognition reads like a gene that is not there: no
        // anchor of it is found either way, and the sequence cannot be cut out. What
        // tells the two apart is that the bases are still between the flanks, so this
        // one must not be called deleted. That false positive was found once before.
        let (reference, genes) = toy();
        let g = &genes[0];
        let mut q = reference.clone();
        let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // one substitution every 7 bases leaves no 21-base anchor of the gene standing
        let mut i = g.start - 1;
        while i < g.end {
            q[i] = flip(q[i]);
            i += 7;
        }
        // and one on each side, so no flanking pair can delimit the sequence either
        q[g.start - 6] = flip(q[g.start - 6]);
        q[g.end + 4] = flip(q[g.end + 4]);
        let got = verdicts(&reference, &genes, &[("c1".into(), q)]);
        assert_eq!(
            got[0],
            Verdict::Undetermined,
            "a gene that is there was called {:?}",
            got[0]
        );
    }

    #[test]
    fn an_assembly_keeps_the_name_its_file_has() {
        // Read files come in pairs and the two are one sample; assemblies are not pairs,
        // and calling both rows "isolate" lost one of them.
        assert_eq!(genome_name("isolate_1.fasta"), "isolate_1");
        assert_eq!(genome_name("/data/isolate_2.fa.gz"), "isolate_2");
        assert_eq!(read_sample_name("isolate_1.fastq.gz"), "isolate");
        assert_eq!(read_sample_name("isolate_R2.fq"), "isolate");
        assert_eq!(read_sample_name("isolate.fastq"), "isolate");
    }

    #[test]
    fn two_contigs_of_the_same_name_do_not_cross() {
        // Keyed by name, one of them disappears and the bases are read out of the other.
        let (reference, genes) = toy();
        let half = reference.len() / 2;
        let contigs = vec![
            ("same".to_string(), reference[..half].to_vec()),
            ("same".to_string(), reference[half..].to_vec()),
        ];
        let got = verdicts(&reference, &genes, &contigs);
        assert!(!got[0].is_loss_of_function(), "got {:?}", got[0]);
        assert!(!got[1].is_loss_of_function(), "got {:?}", got[1]);
    }
}
