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

use clap::Parser;
use log::{debug, info, warn};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

use crate::classify::reverse_complement_sequence;
use crate::errors::{AppError, AppResult};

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
    #[arg(short = 'l', long = "input-list", required_unless_present_any = ["fasta_files"])]
    pub tsv_genomes: Option<String>,

    /// FASTA files to analyse.
    #[arg(long = "input-files", short = 'i', num_args = 1.., required_unless_present_any = ["tsv_genomes"])]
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
}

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
    /// All distinct anchor sequences; a slot is an index into this.
    sequences: Vec<Vec<u8>>,
    /// Inner anchors of each gene, in reference order.
    inner: Vec<Vec<Anchor>>,
    /// Flanking candidates of each gene, nearest usable first.
    flanks: Vec<[Vec<Flank>; 2]>,
}

/// Lays anchors along each gene and on both sides of it.
///
/// An anchor the reference carries more than once says nothing about which copy was read,
/// so only unique ones are kept, which is the rule `AnchorIndex` applies in `markers.rs`.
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

    let plain = |s: &[u8]| s.len() == k && s.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'));
    let at = |p: usize| -> &[u8] {
        // p is 1-based; returns the k bases starting there, or an empty slice
        if p == 0 || p + k - 1 > reference.len() {
            &[]
        } else {
            &reference[p - 1..p - 1 + k]
        }
    };

    // Candidate positions, before the uniqueness filter.
    let mut inner_pos: Vec<Vec<usize>> = Vec::with_capacity(genes.len());
    let mut flank_pos: Vec<[Vec<usize>; 2]> = Vec::with_capacity(genes.len());
    for g in genes {
        let mut ps: Vec<usize> = Vec::new();
        let last = g.end.saturating_sub(k) + 1;
        let mut p = g.start;
        while p <= last {
            ps.push(p);
            p += step;
        }
        if last > g.start && ps.last() != Some(&last) {
            ps.push(last);
        }
        inner_pos.push(ps.into_iter().filter(|&p| plain(at(p))).collect());

        let mut left: Vec<usize> = Vec::new();
        let mut right: Vec<usize> = Vec::new();
        for off in 0..flank_search {
            if g.start > k + off {
                let p = g.start - k - off;
                if plain(at(p)) {
                    left.push(p);
                }
            }
            let p = g.end + 1 + off;
            if p + k - 1 <= reference.len() && plain(at(p)) {
                right.push(p);
            }
        }
        flank_pos.push([left, right]);
    }

    // How often each candidate sequence occurs in the reference, either strand, and how
    // many candidates ask for it.
    let mut asked: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    let note = |s: &[u8], asked: &mut FxHashMap<Vec<u8>, usize>| {
        if !s.is_empty() {
            *asked.entry(s.to_vec()).or_insert(0) += 1;
        }
    };
    for (gi, g) in genes.iter().enumerate() {
        for &p in &inner_pos[gi] {
            note(at(p), &mut asked);
        }
        for side in &flank_pos[gi] {
            for &p in side {
                note(at(p), &mut asked);
            }
        }
        // The boundary anchors inside the gene are counted as one with the inner anchor
        // they coincide with: the k-mer starting at the gene's first base is both. Asking
        // for it twice would make the uniqueness filter drop it from both roles.
        let mut j = 3;
        while j < k {
            for p in [g.start + j, (g.end + 1).saturating_sub(k + j)] {
                if !inner_pos[gi].contains(&p) {
                    note(at(p), &mut asked);
                }
            }
            j += 3;
        }
        for p in [g.start, (g.end + 1).saturating_sub(k)] {
            if !inner_pos[gi].contains(&p) {
                note(at(p), &mut asked);
            }
        }
    }
    let keys: FxHashSet<Vec<u8>> = asked.keys().cloned().collect();
    let mut seen: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    let rc_of = |s: &[u8]| reverse_complement_sequence(&String::from_utf8_lossy(s)).into_bytes();
    let mut look: FxHashSet<Vec<u8>> = FxHashSet::default();
    for s in &keys {
        look.insert(s.clone());
        look.insert(rc_of(s));
    }
    if reference.len() >= k {
        for i in 0..=reference.len() - k {
            let w = &reference[i..i + k];
            if look.contains(w) {
                *seen.entry(w.to_vec()).or_insert(0) += 1;
            }
        }
    }
    let unique = |s: &[u8]| -> bool {
        if s.is_empty() {
            return false;
        }
        let direct = seen.get(s).copied().unwrap_or(0);
        let other = seen.get(&rc_of(s)).copied().unwrap_or(0);
        direct + other == 1 && asked.get(s).copied().unwrap_or(0) == 1
    };

    // Give every distinct sequence one slot: the boundary anchors are also inner anchors,
    // and two ids pointing at the same k-mer would mean only the last of them ever sees
    // its hits.
    let mut sequences: Vec<Vec<u8>> = Vec::new();
    let mut slot_of: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    let slot_for = |s: &[u8],
                    sequences: &mut Vec<Vec<u8>>,
                    slot_of: &mut FxHashMap<Vec<u8>, usize>|
     -> usize {
        if let Some(&i) = slot_of.get(s) {
            return i;
        }
        let i = sequences.len();
        sequences.push(s.to_vec());
        slot_of.insert(s.to_vec(), i);
        i
    };

    let mut inner: Vec<Vec<Anchor>> = Vec::with_capacity(genes.len());
    let mut flanks: Vec<[Vec<Flank>; 2]> = Vec::with_capacity(genes.len());
    for (gi, g) in genes.iter().enumerate() {
        let mut gene_inner: Vec<Anchor> = Vec::new();
        for &p in &inner_pos[gi] {
            if unique(at(p)) {
                let slot = slot_for(at(p), &mut sequences, &mut slot_of);
                gene_inner.push(Anchor { slot, pos: p });
            }
        }
        inner.push(gene_inner);

        let mut sides: [Vec<Flank>; 2] = [Vec::new(), Vec::new()];
        for (side, candidates) in flank_pos[gi].iter().enumerate() {
            let mut kept: Vec<Flank> = Vec::new();
            for &p in candidates {
                if kept.len() >= flank_keep {
                    break;
                }
                if !unique(at(p)) {
                    continue;
                }
                if let Some(last) = kept.last() {
                    if last.pos.abs_diff(p) < k {
                        continue; // must not overlap the one before it
                    }
                }
                let slot = slot_for(at(p), &mut sequences, &mut slot_of);
                kept.push(Flank { slot, pos: p });
            }
            sides[side] = kept;
        }
        // boundary anchors inside the gene, next in line on each side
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
                if unique(at(p)) {
                    let slot = slot_for(at(p), &mut sequences, &mut slot_of);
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
        sequences,
        inner,
        flanks,
    }
}

/// Where each anchor sequence sits in this genome.
fn scan_genome(contigs: &[(String, Vec<u8>)], anchors: &Anchors, k: usize) -> Vec<Vec<Hit>> {
    let mut index: FxHashMap<&[u8], (usize, bool)> = FxHashMap::default();
    let mut rcs: Vec<Vec<u8>> = Vec::with_capacity(anchors.sequences.len());
    for s in &anchors.sequences {
        rcs.push(reverse_complement_sequence(&String::from_utf8_lossy(s)).into_bytes());
    }
    for (i, s) in anchors.sequences.iter().enumerate() {
        index.insert(s.as_slice(), (i, true));
    }
    for (i, s) in rcs.iter().enumerate() {
        index.entry(s.as_slice()).or_insert((i, false));
    }
    let mut hits: Vec<Vec<Hit>> = vec![Vec::new(); anchors.sequences.len()];
    for (ci, (_, seq)) in contigs.iter().enumerate() {
        if seq.len() < k {
            continue;
        }
        for i in 0..=seq.len() - k {
            if let Some(&(slot, forward)) = index.get(&seq[i..i + k]) {
                hits[slot].push(Hit {
                    contig: ci,
                    pos: i + 1,
                    forward,
                });
            }
        }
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
    if seq.len() < 30.min(ref_len / 3) {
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
    let read_once = |slot: usize| -> Option<Hit> {
        match hits[slot].len() {
            1 => Some(hits[slot][0]),
            _ => None,
        }
    };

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
            notes.push(if !why.is_empty() {
                why.to_string()
            } else if tried == 0 {
                "no flank anchor pair read".to_string()
            } else {
                "flanks unusable".to_string()
            });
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
    for ext in [".gz", ".fasta", ".fa", ".fna", ".fas"] {
        if let Some(stripped) = name.strip_suffix(ext) {
            name = stripped;
        }
    }
    name.to_string()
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

pub fn run(args: Args) -> AppResult<()> {
    if args.kmer_size < 11 {
        return Err(AppError::Generic(format!(
            "--kmer-size {} is too short to be unique in a genome; use 11 or more.",
            args.kmer_size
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

    let genomes: Vec<(String, String)> = match (&args.tsv_genomes, &args.fasta_files) {
        (Some(list), _) => read_genome_list(list)?,
        (None, Some(files)) => files.iter().map(|p| (genome_name(p), p.clone())).collect(),
        (None, None) => return Err(AppError::Generic("no genomes given".into())),
    };

    let base = args
        .ofile
        .strip_suffix(".tsv")
        .unwrap_or(&args.ofile)
        .to_string();
    let rows_path = format!("{}_lof.tsv", base);
    let segs_path = format!("{}_lof_segments.tsv", base);
    info!("Writing {} and {}", rows_path, segs_path);
    let mut rows_out = BufWriter::new(File::create(&rows_path)?);
    let mut segs_out = BufWriter::new(File::create(&segs_path)?);
    writeln!(
        rows_out,
        "genome\tgene\tdrug\tgrade\tanchors_read\tanchors_total\tnet_change\t\
         distance_says\tprotein_says\tverdict\tresistant_by_rule\tnotes"
    )?;
    writeln!(segs_out, "genome\tgene\tfrom\tto\tdelta")?;

    let mut called = 0usize;
    for (name, path) in &genomes {
        debug!("Reading {}", path);
        let contigs = read_contigs(path)?;
        let (rows, segments) = analyse_genome(
            name,
            &contigs,
            &reference,
            &genes,
            &anchors,
            &ref_cds,
            k,
            args.min_read,
        );
        for r in &rows {
            let lof = r.verdict.is_loss_of_function() && (r.grade == 1 || r.grade == 2);
            if lof {
                called += 1;
            }
            writeln!(
                rows_out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
        let mut fwd = gene_of(60);
        seq.append(&mut fwd);
        let fwd_end = seq.len();
        seq.extend((0..400).map(|_| base()));
        let rev_start = seq.len() + 1;
        let rev = gene_of(60);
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
        let (reference, genes) = toy();
        let cut = (genes[0].start + genes[0].end) / 2;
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
