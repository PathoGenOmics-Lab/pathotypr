//! Evidence that a sample holds more than one lineage.
//!
//! A clonal sample carries every marker of its own lineage path and none of
//! any other. Two strains in one tube break that in ways a single lineage call
//! cannot show, so the panel itself is read a second time here, asking not
//! which lineage won but whether one lineage can account for what was seen.
//!
//! Four things give a mixture away, and all of them need absence to be told
//! apart from silence. A marker that could be read neither way is no evidence,
//! which is why [`LabelEvidence`] keeps `undetermined` out of every share it
//! computes (see the `_undetermined` outputs).
//!
//! 1. Markers of two lineages that cannot both be true, each with its whole
//!    set of markers behind it. Both strains are above the calling threshold,
//!    so each lineage looks complete on its own.
//! 2. A few markers of some other lineage, with the rest of that lineage's
//!    markers read as reference. A strain of that lineage would carry them
//!    all, so partial support points either at a second strain whose remaining
//!    markers fell under the threshold, or at a lineage that is not really
//!    there. Both are worth a warning rather than a silent call.
//! 3. Reads carrying a marker's variant at a share too low to call it present.
//!    One marker's share is noise at two or three reads, so what counts is the
//!    share of the reads at **every** locus of that lineage: a strain carries
//!    its variants at all of them and an error carries one. That share
//!    estimates how much of the sample the population is, and grades the
//!    verdict, since a lineage at one or two percent is as often DNA from a
//!    neighbouring sample as a second strain. Only reads can show this.
//! 4. Both alleles of a marker, where nothing can say which copy of the locus
//!    was read. For one position that is a duplicated region or a k-mer from
//!    elsewhere, which is why the scan reports such markers as unread rather
//!    than present; for the whole marker set of one lineage it is two strains
//!    in one assembly, which is the only reading an assembly gives of them.
//!
//! The thresholds live in [`Thresholds`] rather than on the command line: they
//! are part of the criterion, not of a run.

use std::collections::HashMap;
use std::fmt;

/// Reads carrying a variant below this many are treated as noise, never as a
/// population of its own.
pub const MIN_SUBTHRESHOLD_READS: u32 = 2;

/// And so is a variant under this share of the reads at its locus, however many
/// reads carry it. Deep enough, a persistent error passes
/// `MIN_SUBTHRESHOLD_READS` on its own.
///
/// This is the floor for one marker, and it is low because one marker is not
/// what the criterion judges: what rules a lineage in or out is
/// [`MIN_LABEL_ALLELE_PERCENT`], the share of the reads at **all** of that
/// lineage's loci. A floor of five percent per marker was keeping a second
/// strain under five percent of the sample out of the warning altogether, and
/// a strain at three percent carries all of its lineage's markers at three
/// percent, which no error does.
pub const MIN_SUBTHRESHOLD_PERCENT: f32 = 1.0;

/// What a lineage's share of the reads has to reach before the sample is
/// called mixed rather than warned about.
///
/// Measured on two real samples of one sequencing project. ERR221623 holds two
/// strains of L1 at 23% and 70%: that is a mixture. ERR221646 is a clonal L4.9
/// that carries the whole path of L2.2.1, the lineage of the three samples
/// sequenced alongside it, at 1.5%: that is their DNA in its lane, not a
/// second strain in the patient. Both are worth reporting and only the first
/// is worth asserting, so the share grades the verdict and the column says
/// what it was.
pub const MIXTURE_ALLELE_PERCENT: f32 = 5.0;

/// What the reads at a lineage's loci, all of them, have to carry before the
/// lineage counts as a population of its own.
///
/// Measured on a real sample, ERR221623, which holds two strains of L1 at 28%
/// and 70%: the labels that no strain of the sample belongs to still collected
/// stray reads, one to four markers each, but summed over every marker the
/// panel defines for them those came to 0.01% to 0.05%, and 0.61% in the worst
/// case, a single marker with four reads on a label of six. Summing over the
/// whole label is what tells the two apart, because an error is one locus and
/// a strain is every locus of its lineage.
pub const MIN_LABEL_ALLELE_PERCENT: f32 = 1.0;

/// How one lineage label of the panel was read in one sample.
///
/// The counts are per exact lineage path, never rolled up into the parent, so
/// `present` can be compared against the number of markers the panel defines
/// for that path.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LabelEvidence {
    /// Markers of this label whose variant was called present.
    pub present: usize,
    /// Markers of this label read as carrying the reference allele.
    pub absent: usize,
    /// Markers that could be read neither way. No evidence either way.
    pub undetermined: usize,
    /// Markers whose variant is in the reads but under the share needed to
    /// call it present, counted neither as present nor as absent. Always zero
    /// for an assembly, which has no depth to read a second population from.
    pub subthreshold: usize,
    /// The share of reads carrying the variant at each of those markers, where
    /// reads were counted. Empty for an assembly, which has no depth.
    pub subthreshold_percent: Vec<f32>,
    /// Reads carrying the variant at every locus of this label the sample read
    /// and did not call present, and how deeply those loci were read. Their
    /// ratio is what [`MIN_LABEL_ALLELE_PERCENT`] is tested against: one
    /// marker's share is noisy at two or three reads, and summing the lineage
    /// is what separates a small population from a stray error. Zero for an
    /// assembly, which counts no reads.
    pub alt_reads: u32,
    pub locus_depth: u32,
    /// Markers of this label where the sample showed **both** alleles and
    /// nothing could say which copy of the locus it read. A duplicated region
    /// does that to the markers at one position; two strains do it to the
    /// markers of a whole lineage, which is the only reading an assembly can
    /// give of a sample that holds two of them.
    pub both_alleles: usize,
}

impl LabelEvidence {
    /// Every marker the panel defines for this label, however it was read.
    pub fn panel_total(&self) -> usize {
        self.readable() + self.undetermined
    }

    /// Markers of this label the sample could answer for, either way.
    ///
    /// Undetermined markers are left out: counting them as absent would turn
    /// a hard-to-read genome into a mixture.
    pub fn readable(&self) -> usize {
        self.present + self.absent + self.subthreshold
    }

    /// Markers of this label the sample came down on one side of: present, or
    /// read as carrying the reference allele.
    ///
    /// A marker whose variant sits under the calling threshold is not one of
    /// them. It is evidence the lineage is there, not evidence against it, so
    /// counting it with the markers read as reference would make a second
    /// strain look less complete the more of it the reads show.
    pub fn decided(&self) -> usize {
        self.present + self.absent
    }

    /// The share of decided markers found present, or `None` when the label
    /// was decided neither way.
    pub fn support(&self) -> Option<f32> {
        match self.decided() {
            0 => None,
            decided => Some(self.present as f32 / decided as f32),
        }
    }

    /// The share of the reads at this label's loci that carry its variants,
    /// over every locus the sample read and did not call present.
    ///
    /// This is the estimate of how much of the sample that population is, and
    /// the figure the criterion decides on. `None` where no reads were
    /// counted, which is every assembly.
    pub fn allele_share(&self) -> Option<f32> {
        match self.locus_depth {
            0 => None,
            depth => Some(self.alt_reads as f32 / depth as f32 * 100.0),
        }
    }

    /// The share reported next to a subthreshold signal: the one the verdict
    /// was decided on where reads were counted, and the middle of the markers'
    /// own shares otherwise.
    pub fn reported_share(&self) -> Option<f32> {
        self.allele_share().or_else(|| self.median_subthreshold_percent())
    }

    /// The middle of the shares below the threshold, which estimates how much
    /// of the sample that population is.
    ///
    /// Only the markers that passed `MIN_SUBTHRESHOLD_PERCENT` are in it, so
    /// close to that floor the estimate reads high: the markers of the same
    /// lineage that fell under it are the low ones, and leaving them out pulls
    /// the middle up. Read it as the order of magnitude of the share, not as a
    /// measurement of it.
    pub fn median_subthreshold_percent(&self) -> Option<f32> {
        if self.subthreshold_percent.is_empty() {
            return None;
        }
        let mut sorted = self.subthreshold_percent.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mid = sorted.len() / 2;
        Some(if sorted.len().is_multiple_of(2) {
            (sorted[mid - 1] + sorted[mid]) / 2.0
        } else {
            sorted[mid]
        })
    }
}

/// What the criterion needs to call something a mixture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thresholds {
    /// Markers of one lineage needed before it counts as evidence. A single
    /// marker is homoplasy, a sequencing error or a gap in the panel far more
    /// often than it is a second strain.
    pub min_markers: usize,
    /// The share of a label's readable markers that has to be present before
    /// the label is taken as a whole lineage rather than a piece of one.
    pub complete_support: f32,
    /// And the share of the label's markers the sample has to have read at
    /// all. A contig or a badly covered genome leaves most of a lineage's
    /// markers unreadable, and two of the few that could be read are not a
    /// whole lineage, however cleanly they agree. Without this floor the same
    /// assembly reads as a mixture contig by contig and as a partial lineage
    /// whole, because `classify` takes every sequence of a FASTA as a genome
    /// of its own.
    pub min_read_share: f32,
}

impl Default for Thresholds {
    fn default() -> Self {
        Self { min_markers: 2, complete_support: 0.9, min_read_share: 0.5 }
    }
}

/// What the panel says about the sample holding one lineage or several.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum Verdict {
    /// One lineage accounts for every marker that was read.
    Clonal,
    /// Markers no single lineage accounts for, but not enough of them, or not
    /// consistent enough, to call the sample mixed.
    Possible,
    /// Two lineages, each with its own markers behind it.
    Mixed,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            // Not "clonal": what was tested is that one lineage accounts for
            // every marker the sample could read, which is a weaker statement
            // than one strain. Two strains of a lineage the panel does not
            // divide any further read exactly like one, and the word has to
            // leave room for that. How far the panel could look is reported
            // alongside, as [`Reach`].
            Verdict::Clonal => "single_lineage",
            Verdict::Possible => "possible_mixture",
            Verdict::Mixed => "mixture",
        }
    }
}

impl fmt::Display for Verdict {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// One reason the sample does not read as clonal.
///
/// The ratio each signal carries is the one its verdict was decided on, so
/// that the reasons can be checked against the thresholds. For the two
/// signals counting markers found present that is `present` out of the
/// markers the sample came down on one side of ([`LabelEvidence::decided`]),
/// never out of every marker it could read: a marker whose variant sits under
/// the calling threshold is evidence the lineage is there, and printing it in
/// the denominator would show a lineage called whole on eight markers out of
/// eight as eight out of nine, under a threshold it had passed.
#[derive(Clone, Debug, PartialEq)]
pub enum Signal {
    /// A lineage off the called branch with its whole marker set present.
    ConflictingLineage { label: String, present: usize, decided: usize, unread: usize },
    /// A lineage off the called branch, or a sublineage of it, with a few of
    /// its markers present and the rest read as reference, or too few of them
    /// read to say more.
    PartialLineage { label: String, present: usize, decided: usize, unread: usize },
    /// A lineage whose markers carry the variant in the reads at a share under
    /// the one needed to call it present. Both strains of a mixture show this
    /// when neither reaches the threshold: the shares then say how the sample
    /// divides between them.
    ///
    /// `whole` says whether enough of the label's markers were read at all to
    /// take those shares for a lineage of its own, by the same floor the
    /// markers found present answer to.
    SubThresholdAllele {
        label: String,
        markers: usize,
        readable: usize,
        unread: usize,
        percent: Option<f32>,
        whole: bool,
    },
    /// A lineage whose markers the sample carries **both** alleles of, where
    /// nothing could say which copy of the locus was read. Two strains in one
    /// assembly leave exactly this, since the scan reports those markers as
    /// unread rather than present.
    ///
    /// `whole` says whether that is most of the lineage's panel, which a
    /// duplicated region never is: it covers the markers at one position.
    BothAlleles { label: String, markers: usize, panel: usize, whole: bool },
    /// The called lineage's own markers disagree: some present, some read as
    /// reference, so part of the sample does not belong to the call.
    IncompleteCall { label: String, present: usize, absent: usize },
}

impl Signal {
    /// The lineage this signal is about.
    pub fn label(&self) -> &str {
        match self {
            Signal::ConflictingLineage { label, .. }
            | Signal::PartialLineage { label, .. }
            | Signal::SubThresholdAllele { label, .. }
            | Signal::BothAlleles { label, .. }
            | Signal::IncompleteCall { label, .. } => label,
        }
    }

    fn kind(&self) -> u8 {
        match self {
            Signal::ConflictingLineage { .. } => 0,
            Signal::PartialLineage { .. } => 1,
            Signal::SubThresholdAllele { .. } => 2,
            Signal::BothAlleles { .. } => 3,
            Signal::IncompleteCall { .. } => 4,
        }
    }

    fn verdict(&self) -> Verdict {
        match self {
            Signal::ConflictingLineage { .. } => Verdict::Mixed,
            // Two markers of forty read, both carrying the variant weakly, are
            // not a second population: that is the same floor the markers
            // found present answer to, and without it the strongest verdict
            // was the one with no floor at all.
            Signal::SubThresholdAllele { whole: true, percent, .. } => {
                // A lineage read at a share two strains in one sample reach,
                // rather than the one DNA from a neighbouring sample does.
                match percent {
                    Some(share) if *share < MIXTURE_ALLELE_PERCENT => Verdict::Possible,
                    _ => Verdict::Mixed,
                }
            }
            // Both alleles of most of a lineage's markers is two genomes in
            // one file; a handful of them is a repeat the anchors could not
            // tell apart, which is worth a warning and no more.
            Signal::BothAlleles { whole: true, .. } => Verdict::Mixed,
            Signal::SubThresholdAllele { whole: false, .. }
            | Signal::BothAlleles { whole: false, .. }
            | Signal::PartialLineage { .. }
            | Signal::IncompleteCall { .. } => Verdict::Possible,
        }
    }
}

impl fmt::Display for Signal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Signal::ConflictingLineage { label, present, decided, unread } => {
                write!(f, "conflicting_lineage={}({}/{}", label, present, decided)?;
                write_unread(f, *unread)
            }
            Signal::PartialLineage { label, present, decided, unread } => {
                write!(f, "partial_lineage={}({}/{}", label, present, decided)?;
                write_unread(f, *unread)
            }
            Signal::SubThresholdAllele { label, markers, readable, unread, percent, .. } => {
                write!(f, "subthreshold_allele={}({}/{}", label, markers, readable)?;
                if let Some(percent) = percent {
                    write!(f, ",{:.1}%", percent)?;
                }
                write_unread(f, *unread)
            }
            Signal::BothAlleles { label, markers, panel, .. } => {
                write!(f, "both_alleles={}({}/{})", label, markers, panel)
            }
            Signal::IncompleteCall { label, present, absent } => {
                write!(f, "incomplete_call={}({} present,{} absent)", label, present, absent)
            }
        }
    }
}

/// How far down the panel could still have told two strains apart.
///
/// A panel of lineage markers sees a mixture only where the two strains carry
/// different alleles at one of its markers, which means belonging to different
/// groups of the panel. Below the lineage a sample resolves to, the markers
/// the panel defines are the only chance it had of splitting that lineage, so
/// their number is the reach of the answer: `below: 0` says that two strains
/// of this lineage could not have been seen at all, and no verdict of
/// [`Verdict::Clonal`] on this sample means more than "one lineage".
///
/// Measured on two strains of the same sublineage mixed 70/30 in vitro
/// (ERR221628): both carry the same 55 markers as either strain alone, and the
/// panel defines 8 markers below the lineage they share, all read as
/// reference, so neither strain is in either subgroup and nothing could have
/// separated them.
#[derive(Clone, Debug, PartialEq)]
pub struct Reach {
    /// The lineage the sample resolved to.
    pub label: String,
    /// Markers the panel defines below it, over every sublineage of it.
    pub below: usize,
    /// How many of those the sample could read either way. Markers it could
    /// not read are no chance at all.
    pub read: usize,
}

impl fmt::Display for Reach {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "panel_reach={}(below={}", self.label, self.below)?;
        if self.below > 0 {
            write!(f, ",read={}", self.read)?;
        }
        f.write_str(")")
    }
}

/// The verdict for one sample and the reasons behind it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MixtureReport {
    pub signals: Vec<Signal>,
    /// How far the panel could look below the lineage the sample resolved to.
    /// Reported when nothing else is, since a verdict of one lineage is only
    /// worth as much as the chance the panel had of finding a second.
    pub reach: Option<Reach>,
    /// What the whole genome said, for the samples where it was asked: the
    /// loci read with two alleles, panel or no panel. This is the only thing
    /// that sees two strains of a lineage the panel does not divide, which is
    /// what [`Reach`] with `below: 0` warns about.
    pub whole_genome: Option<crate::heterozygosity::Heterozygosity>,
}

impl MixtureReport {
    /// The strongest verdict the evidence supports, from the panel or from
    /// the genome as a whole.
    pub fn verdict(&self) -> Verdict {
        let from_panel = self.signals.iter().map(Signal::verdict).max();
        let from_genome = self
            .whole_genome
            .as_ref()
            .filter(|found| found.is_mixed())
            .map(|_| Verdict::Mixed);
        from_panel.into_iter().chain(from_genome).max().unwrap_or(Verdict::Clonal)
    }

    /// The reasons as one column: the panel's signals, or how far the panel
    /// could look when it has none, and then what the whole genome said where
    /// it was asked.
    pub fn evidence(&self) -> String {
        let mut parts: Vec<String> = if self.signals.is_empty() {
            self.reach.iter().map(Reach::to_string).collect()
        } else {
            self.signals.iter().map(Signal::to_string).collect()
        };
        parts.extend(self.whole_genome.iter().map(|found| found.to_string()));
        parts.join(" ")
    }
}

/// What the panel still had below `branch`: the markers of every sublineage of
/// it, and how many of them the sample read either way.
fn reach_below(
    evidence: &HashMap<String, LabelEvidence>,
    branch: &str,
) -> Reach {
    let prefix = format!("{};", branch);
    let (below, read) = evidence
        .iter()
        .filter(|(label, _)| label.starts_with(&prefix))
        .fold((0, 0), |(below, read), (_, counts)| {
            (below + counts.panel_total(), read + counts.readable())
        });
    Reach { label: branch.to_string(), below, read }
}

/// Closes a signal's bracket, naming the markers of that label the sample
/// could not read. They are no evidence either way, and leaving them silent
/// would make a lineage read from two markers look like one read from forty.
///
/// `unread=38` rather than `38 unread`, because the signals of one sample are
/// joined with a space: a space inside a signal would leave the column with no
/// separator that tells one signal from the next.
fn write_unread(f: &mut fmt::Formatter<'_>, unread: usize) -> fmt::Result {
    if unread > 0 {
        write!(f, ",unread={}", unread)?;
    }
    f.write_str(")")
}

/// Whether two lineage paths can both be true of one strain, which is to say
/// one is the other or an ancestor of it.
///
/// The `;` matters: `L1` is not an ancestor of `L12`.
fn shares_branch(a: &str, b: &str) -> bool {
    a == b || a.starts_with(&format!("{};", b)) || b.starts_with(&format!("{};", a))
}

/// Whether `label` is on the path the called strain itself has to carry: the
/// branch or one of its ancestors.
///
/// A label *below* the branch is not. A sublineage of the call with some of
/// its markers present and the rest read as reference says nothing about the
/// call being incomplete: it is a lineage that is either not there at all or
/// belongs to a second strain, which is what [`Signal::PartialLineage`] says.
fn is_on_path(label: &str, branch: &str) -> bool {
    label == branch || branch.starts_with(&format!("{};", label))
}

/// Whether a label's own markers make a whole lineage rather than a handful of
/// one: enough of them present, enough of them read at all, and the ones the
/// sample decided almost all present.
fn is_whole_lineage(counts: &LabelEvidence, thresholds: &Thresholds) -> bool {
    counts.present >= thresholds.min_markers
        && read_enough(counts, thresholds)
        && counts.support().is_some_and(|share| share >= thresholds.complete_support)
}

/// Whether enough of a label's markers were read at all to say anything about
/// the lineage as a whole. Two markers out of two read, with the other
/// thirty-eight unreadable, say nothing about a whole lineage.
fn read_enough(counts: &LabelEvidence, thresholds: &Thresholds) -> bool {
    counts.readable() as f32 >= thresholds.min_read_share * counts.panel_total() as f32
}

/// Reads the panel a second time, asking whether `call` accounts for what was
/// seen, and reports every way in which it does not.
///
/// `evidence` is per exact lineage path. `call` is the lineage the sample was
/// called as; the branch the other labels are judged against is resolved from
/// it by [`resolve_branch`], which walks down to the deepest lineage the
/// markers support, since the call itself need not name it. When nothing was
/// called, the best supported label stands in for it, so that an unclassified
/// sample still gets its markers compared with each other.
///
/// A mixture where neither strain reaches the calling threshold leaves no
/// label present at all, and so no branch to judge the others against. That is
/// the case the lineage call itself cannot report, since it comes out
/// unclassified with nothing to say why, so every lineage whose markers carry
/// the variant below the threshold is reported, each with the share it sits
/// at. Two lineages at complementary shares are the two strains.
pub fn assess(
    evidence: &HashMap<String, LabelEvidence>,
    call: &str,
    thresholds: &Thresholds,
) -> MixtureReport {
    let branch = resolve_branch(evidence, call, thresholds);

    let mut labels: Vec<&String> = evidence.keys().collect();
    labels.sort();

    // Labels of the called branch whose markers carry the variant under the
    // threshold. On that branch the share alone cannot tell a second strain
    // from noise: a marker read 15 times out of 16 sits just under a 95%
    // threshold, and so does the major strain of a 94/6 mixture. What cannot
    // come from noise is two of these labels contradicting each other, since
    // the called lineage's own markers all lie on one path. Two sublineages
    // of it, each at its own share, are two strains, and a minor strain of
    // another lineage is caught on its own markers anyway, off the branch.
    let contested: Vec<&String> = labels
        .iter()
        .copied()
        .filter(|label| evidence[*label].subthreshold >= thresholds.min_markers)
        .filter(|label| branch.as_deref().is_some_and(|branch| shares_branch(label, branch)))
        .collect();

    let mut signals: Vec<Signal> = Vec::new();

    for label in labels {
        let counts = &evidence[label];
        let readable = counts.readable();
        if readable == 0 && counts.both_alleles == 0 {
            continue;
        }
        if branch.as_deref().is_some_and(|branch| is_on_path(label, branch)) {
            // The called strain's own path. Markers of it that the sample
            // reads as reference mean part of what is in the tube is not of
            // that lineage, however the call came out.
            let incomplete = counts.present >= 1
                && counts.absent >= thresholds.min_markers
                && counts.support().is_some_and(|share| share < thresholds.complete_support);
            if incomplete {
                signals.push(Signal::IncompleteCall {
                    label: label.clone(),
                    present: counts.present,
                    absent: counts.absent,
                });
            }
        } else if counts.present >= thresholds.min_markers {
            signals.push(if is_whole_lineage(counts, thresholds) {
                Signal::ConflictingLineage {
                    label: label.clone(),
                    present: counts.present,
                    decided: counts.decided(),
                    unread: counts.undetermined,
                }
            } else {
                Signal::PartialLineage {
                    label: label.clone(),
                    present: counts.present,
                    decided: counts.decided(),
                    unread: counts.undetermined,
                }
            });
        }
        // Reads carrying the variant under the calling threshold. Off the
        // called branch they are a lineage that should not be there at all.
        // On it, only a label another one contradicts counts: that is two
        // strains of the same lineage, where every marker they share is
        // called, the call stops at the lineage they have in common, and
        // nothing else says why.
        let on_branch = branch.as_deref().is_some_and(|branch| shares_branch(label, branch));
        let worth_reporting = !on_branch
            || contested.iter().any(|other| !shares_branch(label, other));
        // One marker's share is noisy at two or three reads, so what decides
        // this is the share of the reads at every locus of the lineage, which
        // an error cannot reach: summed that way, the stray reads of a label
        // no strain of the sample belongs to come to a fraction of a percent.
        let carries_allele = counts
            .allele_share()
            .map(|share| share >= MIN_LABEL_ALLELE_PERCENT)
            .unwrap_or(true);
        if counts.subthreshold >= thresholds.min_markers && worth_reporting && carries_allele {
            signals.push(Signal::SubThresholdAllele {
                label: label.clone(),
                markers: counts.subthreshold,
                readable,
                unread: counts.undetermined,
                percent: counts.reported_share(),
                whole: read_enough(counts, thresholds),
            });
        }
        // Both alleles of several of a lineage's markers, which is what two
        // strains leave in one assembly. Off the called branch only: on it,
        // the called lineage's own markers reading both ways is what
        // `IncompleteCall` already says.
        if !on_branch && counts.both_alleles >= thresholds.min_markers {
            let panel = counts.panel_total();
            signals.push(Signal::BothAlleles {
                label: label.clone(),
                markers: counts.both_alleles,
                panel,
                whole: counts.both_alleles as f32 >= thresholds.min_read_share * panel as f32,
            });
        }
    }

    collapse_ancestors(&mut signals);
    signals.sort_by(|a, b| a.kind().cmp(&b.kind()).then_with(|| a.label().cmp(b.label())));
    let reach = branch.as_deref().map(|branch| reach_below(evidence, branch));
    MixtureReport { signals, reach, whole_genome: None }
}

/// The branch every other label is judged against: the deepest lineage the
/// markers support below the call, or below the best supported label when
/// there is no call to go on.
///
/// The call the summary reports is not always that path. Without
/// `--nested-classification`, which is off by default, the call is the most
/// abundant label, and that is always the shallowest one: every marker found
/// is credited to its ancestors as well, so `L4` outnumbers each of its
/// sublineages by construction. Judged against `L4`, every sublineage of it
/// counts as the same branch, and two strains of two sublineages, each with
/// its whole marker set present, then contradict nothing and the sample reads
/// as clonal. Measured on a real H37Rv (`L4;L4.9`) carrying the eight markers
/// of `L4;L4.3` as well: `clonal` with the flag off, `mixture` with it on.
///
/// What the criterion asks is whether one strain can account for the markers,
/// and that is a question about the deepest path they support, not about how
/// the call is written. So the branch is resolved here, from the evidence.
fn resolve_branch(
    evidence: &HashMap<String, LabelEvidence>,
    call: &str,
    thresholds: &Thresholds,
) -> Option<String> {
    let base = base_branch(evidence, call)?;
    Some(deepest_whole_sublineage(evidence, &base, thresholds).unwrap_or(base))
}

/// The deepest sublineage of `branch` whose own markers make a whole lineage.
///
/// Only a whole one takes the branch down with it: a sublineage read from two
/// of its forty markers, or with its markers split between present and
/// reference, is what a second strain or a stray marker looks like, and
/// walking into it would report the strain that is really there as the
/// intruder. Ties go to the one with most markers present, then to the first
/// by name, so the branch does not depend on the order of a hash map.
fn deepest_whole_sublineage(
    evidence: &HashMap<String, LabelEvidence>,
    branch: &str,
    thresholds: &Thresholds,
) -> Option<String> {
    let prefix = format!("{};", branch);
    let mut best: Option<(usize, usize, &String)> = None;
    for (label, counts) in evidence {
        if !label.starts_with(&prefix) || !is_whole_lineage(counts, thresholds) {
            continue;
        }
        let rank = (label.split(';').count(), counts.present);
        let better = match best {
            None => true,
            Some((depth, present, best_label)) => {
                rank > (depth, present) || (rank == (depth, present) && label < best_label)
            }
        };
        if better {
            best = Some((rank.0, rank.1, label));
        }
    }
    best.map(|(_, _, label)| label.clone())
}

/// The label the call names, or the best supported one when it names none.
fn base_branch(evidence: &HashMap<String, LabelEvidence>, call: &str) -> Option<String> {
    if !call.is_empty() && evidence.contains_key(call) {
        return Some(call.to_string());
    }
    if !call.is_empty() && call != "Unclassified" {
        // A call the panel does not list as a label of its own, such as a
        // deeper path the caller composed. Its own branch still applies.
        return Some(call.to_string());
    }
    let mut best: Option<(&String, usize)> = None;
    for (label, counts) in evidence {
        if counts.present == 0 {
            continue;
        }
        let better = match best {
            None => true,
            Some((best_label, best_present)) => {
                counts.present > best_present
                    || (counts.present == best_present && label < best_label)
            }
        };
        if better {
            best = Some((label, counts.present));
        }
    }
    best.map(|(label, _)| label.clone())
}

/// Drops a signal whose lineage is an ancestor of another signal of the same
/// kind. A whole second lineage lights up every label of its path, and naming
/// the deepest one says it better than naming all of them.
///
/// Only when the deeper one says at least as much: one kind of signal can
/// carry either verdict, so dropping the ancestor could otherwise leave the
/// sample reported as less than its own evidence supports.
fn collapse_ancestors(signals: &mut Vec<Signal>) {
    let kept: Vec<Signal> = signals
        .iter()
        .filter(|signal| {
            !signals.iter().any(|other| {
                other.kind() == signal.kind()
                    && other.label() != signal.label()
                    && other.label().starts_with(&format!("{};", signal.label()))
                    && other.verdict() >= signal.verdict()
            })
        })
        .cloned()
        .collect();
    *signals = kept;
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn evidence(entries: &[(&str, LabelEvidence)]) -> HashMap<String, LabelEvidence> {
        entries.iter().map(|(label, counts)| ((*label).to_string(), counts.clone())).collect()
    }

    fn present(present: usize, absent: usize) -> LabelEvidence {
        LabelEvidence { present, absent, ..Default::default() }
    }

    #[test]
    fn a_clonal_sample_raises_nothing() {
        let counts = evidence(&[
            ("L4", present(12, 0)),
            ("L4;L4.3", present(8, 0)),
            ("L2;L2.2", present(0, 20)),
        ]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
        // Nothing contradicts the call, and the panel has nothing below the
        // lineage it resolved to: two strains of it would read the same way.
        assert_eq!(report.evidence(), "panel_reach=L4;L4.3(below=0)");
    }

    #[test]
    fn the_reach_counts_the_markers_the_panel_still_had_below_the_call() {
        // The same clonal sample, with a subgroup of the called lineage in the
        // panel: ten markers, all read, none present. A second strain of that
        // subgroup would have shown, so the answer reaches further down than
        // it does when the panel bottoms out.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            ("L4;L4.3", present(8, 0)),
            ("L4;L4.3;L4.3.4", present(0, 10)),
        ]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
        assert_eq!(report.evidence(), "panel_reach=L4;L4.3(below=10,read=10)");
    }

    #[test]
    fn markers_below_the_call_that_went_unread_were_no_chance_at_all() {
        // Ten markers below the call, none of them readable: the panel had
        // them, this sample did not, and the reach says so.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            ("L4;L4.3", present(8, 0)),
            (
                "L4;L4.3;L4.3.4",
                LabelEvidence { undetermined: 10, ..Default::default() },
            ),
        ]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.evidence(), "panel_reach=L4;L4.3(below=10,read=0)");
    }

    #[test]
    fn two_whole_lineages_are_a_mixture() {
        let counts = evidence(&[
            ("L4", present(12, 0)),
            ("L4;L4.3", present(8, 0)),
            ("L2", present(15, 0)),
            ("L2;L2.2", present(9, 1)),
        ]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        // Only the deepest label of the second lineage is named.
        assert_eq!(report.evidence(), "conflicting_lineage=L2;L2.2(9/10)");
    }

    #[test]
    fn a_few_markers_of_another_lineage_with_the_rest_absent_warn() {
        let counts = evidence(&[
            ("L4", present(12, 0)),
            // Three of twenty, so the other seventeen were read as reference.
            ("L1;L1.1", present(3, 17)),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "partial_lineage=L1;L1.1(3/20)");
    }

    #[test]
    fn one_stray_marker_is_not_evidence() {
        let counts = evidence(&[("L4", present(12, 0)), ("L1;L1.1", present(1, 19))]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
    }

    #[test]
    fn unreadable_markers_are_neither_absence_nor_a_whole_lineage() {
        // Three present and the rest unreadable is a badly covered genome, not
        // a lineage with its markers missing, so the three are not called
        // absent. Nor are they a whole second lineage: too little of it was
        // read to say that, and the column says how much went unread.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            (
                "L1;L1.1",
                LabelEvidence { present: 3, absent: 0, undetermined: 17, ..Default::default() },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "partial_lineage=L1;L1.1(3/3,unread=17)");
    }

    #[test]
    fn two_strains_of_one_lineage_are_not_clonal() {
        // Both strains are L4, so every marker they share is called and the
        // lineage call stops at L4. What tells them apart are the markers of
        // each sublineage, each at its own share of the reads, under the
        // threshold. Reported against the called branch, this is the mixture
        // the call itself can never show.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            (
                "L4;L4.3",
                LabelEvidence {
                    subthreshold: 8,
                    subthreshold_percent: vec![52.0; 8],
                    ..Default::default()
                },
            ),
            (
                "L4;L4.1",
                LabelEvidence {
                    subthreshold: 7,
                    subthreshold_percent: vec![48.0; 7],
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(
            report.evidence(),
            "subthreshold_allele=L4;L4.1(7/7,48.0%) subthreshold_allele=L4;L4.3(8/8,52.0%)"
        );
    }

    #[test]
    fn the_called_lineage_a_little_under_the_threshold_is_not_a_mixture() {
        // Measured on reads with a 1% error rate: twelve of a lineage's own
        // markers sat around 94% of the reads, under a 95% threshold, because
        // at that depth a marker read 15 times out of 16 is just noise. These
        // markers all lie on one path and contradict nothing, so they are no
        // mixture by themselves.
        let counts = evidence(&[(
            "L7",
            LabelEvidence {
                present: 281,
                subthreshold: 12,
                subthreshold_percent: vec![93.8; 12],
                ..Default::default()
            },
        )]);
        let report = assess(&counts, "L7", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
        assert_eq!(report.evidence(), "panel_reach=L7(below=0)");
    }

    #[test]
    fn a_clonal_genome_read_in_pieces_is_not_a_mixture() {
        // One contig of a draft assembly, where the markers of every other
        // contig are unreadable. `classify` takes each sequence of a FASTA as
        // a genome, so without the floor on how much was read this is where
        // the warning would fire on every assembly.
        let counts = evidence(&[
            ("L4", LabelEvidence { present: 2, undetermined: 10, ..Default::default() }),
            (
                "L2;L2.2",
                LabelEvidence { present: 2, undetermined: 38, ..Default::default() },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "partial_lineage=L2;L2.2(2/2,unread=38)");
    }

    #[test]
    fn sub_threshold_reads_on_another_lineage_are_a_mixture() {
        let counts = evidence(&[
            ("L4", present(12, 0)),
            (
                "L2;L2.2",
                LabelEvidence {
                    absent: 6,
                    subthreshold: 4,
                    subthreshold_percent: vec![18.0, 22.0, 19.5, 21.0],
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "subthreshold_allele=L2;L2.2(4/10,20.2%)");
    }

    #[test]
    fn the_called_lineage_missing_its_own_markers_warns() {
        let counts = evidence(&[("L4", present(12, 0)), ("L4;L4.3", present(4, 6))]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "incomplete_call=L4;L4.3(4 present,6 absent)");
    }

    #[test]
    fn a_sibling_sublineage_is_off_the_called_branch() {
        // L4.3 called, L4.1 markers present as well: one strain cannot be both.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            ("L4;L4.3", present(8, 0)),
            ("L4;L4.1", present(6, 0)),
        ]);
        let report = assess(&counts, "L4;L4.3", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "conflicting_lineage=L4;L4.1(6/6)");
    }

    #[test]
    fn a_name_that_merely_starts_the_same_is_another_branch() {
        let counts = evidence(&[("L1", present(10, 0)), ("L12", present(9, 0))]);
        let report = assess(&counts, "L1", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "conflicting_lineage=L12(9/9)");
    }

    #[test]
    fn no_markers_at_all_reports_nothing() {
        let counts = evidence(&[("L4", present(0, 0))]);
        let report = assess(&counts, "Unclassified", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
        assert!(report.signals.is_empty());
    }

    #[test]
    fn an_unclassified_sample_is_judged_against_its_best_supported_label() {
        let counts = evidence(&[("L4", present(12, 0)), ("L2", present(11, 1))]);
        let report = assess(&counts, "Unclassified", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "conflicting_lineage=L2(11/12)");
    }

    #[test]
    fn two_strains_under_the_threshold_leave_no_call_and_are_still_reported() {
        // Four fifths of one lineage and one fifth of another: no marker
        // reaches the share needed to call it present, so the sample comes out
        // unclassified. The shares say what is in it.
        let counts = evidence(&[
            (
                "L4;L4.3",
                LabelEvidence {
                    absent: 0,
                    subthreshold: 8,
                    subthreshold_percent: vec![80.0; 8],
                    ..Default::default()
                },
            ),
            (
                "L2;L2.2",
                LabelEvidence {
                    absent: 0,
                    subthreshold: 8,
                    subthreshold_percent: vec![20.0; 8],
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "Unclassified", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(
            report.evidence(),
            "subthreshold_allele=L2;L2.2(8/8,20.0%) subthreshold_allele=L4;L4.3(8/8,80.0%)"
        );
    }

    #[test]
    fn a_whole_second_lineage_stays_a_mixture_when_one_marker_is_under_the_threshold() {
        // Eight markers present and a ninth whose variant is in the reads
        // under the threshold. That ninth marker is more evidence of a second
        // strain, not less, so it must not soften the verdict, and the column
        // says eight of the eight markers the sample decided rather than eight
        // of nine, which under a threshold of nine tenths would read as a
        // lineage called whole on 89% of its markers.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            (
                "L2;L2.2",
                LabelEvidence {
                    present: 8,
                    absent: 0,
                    subthreshold: 1,
                    subthreshold_percent: vec![40.0],
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "conflicting_lineage=L2;L2.2(8/8)");
    }

    #[test]
    fn two_whole_sublineages_are_a_mixture_whatever_the_call_names() {
        // Both strains are L4 and both are above the calling threshold, which
        // is what a chimeric assembly of the two gives. Every marker they
        // share is present, so the most abundant label is L4 and that is the
        // call without --nested-classification, the default. Judged against
        // L4, both sublineages would be the same branch as the call and the
        // sample would read as clonal; the branch has to walk down to the
        // deepest lineage the markers support.
        let counts = evidence(&[
            ("L4", present(56, 0)),
            ("L4;L4.1", present(7, 0)),
            ("L4;L4.3", present(9, 0)),
        ]);
        // Whichever sublineage the branch ends on, the other one is the
        // signal. Called as the lineage they share, the better supported of
        // the two takes the branch.
        for (call, named) in [
            ("L4", "conflicting_lineage=L4;L4.1(7/7)"),
            ("L4;L4.3", "conflicting_lineage=L4;L4.1(7/7)"),
            ("L4;L4.1", "conflicting_lineage=L4;L4.3(9/9)"),
        ] {
            let report = assess(&counts, call, &Thresholds::default());
            assert_eq!(report.verdict(), Verdict::Mixed, "called as {}", call);
            assert_eq!(report.evidence(), named, "called as {}", call);
        }
    }

    #[test]
    fn the_branch_does_not_walk_into_a_sublineage_that_is_not_whole() {
        // A clonal L4;L4.9 genome with three stray markers of L4;L4.1, the
        // rest of that sublineage read as reference. Walking the branch into
        // L4;L4.1 would report the lineage that is really there as the
        // intruder, so only a whole sublineage takes the branch down with it.
        let counts = evidence(&[
            ("L4", present(56, 0)),
            ("L4;L4.9", present(6, 0)),
            ("L4;L4.1", present(3, 4)),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "partial_lineage=L4;L4.1(3/7)");
    }

    #[test]
    fn a_sublineage_of_the_call_is_not_the_call_itself() {
        // The same three markers of a sublineage of the call, with no deeper
        // lineage to walk into. The call's own markers are all present, so
        // nothing says the call is incomplete: what the sublineage's split
        // markers say is that it is either not there or belongs to a second
        // strain, which is what the signal has to name.
        let counts = evidence(&[("L4", present(56, 0)), ("L4;L4.1", present(3, 4))]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "partial_lineage=L4;L4.1(3/7)");
    }

    #[test]
    fn an_under_read_lineage_is_no_mixture_however_its_reads_divide() {
        // Two of a lineage's nine markers read, both carrying the variant
        // weakly. The same two read as present are a possible mixture, so
        // reads under the threshold cannot make them more than that, and the
        // column says how many of that lineage's markers went unread.
        let counts = evidence(&[
            ("L4", present(12, 0)),
            (
                "L2;L2.2",
                LabelEvidence {
                    subthreshold: 2,
                    undetermined: 7,
                    subthreshold_percent: vec![8.0, 8.0],
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "subthreshold_allele=L2;L2.2(2/2,8.0%,unread=7)");
    }

    #[test]
    fn a_small_second_strain_is_found_by_the_share_of_its_whole_lineage() {
        // Three percent of the reads, at every one of that lineage's eight
        // loci. No single marker reaches the share a call needs, and under a
        // five percent floor per marker none of them counted at all, but a
        // lineage carrying three percent of the reads at all of its loci is a
        // population, not an error.
        let counts = evidence(&[
            ("L4", present(56, 0)),
            (
                "L2;L2.2",
                LabelEvidence {
                    subthreshold: 8,
                    subthreshold_percent: vec![2.6, 3.1, 2.9, 3.4, 3.0, 2.8, 3.2, 3.0],
                    alt_reads: 24,
                    locus_depth: 800,
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        // Reported, and not asserted: three percent is as much what a
        // neighbouring sample leaves in a lane as what a second strain does.
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "subthreshold_allele=L2;L2.2(8/8,3.0%)");
    }

    #[test]
    fn stray_reads_over_a_lineage_are_not_a_population() {
        // The shape measured on a real clonal sample: a couple of markers of
        // some lineage the sample does not belong to collect a few reads each,
        // while every other marker of that lineage collects none. Summed over
        // the lineage that is a third of a percent, which no strain is.
        let counts = evidence(&[
            ("L4", present(56, 0)),
            (
                "A3",
                LabelEvidence {
                    absent: 18,
                    subthreshold: 2,
                    subthreshold_percent: vec![1.8, 2.0],
                    alt_reads: 7,
                    locus_depth: 2200,
                    ..Default::default()
                },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Clonal);
        // No signal, and the column then says how far the panel could look
        // rather than staying empty: a verdict of one lineage means what the
        // panel can see, and here it decided every marker it holds.
        assert_eq!(report.evidence(), "panel_reach=L4(below=0)");
    }

    #[test]
    fn two_strains_in_one_assembly_show_both_alleles_of_a_lineage() {
        // An assembly that kept both strains carries both alleles of every
        // marker of the second lineage, and the scan can place neither, so it
        // reports them as unread. That is the one reading an assembly gives of
        // a sample holding two strains, and ignoring it leaves the clearest
        // case of all unreported.
        let counts = evidence(&[
            ("L6", LabelEvidence { present: 2, absent: 9, undetermined: 66, both_alleles: 66, ..Default::default() }),
            ("L4", LabelEvidence { undetermined: 54, both_alleles: 54, ..Default::default() }),
        ]);
        let report = assess(&counts, "L6", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Mixed);
        assert_eq!(report.evidence(), "both_alleles=L4(54/54) incomplete_call=L6(2 present,9 absent)");
    }

    #[test]
    fn a_duplicated_region_shows_both_alleles_of_a_few_markers_only() {
        // A repeat the anchors cannot tell apart hits the markers at one
        // position, never a lineage's whole set, so it is worth a warning and
        // not a verdict.
        let counts = evidence(&[
            ("L4", present(56, 0)),
            (
                "L2;L2.2",
                LabelEvidence { absent: 38, undetermined: 2, both_alleles: 2, ..Default::default() },
            ),
        ]);
        let report = assess(&counts, "L4", &Thresholds::default());
        assert_eq!(report.verdict(), Verdict::Possible);
        assert_eq!(report.evidence(), "both_alleles=L2;L2.2(2/40)");
    }

    #[test]
    fn the_median_of_an_even_number_of_shares_is_the_middle_pair() {
        let counts = LabelEvidence { subthreshold_percent: vec![10.0, 30.0], ..Default::default() };
        assert_eq!(counts.median_subthreshold_percent(), Some(20.0));
    }
}
