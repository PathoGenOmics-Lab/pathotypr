//! The part of the WHO catalogue that is a rule rather than a row.
//!
//! A marker panel answers one question: is this variant listed, and in which
//! group. That is the first step of Figure 1 of the third edition and nothing
//! more. The rest of the figure cannot be written as a marker row, because it
//! asks about the gene, about the sample, or about two variants at once:
//!
//! - **Table 1**, the additional grading rules: a loss of function in one of
//!   the genes that carry the rule, and any non-silent change in the RRDR of
//!   *rpoB*.
//! - **The silent-mutation rule**: an unlisted synonymous change is group 4.
//! - **Species identification**, which comes before any grade is read.
//! - **Epistasis**, which can cancel a call.
//! - **The *katG* plus *ahpC* link**, which can raise one.
//! - **The level of resistance**, high or low, and the linked low-level
//!   mutations that add up to high.
//! - **The drugs that inherit another drug's grades.**
//!
//! Almost none of it is written here. The genes with a loss-of-function rule
//! come from the `<gene>_LoF` rows of the catalogue, and the epistasis pairs,
//! the *ahpC* link and the level come from the WHO comment on each row, read
//! at load time. Three things are written here because the report states them
//! in prose and no column carries them: the RRDR window, the drugs that
//! inherit, and the species markers. They carry the sentence they come from.
//!
//! The order is the order of the figure, and it matters: a variant the list
//! holds is graded by the list, so the rules of Table 1 are reached only by a
//! variant the list does not hold.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::errors::{AppError, AppResult};

/// Table 1, note b: "Corresponds to codons 426-452, including deletions that
/// start outside of RRDR but still affect RRDR (e.g. rpoB Phe425_Gly426del)."
pub const RRDR: (&str, u32, u32) = ("rpoB", 426, 452);

/// Table 1: drugs with no data of their own, which take another drug's grades
/// unchanged.
pub const INHERITS: [(&str, &str); 3] = [
    ("Rifapentine", "Rifampicin"),
    ("Terizidone", "Cycloserine"),
    ("Prothionamide", "Ethionamide"),
];

/// Figure 1, species identification. *M. bovis* BCG is named by its own
/// marker; the variants of *M. canettii* are read from the catalogue's
/// comments at load time, since the comment names the species.
const BCG_MARKER: (&str, &str) = ("cycA", "p.Gly122Ser");
const BCG_RESISTANT_TO: [&str; 3] = ["Pyrazinamide", "Cycloserine", "Terizidone"];
const CANETTII_RESISTANT_TO: [&str; 2] = ["Pyrazinamide", "Pretomanid"];

/// Table 1, "other interpretation criteria": the level a gene's mutations are
/// assumed to confer when the variant's own comment carries none.
const LEVEL_BY_GENE: [(&str, &str, Level); 2] = [
    ("Isoniazid", "katG", Level::High),
    ("Isoniazid", "inhA", Level::Low),
];

/// The effects that make a variant a loss of function.
pub fn is_loss_of_function(effect: &str) -> bool {
    matches!(
        effect,
        "frameshift"
            | "stop_gained"
            | "start_lost"
            | "feature_ablation"
            | "transcript_ablation"
            | "LoF"
    )
}

/// The effects that make it silent.
pub fn is_silent(effect: &str) -> bool {
    matches!(effect, "synonymous_variant" | "silent")
}

/// A WHO confidence group. One is the strongest, so the order is the order of
/// the groups and a smaller number wins.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Group(pub u8);

impl Group {
    /// The group of a grade cell, as the catalogue writes it: "1) Assoc w R".
    pub fn parse(cell: &str) -> Option<Group> {
        let digit = cell.trim().chars().next()?.to_digit(10)? as u8;
        (1..=5).contains(&digit).then_some(Group(digit))
    }

    /// Whether this group is resistance.
    pub fn resistant(self) -> bool {
        self.0 == 1 || self.0 == 2
    }
}

impl std::fmt::Display for Group {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

/// The level of resistance a variant confers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    High,
    Low,
}

impl std::fmt::Display for Level {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Level::High => "high",
            Level::Low => "low",
        })
    }
}

/// One variant found in a sample.
///
/// `phase` labels genetic linkage: two variants with the same label sit on one
/// chromosome, and `None` means linkage is unknown, which is treated as not
/// linked. That is the reading of Question 13 of the report, which says
/// epistasis has to be established before it is acted on, and it cuts both
/// ways: an unphased *mmpL5* loss of function silences nothing either.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Variant {
    pub gene: String,
    pub mutation: String,
    pub effect: Option<String>,
    pub phase: Option<String>,
}

impl Variant {
    pub fn new(gene: &str, mutation: &str) -> Self {
        Self { gene: gene.to_string(), mutation: mutation.to_string(), effect: None, phase: None }
    }

    pub fn with_effect(mut self, effect: &str) -> Self {
        self.effect = Some(effect.to_string());
        self
    }

    pub fn with_phase(mut self, phase: Option<&str>) -> Self {
        self.phase = phase.map(str::to_string);
        self
    }

    /// `gene_mutation`, which is how the catalogue names a variant.
    pub fn name(&self) -> String {
        format!("{}_{}", self.gene, self.mutation)
    }

    /// The effect given, or the one the mutation's own spelling implies.
    pub fn inferred_effect(&self) -> String {
        if let Some(effect) = &self.effect {
            return effect.clone();
        }
        let m = self.mutation.as_str();
        if m == "deletion" || m == "p.0?" {
            return "feature_ablation".into();
        }
        if let Some(protein) = protein_change(m) {
            if protein.to == "*" || protein.to == "Ter" {
                return "stop_gained".into();
            }
            if protein.from == "Met" && protein.at == 1 {
                return "start_lost".into();
            }
            if protein.from == protein.to {
                return "synonymous_variant".into();
            }
        }
        if m == "p.Met1?" {
            return "start_lost".into();
        }
        if m.ends_with("fs") {
            return "frameshift".into();
        }
        if let Some(shifts) = coding_indel_shifts_frame(m) {
            return if shifts { "frameshift".into() } else { "inframe_indel".into() };
        }
        "unknown".into()
    }

    /// The codon a protein change or a coding nucleotide change sits on.
    pub fn codon(&self) -> Option<u32> {
        if let Some(protein) = protein_change(&self.mutation) {
            return Some(protein.at);
        }
        let digits = self.mutation.strip_prefix("c.")?;
        let number: String = digits.chars().take_while(char::is_ascii_digit).collect();
        let position: u32 = number.parse().ok()?;
        Some((position - 1) / 3 + 1)
    }

    /// The first and the last codon a variant touches, for a range such as
    /// `p.Phe425_Gly426del`.
    pub fn codon_span(&self) -> Option<(u32, u32)> {
        if let Some((first, second)) = protein_range(&self.mutation) {
            return Some((first, second));
        }
        if let Some(rest) = self.mutation.strip_prefix("c.") {
            if let Some((a, b)) = rest.split_once('_') {
                let first: u32 = a.chars().take_while(char::is_ascii_digit).collect::<String>().parse().ok()?;
                let tail: String = b.chars().take_while(char::is_ascii_digit).collect();
                let second: u32 = tail.parse().ok()?;
                return Some(((first - 1) / 3 + 1, (second - 1) / 3 + 1));
            }
        }
        self.codon().map(|c| (c, c))
    }
}

/// `p.Xxx123Yyy` taken apart. The three-letter codes are what the catalogue
/// writes, and a stop is written `*` or `Ter`.
struct ProteinChange {
    from: String,
    at: u32,
    to: String,
}

fn protein_change(mutation: &str) -> Option<ProteinChange> {
    let rest = mutation.strip_prefix("p.")?;
    let from: String = rest.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    if from.len() != 3 {
        return None;
    }
    let rest = &rest[from.len()..];
    let digits: String = rest.chars().take_while(char::is_ascii_digit).collect();
    if digits.is_empty() {
        return None;
    }
    let at: u32 = digits.parse().ok()?;
    let to = rest[digits.len()..].to_string();
    // A range or an indel is not a substitution: those are read elsewhere.
    if to.is_empty() || to.contains('_') || to.ends_with("del") || to.ends_with("dup") {
        return None;
    }
    Some(ProteinChange { from, at, to })
}

/// The two codons of `p.Xxx123_Yyy456...`.
fn protein_range(mutation: &str) -> Option<(u32, u32)> {
    let rest = mutation.strip_prefix("p.")?;
    let (left, right) = rest.split_once('_')?;
    let first: u32 = left.trim_start_matches(char::is_alphabetic).parse().ok()?;
    let digits: String = right
        .trim_start_matches(char::is_alphabetic)
        .chars()
        .take_while(char::is_ascii_digit)
        .collect();
    Some((first, digits.parse().ok()?))
}

/// Whether a `c.` indel changes the reading frame. `None` when the mutation is
/// not a coding indel at all.
fn coding_indel_shifts_frame(mutation: &str) -> Option<bool> {
    let rest = mutation.strip_prefix("c.")?;
    let (first, rest) = signed_number(rest)?;
    let (second, rest) = match rest.strip_prefix('_') {
        Some(after) => {
            let (number, rest) = signed_number(after)?;
            (Some(number), rest)
        }
        None => (None, rest),
    };
    let operation = ["del", "dup", "ins"].into_iter().find(|op| rest.starts_with(op))?;
    let rest = &rest[operation.len()..];
    let bases: String = rest.chars().take_while(|c| "ACGT".contains(*c)).collect();
    let rest = &rest[bases.len()..];
    let inserted: String = match rest.strip_prefix("ins") {
        Some(after) => after.chars().take_while(|c| "ACGT".contains(*c)).collect(),
        None => String::new(),
    };
    if operation == "ins" {
        return Some(!bases.len().is_multiple_of(3));
    }
    let span: u64 = if bases.is_empty() {
        (second.unwrap_or(first) - first).unsigned_abs() + 1
    } else {
        bases.len() as u64
    };
    if !inserted.is_empty() {
        let net = span as i64 - inserted.len() as i64;
        return Some(net % 3 != 0);
    }
    Some(!span.is_multiple_of(3))
}

fn signed_number(text: &str) -> Option<(i64, &str)> {
    let digits: String = text
        .chars()
        .enumerate()
        .take_while(|(i, c)| c.is_ascii_digit() || (*i == 0 && *c == '-'))
        .map(|(_, c)| c)
        .collect();
    if digits.is_empty() || digits == "-" {
        return None;
    }
    Some((digits.parse().ok()?, &text[digits.len()..]))
}

/// What the catalogue says about one drug for one sample.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Call {
    pub drug: String,
    /// None until something is known. [`Call::final_group`] reads that as
    /// group 3, uncertain, which is what an unlisted variant with no rule
    /// amounts to.
    pub group: Option<Group>,
    pub level: Option<Level>,
    pub rules: Vec<String>,
    pub evidence: Vec<String>,
}

impl Call {
    pub fn final_group(&self) -> Group {
        self.group.unwrap_or(Group(3))
    }

    pub fn resistant(&self) -> bool {
        self.final_group().resistant()
    }
}

/// The catalogue, with its rules read out of it.
#[derive(Debug, Default)]
pub struct Catalogue {
    pub drugs: BTreeSet<String>,
    grade: HashMap<(String, String), Group>,
    /// (drug, gene) for the `<gene>_LoF` rows.
    lof_rule: HashMap<(String, String), Group>,
    /// (drug, variant) to the gene whose linked variants it silences.
    abrogators: HashMap<(String, String), String>,
    /// (drug, variant) to the gene it needs a functional copy of.
    needs_partner: HashMap<(String, String), String>,
    ahpc_compensatory: HashSet<(String, String)>,
    katg_upgradable: HashSet<(String, String)>,
    level: HashMap<(String, String), Level>,
    additive: HashSet<(String, String)>,
    canettii: HashSet<(String, String)>,
}

impl Catalogue {
    /// Reads the catalogue's master file, in the layout the second edition
    /// used, and derives from it every rule that is not written in this file.
    pub fn load(path: &str) -> AppResult<Catalogue> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| AppError::Generic(format!("could not read the catalogue '{path}': {e}")))?;
        let mut lines = text.lines();
        let header: Vec<&str> = lines
            .next()
            .ok_or_else(|| AppError::Generic(format!("the catalogue '{path}' is empty")))?
            .split('\t')
            .collect();
        let column = |name: &str| header.iter().position(|h| h.trim() == name);
        let (drug_at, variant_at, grade_at) = (
            column("drug"),
            column("variant"),
            column("FINAL CONFIDENCE GRADING"),
        );
        let (Some(drug_at), Some(variant_at), Some(grade_at)) = (drug_at, variant_at, grade_at)
        else {
            return Err(AppError::Generic(format!(
                "'{path}' does not look like the catalogue's master file: it needs the columns \
                 drug, variant and FINAL CONFIDENCE GRADING"
            )));
        };
        let comment_at = column("Comment");

        let mut cat = Catalogue::default();
        let mut comments: Vec<((String, String), String)> = Vec::new();
        for line in lines {
            let cells: Vec<&str> = line.split('\t').collect();
            let (Some(drug), Some(variant)) = (cells.get(drug_at), cells.get(variant_at)) else {
                continue;
            };
            let (drug, variant) = (drug.trim().to_string(), variant.trim().to_string());
            let Some(group) = cells.get(grade_at).and_then(|cell| Group::parse(cell)) else {
                continue;
            };
            if drug.is_empty() || variant.is_empty() {
                continue;
            }
            cat.drugs.insert(drug.clone());
            cat.grade.insert((drug.clone(), variant.clone()), group);
            if let Some(gene) = variant.strip_suffix("_LoF") {
                cat.lof_rule.insert((drug.clone(), gene.to_string()), group);
            }
            if let Some(comment) = comment_at.and_then(|at| cells.get(at)) {
                let comment = comment.trim();
                if !comment.is_empty() && comment != "NA" {
                    comments.push(((drug, variant), comment.to_string()));
                }
            }
        }
        cat.derive_rules(&comments);
        Ok(cat)
    }

    /// Reads the conditional rules out of the WHO comments.
    fn derive_rules(&mut self, comments: &[((String, String), String)]) {
        for ((drug, variant), comment) in comments {
            let lower = comment.to_ascii_lowercase();
            let key = (drug.clone(), variant.clone());
            if let Some(gene) = after_phrase(&lower, "abrogates effect of genetically linked ")
                .and_then(|rest| word_before(rest, " mutations"))
            {
                self.abrogators.insert(key.clone(), gene);
            }
            if let Some(gene) =
                after_phrase(&lower, "only confer resistance if genetically linked to a functional ")
                    .map(first_word)
            {
                self.needs_partner.insert(key.clone(), gene);
            }
            if lower.contains("compensatory mutation") && lower.contains("upgrade to group 2") {
                self.ahpc_compensatory.insert(key.clone());
            }
            if lower.starts_with("if genetically linked with an ahpc compensatory mutation") {
                self.katg_upgradable.insert(key.clone());
            }
            if lower.starts_with("high-level resistance") {
                self.level.insert(key.clone(), Level::High);
            }
            if lower.starts_with("low-level resistance") {
                self.level.insert(key.clone(), Level::Low);
                if lower.contains("additive") {
                    self.additive.insert(key.clone());
                }
            }
            if lower.contains("m. canettii") {
                if let Some((gene, mutation)) = variant.split_once('_') {
                    self.canettii.insert((gene.to_string(), mutation.to_string()));
                }
            }
        }
    }

    /// Whether the catalogue lists this variant for this drug at all.
    pub fn knows(&self, drug: &str, variant: &str) -> bool {
        self.grade.contains_key(&(drug.to_string(), variant.to_string()))
    }

    fn graded(&self, drug: &str, variant: &str) -> Option<Group> {
        self.grade.get(&(drug.to_string(), variant.to_string())).copied()
    }

    /// The group of a variant, letting a caller's own grades answer first.
    ///
    /// A run of pathotypr already matched its markers against a panel built
    /// from this catalogue, and that row is the authority for the variant it
    /// matched. Reading it here means the answer does not depend on the panel
    /// and the catalogue spelling a variant's name the same way, which they
    /// often do not.
    fn graded_with(
        &self,
        drug: &str,
        variant: &str,
        listed: &HashMap<(String, String), Group>,
    ) -> Option<Group> {
        listed
            .get(&(drug.to_string(), variant.to_string()))
            .copied()
            .or_else(|| self.graded(drug, variant))
    }

    /// The additional grading rules of Table 1, for a variant the list does
    /// not hold.
    fn rule_group(&self, drug: &str, variant: &Variant) -> Option<(Group, String)> {
        let effect = variant.inferred_effect();
        if is_loss_of_function(&effect) {
            if let Some(group) = self.lof_rule.get(&(drug.to_string(), variant.gene.clone())) {
                return Some((*group, format!("loss-of-function rule for {}", variant.gene)));
            }
        }
        if drug == "Rifampicin" && variant.gene == RRDR.0 && !is_silent(&effect) {
            if let Some((first, last)) = variant.codon_span() {
                if last >= RRDR.1 && first <= RRDR.2 {
                    let group = self.graded(drug, "RRDR").unwrap_or(Group(1));
                    return Some((
                        group,
                        format!("RRDR rule (codons {} to {})", RRDR.1, RRDR.2),
                    ));
                }
            }
        }
        if is_silent(&effect) {
            return Some((Group(4), "silent-mutation rule".to_string()));
        }
        None
    }

    /// Interprets one sample: one call per drug the catalogue has something to
    /// say about.
    pub fn interpret(&self, variants: &[Variant]) -> BTreeMap<String, Call> {
        self.interpret_with(variants, &HashMap::new())
    }

    /// The same, with the grades a run already read off its panel.
    pub fn interpret_with(
        &self,
        variants: &[Variant],
        listed: &HashMap<(String, String), Group>,
    ) -> BTreeMap<String, Call> {
        let mut calls: BTreeMap<String, Call> = BTreeMap::new();
        let note = |calls: &mut BTreeMap<String, Call>, drug: &str| {
            calls
                .entry(drug.to_string())
                .or_insert_with(|| Call { drug: drug.to_string(), ..Call::default() });
        };

        // Step 0: species identification comes before any grade is read.
        let species: [(&str, bool, &[&str]); 2] = [
            (
                "M. bovis BCG",
                variants
                    .iter()
                    .any(|v| v.gene == BCG_MARKER.0 && v.mutation == BCG_MARKER.1),
                &BCG_RESISTANT_TO,
            ),
            (
                "M. canettii",
                !self.canettii.is_empty()
                    && variants
                        .iter()
                        .any(|v| self.canettii.contains(&(v.gene.clone(), v.mutation.clone()))),
                &CANETTII_RESISTANT_TO,
            ),
        ];
        for (name, found, drugs) in species {
            if !found {
                continue;
            }
            for drug in drugs {
                note(&mut calls, drug);
                let call = calls.get_mut(*drug).expect("just inserted");
                call.group = Some(Group(1));
                call.rules.push(format!("species marker: {name}, intrinsically resistant"));
                call.evidence.push(name.to_string());
            }
        }

        // Step 1: grade each variant, by the list or by a rule.
        let mut per_variant: BTreeMap<(String, String), (Group, Option<String>)> = BTreeMap::new();
        for variant in variants {
            let name = variant.name();
            for drug in &self.drugs {
                match self.graded_with(drug, &name, listed) {
                    Some(group) => {
                        per_variant.insert((drug.clone(), name.clone()), (group, None));
                    }
                    None => {
                        if let Some((group, rule)) = self.rule_group(drug, variant) {
                            per_variant.insert((drug.clone(), name.clone()), (group, Some(rule)));
                        }
                    }
                }
            }
        }

        // Step 2: epistasis, which can cancel a call.
        let mut silenced: HashSet<(String, String)> = HashSet::new();
        for variant in variants {
            let key_name = variant.name();
            for drug in &self.drugs {
                if let Some(gene) = self.abrogators.get(&(drug.clone(), key_name.clone())) {
                    for other in variants {
                        if std::ptr::eq(other, variant)
                            || !other.gene.eq_ignore_ascii_case(gene)
                            || other.phase.is_none()
                            || other.phase != variant.phase
                        {
                            continue;
                        }
                        silenced.insert((drug.clone(), other.name()));
                    }
                }
                if let Some(partner) = self.needs_partner.get(&(drug.clone(), key_name.clone())) {
                    for other in variants {
                        if !other.gene.eq_ignore_ascii_case(partner)
                            || !is_loss_of_function(&other.inferred_effect())
                            || other.phase.is_none()
                            || other.phase != variant.phase
                        {
                            continue;
                        }
                        silenced.insert((drug.clone(), key_name.clone()));
                    }
                }
            }
        }

        // Step 3: the katG plus ahpC link.
        let compensatory: Vec<&Variant> = variants
            .iter()
            .filter(|v| {
                self.drugs
                    .iter()
                    .any(|d| self.ahpc_compensatory.contains(&(d.clone(), v.name())))
            })
            .collect();
        let mut upgraded: HashSet<(String, String)> = HashSet::new();
        if !compensatory.is_empty() {
            for variant in variants {
                for drug in &self.drugs {
                    if !self.katg_upgradable.contains(&(drug.clone(), variant.name())) {
                        continue;
                    }
                    if compensatory
                        .iter()
                        .any(|c| c.phase.is_some() && c.phase == variant.phase)
                    {
                        upgraded.insert((drug.clone(), variant.name()));
                    }
                }
            }
        }

        // Step 4: fold the variants into one call per drug.
        for ((drug, name), (group, rule)) in &per_variant {
            note(&mut calls, drug);
            let call = calls.get_mut(drug).expect("just inserted");
            let mut group = *group;
            if silenced.contains(&(drug.clone(), name.clone())) {
                call.rules
                    .push(format!("{name}: silenced by epistasis, reclassified as group 4"));
                if call.group.is_none() {
                    call.group = Some(Group(4));
                }
                continue;
            }
            if upgraded.contains(&(drug.clone(), name.clone())) {
                group = Group(2);
                call.rules.push(format!(
                    "{name}: upgraded to group 2 by a linked ahpC compensatory mutation"
                ));
                call.level = Some(Level::High);
            }
            if call.group.is_none_or(|current| group < current) {
                call.group = Some(group);
            }
            call.evidence.push(match rule {
                Some(rule) => format!("{name} ({rule})"),
                None => name.clone(),
            });
            if let Some(rule) = rule {
                call.rules.push(format!("{name}: {rule}"));
            }
            let gene = name.split('_').next().unwrap_or_default();
            let level = self.level.get(&(drug.clone(), name.clone())).copied().or_else(|| {
                group.resistant().then(|| {
                    LEVEL_BY_GENE
                        .iter()
                        .find(|(d, g, _)| d == drug && *g == gene)
                        .map(|(_, _, level)| *level)
                })?
            });
            match level {
                Some(Level::High) => call.level = Some(Level::High),
                Some(Level::Low) if call.level.is_none() => call.level = Some(Level::Low),
                _ => {}
            }
        }

        // Step 5: several linked low-level mutations are additive.
        let drugs_called: Vec<String> = calls.keys().cloned().collect();
        for drug in drugs_called {
            let lows: Vec<&String> = per_variant
                .keys()
                .filter(|(d, name)| {
                    d == &drug
                        && self.additive.contains(&(d.clone(), name.clone()))
                        && !silenced.contains(&(d.clone(), name.clone()))
                })
                .map(|(_, name)| name)
                .collect();
            if lows.len() < 2 || calls[&drug].level != Some(Level::Low) {
                continue;
            }
            let phases: HashSet<Option<String>> = variants
                .iter()
                .filter(|v| lows.iter().any(|name| **name == v.name()))
                .map(|v| v.phase.clone())
                .collect();
            if phases.len() == 1 && !phases.contains(&None) {
                let call = calls.get_mut(&drug).expect("named above");
                call.level = Some(Level::High);
                call.rules
                    .push("several genetically linked low-level mutations are additive".to_string());
            }
        }

        // Step 6: drugs that inherit another drug's grades.
        for (inheritor, source) in INHERITS {
            if calls.contains_key(inheritor) {
                continue;
            }
            let Some(from) = calls.get(source) else { continue };
            let mut rules = from.rules.clone();
            rules.push(format!("grades inherited from {}", source.to_ascii_lowercase()));
            let inherited = Call {
                drug: inheritor.to_string(),
                group: from.group,
                level: from.level,
                rules,
                evidence: from.evidence.clone(),
            };
            calls.insert(inheritor.to_string(), inherited);
        }
        calls
    }
}

/// What follows a phrase, where the text holds it.
fn after_phrase<'a>(text: &'a str, phrase: &str) -> Option<&'a str> {
    text.find(phrase).map(|at| &text[at + phrase.len()..])
}

/// The last word before a phrase, which is how the WHO comments name the gene
/// a variant silences: "abrogates effect of genetically linked Rv0678
/// mutations".
fn word_before(text: &str, phrase: &str) -> Option<String> {
    let at = text.find(phrase)?;
    let before = text[..at].trim_end();
    Some(before.rsplit(|c: char| c.is_whitespace()).next()?.to_string())
}

fn first_word(text: &str) -> String {
    text.trim_start()
        .split(|c: char| !c.is_alphanumeric())
        .next()
        .unwrap_or_default()
        .to_ascii_lowercase()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_grade_cell_is_read_as_its_group() {
        assert_eq!(Group::parse("1) Assoc w R"), Some(Group(1)));
        assert_eq!(Group::parse("3) Uncertain significance"), Some(Group(3)));
        assert_eq!(Group::parse("5) Not assoc w R"), Some(Group(5)));
        assert_eq!(Group::parse("NA"), None);
        assert_eq!(Group::parse(""), None);
        assert!(Group(1).resistant() && Group(2).resistant());
        assert!(!Group(3).resistant());
        // One is the strongest, so it sorts first.
        assert!(Group(1) < Group(3));
    }

    #[test]
    fn the_effect_of_a_mutation_is_read_from_how_it_is_written() {
        let effect = |m: &str| Variant::new("x", m).inferred_effect();
        assert_eq!(effect("p.Trp728Ter"), "stop_gained");
        assert_eq!(effect("p.Trp728*"), "stop_gained");
        assert_eq!(effect("p.Met1Val"), "start_lost");
        assert_eq!(effect("p.Met1?"), "start_lost");
        assert_eq!(effect("p.Ser315Ser"), "synonymous_variant");
        assert_eq!(effect("deletion"), "feature_ablation");
        assert_eq!(effect("p.Ser315Thr"), "unknown");
    }

    #[test]
    fn a_coding_indel_says_whether_it_shifts_the_frame() {
        let effect = |m: &str| Variant::new("x", m).inferred_effect();
        assert_eq!(effect("c.456dupC"), "frameshift");
        assert_eq!(effect("c.21delC"), "frameshift");
        // Three bases in or out keep the frame.
        assert_eq!(effect("c.100_102del"), "inframe_indel");
        assert_eq!(effect("c.100insACG"), "inframe_indel");
        assert_eq!(effect("c.100insAC"), "frameshift");
    }

    #[test]
    fn a_codon_is_read_from_a_protein_or_a_coding_change() {
        assert_eq!(Variant::new("rpoB", "p.Ser450Leu").codon(), Some(450));
        // The first base of codon 1 is c.1, so c.4 is codon 2.
        assert_eq!(Variant::new("rpoB", "c.4A>G").codon(), Some(2));
        assert_eq!(Variant::new("rpoB", "p.Phe425_Gly426del").codon_span(), Some((425, 426)));
        assert_eq!(Variant::new("rpoB", "p.Ser450Leu").codon_span(), Some((450, 450)));
    }

    /// The window of Table 1, note b, and the deletion that starts outside it.
    #[test]
    fn the_rrdr_window_is_the_one_the_report_names() {
        assert_eq!(RRDR, ("rpoB", 426, 452));
        let inside = Variant::new("rpoB", "p.Phe425_Gly426del");
        let (first, last) = inside.codon_span().expect("a range");
        assert!(last >= RRDR.1 && first <= RRDR.2, "a deletion reaching in is inside");
        let outside = Variant::new("rpoB", "p.Leu511Pro");
        let (first, last) = outside.codon_span().expect("a codon");
        assert!(!(last >= RRDR.1 && first <= RRDR.2));
    }

    /// A catalogue of a handful of rows, so these tests say what they test
    /// rather than depending on a file of tens of thousands.
    fn small_catalogue() -> (Catalogue, tempdir::Scratch) {
        let scratch = tempdir::Scratch::new("rules");
        let path = scratch.join("master.txt");
        let rows = [
            // drug, variant, grade, comment
            ("Rifampicin", "rpoB_p.Ser450Leu", "1) Assoc w R", ""),
            ("Rifampicin", "RRDR", "1) Assoc w R", ""),
            ("Rifampicin", "rpoB_p.Leu511Pro", "3) Uncertain significance", ""),
            ("Bedaquiline", "Rv0678_LoF", "1) Assoc w R", ""),
            ("Bedaquiline", "Rv0678_p.Ile67Ser", "1) Assoc w R",
             "Only confer resistance if genetically linked to a functional mmpL5"),
            ("Bedaquiline", "mmpL5_LoF", "4) Not assoc w R",
             "Abrogates effect of genetically linked Rv0678 mutations"),
            ("Isoniazid", "katG_p.Ser315Thr", "1) Assoc w R", "High-level resistance"),
            ("Isoniazid", "katG_p.Asn138His", "3) Uncertain significance",
             "If genetically linked with an ahpC compensatory mutation, upgrade to group 2"),
            ("Isoniazid", "ahpC_c.-52C>T", "3) Uncertain significance",
             "Compensatory mutation; upgrade to group 2 the linked katG variant"),
            ("Cycloserine", "cycA_p.Gly122Ser", "3) Uncertain significance", ""),
            ("Pyrazinamide", "pncA_LoF", "1) Assoc w R", ""),
        ];
        let mut text = String::from("drug\tvariant\tFINAL CONFIDENCE GRADING\tComment\n");
        for (drug, variant, grade, comment) in rows {
            text.push_str(&format!("{drug}\t{variant}\t{grade}\t{comment}\n"));
        }
        std::fs::write(&path, text).expect("the fixture is written");
        (Catalogue::load(path.to_str().unwrap()).expect("it loads"), scratch)
    }

    #[test]
    fn a_listed_variant_is_graded_by_the_list() {
        let (cat, _scratch) = small_catalogue();
        let calls = cat.interpret(&[Variant::new("rpoB", "p.Ser450Leu")]);
        assert_eq!(calls["Rifampicin"].group, Some(Group(1)));
        assert!(calls["Rifampicin"].rules.is_empty(), "the list said it, no rule did");
        // And rifapentine takes rifampicin's grades, which is Table 1.
        assert_eq!(calls["Rifapentine"].group, Some(Group(1)));
        assert!(calls["Rifapentine"].rules.iter().any(|r| r.contains("inherited")));
    }

    #[test]
    fn a_loss_of_function_is_graded_by_the_rule_of_its_gene() {
        let (cat, _scratch) = small_catalogue();
        let broken = Variant::new("Rv0678", "frameshift").with_effect("frameshift");
        let calls = cat.interpret(&[broken]);
        assert_eq!(calls["Bedaquiline"].group, Some(Group(1)));
        assert!(calls["Bedaquiline"].rules.iter().any(|r| r.contains("loss-of-function")));
        // A gene read as whole is not a loss of function.
        let whole = Variant::new("Rv0678", "no_length_change").with_effect("no_length_change");
        assert!(!cat.interpret(&[whole]).contains_key("Bedaquiline"));
    }

    /// The rule is for a change the list does not hold: one it holds keeps the
    /// grade it was given, which is the order of Figure 1.
    #[test]
    fn the_rrdr_rule_reaches_only_what_the_list_does_not_hold() {
        let (cat, _scratch) = small_catalogue();
        let unlisted = Variant::new("rpoB", "p.Ala426Cys");
        let calls = cat.interpret(&[unlisted]);
        assert_eq!(calls["Rifampicin"].group, Some(Group(1)));
        assert!(calls["Rifampicin"].rules.iter().any(|r| r.contains("RRDR")));
        // Listed, and graded 3 by the list, inside the same window.
        let listed = cat.interpret(&[Variant::new("rpoB", "p.Leu511Pro")]);
        assert_eq!(listed["Rifampicin"].group, Some(Group(3)));
        // A deletion that starts outside the window but reaches into it.
        let reaching = cat.interpret(&[Variant::new("rpoB", "p.Phe425_Gly426del")]);
        assert_eq!(reaching["Rifampicin"].group, Some(Group(1)));
    }

    #[test]
    fn the_katg_link_needs_the_linkage_to_be_established() {
        let (cat, _scratch) = small_catalogue();
        let katg = Variant::new("katG", "p.Asn138His");
        let ahpc = Variant::new("ahpC", "c.-52C>T");
        // Question 13: linkage unknown means the rule does not fire.
        let alone = cat.interpret(&[katg.clone(), ahpc.clone()]);
        assert_eq!(alone["Isoniazid"].group, Some(Group(3)));
        assert_eq!(alone["Isoniazid"].level, None);
        let linked = cat.interpret(&[
            katg.with_phase(Some("A")),
            ahpc.with_phase(Some("A")),
        ]);
        assert_eq!(linked["Isoniazid"].group, Some(Group(2)));
        assert_eq!(linked["Isoniazid"].level, Some(Level::High));
        assert!(linked["Isoniazid"].rules.iter().any(|r| r.contains("ahpC")));
    }

    #[test]
    fn epistasis_cancels_a_call_only_when_the_two_are_linked() {
        let (cat, _scratch) = small_catalogue();
        let call = Variant::new("Rv0678", "p.Ile67Ser");
        // The catalogue names it `mmpL5_LoF`, so the gene is mmpL5 and the
        // mutation is LoF; the effect is what makes it a loss of function.
        let silencer = Variant::new("mmpL5", "LoF").with_effect("frameshift");
        assert_eq!(silencer.name(), "mmpL5_LoF");
        assert_eq!(cat.interpret(&[call.clone()])["Bedaquiline"].group, Some(Group(1)));
        // Unphased, it silences nothing: the call stands.
        let unphased = cat.interpret(&[call.clone(), silencer.clone()]);
        assert_eq!(unphased["Bedaquiline"].group, Some(Group(1)));
        let linked = cat.interpret(&[
            call.with_phase(Some("A")),
            silencer.with_phase(Some("A")),
        ]);
        assert_eq!(linked["Bedaquiline"].group, Some(Group(4)));
        assert!(linked["Bedaquiline"].rules.iter().any(|r| r.contains("silenced")));
    }

    #[test]
    fn the_level_of_resistance_comes_from_the_comment_or_the_gene() {
        let (cat, _scratch) = small_catalogue();
        let calls = cat.interpret(&[Variant::new("katG", "p.Ser315Thr")]);
        assert_eq!(calls["Isoniazid"].level, Some(Level::High));
    }

    #[test]
    fn a_catalogue_that_is_not_one_is_refused_by_name() {
        let scratch = tempdir::Scratch::new("rules-bad");
        let path = scratch.join("not_a_catalogue.tsv");
        std::fs::write(&path, "position\tref\talt\n1\tA\tG\n").unwrap();
        let err = Catalogue::load(path.to_str().unwrap()).unwrap_err().to_string();
        assert!(err.contains("master file"), "{err}");
    }

    #[test]
    fn the_comments_name_the_gene_a_variant_silences() {
        assert_eq!(
            word_before(
                "abrogates effect of genetically linked rv0678 mutations",
                " mutations"
            ),
            Some("rv0678".to_string())
        );
        assert_eq!(first_word(" mmpl5 gene"), "mmpl5");
    }
}

/// A directory of one's own for a test, removed when the test ends.
#[cfg(test)]
mod tempdir {
    use std::path::{Path, PathBuf};

    pub struct Scratch(PathBuf);

    impl Scratch {
        pub fn new(what: &str) -> Scratch {
            let path = std::env::temp_dir()
                .join(format!("pathotypr-{what}-{}-{:?}", std::process::id(), std::thread::current().id()));
            std::fs::create_dir_all(&path).expect("a directory of its own");
            Scratch(path)
        }

        pub fn join(&self, name: &str) -> PathBuf {
            self.0.join(name)
        }

        pub fn path(&self) -> &Path {
            &self.0
        }
    }

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(self.path());
        }
    }
}
