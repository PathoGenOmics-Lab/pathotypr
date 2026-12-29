//! Answers per drug, by joining what a run found to the catalogue's rules.
//!
//! [`classify`](crate::classify) and [`split-fastq`](crate::classify_split_fastq)
//! answer with the markers of a panel, and [`lof`](crate::lof) answers with the
//! genes that lost their function. Neither alone is the catalogue's answer: the
//! grade of a loss of function is on the gene, a drug can inherit another
//! drug's grades, one variant can silence another, and a *katG* variant can be
//! raised a group by a linked *ahpC* one. [`crate::rules`] holds those rules;
//! this reads the two tables, hands them over, and writes the answer.
//!
//! Three things stand between a run and the catalogue, and each is handled
//! here rather than wished away.
//!
//! **The drug names.** A panel writes `RIF` and the catalogue `Rifampicin`,
//! and some panel codes name several drugs, `BDQ_CFZ`. A code the map does not
//! hold is reported on the log, never guessed.
//!
//! **The mutation names.** A panel writes a protein change as `S450L` and the
//! catalogue as `p.Ser450Leu`. Measured on the third edition panel, 16,785 of
//! its 33,861 marker names are in the catalogue unchanged and translating
//! takes it to 33,452, which is 98.8%. It matters only for the rules, because
//! the grade of a listed variant is taken from the run's own row.
//!
//! **Genetic linkage.** The *katG* plus *ahpC* link and epistasis need it, and
//! no run of pathotypr phases anything, so by default no variant carries a
//! phase and neither rule fires. `--linked` says the variants of one genome
//! sit on one chromosome, which is what co-occurrence means in a clonal
//! isolate. With `--summary` the assumption is withdrawn for any genome the
//! run read as a mixture, which is the case that makes it unsafe.
//!
//! One rule cannot be reached from a panel at all. The RRDR rule is for a
//! change the catalogue does not list, and every marker of a panel is listed
//! by construction, so `--variants` takes the rest of the genome from another
//! caller.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};

use clap::Parser;
use log::{info, warn};

use crate::errors::{AppError, AppResult};
use crate::rules::{Catalogue, Group, Variant};

/// The panel's drug codes, as the catalogue names them. A code naming several
/// drugs is split on the underscore.
const DRUGS: [(&str, &str); 15] = [
    ("AMI", "Amikacin"),
    ("BDQ", "Bedaquiline"),
    ("CAP", "Capreomycin"),
    ("CFZ", "Clofazimine"),
    ("CS", "Cycloserine"),
    ("DLM", "Delamanid"),
    ("EMB", "Ethambutol"),
    ("ETH", "Ethionamide"),
    ("INH", "Isoniazid"),
    ("KAN", "Kanamycin"),
    ("LZD", "Linezolid"),
    ("PMD", "Pretomanid"),
    ("PZA", "Pyrazinamide"),
    ("RIF", "Rifampicin"),
    ("STR", "Streptomycin"),
];

/// The fluoroquinolones are two drugs in the catalogue and one code in a
/// panel.
const FLUOROQUINOLONES: [&str; 2] = ["Levofloxacin", "Moxifloxacin"];

/// Codes that name no drug of the catalogue. `OTHER` is a panel's bucket for
/// markers of no drug, and `PAS` has no graded rows in the third edition, so
/// it is an absence there and not an omission here.
const NO_DRUG: [&str; 2] = ["OTHER", "PAS"];

/// One-letter amino acid codes to the three-letter ones the catalogue writes.
const ONE_TO_THREE: [(char, &str); 21] = [
    ('A', "Ala"), ('C', "Cys"), ('D', "Asp"), ('E', "Glu"), ('F', "Phe"),
    ('G', "Gly"), ('H', "His"), ('I', "Ile"), ('K', "Lys"), ('L', "Leu"),
    ('M', "Met"), ('N', "Asn"), ('P', "Pro"), ('Q', "Gln"), ('R', "Arg"),
    ('S', "Ser"), ('T', "Thr"), ('V', "Val"), ('W', "Trp"), ('Y', "Tyr"),
    ('*', "Ter"),
];

/// What `lof` calls a loss of function, and what the rules call the same
/// thing. A verdict outside this list is not one.
const LOF_VERDICTS: [(&str, &str); 5] = [
    ("frameshift", "frameshift"),
    ("premature_stop", "stop_gained"),
    ("start_lost", "start_lost"),
    ("no_stop_codon", "stop_lost"),
    ("gene_deleted", "feature_ablation"),
];

#[derive(Parser, Debug)]
pub struct Args {
    /// The detail table of a classify or split-fastq run against a resistance
    /// panel.
    #[arg(short = 'm', long)]
    pub markers: String,

    /// The catalogue's master file, which carries the comments the rules are
    /// read from.
    #[arg(short = 'c', long)]
    pub catalogue: String,

    /// The `_lof.tsv` of a lof run over the same genomes.
    #[arg(long)]
    pub lof: Option<String>,

    /// The `_summary.tsv` of the same run. With `--linked`, the assumption is
    /// withdrawn for any genome read as a mixture.
    #[arg(long)]
    pub summary: Option<String>,

    /// A TSV of `gene` and `mutation` from another variant caller, for the
    /// changes a panel does not hold.
    #[arg(long)]
    pub variants: Option<String>,

    /// Treat the variants of one genome as genetically linked. An assumption
    /// about the sample, not a measurement, and wrong for a mixed one.
    #[arg(long)]
    pub linked: bool,

    /// Where to write the table.
    #[arg(short = 'o', long)]
    pub output: String,
}

/// The catalogue's drugs for one panel code, and the parts of it that name no
/// drug anyone here knows.
pub fn drugs_of(code: &str) -> (Vec<String>, Option<String>) {
    let code = code.trim().to_ascii_uppercase();
    if code.is_empty() || NO_DRUG.contains(&code.as_str()) {
        return (Vec::new(), None);
    }
    let (mut named, mut unknown) = (Vec::new(), Vec::new());
    for part in code.split('_') {
        if part == "FQ" {
            named.extend(FLUOROQUINOLONES.iter().map(|d| d.to_string()));
        } else if let Some((_, drug)) = DRUGS.iter().find(|(c, _)| *c == part) {
            named.push(drug.to_string());
        } else if !NO_DRUG.contains(&part) {
            unknown.push(part.to_string());
        }
    }
    (named, (!unknown.is_empty()).then(|| unknown.join("_")))
}

/// Every way the catalogue might write this mutation, best first. The panel's
/// own spelling is always a candidate, so nothing is lost where they agree.
pub fn to_hgvs(mutation: &str) -> Vec<String> {
    let mutation = mutation.trim();
    if mutation.is_empty() {
        return Vec::new();
    }
    if mutation.starts_with("p.") || mutation.starts_with("c.") || mutation.starts_with("n.") {
        return vec![mutation.to_string()];
    }
    let three = |c: char| ONE_TO_THREE.iter().find(|(one, _)| *one == c).map(|(_, t)| *t);
    let mut out: Vec<String> = Vec::new();
    let chars: Vec<char> = mutation.chars().collect();

    // S450L, and W728* which the catalogue writes either way.
    if let Some((first, rest)) = chars.split_first() {
        let digits: String = rest.iter().take_while(|c| c.is_ascii_digit()).collect();
        let tail: String = rest[digits.len()..].iter().collect();
        if !digits.is_empty() {
            if let (Some(from), Some(to)) = (three(*first), tail.chars().next().and_then(three)) {
                if tail.chars().count() == 1 {
                    out.push(format!("p.{from}{digits}{to}"));
                    if tail == "*" {
                        out.push(format!("p.{from}{digits}*"));
                    }
                }
            }
            // A348del, and the same with dup or fs.
            if ["del", "dup", "fs"].contains(&tail.as_str()) {
                if let Some(from) = three(*first) {
                    out.push(format!("p.{from}{digits}{tail}"));
                }
            }
        }
    }
    // Ter741W, where the first code is already the catalogue's.
    let long: String = chars.iter().take(3).collect();
    if out.is_empty() && long.len() == 3 && long.chars().all(|c| c.is_ascii_alphabetic()) {
        let rest: Vec<char> = chars[3..].to_vec();
        let digits: String = rest.iter().take_while(|c| c.is_ascii_digit()).collect();
        let tail: String = rest[digits.len()..].iter().collect();
        if !digits.is_empty() && tail.chars().count() == 1 {
            if let Some(to) = tail.chars().next().and_then(three) {
                out.push(format!("p.{long}{digits}{to}"));
                out.push(format!("p.{long}{digits}{tail}"));
            }
        }
    }
    // Phe425_Gly426del and the like only need their prefix.
    if out.is_empty() && long.len() == 3 && mutation.len() > 3 {
        let after: String = chars[3..].iter().collect();
        if after.starts_with(|c: char| c.is_ascii_digit()) {
            out.push(format!("p.{mutation}"));
        }
    }
    out.push(mutation.to_string());
    out
}

/// One marker a run found, as its detail row carries it.
struct Marker {
    drugs: Vec<String>,
    group: Option<Group>,
    gene: String,
    mutation: String,
}

/// The markers of a run, per genome.
fn read_markers(path: &str) -> AppResult<(BTreeMap<String, Vec<Marker>>, BTreeSet<String>)> {
    let text = read_table(path)?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| AppError::Generic(format!("'{path}' is empty")))?
        .split('\t')
        .collect();
    let at = |name: &str| header.iter().position(|h| h.trim() == name);
    let (Some(genome_at), Some(path_at)) = (at("genome"), at("lineage")) else {
        return Err(AppError::Generic(format!(
            "'{path}' has no `genome` and `lineage` columns, so it is not the detail table of a run"
        )));
    };
    let mut per_genome: BTreeMap<String, Vec<Marker>> = BTreeMap::new();
    let mut unknown: BTreeSet<String> = BTreeSet::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(genome), Some(marker_path)) = (cells.get(genome_at), cells.get(path_at)) else {
            continue;
        };
        let (genome, marker_path) = (genome.trim(), marker_path.trim());
        if genome.is_empty() || marker_path.is_empty() {
            continue;
        }
        let parts: Vec<&str> = marker_path.split(';').map(str::trim).collect();
        if parts.len() < 6 {
            continue;
        }
        let (code, grade, gene, mutation) = (parts[0], parts[3], parts[4], parts[5]);
        let (drugs, missed) = drugs_of(code);
        if let Some(missed) = missed {
            unknown.insert(missed);
        }
        if drugs.is_empty() {
            continue;
        }
        per_genome.entry(genome.to_string()).or_default().push(Marker {
            drugs,
            group: Group::parse(grade),
            gene: gene.to_string(),
            mutation: mutation.to_string(),
        });
    }
    Ok((per_genome, unknown))
}

/// The genes a lof run read as broken, per genome.
fn read_lof(path: &str) -> AppResult<BTreeMap<String, Vec<(String, String, String)>>> {
    let text = read_table(path)?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| AppError::Generic(format!("'{path}' is empty")))?
        .split('\t')
        .collect();
    let at = |name: &str| header.iter().position(|h| h.trim() == name);
    let (Some(genome_at), Some(gene_at), Some(verdict_at)) =
        (at("genome"), at("gene"), at("verdict"))
    else {
        return Err(AppError::Generic(format!(
            "'{path}' needs the columns genome, gene and verdict"
        )));
    };
    let mut per_genome: BTreeMap<String, Vec<(String, String, String)>> = BTreeMap::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(genome), Some(gene), Some(verdict)) =
            (cells.get(genome_at), cells.get(gene_at), cells.get(verdict_at))
        else {
            continue;
        };
        let verdict = verdict.trim();
        let Some((_, effect)) = LOF_VERDICTS.iter().find(|(v, _)| *v == verdict) else {
            continue;
        };
        per_genome.entry(genome.trim().to_string()).or_default().push((
            gene.trim().to_string(),
            verdict.to_string(),
            effect.to_string(),
        ));
    }
    Ok(per_genome)
}

/// The genomes a run did not read as one strain.
fn read_mixed(path: &str) -> AppResult<BTreeSet<String>> {
    let text = read_table(path)?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| AppError::Generic(format!("'{path}' is empty")))?
        .split('\t')
        .collect();
    let at = |name: &str| header.iter().position(|h| h.trim() == name);
    let (Some(genome_at), Some(mixture_at)) = (at("genome"), at("mixture")) else {
        return Ok(BTreeSet::new());
    };
    let mut mixed = BTreeSet::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(genome), Some(verdict)) = (cells.get(genome_at), cells.get(mixture_at)) else {
            continue;
        };
        let verdict = verdict.trim();
        if !verdict.is_empty() && verdict != "single_lineage" && verdict != "clonal" {
            mixed.insert(genome.trim().to_string());
        }
    }
    Ok(mixed)
}

/// Variants from another caller: `gene` and `mutation`, optionally `genome`,
/// `effect` and `phase`.
fn read_variants(path: &str) -> AppResult<BTreeMap<String, Vec<Variant>>> {
    let text = read_table(path)?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| AppError::Generic(format!("'{path}' is empty")))?
        .split('\t')
        .collect();
    let at = |name: &str| header.iter().position(|h| h.trim() == name);
    let (Some(gene_at), Some(mutation_at)) = (at("gene"), at("mutation")) else {
        return Err(AppError::Generic(format!(
            "'{path}' needs the columns gene and mutation"
        )));
    };
    let mut per_genome: BTreeMap<String, Vec<Variant>> = BTreeMap::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(gene), Some(mutation)) = (cells.get(gene_at), cells.get(mutation_at)) else {
            continue;
        };
        let cell = |column: Option<usize>| {
            column
                .and_then(|i| cells.get(i))
                .map(|c| c.trim())
                .filter(|c| !c.is_empty())
        };
        let mut variant = Variant::new(gene.trim(), mutation.trim());
        if let Some(effect) = cell(at("effect")) {
            variant = variant.with_effect(effect);
        }
        variant = variant.with_phase(cell(at("phase")));
        per_genome
            .entry(cell(at("genome")).unwrap_or_default().to_string())
            .or_default()
            .push(variant);
    }
    Ok(per_genome)
}

fn read_table(path: &str) -> AppResult<String> {
    std::fs::read_to_string(path)
        .map_err(|e| AppError::Generic(format!("could not read '{path}': {e}")))
}

/// The variants of one genome, and the grades its own run read off the panel.
fn variants_of(
    markers: &[Marker],
    broken: &[(String, String, String)],
    cat: &Catalogue,
    phase: Option<&str>,
) -> (Vec<Variant>, HashMap<(String, String), Group>) {
    let mut variants: Vec<Variant> = Vec::new();
    let mut listed: HashMap<(String, String), Group> = HashMap::new();
    for marker in markers {
        let spellings = to_hgvs(&marker.mutation);
        // The spelling the catalogue knows, so a rule that reads the mutation
        // reads one it can parse; failing that, the panel's own.
        let spelling = spellings
            .iter()
            .find(|form| {
                marker
                    .drugs
                    .iter()
                    .any(|drug| cat.knows(drug, &format!("{}_{}", marker.gene, form)))
            })
            .cloned()
            .unwrap_or_else(|| spellings.first().cloned().unwrap_or_default());
        let variant = Variant::new(&marker.gene, &spelling).with_phase(phase);
        if let Some(group) = marker.group {
            for drug in &marker.drugs {
                listed.insert((drug.clone(), variant.name()), group);
            }
        }
        variants.push(variant);
    }
    for (gene, verdict, effect) in broken {
        // `lof` reads a gene, not a change, so the variant stands for "this
        // gene lost its function" and carries the effect the rule looks for.
        variants.push(Variant::new(gene, verdict).with_effect(effect).with_phase(phase));
    }
    (variants, listed)
}

pub fn run(args: Args) -> AppResult<()> {
    if args.output == args.markers
        || Some(&args.output) == args.lof.as_ref()
        || Some(&args.output) == args.summary.as_ref()
        || Some(&args.output) == args.variants.as_ref()
    {
        return Err(AppError::Generic(format!(
            "The output '{}' is one of the inputs. Writing it would destroy that input; \
             choose another output name.",
            args.output
        )));
    }
    info!("▶ Reading the catalogue...");
    let cat = Catalogue::load(&args.catalogue)?;
    info!("  {} drugs, with their rules read from the comments.", cat.drugs.len());

    let (markers, unknown) = read_markers(&args.markers)?;
    for code in &unknown {
        warn!("  ⚠️ the panel's drug code {code} names no drug of the catalogue; its markers are left out");
    }
    let broken = match &args.lof {
        Some(path) => read_lof(path)?,
        None => BTreeMap::new(),
    };
    let mixed = match &args.summary {
        Some(path) => read_mixed(path)?,
        None => BTreeSet::new(),
    };
    let mut extra = match &args.variants {
        Some(path) => read_variants(path)?,
        None => BTreeMap::new(),
    };
    // Variants with no genome of their own belong to every genome of the run,
    // which is what one sample at a time looks like.
    let loose = extra.remove("").unwrap_or_default();

    let mut genomes: BTreeSet<String> = BTreeSet::new();
    genomes.extend(markers.keys().cloned());
    genomes.extend(broken.keys().cloned());
    genomes.extend(extra.keys().cloned());
    if genomes.is_empty() && !loose.is_empty() {
        genomes.insert(String::new());
    }

    let file = File::create(&args.output)
        .map_err(|e| AppError::Generic(format!("could not write '{}': {e}", args.output)))?;
    let mut out = BufWriter::new(file);
    writeln!(out, "genome\tdrug\tgroup\tresistant\tlevel\tevidence\trules")?;

    let (mut rows, mut resistant_rows) = (0usize, 0usize);
    for genome in &genomes {
        let assume = args.linked && !mixed.contains(genome);
        let phase = assume.then_some(genome.as_str());
        let (mut variants, listed) = variants_of(
            markers.get(genome).map(Vec::as_slice).unwrap_or_default(),
            broken.get(genome).map(Vec::as_slice).unwrap_or_default(),
            &cat,
            phase,
        );
        for variant in extra.get(genome).into_iter().flatten().chain(loose.iter()) {
            let mut variant = variant.clone();
            if variant.phase.is_none() {
                variant = variant.with_phase(phase);
            }
            variants.push(variant);
        }
        // With no panel grades of our own, which is a run of nothing but
        // `--variants`, the catalogue answers on its own terms.
        let calls = if listed.is_empty() {
            cat.interpret(&variants)
        } else {
            cat.interpret_with(&variants, &listed)
        };
        for (drug, call) in calls {
            let Some(group) = call.group else { continue };
            let mut rules = call.rules.clone();
            if assume && !rules.is_empty() {
                rules.push("linkage assumed: one chromosome per genome".to_string());
            }
            writeln!(
                out,
                "{genome}\t{drug}\t{group}\t{}\t{}\t{}\t{}",
                if call.resistant() { "yes" } else { "no" },
                call.level.map(|l| l.to_string()).unwrap_or_default(),
                call.evidence.join(" "),
                rules.join("; "),
            )?;
            rows += 1;
            if call.resistant() {
                resistant_rows += 1;
            }
        }
    }
    out.flush()?;
    info!(
        "✅ {rows} drug calls over {} genomes, {resistant_rows} of them resistance. Written to {}",
        genomes.len(),
        args.output
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_drug_codes_of_a_panel_are_the_catalogues_drugs() {
        assert_eq!(drugs_of("RIF"), (vec!["Rifampicin".to_string()], None));
        assert_eq!(
            drugs_of("BDQ_CFZ"),
            (vec!["Bedaquiline".to_string(), "Clofazimine".to_string()], None)
        );
        assert_eq!(
            drugs_of("AMI_KAN_CAP"),
            (
                vec!["Amikacin".to_string(), "Kanamycin".to_string(), "Capreomycin".to_string()],
                None
            )
        );
        assert_eq!(
            drugs_of("FQ"),
            (vec!["Levofloxacin".to_string(), "Moxifloxacin".to_string()], None)
        );
        assert_eq!(drugs_of("OTHER"), (Vec::new(), None));
        // A code nobody mapped is reported, never guessed into a drug.
        assert_eq!(drugs_of("XYZ"), (Vec::new(), Some("XYZ".to_string())));
    }

    #[test]
    fn a_panels_mutation_is_offered_the_way_the_catalogue_writes_it() {
        assert_eq!(to_hgvs("S450L")[0], "p.Ser450Leu");
        assert_eq!(to_hgvs("W728*")[..2], ["p.Trp728Ter", "p.Trp728*"]);
        assert_eq!(to_hgvs("A348del")[0], "p.Ala348del");
        assert_eq!(to_hgvs("Ter741W")[0], "p.Ter741Trp");
        assert_eq!(to_hgvs("Phe425_Gly426del")[0], "p.Phe425_Gly426del");
        assert_eq!(to_hgvs("c.-15C>T"), vec!["c.-15C>T".to_string()]);
        // Whatever happens, the panel's own spelling is still a candidate.
        assert_eq!(to_hgvs("S450L").last().unwrap(), "S450L");
    }

    #[test]
    fn a_lof_verdict_that_is_not_a_loss_of_function_is_not_one() {
        let broken: Vec<&str> = LOF_VERDICTS.iter().map(|(v, _)| *v).collect();
        assert!(broken.contains(&"frameshift") && broken.contains(&"gene_deleted"));
        assert!(!broken.contains(&"no_length_change"));
        assert!(!broken.contains(&"undetermined"));
        assert!(!broken.contains(&"in_frame_indel"));
    }
}
