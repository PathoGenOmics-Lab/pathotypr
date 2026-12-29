---
title: `interpret`
lead: Answers per drug. It takes what a run found, markers and broken genes, and applies the part of the WHO catalogue that is a rule rather than a row: the loss-of-function rule, the RRDR, epistasis, the katG plus ahpC link, the level of resistance and the drugs that inherit another drug's grades.
---
```bash
pathotypr interpret \
  -m run.tsv \
  --lof run_lof.tsv \
  -c WHO-2026.3rd-eng_catalogue_master_file.txt \
  -o resistance.tsv
```

:::note It is not in a release yet.
`interpret` is newer than the published version. [Build it from the source
code](/installation/#source) to have it.
:::

## Why a panel is not the answer {#why}

A marker panel answers the first question of Figure 1 of the catalogue and
nothing more: is this variant listed, and in which group. The rest of the
figure cannot be written as a marker row, because it asks about the gene, about
the sample, or about two variants at once.

| What the catalogue asks | Why no row can carry it |
|---|---|
| Did a gene lose its function? | The grade is on the gene, not on the change. [`lof`](/lof/) reads it |
| Is the change in the RRDR of *rpoB*? | A window of codons, not a list of variants |
| Which species is this? | *M. bovis* BCG and *M. canettii* are resistant to drugs before any grade is read |
| Does one variant silence another? | Epistasis takes two variants, and their linkage |
| Is this *katG* variant linked to a compensatory *ahpC* one? | Two variants again, and it raises a group |
| High level or low? | A property of the gene or of the comment, not of the panel |
| What about rifapentine? | It has no data of its own and takes rifampicin's grades |

So [`classify`](/classify/) answers `Resistant: RIF,INH` and leaves the rest to
a reader. This takes that table and answers the question the catalogue is for.

Almost none of the rules are written in pathotypr. The genes with a
loss-of-function rule come from the `<gene>_LoF` rows of the catalogue, and the
epistasis pairs, the *ahpC* link and the level come from the WHO comment on
each row. Three things are written down because the report states them in prose
and no column carries them: the RRDR window, the drugs that inherit, and the
species markers.

## What you need {#inputs}

- **The detail table of a run**, `<prefix>.tsv` from [`classify`](/classify/)
  or [`split-fastq`](/split-fastq/) against a resistance panel.
- **The catalogue's master file**, which carries the comments. The panel does
  not: it holds the grade of each variant and nothing else, and the comments
  are where most of the rules live.
- **Optionally the `_lof.tsv`** of a [`lof`](/lof/) run over the same genomes,
  which is what brings the loss-of-function rule into the answer.

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-m`, `--markers` | needed | The detail table of a classify or split-fastq run |
| `-c`, `--catalogue` | needed | The catalogue's master file |
| `--lof` | none | The `_lof.tsv` of a lof run over the same genomes |
| `--summary` | none | The `_summary.tsv` of the same run, for the mixture check below |
| `--variants` | none | A TSV of `gene` and `mutation` from another caller |
| `--linked` | off | Treat the variants of one genome as genetically linked |
| `-o`, `--output` | needed | Where to write the table |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## What you get {#outputs}

One row per genome and per drug the catalogue has something to say about:

| Column | What it says |
|---|---|
| `genome`, `drug` | which sample, and which drug of the catalogue |
| `group` | the WHO confidence group, 1 to 5 |
| `resistant` | `yes` for groups 1 and 2, which is what resistance means here |
| `level` | `high` or `low`, where the catalogue stratifies it |
| `evidence` | the variants behind the call, each naming the rule that graded it |
| `rules` | the rules that fired, in the order of Figure 1 |

Measured on one real assembly with one base deleted in each of the 13 genes
that carry the rule, `classify` alone answers `Resistant: BDQ_CFZ`, one drug
pair. With `--lof` it answers ten drugs, each naming the gene and the rule:
bedaquiline, capreomycin, clofazimine, delamanid, ethionamide, isoniazid at
high level, pretomanid, prothionamide, pyrazinamide and streptomycin.

## Three things between a panel and the catalogue {#between}

**The drug names.** A panel writes `RIF` and the catalogue `Rifampicin`, and
some panel codes name several drugs, `BDQ_CFZ`. A code the map does not hold is
reported on the log and its markers are left out, never guessed into a drug.

**The mutation names.** A panel writes a protein change as `S450L` and the
catalogue as `p.Ser450Leu`. Measured on the third edition panel, 16,785 of its
33,861 marker names are in the catalogue unchanged, and translating the rest
takes it to 33,452, which is 98.8%. It only matters for the rules: the grade of
a variant the panel lists is taken from the run's own row, so a name this
cannot translate still keeps its grade. What it loses is its chance to be
judged by a rule.

**Genetic linkage.** The *katG* plus *ahpC* link and epistasis both need two
variants to sit on one chromosome, and pathotypr phases nothing. By default no
variant carries a phase, so neither rule fires. That is the reading of Question
13 of the report, which says epistasis has to be established before it is acted
on, and it cuts both ways: an unphased *mmpL5* loss of function silences
nothing either.

`--linked` says the variants of one genome are on one chromosome, which is what
co-occurrence means in a clonal isolate and how most pipelines read it. It is
off by default because it is an assumption about the sample and not a
measurement, and it is wrong for a sample holding two strains. Give
`--summary` with it and the assumption is withdrawn for any genome the run
read as a mixture, which is the one case that makes it unsafe. Every call that
used it says so in its `rules` column.

## What it cannot reach {#limits}

:::warn The RRDR rule does not fire on a panel's markers.
It is for a change the catalogue does not list, and every marker of a panel is
listed by construction. `--variants` takes a TSV of `gene` and `mutation` from
another caller for the rest of the genome, and the rule fires on those.
:::

- **It reads variants, not reads.** Whether a variant is called at all, and at
  what frequency, happens upstream. The report warns that a sequencing artefact
  can trigger the loss-of-function rule wrongly, and that is upstream too.
- **One sample at a time, by genome.** There is no reading across samples.
- **The catalogue's master file is needed.** A marker panel carries grades and
  not comments, and most of the rules are in the comments.
