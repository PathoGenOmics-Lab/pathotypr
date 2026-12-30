---
title: `split-fastq`
lead: Reads the markers straight from the reads. There is no assembly and no alignment, and the memory stays at about 26 MB.
---
```bash
pathotypr split-fastq \
  -i sample_R1.fastq.gz sample_R2.fastq.gz \
  -m pathotypr_lineage_markers_v1.0.2.tsv \
  -r MTB_ancestor_reference.fasta \
  -o lineage
```

## What you need {#inputs}

- **A panel of markers**, the same as for [classify](/classify/). Insertions and deletions are skipped here, because short reads do not read them well.
- **The reference** that gives the positions to the panel, with a single record.
- **Your reads**, in FASTQ. They can be compressed with gzip.

### Paired files {#paired}

Two files are a pair when their names are the same except for one of these endings:

| Ending | Example |
|---|---|
| `_R1` and `_R2` | `sample_R1.fastq.gz`, `sample_R2.fastq.gz` |
| `_R1_001` and `_R2_001` | `sample_R1_001.fastq.gz`, `sample_R2_001.fastq.gz` |
| `_1` and `_2` | `sample_1.fastq.gz`, `sample_2.fastq.gz` |
| `.1` and `.2` | `sample.1.fastq.gz`, `sample.2.fastq.gz` |

If your names are different, write a list. It is also the best way to run many samples:

```text
sample_1	reads/a_forward.fq.gz	reads/a_reverse.fq.gz
sample_2	reads/b.fq.gz
```

```bash
pathotypr split-fastq -l reads.tsv -m panel.tsv -r reference.fasta -o run
```

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-m`, `--markers` | needed | The panel |
| `-r`, `--reference` | needed | The reference, with a single record |
| `-i`, `--input` | one of the two | FASTQ files |
| `-l`, `--input-list` | one of the two | List of samples |
| `-o`, `--output-prefix` | `split` | How the names of the results start |
| `--min-depth` | `10` | The fewest reads to decide about a marker |
| `--min-alt-percent` | `95` | The share of the reads that must have the change |
| `--nested-classification` | off | Gives the deepest sublineage with support, and not only the main lineage |
| `--paired` | off | Takes the files two by two, in the order you write them |
| `--no-auto-paired` | off | Each file is a sample of its own |
| `--no-anchor-rescue` | off | Does not use the anchors. It is faster and leaves more markers without an answer |
| `--whole-genome-mixture` | off | Looks for two strains over every position of the reference, and not only where the panel has a marker. Needs a lineage panel |
| `-k`, `--kmer-size` | `31` | Length of the k-mers, from 1 to 31. An odd number puts the change in the centre |
| `--excel` | off | Writes Excel files too |
| `-t`, `--threads` | all | Processors to use |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## 10 reads and 95% {#thresholds}

These two numbers decide each marker, so think about them before you run.

- **`--min-depth 10`**: with fewer reads the marker is undetermined. Use a lower number if you have little coverage.
- **`--min-alt-percent 95`**: with a lower share the marker is absent. A change in 60% of the reads is not called. Use a lower number if you look for resistance in part of the bacteria, and expect some sequencing errors with it.

You do not need to change them to find [two strains in a sample](/output-files/#mixture-columns). That is measured apart.

## How a marker is decided {#states}

{{figure flow-reads|How each marker is decided. [Try it with real cases](/#marker)}}

If another change close to the marker hides its k-mers, pathotypr reads the FASTQ again and looks for the anchors, the 30 bases on each side. Only anchors that occur once in the reference are used.

"Read by a neighbour" means that another marker in the same place has reads. Those reads cover this marker too, and they do not have its change.

## What you get {#outputs}

| File | What it has |
|---|---|
| `lineage_summary.tsv` | One row for each sample, with the answer |
| `lineage_<sample>_mutations.tsv` | The markers that are present, with their reads |
| `lineage_<sample>_undetermined.tsv` | The markers that could not be read, with the reason |

{{table reads_sample_B_mutations only=pos,ref_allele,alt_allele,ref_count,alt_count,alt_fraction,lineage_path,evidence}}

The first marker was read by its left anchor, with 22 reads. All the columns are in [Files you get](/output-files/#split-fastq).

:::warn With a resistance panel, look at the undetermined markers.
A drug with no marker found, and with markers that could not be read, is not shown to be susceptible.
:::


## Two strains the panel cannot see {#whole-genome-mixture}

A panel finds a mixture only where the two strains carry different alleles at
one of its markers. Two strains of the same sublineage carry the same markers,
so the panel reads them as one and says `single_lineage`, with a `panel_reach`
that shows how little chance it had.

`--whole-genome-mixture` asks the same question of every position of the
reference. It costs a second pass over the reads, so you add it when a run
needs it: it is **off unless you pass it**, and it takes no value, so there is
nothing to turn off. The desktop app is the other way round, where **Mixture
beyond the panel** is a box that starts ticked.

It reads a **lineage panel** only. Against a resistance catalogue there is no
lineage for a second strain to belong to, so the scan does not run; the run
says so on the log rather than leaving you to wonder why nothing appeared.

It aligns nothing. A read carrying a change in the middle of a window gives the
reference's k-mer for that window with its middle base swapped, so putting the
base back finds the locus. Four things keep the answer from being noise:

- Only windows the reference holds **once** are read. One it holds twice pools
  the reads of two places, which is two alleles at one locus by construction.
- The base in the middle, the one that decides the locus, has to be called at
  Phred 20 or better. A read with no quality at all decides nothing.
- A locus has to be read at `--min-depth`, and at most **1.25 times the
  sample's own median depth**. Above that the window is there twice, however
  pure the sample.
- The minor allele has to hold at least 5% of the locus, and 5 reads of it.

A sample is called mixed at **250 loci or more**. Measured on mixtures made in
the laboratory from two clinical isolates each, and on the pure strains they
came from: 343, 352, 559, 1169 and 2073 loci against 138 and 142.

The k-mer has to have a middle base, so this needs an odd `--kmer-size`: with
an even one the reads of the minus strand place their allele one base along,
and the run is refused rather than reporting twice the loci at half the share.

:::warn It says there are two strains, not which ones.
The mixtures it finds and the panel cannot are the ones where no marker tells
the strains apart, so there is nothing left to name the second one with. It
carries no mapping quality either, and masks no gene family by name, which is
what a tool built for this does.
:::

The loci themselves are written to `lineage_<sample>_two_allele_loci.tsv`, one
row per position read with two alleles, counted or not, so the number in the
summary can be checked.
