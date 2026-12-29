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
