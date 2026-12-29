---
title: `match`
lead: Finds which of your genomes is the closest to the reads. It is useful to choose a reference, or to check that a sample is what you think.
---
```bash
pathotypr match \
  -i sample_R1.fastq.gz sample_R2.fastq.gz \
  -r genomes.fasta \
  -o match.tsv
```

## What you need {#inputs}

- **Your reads**, in FASTQ. An assembly in FASTA works too.
- **The candidate genomes**, all in one FASTA. Each record is one candidate, so they must be complete genomes and not contigs.

There are no markers and no positions, so it works with any organism.

:::warn All the reads are one sample.
Even with a list, `match` puts all the files together and gives one answer. For several samples, run it once for each.
:::

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-r`, `--references` | needed | FASTA with the candidate genomes |
| `-i`, `--input` | one of the two | FASTQ files |
| `-l`, `--input-list` | one of the two | List of FASTQ files |
| `-o`, `--output` | screen | The table to write |
| `-k`, `--kmer-size` | `31` | Length of the k-mers, from 1 to 31 |
| `--min-kmer-count` | `1` | Leaves out the k-mers seen fewer times than this. `1` keeps all |
| `--excel` | off | Writes an Excel file too. It needs `-o` |
| `--paired` | off | Takes the files two by two. The answer does not change |
| `--no-auto-paired` | off | Does not look for pairs. The answer does not change |
| `-t`, `--threads` | all | Processors to use. Fewer threads need less memory |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

The options `--early-stop-confidence`, `--early-stop-min-kmers` and `--strict-percentages` still exist so that old scripts work, but they do nothing.

## What you get {#outputs}

One row, with the best candidate:

{{table match}}

The score is the share of the k-mers of the reads that the genome has. These are the scores of the three candidates:

{{figure scores|`sample_B` is an invented L4 genome. `match` writes only the best one.}}

- **Close to 1:** the genome has almost everything that is in the reads.
- **Low:** none of your candidates is close, or the reads have DNA from something else. Sequencing errors also lower it.
- **`0.0000`:** there is nothing in common. The name in the row is only the first candidate.

:::warn With little coverage, keep `--min-kmer-count` at 1.
When most k-mers are seen once, leaving those out removes the evidence. In a test with 0.15x of coverage, the right genome got 1.0000 and one that was 250 SNPs away got 0.9990.
:::

## Memory {#memory}

`match` is the command that needs most memory: 4.6 GB with one million reads and 20 genomes. The candidates are read in groups, one for each thread and at least 4, so more candidates take more time but not more memory. For less memory, use fewer threads:

```bash
pathotypr match \
  -i sample.fastq.gz \
  -r genomes.fasta \
  -o match.tsv \
  --threads 4
```
