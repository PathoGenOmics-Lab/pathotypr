---
title: `train`
lead: Learns the lineages from genomes you already know, and saves a model for [predict](/predict/).
---
```bash
pathotypr train -i labelled_genomes.fasta -o model.pathotypr.zst
```

## What you need {#inputs}

One FASTA with all the genomes. The first word of each name is the lineage:

```text
>L2.2 sample_A
ACGTACGT...
>L4.9 sample_B
ACGTACGT...
```

- There must be at least two different lineages.
- Aim for 10 genomes or more of each one. With one or two, the model learns almost nothing about that lineage.
- Each record is one genome. Join the contigs of a draft assembly first.

:::note `L4` and `L4.1` are two different names for train.
It does not know that one is inside the other. Write the names at the level you want to predict.
:::

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-i`, `--input` | needed | FASTA with the lineage as the first word of each name |
| `-o`, `--output` | needed | Where to save the model |
| `-k`, `--kmer-size` | `21` | Length of the k-mers, from 1 to 31 |
| `-s`, `--test-split` | `0.2` | Share of the genomes kept apart to measure the accuracy. `0` keeps none |
| `--cv-folds` | off | Measures the accuracy with cross-validation, in this number of parts |
| `--max-depth` | `20` | The most levels a tree can have |
| `--min-samples-leaf` | `1` | The fewest genomes at the end of a branch. A high number makes trees too simple to separate small lineages |
| `-t`, `--threads` | all | Processors to use |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## How good is the model {#accuracy}

pathotypr prints two numbers when it ends. They are on the screen, not in a file.

- **The accuracy with genomes kept apart.** A model learns from 80% of the genomes and is tested with the other 20%. With `--cv-folds 5` this is done five times, so every genome is tested once. Use it when you have few genomes.
- **The out-of-bag accuracy.** Each tree learns from a random draw that leaves out about 37% of the genomes. Those test the tree.

The model that is saved always learns from all the genomes.

:::switch
=== Few genomes
```bash
pathotypr train \
  -i labelled_genomes.fasta \
  -o model.pathotypr.zst \
  --cv-folds 5
```

=== Longer k-mers
```bash
pathotypr train \
  -i labelled_genomes.fasta \
  -o model.pathotypr.zst \
  --kmer-size 31 \
  --threads 8
```
:::

The same genomes and the same options always give the same model.

## What you get {#outputs}

| File | What it has |
|---|---|
| `model.pathotypr.zst` | The model |
| `model.pathotypr.importance.tsv` | The 500 boxes of k-mers that the trees used most |
| `model.pathotypr.importance.coords.tsv` | Where those k-mers are in your genomes |

The columns are in [Files you get](/output-files/#train). A box has all the k-mers that end in the same ten bases, so the list shows candidates and not the exact k-mer that a tree used. [Why it is like that](/algorithms/#boxes).
