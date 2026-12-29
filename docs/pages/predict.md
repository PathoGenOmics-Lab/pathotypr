---
title: `predict`
lead: Gives the lineage of a genome with a trained model. It needs no panel and no reference.
---
```bash
pathotypr predict \
  -i sample.fasta \
  -m pathotypr_rf_model_v1.0.2.pathotypr \
  -o predictions.tsv
```

## What you need {#inputs}

- **Your genomes**, in one FASTA. Each record gets its own answer, so join the contigs of a draft assembly first.
- **A model**, from [train](/train/) or the one for the *M. tuberculosis* complex on [Zenodo](https://doi.org/10.5281/zenodo.19210043). That one learned from 398 complete genomes.

The length of the k-mers is saved in the model, so you do not choose it here.

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-i`, `--input` | needed | FASTA with your genomes. It can be compressed with gzip |
| `-m`, `--model` | needed | The model |
| `-o`, `--output` | needed | The table to write |
| `--excel` | off | Writes an Excel file too |
| `-t`, `--threads` | all | Processors to use |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## What you get {#outputs}

{{table predictions}}

The model has 100 trees and each one votes. These are the votes for `sample_C`:

{{figure votes|`Confidence` is the share of the trees that say the same. `Confidence_Margin` is the distance to the second lineage.}}

`Undetermined` means that the sequence had no k-mer to read. Here `masked_1` is all N.

:::warn The model always gives one of the lineages it knows.
If your genome is from another one, the answer is the closest lineage, usually with a low confidence and a low margin. Look at both, and at `Kmers_Used`. A confidence of 0.97 means that 97 of 100 trees agree. It is not a probability of being right.
:::

## predict or classify {#or-classify}

[classify](/classify/) shows which markers the genome has, so you can check the answer, and it also reads resistance. `predict` looks at the whole genome and needs only the model. If both agree, you can trust the answer more.
