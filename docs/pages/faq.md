---
title: Questions
lead: The ones that come up most often. If yours is not here, ask on [GitHub](https://github.com/PathoGenOmics-Lab/pathotypr/issues).
---
## Choosing a command {#choosing}

?? Which command do I need?
  - You have an assembly: [classify](/classify/).
  - You have reads: [split-fastq](/split-fastq/).
  - You want the lineage without a panel: [predict](/predict/), with a model.
  - You want your own model: [train](/train/).
  - You want to know which genome is the closest: [match](/match/).
  - You want to know if a gene lost its function: [lof](/lof/).

  You can also [write your command](/#start) with two clicks.

?? Can I use it with another organism?
  Yes, with your own [marker panel](/marker_format/) or your own [model](/train/). Nothing in the program is only for tuberculosis.

  But it was only validated with the *M. tuberculosis* complex. With another organism, compare the answers with genomes you know well before you use them.

?? Why are classify and predict different for the same genome?
  `classify` reads chosen markers, and `predict` looks at the whole genome with a model. If the genome is of a lineage that the model does not know, `predict` still gives the closest one. Look at its confidence and at the markers of `classify`.

## Results that look odd {#odd}

?? The lineage is not very precise
  Add `--nested-classification`. Without it, the answer is the level with most markers, and that is usually the main lineage.

?? What is an undetermined marker?
  One that could not be read. The part may be missing, have too few reads, or have another change next to it. It is not the same as absent. The [reason](/output-files/#undetermined) is in the table of undetermined markers.

?? The answer is `Unclassified`
  No lineage has a marker present. Check these things:

  1. The reference is the one of the panel. For the panels of the *M. tuberculosis* complex it is the ancestor, not H37Rv.
  2. The coverage is enough. With `split-fastq` a marker needs 10 reads.
  3. The sample is not a mixture. When two strains are half and half, no marker gets to 95%. Look at the column `mixture`.
  4. The sample is of the organism you expect.

?? Does "No resistance markers found" mean susceptible?
  No. It means that no marker of grade 1 or 2 was found. Look at `undetermined:count` to know which drugs had markers that could not be read.

?? How do I know if there are two strains?
  Look at `mixture` and `mixture_evidence`, the last two columns of the summary. [How to read them](/output-files/#mixture-columns).

?? My summary has no `mixture` column
  You have version 1.0.3 or an older one. Build it [from source](/installation/#source) or wait for the next release.

?? predict gives a lineage with low confidence
  The genome may be of a lineage that is not in the model, or have few k-mers. Look at `Confidence_Margin` and `Kmers_Used`.

## Files {#files}

?? I have a draft assembly with many contigs
  - With `classify`, use a [list](/input-formats/#genome-list). All the contigs of a file count as one sample.
  - With `predict` and `train`, join the contigs in one record first. If not, each contig is a sequence of its own.

?? My two files of reads were not paired
  Their names do not end in one of the [known ways](/split-fastq/#paired). Use a [list](/input-formats/#read-list), or `--paired` to take them two by two in the order you write them.

?? I get "contains multiple records; provide a single-record FASTA"
  The reference has more than one sequence. Leave only the chromosome.

?? I get "k-mer size must be between 1 and 31"
  Use a number from 1 to 31. With `predict` you do not choose it, because it is saved in the model.

?? How do I get Excel files?
  Add `--excel`. The tables with tabs are written too. `train` does not have this option.

## Running it {#running}

?? The computer says that the app is from an unknown developer
  It is normal the first time, because the app is not signed. [What to click](/installation/#first-launch).

?? It uses too much memory
  It is almost always `match`. Use fewer threads, for example `--threads 4`. [Why](/match/#memory).

?? I want to see what it is doing
  Add `-v`, or `-vv` for even more. It works with all the commands.

?? The model was made with another version
  If only the version of pathotypr is different, you get a warning and it works. If the format of the model changed, it stops, and you have to train the model again.

?? How do I write down the version I used?
  Run `pathotypr --version` and keep it with your results. The tables do not have it inside. Keep also the version of the panel, which is in the name of its file.
