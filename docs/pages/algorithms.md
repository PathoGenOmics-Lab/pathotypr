---
title: How it works
lead: pathotypr cuts the DNA into short words, the k-mers, and looks them up. This page shows what each command does with them, in the order of the [metro map](/#map).
---
## One idea for the five commands {#kmers}

A k-mer is a piece of DNA of a fixed length, for example 31 bases. To know if a genome has a change, pathotypr does not line up the genome with the reference. It asks if the k-mer with the change is there, and if the k-mer without it is there.

{{figure kmers|The two k-mers of an invented marker. They only differ in the base of the centre.}}

DNA has two strands, so pathotypr always looks at both.

## Boxes: a genome becomes a list of numbers {#boxes}

This is for [train](/train/) and [predict](/predict/). A genome of tuberculosis has 4.4 million k-mers, and the trees need a short list of numbers. So pathotypr puts each k-mer in one of 1,048,576 boxes and counts how many fall in each one.

{{figure boxes|The box of a k-mer is given by its last ten bases.}}

There is one box for each word of ten bases. Two k-mers with the same last ten bases share a box, whatever their length. With 21-base k-mers, H37Rv fills 652,008 boxes, 62% of them.

Sharing boxes did not cost any correct answer in our tests. We compared these boxes with one box for each k-mer, in simulated genomes:

| Lineages in the test | Correct with these boxes | Correct with a box for each k-mer |
|---|---|---|
| L1 to L7 and A4 | 32 of 32 | 32 of 32 |
| L4.1 to L4.9 | 36 of 36 | 36 of 36 |
| A4.1 to A4.8 | 32 of 32 | 32 of 32 |

The separate boxes gave clearer votes in the last group, with a mean margin of 0.61 against 0.50, but training took twice as long.

## The forest: 100 trees learn from the boxes {#forest}

A tree is a list of questions such as "does box 355,068 have more than one k-mer?". Each answer goes to another question, and the last one gives a lineage.

1. Each of the 100 trees gets its own random draw of the genomes. About 63% of them are in the draw.
2. At each question, the tree looks at a random group of boxes and takes the one that separates the lineages best.
3. It stops when all the genomes of a branch are of the same lineage, or at 20 levels.
4. The genomes that were not in the draw test the tree. This is the out-of-bag accuracy.

The random numbers always start from the same seed, so the same genomes give the same model.

## The votes {#votes}

[predict](/predict/) puts the new genome in the same boxes and asks the 100 trees.

{{figure votes|The votes of the 100 trees for the invented genome `sample_C`.}}

- **Confidence** is the votes of the first lineage divided by 100.
- **Margin** is the distance between the first lineage and the second.

There is no vote for "none of them". That is why a lineage that was not in the training gets the name of another one.

## A marker in an assembly {#marker}

This is for [classify](/classify/). Each marker has two k-mers and two anchors. The anchors are the 30 bases on each side. If an anchor is in the genome, the next base is the marker.

{{figure flow-assembly|The anchors go first, because they read the base whatever happens on the other side.}}

An anchor is used only if it is once in the reference and once in the genome. If the two anchors read different bases, the marker is undetermined.

Here nothing of the marker is left, because the assembly lost this part:

{{figure lost|The marker of L4.9 at 2,105 in the invented `sample_C`.}}

[Follow these cases step by step](/#marker).

## A marker in the reads {#reads}

This is for [split-fastq](/split-fastq/). The reads go through in groups of 8,192, and only the counts are kept. That is why the memory does not grow.

1. A quick filter throws away the k-mers that are not in the panel, which are almost all of them.
2. The others are looked up in the panel, and the count of that marker goes up by one.
3. With 10 reads or more, the share of reads decides.
4. With fewer, the FASTQ is read again to look for the anchors of the markers that have no answer yet.

{{figure flow-reads|Here the k-mers go first, and the anchors rescue what they missed.}}

A read that covers the whole marker has both anchors. So the reads of the two sides are not added. The side with more reads answers, and the other one has to agree if it has 10 reads or more.

## The lineage, and a second one {#lineage}

The markers that are present are counted for each level. A marker of L4.9 also counts for L4. The answer is the level with most markers, or the deepest one with `--nested-classification`.

Then the same counts are read again with another question: does one lineage explain all of them? If not, the summary says that there may be [more than one strain](/output-files/#mixture-columns).

## The closest genome {#containment}

This is for [match](/match/). It uses no panel.

1. Count all the k-mers of the reads.
2. Cut each candidate genome into k-mers.
3. The score is the share of the k-mers of the reads that the candidate has. A k-mer that was seen 30 times counts 30 times.

{{figure scores|The scores of three invented genomes with the reads of an L4 genome.}}

Each group of candidates leaves the memory before the next one comes in, so you can have as many as you want.
