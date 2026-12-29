---
title: Files you get
lead: Open the summary first. The other tables tell you which markers are behind the answer, and which ones could not be read.
---
| Command | Summary | Markers present | Markers not read |
|---|---|---|---|
| `classify` | `_summary.tsv` | `.tsv` | `_undetermined.tsv` |
| `split-fastq` | `_summary.tsv` | `_<sample>_mutations.tsv` | `_<sample>_undetermined.tsv` |

The names start with what you wrote in `-o`. With `-o lineage`, the summary is `lineage_summary.tsv`.

[predict](#predict), [match](#match) and [lof](#lof) write their own tables, and [train](#train) writes the model and two lists of k-mers. With `--excel` each table is also written as an Excel file, except in `train`.

## The summary {#summary}

`classify` and `split-fastq` write the same columns, with one row for each sample.

{{table lineage_summary}}

| Column | What it says |
|---|---|
| `genome` | The name of the sample |
| `lineage:count` | How many markers are present for each lineage or each drug. A marker of L4.9 also counts for L4. For a drug, the markers of all the grades count |
| `major_lineage` | The answer: a lineage, or the [resistance](/classify/#resistance) |
| `undetermined` | How many markers could not be read |
| `undetermined:count` | The same number for each lineage or each drug |
| `mixture` | Whether one lineage explains every marker the sample could read |
| `mixture_evidence` | Why, when it does not, and how far the panel could look when nothing was found |

`Unclassified` in `major_lineage` means that no lineage has markers present.

## Loci read with two alleles {#two-allele-loci}

Written by `split-fastq` with `--whole-genome-mixture`, one row for each
position of the reference the sample read with two alleles.

| Column | What it says |
|---|---|
| `position` | The position in the reference, counted from 1 |
| `ref_count` | Reads carrying the reference's own base |
| `alt_count` | Reads carrying another one |
| `minor_percent` | The share of the reads held by whichever allele is in the minority |
| `counted` | Whether the locus counts towards the answer. `no` where the depth is over 1.25 times the sample's median, which says the window is there more than once |

Every locus is listed, counted or not, so the number in the summary can be
checked. What the scan is for is in [Two strains the panel cannot
see](/split-fastq/#whole-genome-mixture).

## One strain or more {#mixture-columns}

The markers of a single strain all agree. In a sample with two strains they do not, and the last two columns say it.

| `mixture` | What it means |
|---|---|
| `single_lineage` | One lineage explains every marker the sample could read |
| `possible_mixture` | There are signs of another lineage, but few. It can also be a little DNA from another sample |
| `mixture` | There are two lineages, each one with its own markers |
| empty | There is nothing to compare: it is a resistance panel, or no marker is present |

:::warn `single_lineage` is not the same as one strain.
It says that one lineage accounts for every marker that was read, and two strains of a lineage the panel does not divide any further satisfy that just as well. `mixture_evidence` carries a `panel_reach` saying how far the panel could look, and [the whole genome scan](/split-fastq/#whole-genome-mixture) asks the question of every position instead.
:::

{{figure mixture|The same panel in four samples. The markers of L2 rise together when there are more reads of L2.}}

This is what the program wrote for these four samples:

{{mixture-table}}

### The evidence {#evidence}

Each reason has the lineage and the numbers behind it.

| Reason | What it means |
|---|---|
| `conflicting_lineage=L4;L4.1(7/7)` | Another lineage has all its markers present, 7 of 7 |
| `partial_lineage=L2(5/41,unread=3)` | Another lineage has some of its markers present, 5 of 41, and 3 could not be read |
| `subthreshold_allele=L2;L2.2(4/10,20.2%)` | The reads have changes of another lineage, but too few to call them. It is 4 markers of 10, and 20.2% of the reads. Only in `split-fastq` |
| `both_alleles=L4;L4.9(6/6)` | The genome has both bases at the markers of a lineage, as when two strains are in the same assembly |
| `panel_reach=L4;L4.9(below=0)` | Nothing was found, and this is how far the panel could look: the lineage the sample came down on, and how many markers it has below it. `below=0` means the panel does not divide it any further, so two strains of it look like one |
| `incomplete_call=L4;L4.3(4 present,6 absent)` | The lineage of the answer does not have all its own markers |

### The limits {#mixture-limits}

- A lineage needs 2 markers or more to count.
- With reads, a second strain is seen from about 1% when the coverage is 150x. It is called `mixture` from 5%, and `possible_mixture` below that.
- With less coverage it sees less. At 60x, a strain below 5% leaves fewer than 2 reads at each marker, and it is not reported.
- Two strains of the same sublineage look like one, because no marker separates them.
- The columns cannot say if the second strain was in the patient or came from the laboratory.

:::note These two columns are newer than version 1.0.3.
If your summary does not have them, build pathotypr [from source](/installation/#source) or wait for the next release.
:::

## The markers that are present {#detail}

### classify {#classify}

{{table lineage only=genome,k-merPOS,SNPgenome,SNPreference,REF,ALT,lineage,alleles_found,evidence}}

Some columns do not fit here. This is the whole list:

| Column | What it says |
|---|---|
| `genome` | The name of the sample |
| `k-mer`, `k-merPOS` | The k-mer that was found and where it starts in your genome |
| `SNPgenome` | Position of the change in your genome |
| `SNPreference` | Position of the marker in the reference |
| `REF`, `ALT` | Base of the reference and base of the marker |
| `lineage` | Lineage or drug of the marker, with its levels |
| `Gene`, `Gene_Start`, `Gene_End` | The gene, if you gave a GFF |
| `AA_Pos`, `AA_Change` | Position and change of the amino acid |
| `alleles_found` | `ALT`, or `ALT,REF` when the k-mer without the change is also in the genome |
| `evidence` | `kmer`, `left_anchor`, `right_anchor` or `both_anchors` |

A marker read by an anchor has no k-mer and no position in your genome, so those cells are empty. A genome with no marker present has one row with only its name.

### split-fastq {#split-fastq}

{{table reads_sample_B_mutations only=pos,ref_allele,alt_allele,ref_count,alt_count,alt_fraction,lineage_path,evidence}}

| Column | What it says |
|---|---|
| `pos` | Position of the marker in the reference |
| `ref_allele`, `alt_allele` | Base of the reference and base of the marker |
| `ref_count`, `alt_count` | Reads with each one |
| `alt_fraction` | Share of the reads with the change, in percent |
| `lineage_path` | Lineage or drug, with its levels |
| `evidence` | `kmer`, `left_anchor`, `right_anchor` or `both_anchors` |
| `extra_annotations...` | Gene and mutation, if the panel has them after an empty column |

## The markers that could not be read {#undetermined}

{{table lineage_undetermined}}

`sample_C` lost this part of its genome, so these two markers are not called absent.

| `reason` | What happened |
|---|---|
| `not_found` | Nothing of the marker is in the genome or in the reads. The part is missing, or it changed on both sides |
| `low_depth` | There are reads, but fewer than `--min-depth`. Only in `split-fastq` |
| `anchors_disagree` | The two anchors read different bases |
| `ambiguous_both_alleles` | The genome has the k-mer with the change and the one without it. Only in `classify` |
| `no_unique_anchor` | The anchors are repeated in the reference. Only in `split-fastq` |
| `alt_kmer_in_reference` | The k-mer with the change is also in another place of the reference, so finding it proves nothing |
| `ref_kmer_repeated` | This part is more than once in the reference, and one copy was not seen |
| `no_reference_kmer` | The marker has a base that is not A, C, G or T. Only in `classify` |

A change inside a codon hides its neighbours. So a resistant sample often has some undetermined markers next to the one that is present. That is normal.

## predict {#predict}

{{table predictions}}

| Column | What it says |
|---|---|
| `Header` | The name of the sequence |
| `Predicted_Lineage` | The lineage with most votes, or `Undetermined` |
| `Confidence` | Share of the trees that voted for it |
| `Confidence_Margin` | Distance to the second lineage |
| `Other_Votes` | The next three lineages, with their share |
| `Kmers_Used` | How many k-mers were read. If there are few, do not trust the answer |

## match {#match}

{{table match}}

| Column | What it says |
|---|---|
| `Query_Files` | The files you gave |
| `Best_Match_Reference` | The name of the closest genome |
| `Shared_Kmer_Fraction` | Share of the k-mers of the reads that it has, from 0 to 1 |
| `Query_Kmers` | How many k-mers of the reads were compared |

## lof {#lof}

`_lof.tsv` has one row for each gene of each genome, with the verdict and why:

{{table genes only=genome,gene,anchors_read,anchors_total,net_change,verdict,resistant_by_rule,read_from}}

`_lof_segments.tsv` says where the changes are. The columns and the verdicts are explained on [the page of lof](/lof/#outputs).

## train {#train}

`model.pathotypr.importance.tsv` has the boxes of k-mers that the trees used most:

| Column | What it says |
|---|---|
| `rank` | 1 is the most used |
| `bucket` | The number of the box |
| `split_count` | How many times the trees used it |
| `importance_pct` | The same, in percent of all the times |
| `kmers` | The k-mers of your genomes that go to that box |

`model.pathotypr.importance.coords.tsv` has one row for each place where one of those k-mers is:

| Column | What it says |
|---|---|
| `rank`, `bucket`, `split_count`, `importance_pct` | The same as above |
| `kmer` | The k-mer |
| `sequence`, `lineage` | The genome and its lineage |
| `position` | Where the k-mer starts in that genome |
