---
title: `lof`
lead: Reads whether a gene has lost its function: a frameshift, a premature stop, a lost start codon, or the gene gone altogether. It answers a catalogue rule that no marker panel can carry.
---
```bash
pathotypr lof \
  -l genomes.tsv \
  -g genes.tsv \
  -r MTB_ancestor_reference.fasta \
  -o run1
```

:::note It is not in a release yet.
`lof` is newer than the published version, so what you download does not have it, in the terminal or in the [desktop app](/gui/). [Build it from the source code](/installation/#source) and both have it, or wait for the next release.
:::

## Why this is not `classify` {#why}

The third edition of the WHO catalogue of mutations states part of its evidence as a rule, not as a list. Any frameshift, premature stop, start loss or whole gene deletion in one of 13 genes counts as resistance, and the grade is on the gene, not on the change. The reason is plain arithmetic: a gene of a thousand bases has a thousand ways to lose one base and three thousand ways to gain one, and no catalogue lists them all.

A marker panel holds single changes, so [`classify`](/classify/) calls the ones that somebody wrote down one by one and says nothing about the rest. `lof` reads the gene instead of the change.

:::warn It does not know about drugs.
`lof` reads genes and writes what it saw. It is not joined with `classify`, so a sample with a loss of function in one file and markers in the other is still two tables to put together by hand.
:::

## What you need {#inputs}

- **A reference**, in FASTA, with one record. The positions in the gene table are of this sequence.
- **A gene table**, which you write. There is no table to download.
- **Your genomes**, as assemblies in FASTA or as reads in FASTQ. Both can go in the same run.

## The gene table {#genes}

One line for each gene you want read:

{{table genes_given}}

- `gene`, `start`, `end` and `strand` are needed. The header is needed too, and the columns can be in any order.
- `start` and `end` are the first and the last base of the coding sequence, counted from 1, as they are written in the reference and not along the gene. `strand` is `+` or `-`.
- `drug` and `grade` are optional, and they are only copied to the answer. `grade` is the WHO grade of the rule for that gene, and `1` or `2` is what makes a loss of function count as resistance.
- Lines that start with `#` are skipped, and extra columns are ignored.

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-r`, `--reference` | needed | FASTA with the reference the positions refer to |
| `-g`, `--genes` | needed | The gene table |
| `-l`, `--input-list` | one of the four | List of assemblies: name, a tab, the FASTA |
| `-i`, `--input-files` | one of the four | FASTA files |
| `-q`, `--reads` | one of the four | FASTQ files of one sample. R1 and R2 go together |
| `--reads-list` | one of the four | List of read samples: name, a tab, R1, a tab, R2 |
| `-o`, `--output-prefix` | needed | The start of the name of the two tables |
| `--kmer-size` | `21` | Length of an anchor, from 11 to 32 |
| `--step` | `30` | Bases between one anchor and the next inside a gene |
| `--min-read` | `0.5` | Share of the anchors of a gene that must be read before the distance is believed |
| `--min-reads` | `5` | Reads that must span a pair of anchors before their answer is used |
| `--min-share` | `0.6` | Share of those reads that must say the same thing |
| `-t`, `--threads` | all | Processors to use |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## How a gene is read {#reading}

`lof` aligns nothing. It uses the same fact the markers use: a word of DNA that is in the reference once finds its place in your genome on its own. Those words are the anchors, and the gene is read twice, in two ways that check each other.

{{figure lof|The two readings of the invented genes of this page. The distance between two anchors says how many bases are there, and the protein between the two flanks says whether it still reads as a protein.}}

- **The distance.** Every pair of anchors measures the bases between them. The total says how many bases the gene gained or lost, and whether that number is a multiple of three. This works even where the gene is too changed to be read whole, and it says where the change is.
- **The protein.** The two anchors outside the gene hold the coding sequence between them. Translating it catches what no length can see: a stop codon before the end, and a lost start codon.

The verdict is the protein where it can be read and the distance otherwise. When the two disagree and the anchors read the gene end to end, the anchors win, because the protein may have read past a flank. When the two disagree and the anchors saw no change, nothing is left to stand on and the row says `conflict`.

A word that is in the reference more than once is not used as an anchor, because it cannot say which copy was read. Outside each end of the gene several candidates are kept close together, so that one changed base beside a gene does not leave it unreadable, and a few more up to about 380 bases out, for a gene that was lost together with the stretch around it.

## What you get {#outputs}

Two tables. `<prefix>_lof.tsv` has one row for each gene of each genome:

{{table genes only=genome,gene,anchors_read,anchors_total,net_change,distance_says,protein_says,verdict,resistant_by_rule}}

| Column | What it says |
|---|---|
| `genome`, `gene`, `drug`, `grade` | copied from what you gave |
| `anchors_read`, `anchors_total` | how much of the gene was read |
| `net_change` | bases gained or lost, as the anchors measured them |
| `distance_says`, `protein_says` | each reading on its own |
| `verdict` | the answer |
| `resistant_by_rule` | `yes` only for a loss of function in a gene of grade 1 or 2 |
| `read_from` | `assembly` or `reads` |
| `notes` | why, in words |

The table above leaves out `drug`, `grade`, `read_from` and `notes`, to fit.

These are the verdicts:

| Verdict | Meaning | Loss of function |
|---|---|---|
| `frameshift` | bases gained or lost, not a multiple of three | yes |
| `premature_stop` | a stop codon before the end | yes |
| `start_lost` | the first codon is not a start codon | yes |
| `no_stop_codon` | it runs past the end without stopping | yes |
| `gene_deleted` | the coding sequence is all but gone | yes |
| `in_frame_indel` | bases gained or lost, a multiple of three | no |
| `no_length_change` | read whole, and nothing changed | no |
| `length_only_no_change` | the length is intact, and the protein was not checked | no |
| `conflict` | the two readings disagree and neither can be trusted | no |
| `undetermined` | too little was read to say | no |

`no_length_change_partial` is a value of `distance_says`, not a verdict: the length is intact, but a contig break or an inversion sits inside the gene.

`<prefix>_lof_segments.tsv` says where the changes are, one row for each stretch between two anchors that did not measure what it should:

{{table genes_segments}}

### What it said of the invented genes {#invented}

The genomes of this page are invented, and each one had one thing done to it. This is what pathotypr answered, from the assembly and from the reads of the same genome:

{{lof-cases}}

Two of them are worth reading twice. The gene lost with 50 bases of each side is `gene_deleted`, read from the few bases left between its flanking anchors, while the one lost with 500 bases of each side is `undetermined`, because nothing near that gene is left to read it by. And the gene cut between two contigs is `undetermined` from the assembly while the reads of the same genome say `length_only_no_change`, because no contig break exists in a read.

## From reads {#reads}

Reads are read by pairs of anchors instead of one anchor at a time, because an anchor turns up in as many reads as the coverage is deep and only an anchor found exactly once can be placed. Two anchors and the bases between them fit inside one short read, and that read says how many bases are there. Many reads say it, and their agreement is the answer: `--min-reads` of them, with `--min-share` saying the same thing.

Pairs are also built over short skips, up to three anchors. An indel usually sits inside an anchor and not between two, and that anchor is then in no read at all, so the pair that measures the change is the one that steps over it. Of the pairs the reads settled, the widest one wins, a pair that spans another has to agree with it, and an anchor that turns up twice in one read casts no vote. Each of those turns a wrong answer into no answer.

{{table genes_reads only=genome,gene,anchors_read,anchors_total,net_change,distance_says,verdict,read_from}}

This path sees less, and it says so:

- There is no coding sequence to translate, so a premature stop and a lost start codon are invisible. `protein_says` is `undetermined` in every row.
- A gene whose length is intact comes out as `length_only_no_change`, never as `no_length_change`.
- A change too large for one read to span is invisible. In the table above, the gene that gained 1,358 bases is `undetermined` from the reads and `frameshift` from the assembly.
- A gene that is in no read at all is not called deleted. From reads that looks the same as a gene that is there and whole, with every anchor changed beyond recognition, so the row says what was seen and leaves the verdict open. An assembly names the deletion, because there the two flanks are read and the bases between them are gone.

### How many reads it needs {#depth}

One base was taken away at a random place inside each of the 13 genes of the WHO rule, in the real genome of the ancestor of the complex, and the reads of those samples were made at several depths:

{{figure depth|Each point is 780 genes. A gene is found when the verdict is `frameshift`. Sequencing errors cost about one step of depth.}}

Twenty reads at each base is enough for nine genes in ten, and thirty does not improve much on it. The last few per cent are not a question of depth: when the base goes away in the first or the last 21 bases of a gene, no pair of anchors goes around it, and the answer is `undetermined` whatever the coverage.

## What it cannot do {#limits}

:::warn Nothing is claimed about a gene that was not read.
A gene split across contigs, a run of N inside it, or a stretch of anchors that were not read all come out as `undetermined`, never as unchanged. A draft assembly gives more of those than a closed chromosome. That is the honest answer, not a failure.
:::

- **A gene lost together with a long stretch around it.** `gene_deleted` needs an anchor on each side of the gene to still be there, and those reach about 380 bases out. A deletion that stops inside that reach is called; a longer one is `undetermined`, with no anchor read. Each of the 13 genes of the rule was taken out of the real genome of the ancestor, one gene at a time: all 13 are `gene_deleted` when the deletion takes the coding sequence and up to 84 bases of each side, 11 of 13 with 100 to 300 bases, and none with 1,000. The two that drop out first are the shortest, where what is left between the anchors could still hold a third of the gene.
- **The other rules of the catalogue.** The rule for the rifampicin resistance determining region and the one that links *katG* and *ahpC* are not here.
- **One gene at a time.** There is no reading across genes, and no grade is combined with another.
- **It has not been tested against phenotypes.** Every loss of function it has called in a gene of grade 1 or 2 was put there on purpose. Resistant isolates of known phenotype are still to be run.

## Speed {#speed}

A sample of 5.8 million paired reads of 150 bases takes under 7 seconds and 61 MB of memory. With assemblies, 4,018 genes read in 600 genomes take a few seconds. The work grows with the number of genes and the number of genomes, and the reference is read once.
