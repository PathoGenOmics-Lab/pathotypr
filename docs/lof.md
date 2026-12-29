# `pathotypr lof`

This reads whether a gene has lost its function in an assembly: a frameshift, a
premature stop, a lost start codon, or the gene gone altogether. It answers a kind of
catalogue entry that a marker panel cannot carry.

!!! note "Why this is not `classify`"
    The third edition of the WHO catalogue of mutations states part of its evidence as a
    **rule**: any frameshift, premature stop, start loss or deletion in one of 15 genes,
    graded on the gene and not on the change. A marker panel holds single variants, so
    [`classify`](classify.md) calls only the ones somebody already catalogued. Around a
    quarter of random frameshifts land on such a row; the rest are invisible to it.

Like the rest of pathotypr, this aligns nothing. It rests on the same fact the marker
anchors already use: a k-mer that occurs once in the reference locates a position in a
query genome on its own.

## Usage

```bash
pathotypr lof \
  --reference MTB_ancestor_reference.fasta \
  --genes lof_genes.tsv \
  --input-files assembly1.fasta assembly2.fasta \
  --output-prefix run1
```

or with a sample sheet:

```bash
pathotypr lof -r reference.fasta -g lof_genes.tsv -l samples.tsv -o run1
```

| Option | Default | What it is |
|---|---|---|
| `-r`, `--reference` | required | FASTA the gene coordinates refer to |
| `-g`, `--genes` | required | the gene table, see below |
| `-l`, `--input-list` | | TSV of `sample_name<TAB>fasta_path` |
| `-i`, `--input-files` | | FASTA files, gzipped or not |
| `-o`, `--output-prefix` | required | writes `<prefix>_lof.tsv` and `<prefix>_lof_segments.tsv` |
| `--kmer-size` | 21 | anchor length, 11 to 32 |
| `--step` | 30 | bases between consecutive anchors inside a gene |
| `--min-read` | 0.5 | fraction of a gene's anchors that must be read before the distance is believed |
| `-t`, `--threads` | all cores | genomes read in parallel |
| `-q`, `--reads` | | FASTQ of one sample, R1 and R2 together; see below |
| `--reads-list` | | TSV of read samples: name, R1, R2 |
| `--min-reads` | 5 | reads that must span a pair of anchors |
| `--min-share` | 0.6 | share of those reads that must agree |

!!! tip "Scale"
    A gene table can hold every coding sequence of a genome rather than a handful, and the
    run can be thousands of assemblies. Both are handled: the whole table of 4,018 coding
    sequences of *M. tuberculosis* against 600 assemblies, 2.4 million rows of output,
    takes a few seconds. Anchors are two-bit codes looked up through a bitset, each genome
    is read on its own thread, and genomes are read in batches so a large run does not
    hold all of them in memory at once.

## The gene table

One row per gene, tab separated, with a header naming the columns. Column order is free and
extra columns are ignored.

```text
gene	start	end	strand	drug	grade
katG	2153889	2156111	-	INH	1
pncA	2288681	2289241	-	PZA	1
Rv0678	778990	779487	+	BDQ_CFZ	1
```

- `start` and `end` are 1-based and inclusive, and they bound the **coding sequence**, not
  the gene plus its promoter. The run fails if a gene reaches past the end of the reference.
- `strand` is `+` or `-`.
- `drug` and `grade` are carried through to the output so a verdict can be read as a call.
  Only grade 1 and 2 are reported as resistance; everything else is reported and left to
  the reader.

## How a gene is read

Each gene is read two ways, and they check each other.

**Distance.** Anchors are laid along the coding sequence, one every `--step` bases, keeping
only the ones that occur once in the reference on either strand. The separation of two
consecutive anchors in the query against their separation in the reference gives the bases
gained or lost, and the total modulo three gives the reading frame. This survives a gene
too changed to be read whole, and it localises the change to one segment, which is what
`<prefix>_lof_segments.tsv` holds.

**Sequence.** Two anchors flanking the gene bracket the coding sequence itself. Translating
it catches what no length can see: a premature stop and a lost start codon.

The verdict is the translation where it can be read and the distance otherwise. Where the
two disagree about length and the inner anchors covered the gene end to end, the anchors
win, because they read the gene while the translation may have read past a flank. Where the
anchors saw no change there is nothing left to stand on, and the row says `conflict`.

Several flanking candidates are kept per side, including anchors just inside the gene,
because one substitution beside a gene would otherwise leave it unreadable.

An anchor that occurs more than once in the reference is dropped, since it cannot say
which copy was read. So is one that is its own reverse complement, which can be found but
not placed on a strand, and the strand is what the distances are measured along; only an
even `--kmer-size` can produce one.

## Output

`<prefix>_lof.tsv`, one row per gene and genome:

| Column | What it says |
|---|---|
| `genome`, `gene`, `drug`, `grade` | from the input |
| `anchors_read`, `anchors_total` | how much of the gene was read |
| `net_change` | bases gained or lost, as the anchors measured it |
| `distance_says`, `protein_says` | each reading on its own |
| `verdict` | the answer, see below |
| `resistant_by_rule` | `yes` only for a loss of function in a gene the catalogue grades 1 or 2 |
| `notes` | why, in words |

| Verdict | Meaning |
|---|---|
| `no_length_change` | read, and nothing changed |
| `in_frame_indel` | bases gained or lost, a multiple of three |
| `frameshift` | bases gained or lost, not a multiple of three |
| `premature_stop` | a stop codon before the end |
| `start_lost` | the first codon is not a start codon |
| `no_stop_codon` | runs past the end without stopping |
| `gene_deleted` | the coding sequence is all but gone |
| `length_only_no_change` | the length is intact but the protein could not be checked |
| `no_length_change_partial` | the length is intact, but a contig break or an inversion sits inside the gene |
| `conflict` | the two readings disagree and neither can be trusted |
| `undetermined` | too little was read to say |

!!! warning "Nothing is claimed about a gene that was not read"
    A gene split across contigs, a run of N inside it, or a stretch of unread anchors all
    come out as `undetermined`, never as unchanged. A draft assembly will produce more of
    those than a closed chromosome; it is not a failure, it is the honest answer.

`<prefix>_lof_segments.tsv` holds every stretch where the length changed: genome, gene, the
two anchor positions it sits between, and the change in bases.

## From reads

```bash
pathotypr lof -r reference.fasta -g lof_genes.tsv \
  --reads sample_R1.fastq.gz sample_R2.fastq.gz -o run1
```

or `--reads-list samples.tsv`, one sample per line: `name<TAB>R1[<TAB>R2]`.

An assembly holds each locus once, which is what lets an anchor found once be placed.
Reads do not: an anchor turns up in as many of them as the coverage is deep. So the
question is asked **per pair of anchors** instead of per anchor. Two anchors sit about
`--step` bases apart, so both of them and the bases between them fit inside one short read,
and that read says how many bases are there. Many reads say it, and their consensus is the
answer: `--min-reads` of them, `--min-share` of those agreeing.

Pairs are also built over short skips, up to three anchors. An indel usually sits inside an
anchor rather than between two, and that anchor is then in no read at all, so the pair that
measures the change is the one that skips over it. The walk along a gene takes the shortest
pair the reads settled, which steps over the broken anchor.

**It sees less than the assembly path does**, and the verdicts say so. There is no coding
sequence to translate, so a premature stop or a lost start codon is invisible, and they
come out as `length_only_no_change`: the length is intact, and that is all this can say
about it. A row from reads never says `no_length_change`.

| From reads | What it means |
|---|---|
| `frameshift`, `in_frame_indel` | the reads measured it |
| `length_only_no_change` | every pair measured, no length change, protein not checked |
| `conflict` | two pairs over the same stretch measured different things |
| `undetermined` | a stretch was not measured, or something says the sample is not one clean copy of this gene: reads carrying an anchor twice, pairs read deeply that disagree, depth twice the sample's, or no anchor of the gene in any read |

A gene absent from every read is **not** reported as deleted. From reads that reads the
same as a gene present and whole whose every anchor has been changed beyond recognition,
and one substitution every 15 bases is enough, so the row says what was seen and leaves the
verdict open. An assembly names the deletion, because there the two flanks are read and the
bases between them are gone.

### What it refuses to answer, and why that matters

The consensus only weighs the votes that exist, and the allele carrying an indel does not
vote against a pair: it stops voting for it, because the indel broke the anchor. So a few
reads of a clean copy can give a short pair a unanimous zero while the pair that skips the
broken anchor measures the change. Five such reads in a sample of twelve hundred used to
turn a frameshift into "no change", with the row still claiming every pair was measured.

Three things guard that now, and each turns a wrong answer into no answer:

- A pair that spans another has to agree with it. Where they do not, the stretch is refused
  and the gene reads `conflict`.
- The widest settled pair wins, not the narrowest, because when the anchors in between are
  missing it is the only one the reads can measure.
- An anchor read twice in one read casts no vote, and is counted: a tandem duplication
  leaves the distance between two different anchors alone, so that count is its only trace.

### How deep it has to be

On a genome with a known frameshift in each of the 15 genes, reads cut at a fixed depth:

| Depth | Called | Partial or undetermined | Said "no change" |
|---|---|---|---|
| 5x | 3 of 15 | 12 | 0 |
| 10x | 8 of 15 | 7 | 0 |
| 20x | 15 of 15 | 0 | 0 |
| 50x | 15 of 15 | 0 | 0 |

20x reads the whole thing. Below that it finds less, and the important column is the last
one: it never claims a gene is unchanged when it did not measure all of it, because the
pairs that span the change are the first to lose their reads.

An indel too large for any pair to span, an insertion the size of IS6110 for instance,
breaks more anchors in a row than a pair can skip, so no pair measures it. That reads as
`undetermined` with the pairs counted, never as no length change.

Speed and memory are not the constraint: 5.8 million paired 150 base reads, about
1,750 Mbp, take under 7 seconds and 61 MB, because reads are streamed in batches and
nothing holds the file.

## What it does not do

- It reports per gene, not per isolate, and it does not merge with the output of
  `classify`. Pairing the two is left to the caller.
- The other two rules of the third edition are untouched. RRDR is a range of *rpoB* codons
  and the *katG* plus *ahpC* rule upgrades grade 3 *katG* variants when a compensatory
  *ahpC* mutation is present; both work on results a marker panel already gives.
- An inversion inside a gene is reported as a note, not as a verdict. The WHO rule does not
  cover inversions.
