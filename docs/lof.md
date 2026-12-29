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

## Assemblies, not reads

This takes assembled sequence, and refuses a FASTQ at the first record rather than
accepting it and answering with a table of `undetermined`.

The reason is not speed: scanning reads is fast, about 150 Mbp a second, so a 200x sample
would be a few seconds. It is that the method rests on each locus being present once. An
anchor occurs in as many reads as the coverage is deep, and only an anchor found exactly
once can be placed, so with reads every gene comes out `undetermined` while looking like an
answer. Measuring a distance inside a single 150 base read would also mean trusting one
read with no consensus behind it, and holding millions of reads in memory to do it.

For reads today, [`split-fastq`](split-fastq.md) answers the marker panel, which is what
reads can answer. Note that it skips indels by design.

A read-aware version of this is possible and is a different method: count, for each pair of
consecutive anchors, the reads that carry both and the bases between them, then take the
consensus. Two anchors and the gap between them fit inside one 150 base read, so that
reaches most frameshifts, but never a premature stop far from an anchor, and never the
whole coding sequence.

## What it does not do

- It reports per gene, not per isolate, and it does not merge with the output of
  `classify`. Pairing the two is left to the caller.
- The other two rules of the third edition are untouched. RRDR is a range of *rpoB* codons
  and the *katG* plus *ahpC* rule upgrades grade 3 *katG* variants when a compensatory
  *ahpC* mutation is present; both work on results a marker panel already gives.
- An inversion inside a gene is reported as a note, not as a verdict. The WHO rule does not
  cover inversions.
