# Output files

Every `pathotypr` subcommand writes tab-separated (TSV) result files, and most can additionally emit an Excel (`.xlsx`) copy. This page is the authoritative reference for **what each command writes, where, and what every column means**. For flags, examples, and algorithm background, follow the per-command links.

Each command's first example is what it writes for the invented [example dataset](input-formats.md#example-dataset), run as shown, laid out as a table with one column per tab-separated field. Where a second example follows, it is an excerpt of a run on real genomes, shown as the raw text of the file.

!!! abstract "Conventions used throughout"
    - **TSV**: UTF-8, tab-delimited, exactly one header row, one record per line. Cells with no value are written **empty** (nothing between the tabs).
    - **`--excel`**: when supported and enabled, the same table is written to a `.xlsx` alongside the TSV. The Excel name is derived from the TSV path by replacing a trailing `.tsv` with `.xlsx`; if the name does not end in `.tsv`, `.xlsx` is appended. Excel sheets add an autofilter, auto-sized columns, and (on some columns) conditional-formatting colours.
    - **Coordinates** are **1-based** unless stated otherwise.
    - **No output over an input**: a command whose output would be written over one of its own input files (for example `classify -l run.tsv -o run`, whose detail table is `run.tsv`) stops before writing anything and says which two files collide.
    - Numeric precision is fixed per column (e.g. `0.9800`) — see each table.

!!! note "Global flags do not change file contents"
    `-v, --verbose` (repeatable: `-v` = debug, `-vv` = trace), `-h, --help` are available on every subcommand (`-V, --version` only on the top-level `pathotypr` command). Verbosity only affects **terminal logging** (progress bars, resolved output paths, accuracy figures) — it never alters the files described below.

## At a glance

| Command | Always writes | Also writes |
|---|---|---|
| [`train`](train.md) | model bundle, `.importance.tsv`, `.importance.coords.tsv` | — (no `--excel`; accuracy is logged, not filed) |
| [`predict`](predict.md) | predictions TSV | `.xlsx` with `--excel` |
| [`classify`](classify.md) | detailed TSV, `_summary.tsv` | `.xlsx` with `--excel`; `_masked.fasta` with `--output-masked-fasta` |
| [`split-fastq`](split-fastq.md) | per-sample `_mutations.tsv` and `_undetermined.tsv`, `_summary.tsv` | `.xlsx` with `--excel` |
| [`match`](match.md) | best-match TSV (or stdout) | `.xlsx` with `--excel` **and** `-o` |

---

## `train`

Writes the trained model plus two feature-importance reports. Filenames are derived from `--output` by replacing its **final** extension. For `-o model.pathotypr.zst`:

| File | When | Content |
|---|---|---|
| `model.pathotypr.zst` | always | Model bundle (config + feature hasher + label encoder + 100 trees), bincode-serialized and zstd-compressed. This is the file [`predict`](predict.md) consumes. |
| `model.pathotypr.importance.tsv` | always | Top 500 feature-hash buckets ranked by ensemble split usage. |
| `model.pathotypr.importance.coords.tsv` | always | Per-occurrence genomic coordinates of the discriminant k-mers behind those buckets. |

!!! note "Accuracy is not written to a file"
    Single-split (or cross-validated) accuracy and out-of-bag accuracy are **logged to the terminal** during the run, not saved. Per-fold accuracies are printed at the default verbosity when `--cv-folds` is used; `-v` only adds debug-level detail. `train` has no `--excel` option.

### `*.importance.tsv` columns

Ranked by how often each bucket was chosen as a split across all 100 trees (highest first), limited to the top 500.

| Column | Description |
|---|---|
| `rank` | 1-based rank of the bucket by split count. |
| `bucket` | Feature-hash bucket index (`0 … 1,048,575`). |
| `split_count` | Number of times this bucket was used as a split across the ensemble. |
| `importance_pct` | `split_count` as a percentage of the total split count over all buckets (4 decimals). |
| `kmers` | Comma-separated training k-mers that fall into this bucket. A bucket is the last ten bases of the canonical k-mer, so these are every k-mer sharing them, and the one the splits used is among them without being singled out: read them as candidates. |

### `*.importance.coords.tsv` columns

One row per occurrence of a discriminant k-mer, ordered by bucket rank, then sequence, then position.

| Column | Description |
|---|---|
| `rank` | Importance rank of the bucket this k-mer maps to. |
| `bucket` | Feature-hash bucket index. |
| `split_count` | Split count for the bucket. |
| `importance_pct` | Percentage of total splits attributable to the bucket (4 decimals). |
| `kmer` | The bases found at `position`, read on the sequence's own strand. That can be the reverse complement of the k-mer listed for the bucket in `*.importance.tsv`, which is the canonical one. |
| `sequence` | Full FASTA header of the training sequence containing the k-mer. |
| `lineage` | Class label of that sequence. |
| `position` | 1-based start of those bases in the sequence. |

On the [example dataset](input-formats.md#example-dataset),
`pathotypr train -i training.fasta -o model.pathotypr.zst` writes the model and
these two tables, of which the first rows are shown:

| rank | bucket | split_count | importance_pct | kmers |
|---|---|---|---|---|
| 1 | 585506 | 4 | 2.0000 | CATGGATCCCTGATGTTAGAG |
| 2 | 978401 | 3 | 1.5000 | CCAGGGCTGTCTGTGTCTGAC |
| 3 | 730549 | 2 | 1.0000 | GCAACCGATCTGTAGCCGTCC |

| rank | bucket | split_count | importance_pct | kmer | sequence | lineage | position |
|---|---|---|---|---|---|---|---|
| 1 | 585506 | 4 | 2.0000 | CTCTAACATCAGGGATCCATG | L1 toy_L1_01 | L1 | 87 |
| 1 | 585506 | 4 | 2.0000 | CTCTAACATCAGGGATCCATG | L1 toy_L1_02 | L1 | 87 |

The most used bucket stands for a k-mer that starts at 87 in every L1 and L4
genome, twenty rows in all, and in no L2 genome, because L2 has a change at 88.
The coordinate table gives it as `CTCTAACATCAGGGATCCATG`, the bases on the
genome's own strand, and the importance table as `CATGGATCCCTGATGTTAGAG`, its
reverse complement and the canonical form. The dataset is small enough that the
trees used only 189 buckets, so the importance table stops there instead of
at 500.

Excerpts of a real run on four genomes of two lineages:

```text
rank	bucket	split_count	importance_pct	kmers
1	603290	2	2.1739	CAGACCACCGGGCATCAGCGG,AACCGGATTGAGCATCAGCGG,AGTCTGCCACCGCATCAGCGG,…
```

```text
rank	bucket	split_count	importance_pct	kmer	sequence	lineage	position
1	603290	2	2.1739	CCGCTGATGCCTACAAAACTG	L1 train_L1_0	L1	8020
1	603290	2	2.1739	CAGACCACCGGGCATCAGCGG	L1 train_L1_0	L1	242297
```

Every k-mer of bucket 603290 ends in `GCATCAGCGG`: those are the ten bases the
bucket is made of. The first coordinate row reads `CCGCTGATGCCTACAAAACTG` at
position 8020, the reverse complement of `CAGTTTTGTAGGCATCAGCGG`, which ends in
the same ten bases.

See also: [Training pipeline](algorithms/training.md), [Feature hashing](algorithms/feature-hashing.md), [Input formats](input-formats.md).

---

## `predict`

Writes one predictions table to `--output`, streamed as sequences are classified.

| File | When | Content |
|---|---|---|
| `<output>` | always | One row per input sequence. |
| `<output → .xlsx>` | with `--excel` | Same columns, with conditional-formatting colours (see below). |

**Header:** `Header  Predicted_Lineage  Confidence  Confidence_Margin  Other_Votes  Kmers_Used`

| Column | Description |
|---|---|
| `Header` | Sequence header from the input FASTA. |
| `Predicted_Lineage` | Most-voted class label across the ensemble, or `Undetermined` when the record yielded no k-mer; `Confidence` and `Confidence_Margin` are then empty and `Kmers_Used` is zero. |
| `Confidence` | Fraction of trees voting for the winner, `0`–`1` (4 decimals). |
| `Confidence_Margin` | Winner votes minus runner-up votes, over total trees, `0`–`1` (4 decimals). |
| `Other_Votes` | Up to the **top 3** runner-up labels as `label:fraction` (fraction to 2 decimals), comma-separated; empty when there are no other votes. |
| `Kmers_Used` | k-mers the record yielded. Zero means the model said nothing about it, and `Predicted_Lineage` is then `Undetermined` with the confidence columns empty. |

On the [example dataset](input-formats.md#example-dataset), with the model
`train` built above,
`pathotypr predict -i queries.fasta -m model.pathotypr.zst -o predictions.tsv`
writes:

| Header | Predicted_Lineage | Confidence | Confidence_Margin | Other_Votes | Kmers_Used |
|---|---|---|---|---|---|
| sample_A | L2 | 1.0000 | 1.0000 |   | 3980 |
| sample_B | L4 | 1.0000 | 1.0000 |   | 3979 |
| sample_C | L4 | 0.9700 | 0.9500 | L2:0.02,L1:0.01 | 3779 |
| masked_1 all bases masked | Undetermined |   |   |   | 0 |

`Confidence` and the fractions in `Other_Votes` are shares of the same 100
trees, so they add up to at most 1, and `Confidence_Margin` is `Confidence`
minus the first fraction in `Other_Votes`: for `sample_C`, 0.97 minus 0.02.
`Kmers_Used` counts the k-mers a record yields, one per position where 21
bases of A, C, G and T fit: 4,000 - 21 + 1 = 3,980 for the 4,000 bases of
`sample_A`, fewer for `sample_B` and `sample_C`, which lost 1 and 201 bases. `masked_1` is 300 `N`: no window
of A, C, G and T is long enough, so no k-mer, no vote, and the row says so
instead of carrying a lineage.

!!! tip "Excel colour coding"
    In the `.xlsx`, **Confidence** is shaded red `< 0.5`, yellow `0.5–0.9`, green `≥ 0.9`; **Confidence_Margin** is shaded red `< 0.1`, yellow `0.1–0.5`, green `≥ 0.5` — so low-confidence calls stand out at a glance.

!!! note "Every input record gets a row"
    A record that yields no k-mer, because it is shorter than the model's k or N-masked, is reported as `Undetermined` with `Kmers_Used` zero, and the run ends by saying how many came out that way. Only a file with no records at all is an error.

See also: [Prediction](algorithms/prediction.md), [`train`](train.md).

---

## `classify`

Marker-based variant calling on assemblies. Writes a detailed per-marker table, a per-genome summary and a table of the markers that could not be read, plus optional Excel and masked-FASTA outputs. The `--output-prefix` (`-o`) drives all names.

| File | When | Content |
|---|---|---|
| `<prefix>.tsv` | always | One row per marker match per genome (the **detailed** table), with the genomes in the order they were given: the rows of the list, the records of the FASTA, or the files. |
| `<prefix>_summary.tsv` | always | One row per genome, sorted by name, with its major-lineage call and its count of undetermined markers. |
| `<prefix>_undetermined.tsv` | always | One row per marker per genome that could be read neither as present nor as absent. Only the header when every marker was read. |
| `<prefix>.xlsx`, `<prefix>_summary.xlsx`, `<prefix>_undetermined.xlsx` | with `--excel` | Excel copies of the three tables. |
| `<input-stem>_masked.fasta` | with `--output-masked-fasta` | One file **per input assembly**, marker sites replaced by `N`, written to the prefix's parent directory. Only produced for reference-coordinate sequences (records whose length matches the reference); other inputs are skipped with the reason logged. Two inputs sharing a file stem do not overwrite each other — the second becomes `<stem>_2_masked.fasta`. See [classify](classify.md#output). |

!!! note "Prefix handling"
    If `--output-prefix` already ends in `.tsv` (e.g. `-o run.tsv`), the detailed file is used verbatim (`run.tsv`) and the summary and undetermined tables drop the trailing `.tsv` before appending (`run_summary.tsv`, `run_undetermined.tsv`). Otherwise `.tsv`, `_summary.tsv` and `_undetermined.tsv` are appended to the prefix.

### Detailed table — `<prefix>.tsv`

**Header:** `genome  k-mer  k-merPOS  SNPgenome  SNPreference  REF  ALT  lineage  Gene  Gene_Start  Gene_End  AA_Pos  AA_Change  alleles_found  evidence`

| Column | Description |
|---|---|
| `genome` | With `-i`, the record's whole FASTA header line; with `--input-files`, that line prefixed with `[filename]`; with `-l`, the sample name from the list. |
| `k-mer` | The diagnostic marker k-mer matched in the query. |
| `k-merPOS` | 1-based start position of that k-mer in the query contig. |
| `SNPgenome` | 1-based position of the variant allele within the query contig. |
| `SNPreference` | 1-based marker position in the reference genome. |
| `REF` | Reference allele. |
| `ALT` | Alternate (marker) allele observed. |
| `lineage` | Lineage path assigned to the marker. |
| `Gene` | Gene ID — from the GFF if one was provided, otherwise the marker's own gene field; empty if neither. |
| `Gene_Start` | 1-based gene start from the GFF; empty if no annotation. |
| `Gene_End` | Gene end from the GFF; empty if no annotation. |
| `AA_Pos` | Amino-acid position of the change; empty if not resolvable. |
| `AA_Change` | Amino-acid change, translated from the sample's own codon when a GFF is given, otherwise the marker's mutation field; empty if neither. The sample's codon is used rather than the reference with this marker's allele dropped into it, so a second change in the same codon does not produce an amino acid nobody carries. |
| `alleles_found` | `ALT` when only the marker's alternative k-mer was found; `ALT,REF` when both turned up, meaning two copies of the region disagree or the alternative k-mer also occurs elsewhere, and an anchor then read this locus as carrying the variant. Both k-mers turning up is never on its own reported as the marker being present. |
| `evidence` | `kmer` when the whole k-mer matched, or `left_anchor` / `right_anchor` / `both_anchors` when the allele was read from the flanks because a nearby change hid the k-mer. An anchor read establishes no genome coordinate, so `k-mer`, `k-merPOS` and `SNPgenome` are empty on those rows. |

!!! note "Genomes with no marker hits still appear"
    A genome that matches no markers gets a single row containing only its name, with all remaining columns empty — so every input is accounted for.

### Summary table — `<prefix>_summary.tsv`

**Header:** `genome  lineage:count  major_lineage  undetermined  undetermined:count  mixture  mixture_evidence`

| Column | Description |
|---|---|
| `genome` | Genome/sample name. |
| `lineage:count` | Space-separated `lineage:count` pairs at **every hierarchical level** (each ancestor path prefix is counted), sorted by count descending, then by name. With a resistance panel, markers found per drug instead: a catalogue path is not a hierarchy, and its grade has spaces in it. |
| `major_lineage` | Final call. For a lineage panel: with `--nested-classification` the deepest fully-supported path wins, otherwise the most abundant lineage. For a WHO resistance catalogue it is the resistance verdict instead, for example `Resistant: INH,RIF`. See [classify](classify.md#resistance-panels). |
| `undetermined` | Number of markers that could be read neither way in this genome. |
| `undetermined:count` | Those markers as `label:count` pairs under the **first level** of their path only (the drug for a resistance panel, the main lineage for a lineage panel), sorted like `lineage:count`. Empty when every marker was read. |
| `mixture` | Whether one lineage accounts for every marker that was read: `single_lineage`, `possible_mixture` or `mixture`. See [Mixture columns](#mixture-columns). |
| `mixture_evidence` | The reasons behind that verdict, or how far the panel could look when it found nothing. See [Mixture columns](#mixture-columns). |

### Mixture columns

Both summaries, the one `classify` writes and the one `split-fastq` writes, end
in the same two columns. They read the panel a second time, asking not which
lineage won but whether **one** lineage can account for every marker that was
read. A sample of one strain carries every marker of its own lineage path and
none of any other; two strains in one tube break that in ways a single lineage
call cannot show.

| `mixture` | Meaning |
|---|---|
| `single_lineage` | One lineage accounts for every marker that was read. Not the same as one strain: see [What the panel could not see](#what-the-panel-could-not-see). |
| `possible_mixture` | Markers no single lineage accounts for, but not enough of them, or not consistent enough, to call the sample mixed. |
| `mixture` | Two lineages, each with its own markers behind it. |
| *empty* | Nothing to judge: a resistance catalogue, which is not a hierarchy, or a sample where no marker carried its variant at all. |

`mixture_evidence` holds the reasons, space separated, each one naming the
lineage it is about, and when there are none, how far the panel could look. The ratio in each is the one its verdict was decided on,
so the numbers can be checked against the thresholds below.

| Signal | Reads as |
|---|---|
| `conflicting_lineage=L4;L4.1(7/7)` | A lineage off the called branch with its whole marker set present: seven of the seven markers the sample came down on one side of. One strain cannot be both. |
| `partial_lineage=L2(5/41,unread=3)` | A lineage with a few of its markers present and the rest read as the reference allele, or too few of them read at all to say more. Either a second strain whose remaining markers fell under the calling threshold, or a lineage that is not really there. |
| `subthreshold_allele=L2;L2.2(4/10,20.2%)` | Four markers of that lineage whose variant is in the reads but under `--min-alt-percent`, out of the ten the sample could read either way, sitting at a median 20.2% of the reads at their locus. That share is the order of magnitude of how much of the sample that population is, not a measurement of it. `split-fastq` only: an assembly has no depth to read a second population from. |
| `incomplete_call=L4;L4.3(4 present,6 absent)` | The called lineage's own markers disagree, so part of what is in the tube is not of that lineage. |
| `panel_reach=L2;L2.2;L2.2.1(below=8,read=8)` | No signal at all, and this is the reach of that answer: below the lineage the sample resolved to, the panel defines eight markers and the sample read all eight. `below=0` says the panel bottoms out there and two strains of that lineage could not have been seen. |
| `two_allele_loci=352(examined=4247957,depth=130,26.9%)` | From `--whole-genome-mixture`, outside the panel: 352 positions of the reference hold two populations, out of 4,247,957 read deeply enough to have an opinion, at a median depth of 130, the minor allele holding a median 26.9% of its reads. Measured on a 70/30 mixture of two strains of one sublineage, which the panel cannot see at all. 250 such loci is what it takes to call a mixture; two pure strains measured the same way gave 138 and 142. It says a sample holds two strains, not what the second one is. See [split-fastq](split-fastq.md#mixture-outside-the-panel). |

A whole second lineage lights up every label of its path, and only the deepest
one is named. `unread=N` counts the markers of that lineage the sample could
read neither way: they are no evidence either way, and without the count a
lineage read from two markers would look like one read from forty.

!!! note "The thresholds are part of the criterion"
    They are not command-line options. A lineage needs **2 markers** before it
    counts as evidence at all (one marker is homoplasy, a sequencing error or a
    gap in the panel far more often than it is a second strain); **90%** of the
    markers it decided present to count as whole rather than partial; and
    **half** of its markers read at all before either verdict. Reads carrying a
    variant under the calling threshold need **2 reads** and **5%** of their
    locus to be a population rather than noise.

!!! note "The verdict does not depend on `--nested-classification`"
    That flag chooses how `major_lineage` is written. The question these two
    columns ask is about the deepest lineage the markers support, which is
    resolved from the markers themselves, so the same sample gets the same
    verdict with the flag and without it.

#### What the panel could not see

A panel of lineage markers finds a mixture only where the two strains carry
different alleles **at one of its markers**, which means belonging to different
groups of the panel. Two strains of the same sublineage differ nowhere in it.
Measured on a 70/30 mixture of two Beijing strains made in vitro (ERR221628):
it calls the same 55 markers as either strain alone, the same 55 even with
`--min-alt-percent 20`, and the panel's 4962 markers cover 0.112% of the
genome, so of the ~185 positions where those two strains differ it would be
expected to hold 0.21 of them. There is nothing to find, which is why the
verdict reads `single_lineage` rather than `clonal`, and why `panel_reach`
says how much chance there was.

`--whole-genome-mixture` (`split-fastq` only) answers the same question without
the panel, over every position of the reference, and adds `two_allele_loci` to
the column. It costs a second pass over the reads. Only windows the reference
holds **once** are read, which keeps repeats and most of the pe/ppe families
out; a locus needs `--min-depth` reads and the minor allele needs 5 reads and
5% of them. See [split-fastq](split-fastq.md).

What an assembly can and cannot show differs from what reads can. A contig
holding both alleles of a marker is a duplicated region, or a k-mer from
somewhere else, far more often than it is two strains, so `classify` reports
those markers as unread rather than present, and they count towards
`undetermined`. A mixture of two strains assembled into one consensus, where
each marker carries whichever allele won, is the case `classify` does report.

### Undetermined table (`<prefix>_undetermined.tsv`)

Every marker that neither the k-mers nor the anchors could read: a change on
both sides of the variant, a region absent from the assembly, a contig break or
a repeated anchor hid the position, so the marker is neither present nor ruled
out. Markers sharing a position and reference allele are read together, so
carrying one of them does not leave the others undetermined. See
[classify](classify.md#present-absent-and-undetermined) for how to read these
rows in a resistance panel.

**Header:** `genome  SNPreference  REF  ALT  lineage  Gene  mutation  reason`

| Column | Description |
|---|---|
| `genome` | Genome/sample name. |
| `SNPreference` | 1-based marker position in the reference genome. |
| `REF`, `ALT` | Alleles of the marker. |
| `lineage` | Lineage (or drug) path of the marker. |
| `Gene`, `mutation` | The marker's own gene and mutation annotation columns; empty when the marker TSV has none, which includes WHO-shaped panels, where the gene and mutation are part of the path. |
| `reason` | `not_found`: nothing of the marker occurs and no anchor could read it. `anchors_disagree`: the two anchors read different alleles. `ambiguous_both_alleles`: both k-mers turned up and no anchor could say which allele the locus carries. `alt_kmer_in_reference`: the reference itself carries this marker's ALT k-mer, so finding it means nothing, and no anchor could tell the real locus from the copy. `ref_kmer_repeated`: the reference carries the window more than once and the genome did not show every copy. `no_reference_kmer`: the marker has no usable reference k-mer (a reference allele outside A, C, G and T) and the anchors could not read it either. |

### Examples

On the [example dataset](input-formats.md#example-dataset),
`pathotypr classify -l samples.tsv -r reference.fasta -m lineage_markers.tsv -o lineage`
writes:

=== "lineage.tsv"

    | genome | k-mer | k-merPOS | SNPgenome | SNPreference | REF | ALT | lineage | Gene | Gene_Start | Gene_End | AA_Pos | AA_Change | alleles_found | evidence |
    |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
    | sample_A | ACGGGATCTCGGTGATTGCAATTTTTGCACC | 1088 | 1103 | 1103 | G | T | L2 |   |   |   |   |   | ALT | kmer |
    | sample_A | AGCTAGTACCTTACGTTAACGTGCAGGTTCA | 1489 | 1504 | 1504 | C | T | L2;L2.2 |   |   |   |   |   | ALT | kmer |
    | sample_B |   |   |   | 2105 | G | C | L4;L4.9 |   |   |   |   |   | ALT | left_anchor |
    | sample_B | GCTAGTTTCAAGATCGCTTATTACATCGCCA | 2193 | 2207 | 2207 | CA | C | L4;L4.9 |   |   |   |   |   | ALT | kmer |
    | sample_B | TAAACTCGTGAGGCGGTGAGGTATGGCGATG | 2590 | 2605 | 2606 | A | G | L4 |   |   |   |   |   | ALT | kmer |
    | sample_C | TAAACTCGTGAGGCGGTGAGGTATGGCGATG | 2390 | 2405 | 2606 | A | G | L4 |   |   |   |   |   | ALT | kmer |

    The marker at 2105 of `sample_B` has no `k-mer`, `k-merPOS` or
    `SNPgenome`: the change at 2111 hides its k-mer, and its left anchor read
    the allele instead. `SNPgenome` and `SNPreference` part ways after a length
    change: the deletion at 2207 moves the 2606 marker of `sample_B` to 2605,
    and the 201 bases `sample_C` lost move it to 2405. The list gives a GFF, but
    no lineage marker falls in a gene, so the gene columns are empty. No sample
    carries an L1 marker, and an absent marker gets no row.

=== "lineage_summary.tsv"

    | genome | lineage:count | major_lineage | undetermined | undetermined:count | mixture | mixture_evidence |
    |---|---|---|---|---|---|---|
    | sample_A | L2:2 L2;L2.2:1 | L2 | 0 |   | single_lineage | panel_reach=L2(below=1,read=1) |
    | sample_B | L4:3 L4;L4.9:2 | L4 | 0 |   | single_lineage | panel_reach=L4;L4.9(below=0) |
    | sample_C | L4:1 | L4 | 2 | L4:2 | single_lineage | panel_reach=L4(below=2,read=0) |

    Every marker also counts towards its ancestors, so `sample_B` has three L4
    markers, two of them L4.9, and by default the most abundant level wins:
    `L4`. With `--nested-classification` the call is the deepest level with
    support: `L2;L2.2` for `sample_A`, `L4;L4.9` for `sample_B`, and still
    `L4` for `sample_C`.

=== "lineage_undetermined.tsv"

    | genome | SNPreference | REF | ALT | lineage | Gene | mutation | reason |
    |---|---|---|---|---|---|---|---|
    | sample_C | 2105 | G | C | L4;L4.9 |   |   | not_found |
    | sample_C | 2207 | CA | C | L4;L4.9 |   |   | not_found |

    `sample_C` lost the region of both L4.9 markers, so neither their k-mers
    nor their anchors turn up. They are not called absent: they are listed as
    undetermined.

With the resistance panel instead,
`pathotypr classify -l samples.tsv -r reference.fasta -m resistance_markers.tsv -o resistance`
writes:

=== "resistance.tsv"

    | genome | k-mer | k-merPOS | SNPgenome | SNPreference | REF | ALT | lineage | Gene | Gene_Start | Gene_End | AA_Pos | AA_Change | alleles_found | evidence |
    |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
    | sample_A | CATATCATATCATCTTGAATGTATACACTTG | 3134 | 3149 | 3149 | C | T | RIF;RIF-R;geneR_S50L;1) Assoc w R;geneR;S50L | geneR | 3001 | 3600 | 50 | Ser50Leu(TCG>TTG) | ALT | kmer |
    | sample_B | CCCCGCCTTGTTGCGTGAGCCGGTATGTCTG | 3193 | 3208 | 3209 | C | T | RIF;RIF-R;geneR_A70V;3) Uncertain significance;geneR;A70V | geneR | 3001 | 3600 | 70 | Ala70Val(GCG>GTG) | ALT | kmer |
    | sample_B | TCCGCTCCTGGCTCGGTCAGGATGGCACAAT | 3839 | 3854 | 3855 | C | G | INH;INH-R;geneI_S15T;1) Assoc w R;geneI;S15T | geneI | 3701 | 3898 | 15 | Ser15Thr(AGC>ACC) | ALT | kmer |
    | sample_C | GGTTGACGGGATCCATACCTTCCTCCGTGGA | 2770 | 2785 | 2986 | C | T | RIF;RIF-R;geneR_c.-15C>T;5) Not assoc w R;geneR;c.-15C>T |   |   |   |   |   | ALT | kmer |

    The GFF fills `Gene` to `AA_Change` for the three markers inside a gene,
    with the amino acid change read from each sample's own codon. The fourth,
    `c.-15C>T`, lies 15 bases before `geneR`, in no gene, so those cells stay
    empty.

=== "resistance_summary.tsv"

    | genome | lineage:count | major_lineage | undetermined | undetermined:count | mixture | mixture_evidence |
    |---|---|---|---|---|---|---|
    | sample_A | RIF:1 | Resistant: RIF | 0 |   |   |   |
    | sample_B | INH:1 RIF:1 | Resistant: INH | 0 |   |   |   |
    | sample_C | RIF:1 | No resistance markers found | 0 |   |   |   |

    `lineage:count` counts the markers found per drug, whatever their grade,
    and the call names only the drugs with a grade 1 or 2 marker. The RIF
    marker of `sample_B` is `3) Uncertain significance` and the one of
    `sample_C` is `5) Not assoc w R`, so neither makes a call. Every marker was
    read, so `resistance_undetermined.tsv` holds only its header.

### From real runs

Excerpts of runs on H37Rv and on two samples against the deposited resistance
panel.

=== "Detailed, lineage panel"

    H37Rv against the lineage panel, with `-i`: the `genome` column is the
    record's whole header line. No GFF was given, so the gene and amino-acid
    columns are empty.

    ```text
    genome	k-mer	k-merPOS	SNPgenome	SNPreference	REF	ALT	lineage	Gene	Gene_Start	Gene_End	AA_Pos	AA_Change	alleles_found	evidence
    NC_000962.3 Mycobacterium tuberculosis H37Rv, complete genome	CGCGTCGGTGAGTATCGTGCACGCGTGTGCG	15102	15117	15117	G	C	L4						ALT	kmer
    NC_000962.3 Mycobacterium tuberculosis H37Rv, complete genome	CGTTCGTAGCCGCAGGACGGCGGTGTCCACG	311598	311613	311613	T	G	L4;L4.9						ALT	kmer
    ```

=== "Detailed, resistance panel with a GFF"

    Two samples from an `--input-list`, against the WHO-shaped resistance panel
    and the H37Rv GFF. `double_435` carries both base changes of one codon, so
    three catalogue rows fire: the two-base one by its k-mer, and the two
    single-base ones by an anchor each, which is why their `k-mer`, `k-merPOS`
    and `SNPgenome` cells are empty. All three report the amino acid the
    sample's own codon reads. `h37rv` matches nothing, and gets the row with its
    name only.

    ```text
    genome	k-mer	k-merPOS	SNPgenome	SNPreference	REF	ALT	lineage	Gene	Gene_Start	Gene_End	AA_Pos	AA_Change	alleles_found	evidence
    h37rv														
    double_435				761109	G	T	RIF;RIF-R;rpoB_D435Y;1) Assoc w R;rpoB;D435Y	rpoB	759807	763325	435	Asp435Phe(GAC>TTC)	ALT	left_anchor
    double_435	TGAGCCAATTCATGTTCCAGAACAACCCGCT	761095	761109	761109	GA	TT	RIF;RIF-R;rpoB_D435F;1) Assoc w R;rpoB;D435F	rpoB	759807	763325	435	Asp435Phe(GAC>TTC)	ALT	kmer
    double_435				761110	A	T	RIF;RIF-R;rpoB_D435V;1) Assoc w R;rpoB;D435V	rpoB	759807	763325	435	Asp435Phe(GAC>TTC)	ALT	right_anchor
    ```

=== "Summary"

    ```text
    genome	lineage:count	major_lineage	undetermined	undetermined:count	mixture	mixture_evidence
    NC_000962.3 Mycobacterium tuberculosis H37Rv, complete genome	L4:62 L4;L4.9:6	L4	0		single_lineage	panel_reach=L4;L4.9(below=4,read=4)
    ```

    By default the most abundant level wins, and every marker also counts
    towards its ancestors, so H37Rv is called `L4` (62 markers) rather than
    `L4.9` (6). With `--nested-classification` the same genome is called
    `L4;L4.9`, the deepest level with support.

=== "Summary, resistance panel"

    ```text
    genome	lineage:count	major_lineage	undetermined	undetermined:count	mixture	mixture_evidence
    double_435	RIF:3	Resistant: RIF	23	RIF:23		
    h37rv		No resistance markers found	0			
    ```

    With a resistance panel `lineage:count` counts the markers found per drug.
    The 23 undetermined markers of `double_435` are indels next to the changed
    codon: indels have no anchors, and the change breaks both of their k-mers.

=== "Undetermined"

    ```text
    genome	SNPreference	REF	ALT	lineage	Gene	mutation	reason
    double_435	761095	T	TGAG	RIF;RIF-R;rpoB_Leu430_Ser431insArg;2) Assoc w R - Interim;rpoB;Leu430_Ser431insArg			not_found
    double_435	761107	TGGACCA	T	RIF;RIF-R;rpoB_Asp435_Gln436del;2) Assoc w R - Interim;rpoB;Asp435_Gln436del			ref_kmer_repeated
    ```

    With a WHO-shaped panel the `Gene` and `mutation` cells are empty: the gene
    and mutation are levels five and six of the path, not annotation columns.

See also: [Assembly classification](algorithms/assembly-classification.md), [Marker format](marker_format.md).

---

## `split-fastq`

Alignment-free genotyping from FASTQ reads. Writes one detailed table **per sample** plus a combined summary. The `--output-prefix` (`-o`, default `split`) drives all names.

| File | When | Content |
|---|---|---|
| `<prefix>_<sample>_mutations.tsv` | always | Per-marker calls for one sample (one file per sample). |
| `<prefix>_<sample>_undetermined.tsv` | always | Markers the reads could answer neither way, one row each, with the `reason`. Only the header when every marker was read. See [split-fastq](split-fastq.md#per-sample-undetermined-tsv). |
| `<prefix>_summary.tsv` | always | One row per sample with its major-lineage call and its count of undetermined markers. |
| `<prefix>_<sample>_mutations.xlsx`, `<prefix>_<sample>_undetermined.xlsx`, `<prefix>_summary.xlsx` | with `--excel` | Excel copies of the three tables. |

!!! note "Sample names in filenames are sanitised"
    Characters outside `A–Z a–z 0–9 _ - .` become `_`, and leading dots / surrounding underscores are trimmed. If two samples sanitise to the same name, the second gets a `_2` suffix, the third `_3`, and so on. The `genome` column in the summary keeps the **original** sample name.

### Detailed table — `<prefix>_<sample>_mutations.tsv`

**Header:** `pos  ref_allele  alt_allele  ref_count  alt_count  alt_fraction  lineage_path  evidence  extra_annotations...`

Only markers meeting `--min-depth` coverage **and** `--min-alt-percent` are written.

| Column | Description |
|---|---|
| `pos` | 1-based marker position. |
| `ref_allele` | Reference allele. |
| `alt_allele` | Alternate allele. |
| `ref_count` | Reads reading the reference allele. |
| `alt_count` | Reads reading the alternate allele. |
| `alt_fraction` | ALT as a percentage of every read that read the locus (2 decimals, `0`–`100`), which is the share the call was made on. That is `ref_count + alt_count` for a marker its own k-mers settled, since the index counts one allele or the other and nothing else. For a marker read from its anchors the reads carrying neither allele read the locus too and count in the denominator, so a variant on 20 of 21 reads is 95.24 rather than 100. |
| `lineage_path` | `;`-joined lineage path for the marker. |
| `evidence` | `kmer` when the marker's own k-mer matched, or `left_anchor` / `right_anchor` / `both_anchors` when its locus was read by counting from one side because a nearby change hid both k-mers. The counts on that row are then the anchor's. |
| `extra_annotations…` | Zero or more **additional tab-separated columns** copied verbatim from the marker's annotation fields — present only when the marker defines them. |

!!! tip "Excel colour coding"
    In the detailed `.xlsx`, the annotation columns collapse to a single `annotations` header, and **alt_fraction** is shaded red `< 50`, yellow `50–95`, green `≥ 95`.

### Undetermined table (`<prefix>_<sample>_undetermined.tsv`)

**Header:** `pos  ref_allele  alt_allele  ref_count  alt_count  lineage_path  reason`

One row per marker the reads could answer neither way, with `reason` one of
`not_found`, `low_depth`, `no_unique_anchor`, `anchors_disagree`,
`alt_kmer_in_reference` or `ref_kmer_repeated`. A marker
read through a neighbour's window, or read from one of its own anchors, is not
listed: it was answered. See
[split-fastq](split-fastq.md#per-sample-undetermined-tsv).

### Summary table — `<prefix>_summary.tsv`

**Header:** `genome  lineage:count  major_lineage  undetermined  undetermined:count  mixture  mixture_evidence`

| Column | Description |
|---|---|
| `genome` | Original sample name. |
| `lineage:count` | Space-separated `lineage:count` pairs across all hierarchical levels, sorted by count descending, then by name. With a resistance panel, markers found per drug instead. |
| `major_lineage` | Final lineage call (`--nested-classification` enables hierarchical path validation; otherwise most-abundant wins). With a WHO drug-resistance panel, the drugs with a grade 1 or 2 marker instead. |
| `undetermined` | How many markers the reads could answer neither way. |
| `undetermined:count` | Those markers as `label:count` pairs under the first level of their path. Empty when every marker was read. |
| `mixture` | Whether one lineage accounts for every marker that was read: `single_lineage`, `possible_mixture` or `mixture`. Reads can show a second population the assembly path cannot; see [Mixture columns](#mixture-columns). |
| `mixture_evidence` | The reasons behind that verdict, or how far the panel could look when it found nothing. See [Mixture columns](#mixture-columns). |

### Example

On the [example dataset](input-formats.md#example-dataset),
`pathotypr split-fastq -l reads.tsv -r reference.fasta -m lineage_markers.tsv -o reads`
writes a mutations table and an undetermined table per sample, and a summary:

=== "reads_sample_B_mutations.tsv"

    | pos | ref_allele | alt_allele | ref_count | alt_count | alt_fraction | lineage_path | evidence | extra_annotations... |
    |---|---|---|---|---|---|---|---|---|
    | 2105 | G | C | 0 | 22 | 100.00 | L4;L4.9 | left_anchor |   |
    | 2606 | A | G | 0 | 16 | 100.00 | L4 | kmer |   |

    The change at 2111 hides both k-mers of the marker at 2105, so the 22
    reads on its row are those of its left anchor. The deletion at 2207 has no
    row: `split-fastq` skips indels.

=== "reads_sample_C_undetermined.tsv"

    | pos | ref_allele | alt_allele | ref_count | alt_count | lineage_path | reason |
    |---|---|---|---|---|---|---|
    | 2105 | G | C | 0 | 0 | L4;L4.9 | not_found |

    No read of `sample_C` covers 2105, so the marker is listed here instead of
    being called absent. The undetermined tables of the other two samples hold
    only their header.

=== "reads_summary.tsv"

    | genome | lineage:count | major_lineage | undetermined | undetermined:count | mixture | mixture_evidence |
    |---|---|---|---|---|---|---|
    | sample_A | L2:2 L2;L2.2:1 | L2 | 0 |   | single_lineage | panel_reach=L2(below=1,read=1) |
    | sample_B | L4:2 L4;L4.9:1 | L4 | 0 |   | single_lineage | panel_reach=L4(below=1,read=1) |
    | sample_C | L4:1 | L4 | 1 | L4:1 | single_lineage | panel_reach=L4(below=1,read=0) |

    The same calls as `classify`, with one L4.9 marker fewer for `sample_B`
    and one undetermined marker fewer for `sample_C`: the deletion is not in
    the FASTQ panel.

### From real runs

Excerpts of a real run of two samples against the resistance panel. Both carry
the same rifampicin variant; in the second, another change seven bases away
hides both of its k-mers, and the marker is read from its left anchor instead.

=== "Mutations"

    ```text
    pos	ref_allele	alt_allele	ref_count	alt_count	alt_fraction	lineage_path	evidence	extra_annotations...
    761155	C	T	0	119	100.00	RIF;RIF-R;rpoB_S450L;1) Assoc w R;rpoB;S450L	kmer
    ```

    ```text
    pos	ref_allele	alt_allele	ref_count	alt_count	alt_fraction	lineage_path	evidence	extra_annotations...
    761155	C	T	0	112	100.00	RIF;RIF-R;rpoB_S450L;1) Assoc w R;rpoB;S450L	left_anchor
    ```

    The header always ends in `extra_annotations...`; the cells only appear
    when the panel has annotation columns after an empty separator, which the
    WHO-shaped panel does not.

=== "Undetermined"

    ```text
    pos	ref_allele	alt_allele	ref_count	alt_count	lineage_path	reason
    759545	TA	CG	0	0	RIF;RIF-R;rpoB_c.-261A>G;5) Not assoc w R;rpoB;c.-261A>G	not_found
    759546	A	G	0	0	RIF;RIF-R;rpoB_c.-261A>G;5) Not assoc w R;rpoB;c.-261A>G	not_found
    ```

    These reads cover a single region, so most of the panel is listed here as
    `not_found`: nothing read it. A whole-genome run lists only the markers
    something actually hid.

=== "Summary"

    ```text
    genome	lineage:count	major_lineage	undetermined	undetermined:count	mixture	mixture_evidence
    variant_and_neighbour	RIF:1	Resistant: RIF	87049	EMB:13401 OTHER:11171 RIF:9525 INH:9014 …		
    variant_only	RIF:1	Resistant: RIF	87059	EMB:13401 OTHER:11171 RIF:9535 INH:9014 …		
    ```

!!! warning "No indels in FASTQ mode"
    `split-fastq` calls SNPs/MNVs only. Insertions and deletions are detected reliably via the assembly-based [`classify`](classify.md) workflow.

See also: [Marker genotyping](algorithms/marker-genotyping.md), [Marker format](marker_format.md).

---

## `match`

Finds the single best-matching reference for a set of FASTQ reads. All input reads (from `--input` or every file in `--input-list`) are pooled into **one** query, so the report has exactly one data row.

| File | When | Content |
|---|---|---|
| `<output>` | when `-o` is given (otherwise printed to **stdout**) | Best-match report. |
| `<output → .xlsx>` | with `--excel` **and** `-o` | Excel copy. |

**Header:** `Query_Files  Best_Match_Reference  Shared_Kmer_Fraction  Query_Kmers`

| Column | Description |
|---|---|
| `Query_Files` | Comma-separated list of all input FASTQ paths that were pooled into the query. |
| `Best_Match_Reference` | Header of the top-scoring reference genome. |
| `Shared_Kmer_Fraction` | Weighted k-mer containment score, `0`–`1` (4 decimals). |
| `Query_Kmers` | The denominator: k-mer occurrences kept from the query after `--min-kmer-count`. |

On the [example dataset](input-formats.md#example-dataset),
`pathotypr match -i reads/sample_B.fastq -r references.fasta -o match.tsv`
writes:

| Query_Files | Best_Match_Reference | Shared_Kmer_Fraction | Query_Kmers |
|---|---|---|---|
| reads/sample_B.fastq | ref_L4 invented L4 representative | 0.9677 | 83930 |

The 1,199 reads of `sample_B` are 100 bp long and give 70 k-mers each
(100 - 31 + 1), 83,930 in all; 96.77% of them occur in `ref_L4`, and the rest
cover the changes `sample_B` has and `ref_L4` does not. `ref_L1` and `ref_L2`
scored 0.7198 and 0.7205, and are not reported. `Best_Match_Reference` is the
whole header line.

```text
Query_Files	Best_Match_Reference	Shared_Kmer_Fraction	Query_Kmers
sample_reads.fastq	reference_A	0.8886	101500
```

A real run: 1,450 reads at 0.15x against two references 250 SNPs apart. The
score is the share of the query's 101,500 k-mer occurrences that `reference_A`
contains; `reference_B` scored 0.8812 and is not reported, since only the best
match is. A whole genome gives far more, since every read of length L adds L - 30 of them with k = 31: about 35 million at 10x with 150 bp reads, and 106 million at 30x.

!!! note "No shared k-mers still gives a row"
    If no reference shares any k-mers with the query, the first reference is still reported with a `Shared_Kmer_Fraction` of `0.0000` — read a near-zero score as "no usable match". Only an empty reference FASTA yields a header-only report. Because the Excel writer needs the resolved output path, `--excel` produces a file **only when `-o` is also set** — with stdout output, no `.xlsx` is created.

See also: [Reference matching](algorithms/reference-matching.md).

---

## See also

- [Input formats](input-formats.md) — FASTA/FASTQ inputs and how labels are parsed.
- [Marker format](marker_format.md) — Marker TSV columns and lineage-path definitions used by `classify` and `split-fastq`.
- [Desktop GUI](gui.md) — The same outputs, produced from the graphical interface.
