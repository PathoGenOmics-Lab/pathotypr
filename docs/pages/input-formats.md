---
title: Files you give
lead: All of them are text files. The tables are separated by tabs, and FASTA and FASTQ can be compressed with gzip.
---
| File | Used by | Option |
|---|---|---|
| [Genomes with their lineage](#training) | train | `-i` |
| [Genomes to classify](#genomes) | predict, classify, lof | `-i`, `-l`, `--input-files` |
| [Reads](#reads) | split-fastq, match, lof | `-i`, `-l`, `-q`, `--reads-list` |
| [Marker panel](/marker_format/) | classify, split-fastq | `-m` |
| [Reference](#reference) | classify, split-fastq, lof | `-r` |
| [Candidate genomes](#candidates) | match | `-r` |
| [Genes to read](#genes) | lof | `-g` |
| [Annotation](#gff) | classify | `--gff`, `--gff-files`, or the list |

If a result would replace one of the files you give, pathotypr stops before it writes anything. `lof` does not check this yet, so give it an `-o` that is not the name of your gene table.

## Genomes with their lineage {#training}

A FASTA for [train](/train/). The first word of each name is the lineage, and the rest is ignored.

```text
>L1 toy_L1_01
AATAAACGGCCTTACAGATTATACAGCCGGACCTGGCTTAATTCG...
>L2 toy_L2_01
AATAAACGGCCTTACAGATTATACAGCCGGACCTGGCTTAATTCG...
```

The lineage can have dots and other signs, for example `L4.3.4.2`, `ST258` or `clade_A`. Empty sequences are skipped.

## Genomes to classify {#genomes}

A normal FASTA. The names are copied to the results. `predict` gives one answer for each record. `classify` does the same with `-i`, and with a list it gives one answer for each sample.

### List of genomes {#genome-list}

For `classify -l`. Each line has the name of the sample, its FASTA and, if you want, a GFF:

```text
sample_A	genomes/sample_A.fasta	annotation.gff
sample_B	genomes/sample_B.fasta	annotation.gff
```

- Each name must be different.
- A path like `genomes/sample_A.fasta` starts at the folder where you run pathotypr, not at the folder of the list.
- Lines that start with `#` are skipped.
- If a file does not exist, pathotypr stops at the start and says which one.

## Reads {#reads}

FASTQ files, single or [paired](/split-fastq/#paired).

### List of reads {#read-list}

For `split-fastq -l` and `match -l`. Each line has the name of the sample and its files, one or two:

```text
sample_A	reads/sample_A.fastq
sample_D	reads/sample_D_R1.fastq.gz	reads/sample_D_R2.fastq.gz
```

`split-fastq` gives one answer for each line. `match` puts all the lines together and gives one answer.

## Reference {#reference}

The genome that gives the positions to the panel. It must have a single record. With more than one, pathotypr stops and says so.

For the panels of the *M. tuberculosis* complex, use [MTB_ancestor_reference.fasta](https://zenodo.org/records/3497110).

## Candidate genomes {#candidates}

For [match](/match/), a FASTA where each record is one complete genome:

```text
>ref_L1 invented L1 representative
AATAAACGGCCTTACAGATTATACAGCCGGACCTGGCTTAATTCG...
>ref_L2 invented L2 representative
AATAAACGGCCTTACAGATTATACAGCCGGACCTGGCTTAATTCG...
```

## Genes to read {#genes}

For [lof](/lof/), the genes whose function you want checked. You write this file; there is none to download.

```text
gene	start	end	strand	drug	grade
katG	2153889	2156111	-	INH	1
pncA	2288681	2289241	-	PZA	1
Rv0678	778990	779487	+	BDQ_CFZ	1
```

- `gene`, `start`, `end` and `strand` are needed, with a header, in any order. `drug` and `grade` are optional.
- `start` and `end` are the first and the last base of the coding sequence in the **reference** you give, counted from 1.

## Annotation {#gff}

A GFF3 file with the genes of the **reference**. `classify` uses it to give the gene and the amino acid change.

```text
##gff-version 3
NC_000962.3	RefSeq	CDS	7302	9818	.	+	0	ID=cds-GyrA;gene=gyrA;locus_tag=Rv0006
NC_000962.3	RefSeq	CDS	2153889	2156111	.	-	0	ID=cds-KatG;gene=katG;locus_tag=Rv1908c
```

- Only the lines of type `CDS` are read.
- The name of the gene is the one in `gene=`. If there is none, it is the first of `locus_tag=`, `Name=` or `ID=` on the line.
- The strand must be `+` or `-`. If not, there is no amino acid.

## The invented data of this site {#example-dataset}

The tables of this site come from small invented genomes, run with pathotypr 1.0.3. The reference has 4,000 bases and two invented genes.

| Sample | Lineage | What it has |
|---|---|---|
| `sample_A` | L2.2 | A resistance change of grade 1 in `geneR` |
| `sample_B` | L4.9 | A change of grade 1 in `geneI`, one of grade 3 in `geneR`, and a second change six bases from its marker at 2,105 |
| `sample_C` | L4 | A change of grade 5 before `geneR`. It lost 201 bases, from 2,050 to 2,250, with the two markers of L4.9 |

This is the lineage panel. It has a small deletion at 2,207:

{{table lineage_markers}}

And this is the resistance panel:

{{table resistance_markers}}

You can make the same files and run them again with [make_examples.py](https://github.com/PathoGenOmics-Lab/pathotypr/tree/main/docs/tools).
