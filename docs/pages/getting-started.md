---
title: Your first run
lead: Install pathotypr, download the tuberculosis panel, and get the lineage and the resistance markers of one sample. It takes four steps.
---
## 1. Install it {#install}

With conda:

```bash
conda create -n pathotypr -c conda-forge -c bioconda pathotypr
conda activate pathotypr
pathotypr --version
```

If you prefer a program with windows and buttons, download the [desktop app](/installation/#desktop). It does the same, and it does not need the terminal.

## 2. Download the panels and the reference {#panels}

The panels and the model for the *M. tuberculosis* complex are on [Zenodo](https://doi.org/10.5281/zenodo.19210043). Download these four files, 14 MB in all:

```bash
url=https://zenodo.org/records/21915539/files
curl -LO $url/pathotypr_lineage_markers_v1.0.2.tsv
curl -LO $url/pathotypr_dr_markers_ancestor_v1.0.2.tsv
curl -LO $url/pathotypr_rf_model_v1.0.2.pathotypr
curl -LO https://zenodo.org/records/3497110/files/MTB_ancestor_reference.fasta
```

| File | What it is |
|---|---|
| `pathotypr_lineage_markers_v1.0.2.tsv` | The lineage panel, 3,707 markers |
| `pathotypr_dr_markers_ancestor_v1.0.2.tsv` | The resistance panel, from the WHO catalogue |
| `pathotypr_rf_model_v1.0.2.pathotypr` | The trained model, for `predict` |
| `MTB_ancestor_reference.fasta` | The reference genome, the ancestor of the complex |

:::warn Use the ancestor as the reference.
The positions are the same as in H37Rv, but some bases are not. With H37Rv, pathotypr would build other k-mers from the lineage panel and lose markers. The program cannot detect this.
:::

Zenodo also has the resistance panel for H37Rv, in case you need that reference.

## 3. Run it {#run}

Choose what you have:

:::switch
=== I have an assembly
Write a list, `genomes.tsv`, with the name of each sample, a tab, and its FASTA. All the contigs of a file count as one sample.

```text
sample_1	assemblies/sample_1.fasta
sample_2	assemblies/sample_2.fasta
```

```bash
pathotypr classify \
  -l genomes.tsv \
  -m pathotypr_lineage_markers_v1.0.2.tsv \
  -r MTB_ancestor_reference.fasta \
  -o lineage --nested-classification
```

=== I have reads
The two files of a pair are found by their names, `_R1` and `_R2`.

```bash
pathotypr split-fastq \
  -i sample_R1.fastq.gz sample_R2.fastq.gz \
  -m pathotypr_lineage_markers_v1.0.2.tsv \
  -r MTB_ancestor_reference.fasta \
  -o lineage --nested-classification
```
:::

`--nested-classification` gives the sublineage. Without it the answer is the main lineage.

For resistance, change the panel and the name of the output:

```bash
pathotypr classify \
  -l genomes.tsv \
  -m pathotypr_dr_markers_ancestor_v1.0.2.tsv \
  -r MTB_ancestor_reference.fasta \
  -o resistance
```

## 4. Read the answer {#read}

Open the file that ends in `_summary.tsv`. It has one row for each sample. This one comes from three small invented genomes:

{{table nested_summary}}

- `major_lineage` is the answer. `sample_A` is L2.2 and `sample_B` is L4.9.
- `undetermined` is how many markers could not be read. `sample_C` lost the part of the genome with the two markers of L4.9, so the answer stops at L4.
- `mixture` says if one lineage explains all the markers.

With the resistance panel, the answer is a list of drugs:

{{table resistance_summary only=genome,lineage:count,major_lineage,undetermined}}

:::warn No marker found is not the same as susceptible.
Look at `undetermined` first. If some markers of a drug could not be read, the sample may still be resistant to it.
:::

## And now {#next}

- See what each column means in [Files you get](/output-files/).
- Learn how a marker is read in [How it works](/algorithms/).
- Write a panel for [another organism](/marker_format/).
