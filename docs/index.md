# pathotypr

**Lineage classification and marker-driven genotyping — from assemblies or raw reads.**

pathotypr is a Rust toolkit that classifies microbial genomes into lineages and
genotypes them against user-defined marker panels. It works with both assembled
genomes (FASTA) and raw sequencing reads (FASTQ), runs on a single laptop, and
ships with a native desktop GUI.

![pathotypr workflow](assets/scheme.svg#only-light){ width="900" }
![pathotypr workflow](assets/scheme-dark.webp#only-dark){ width="900" }

!!! warning "Validated for *M. tuberculosis* only"
    Nothing is hard-coded to one organism, so any species works in principle.
    In practice pathotypr has only been validated on the MTBC: treat other
    organisms as exploratory and check them against a truth set you trust.

## Five commands, one binary

| Command | What it does | Input |
|---|---|---|
| [**`train`**](train.md) | Build a Random Forest classifier from labeled genomes | FASTA |
| [**`predict`**](predict.md) | Assign lineages using a trained model | FASTA + model |
| [**`classify`**](classify.md) | Call known SNP markers in assemblies | FASTA + markers |
| [**`split-fastq`**](split-fastq.md) | Alignment-free genotyping from reads | FASTQ + markers |
| [**`match`**](match.md) | Find the closest reference genome | FASTQ + references |

## Highlights

<div class="grid cards" markdown>

-   :material-bacteria-outline:{ .lg .middle } &nbsp; **Organism-agnostic by design**

    ---

    Bring your own markers for any pathogen — nothing is hard-coded to a
    single organism. Validated on MTBC only; other species are untested.

-   :material-lightning-bolt-outline:{ .lg .middle } &nbsp; **Fast**

    ---

    Rust + SIMD gzip + parallel k-mers process a sample in roughly
    **1–2 seconds**.

-   :material-monitor-dashboard:{ .lg .middle } &nbsp; **Desktop GUI**

    ---

    A native app built with Tauri — drag-and-drop files, no server required.

-   :material-table-large:{ .lg .middle } &nbsp; **Excel + TSV output**

    ---

    Tabular results everywhere, with interactive visualizations in the GUI.

-   :material-call-split:{ .lg .middle } &nbsp; **Mixed infections**

    ---

    Every run says whether one lineage accounts for the markers it read, and
    names the lineages and read shares when it does not.

</div>

## Quick start

=== "Assemblies (FASTA)"

    ```bash
    # Call known markers in an assembled genome
    pathotypr classify \
      -m markers.tsv -r reference.fasta \
      -i sample.fasta -o results --excel

    # Or predict a lineage with a trained model
    pathotypr predict -i query.fasta -m model.pathotypr.zst -o predictions.tsv
    ```

=== "Raw reads (FASTQ)"

    ```bash
    # Alignment-free genotyping straight from reads
    pathotypr split-fastq \
      -m markers.tsv -r reference.fasta \
      -i reads_R1.fastq.gz -i reads_R2.fastq.gz --paired \
      -o genotype

    # Find the closest reference genome
    pathotypr match -i reads_R1.fastq.gz reads_R2.fastq.gz \
      -r references.fasta -o match.tsv
    ```

=== "Train a model"

    ```bash
    # Train a Random Forest lineage classifier from labeled genomes
    pathotypr train -i labeled_genomes.fasta -o model.pathotypr.zst
    ```

!!! tip "Excel output"
    Add `--excel` to `classify`, `predict`, `split-fastq` or `match` to also generate `.xlsx` files alongside the TSVs (`train` writes its reports as TSV only).

## Where to next

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } &nbsp; [**Installation**](installation.md)

    ---

    Pre-built desktop apps, Bioconda, or build the CLI/GUI from source.

-   :material-console:{ .lg .middle } &nbsp; [**Commands**](train.md)

    ---

    Detailed usage, options, and output formats for each subcommand.

-   :material-file-code-outline:{ .lg .middle } &nbsp; [**Input formats**](input-formats.md)

    ---

    Specifications for training FASTA, marker TSVs, and input lists.

-   :material-cog-outline:{ .lg .middle } &nbsp; [**Algorithms**](algorithms/README.md)

    ---

    The design and data structures behind each module.

</div>

## Citation

If you use pathotypr, please cite:

> Ruiz-Rodriguez P, Coscollá M. **Alignment-Free Tool for Assemblies and Reads in
> Genomic Surveillance of Tuberculosis.** *Emerg Infect Dis*. 2026;32(11):1913-1918.
> doi: [10.3201/eid3211.261074](https://doi.org/10.3201/eid3211.261074)

See [Citation](citation.md) for BibTeX and RIS entries, the software and marker
DOI, and the licence.
