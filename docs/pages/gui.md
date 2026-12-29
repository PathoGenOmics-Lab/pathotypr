---
title: Desktop app
lead: Every command, with windows and buttons. Drop your files, press Run, and look at the results in tables and charts.
---
{{downloads}}

## 1. Load the panels {#data}

{{app load|The first window. The menu on the left has one line for each command. These pictures are of the published app, which does not have `lof` yet. The genomes in them are invented.}}

The app downloads the panels and the model from [Zenodo](https://doi.org/10.5281/zenodo.19210043). It always takes the newest version, and it puts each file in its place.

| Button | Where it is | What it brings |
|---|---|---|
| **Load MTB Data** | First window | The lineage panel, the reference and the model |
| **Lineage Markers** | Classify and Split FASTQ | The lineage panel and the reference |
| **DR Markers** | Classify and Split FASTQ | The resistance panel and the reference |
| **MTBC Model** | Predict | The model |

You can load the two panels. The app runs both, and it keeps their results apart.

:::note The red button also changes some options.
It turns on **Nested Classification** in Classify, it uses 4 threads, and it sets the k-mer size of Split FASTQ to 21. The command line uses 31. To compare the two, write the same number in both.
:::

## 2. Run your samples {#run}

{{app run|Classify, with twelve genomes ready.}}

1. Open **Classify** for genomes, or **Split FASTQ** for reads.
2. Load a panel. You can also drop your own files on **Markers TSV** and **Reference FASTA**.
3. Drop your genomes on **FASTA Files**, or your reads on **FASTQ Files**. The two files of a pair are found by their names.
4. If you want the genes too, drop the annotation of your genomes on **GFF Annotation (optional)**. Only Classify has it.
5. Press **Save As** and choose where to save the results.
6. Press **Run**. While it works, the same button says **Cancel**. The **Console** tells you what is going on.

:::warn A genome with several contigs goes in a list.
On **FASTA Files**, each sequence is a sample: an assembly of 200 contigs gives 200 rows. Choose **Sample List** and drop [a list](/input-formats/#genome-list) with the name and the file of each sample.
:::

If you drop a file outside the boxes, the app looks at its extension. When it could go in two boxes, the console asks you to drop it on one of them.

## 3. Look at the results {#results}

Every command but train ends with a table and charts. **View Results** opens the table, and **Visualize** opens the charts.

{{app table|The markers of each genome. With two panels, there is a tab for each one.}}

Click on the name of a column to sort by it. **Copy Filtered TSV** copies the rows that you see, ready to paste in a spreadsheet. The button with a folder shows you where the files are.

### The lineages {#lineages}

{{app lineages|Twelve genomes. Each lineage has its colour of [mycolorsTB](https://github.com/PathoGenOmics-Lab/mycolorsTB).}}

### The resistance {#resistance}

{{app resistance|A row for each sample and a column for each drug. The grades are the ones of the WHO catalogue.}}

An empty cell means that no marker was found. It does not mean that the sample is susceptible: some markers may not have been read. See [the markers that could not be read](/output-files/#undetermined).

### A change in its gene {#gene}

{{app gene|One change of sample_06: the bases, the gene and the amino acids.}}

This is the **Genomic Track**. Choose the sample and the change, or search for a gene. Zoom in until you see the bases. It needs the annotation of the genome, so give it before you press **Run**.

## The files {#files}

They are the same ones that the command line writes, and [Files you get](/output-files/) explains them. The app always writes the Excel files too. With two panels there are files for each one, with a number and the name of the panel: `december_1_lineage_markers_summary.tsv`.

## Your genomes stay on your computer {#private}

The app uses the internet to download the panels and the model, and to load the library that draws the charts. It never sends your files. Without internet, drop your own panel and reference on their boxes. Everything works but the charts.

## The same options as the command line {#options}

| In the app | Option |
|---|---|
| **Markers TSV** | `-m`, `--markers` |
| **Reference FASTA** | `-r`, `--reference` |
| **FASTA Files** | `--input-files` |
| **FASTQ Files** | `-i`, `--input` |
| **Sample List** | `-l`, `--input-list` |
| **GFF Annotation (optional)** | `--gff-files`, or `--gff` with a list |
| **Output Prefix** | `-o`, `--output-prefix` |
| **K-mer Size** | `--kmer-size` |
| **Min Flank Bases** | `--min-flank-bases` |
| **Nested Classification** | `--nested-classification` |
| **Output Masked FASTA** | `--output-masked-fasta` |
| **Min Depth** | `--min-depth` |
| **Min Alt %** | `--min-alt-percent` |
| **Paired-End** | `--paired` |
| **Minimum k-mer count** | `--min-kmer-count` |
| **Test Split** | `--test-split` |
| **CV Folds** | `--cv-folds` |
| **Max Depth** | `--max-depth` |
| **Min Leaf Samples** | `--min-samples-leaf` |
| **Threads** | `-t`, `--threads` |

For many samples, or for something you want to repeat later, the command line is better.

## Build the app {#build}

Only if you want to change the program. To use it, [download it](/installation/#desktop).

You need a recent [Rust](https://rustup.rs/) and version 2 of the Tauri tool:

```bash
cargo install tauri-cli --version "^2"
```

:::switch
=== Debian or Ubuntu
```bash
sudo apt install \
  build-essential cmake pkg-config \
  libgtk-3-dev libwebkit2gtk-4.1-dev \
  libayatana-appindicator3-dev librsvg2-dev
```

WebKitGTK must be the 4.1 one. With 4.0 it does not build.

=== Mac
```bash
xcode-select --install
brew install cmake
```

=== Windows
You need the [C++ Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) and [CMake](https://cmake.org/download/). You also need the WebView2 runtime. Windows 11 already has it. For Windows 10, get it from [Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/).
:::

```bash
cargo tauri dev
```

This opens the app to try your changes. The first time takes some minutes. To make the installers, which go to `target/release/bundle/`:

```bash
cargo tauri build
```
