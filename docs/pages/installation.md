---
title: Installation
lead: There is a desktop app, a conda package and the source code. The three have the same engine.
---
## Desktop app {#desktop}

{{downloads only}}

These are the files of the last version. [The releases](https://github.com/PathoGenOmics-Lab/pathotypr/releases) also have an `.msi` for Windows and all the versions before. To learn how to use it, see [Desktop app](/gui/).

### The first time you open it {#first-launch}

The app is not signed with a paid certificate, so your computer asks you once.

- **Mac:** open the app and close the warning. Then go to **System Settings**, **Privacy & Security**, and click on **Open Anyway**. [Apple explains it here](https://support.apple.com/en-us/102445).
- **Windows:** in the blue window, click on **More info** and then on **Run anyway**.

## Command line, with conda {#conda}

```bash
conda create -n pathotypr -c conda-forge -c bioconda pathotypr
conda activate pathotypr
pathotypr --help
```

:::note The mixture columns are newer than version 1.0.3.
The columns `mixture` and `mixture_evidence` of the summary were added after that release. Until the next one, build pathotypr from source to have them.
:::

## From source {#source}

You need a recent [Rust](https://rustup.rs/), a C compiler and CMake. If you do not have the last two:

:::switch
=== Debian or Ubuntu
```bash
sudo apt install build-essential cmake
```

=== Mac
```bash
xcode-select --install
brew install cmake
```

=== Windows
You need the [C++ Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/) and [CMake](https://cmake.org/download/).
:::

Then build it:

```bash
git clone https://github.com/PathoGenOmics-Lab/pathotypr.git
cd pathotypr
cargo build --release -p pathotypr-core --bin pathotypr
./target/release/pathotypr --help
```

To build the desktop app, see [Build the app](/gui/#build).

## Panels and model {#panels mtbc-marker-files-pre-trained-model}

They are not inside the program. Get them from [Zenodo](https://doi.org/10.5281/zenodo.19210043), with the [commands of the first run](/getting-started/#panels), or with the button **Load MTB Data** of the desktop app.
