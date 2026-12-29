---
title: Speed
lead: How long each command takes and how much memory it needs. All the numbers are from a Mac mini M4 with 16 GB of memory, using 4 threads.
---
## With real tuberculosis data {#real}

{{figure speed|Both scales are logarithmic: each line is ten times the one before.}}

| Command | What was run | Time | Memory |
|---|---|--:|--:|
{{speed-rows}}

- **split-fastq** needs 26 MB with one million reads and with 8.5 million. The larger sample is ERR2659157, with 65x of coverage.
- **match** is the one that needs most memory. [How to use less](/match/#memory).
- **train** goes from less than a second with 10 genomes to 55 seconds with 50. The models are small, 13 KB and 35 KB.

These runs were done by hand, once. The numbers are in the repository, but there is no script that repeats them.

## Next to fastlin {#fastlin}

[fastlin](https://github.com/rderelle/fastlin) also finds the lineage from reads without an alignment. These are two samples from the European Nucleotide Archive, run with both tools:

{{figure fastlin|ERR551304 is L2 and ERR552797 is A4, *M. bovis*. Both tools gave the right main lineage.}}

pathotypr took about half the time and used 28 MB of memory. fastlin used 3 MB. They do not use the same markers: pathotypr looked for the 3,707 of its panel, and fastlin for the 1,230 that it has inside.

## Training with more genomes {#synthetic}

{{figure training|Invented sequences of 1,000 bases with 11-base k-mers. Each point is the median of three runs.}}

The sequences are very short, so use this figure to see how the time grows, and not to know how long your genomes will take. Prediction hardly changes.

## Measure it on your computer {#reproduce}

This script repeats the runs with invented sequences:

```bash
bash benchmarks/run_benchmarks.sh
```

It writes `benchmarks/results.json`, and the figure of this page is drawn from that file.
