---
title: `classify`
lead: Reads known markers in assembled genomes. With a lineage panel it gives the lineage, and with the WHO catalogue it gives the resistance.
---
```bash
pathotypr classify \
  -l genomes.tsv \
  -m pathotypr_lineage_markers_v1.0.2.tsv \
  -r MTB_ancestor_reference.fasta \
  -o lineage
```

## What you need {#inputs}

- **A panel of markers**, a table with position, base and lineage. [How to write one](/marker_format/).
- **The reference** that gives the positions to the panel. It must be a FASTA with a single record.
- **Your genomes**, in one of these three ways.

| Option | One row of the answer is | Use it for |
|---|---|---|
| `-l`, `--input-list` | one sample, with all its contigs | Draft assemblies, and almost everything |
| `-i`, `--input` | one record of the FASTA | A complete genome |
| `--input-files` | one record of each FASTA | Many complete genomes |

:::warn For draft assemblies, use the list.
With `-i`, an assembly of 200 contigs gives 200 rows, and none of them is your sample.
:::

The list has the name of the sample, a tab, its FASTA and, if you want, the [annotation of the reference](#annotation):

```text
sample_1	assemblies/sample_1.fasta	reference.gff
sample_2	assemblies/sample_2.fasta	reference.gff
```

## Options {#options}

| Option | Default | What it does |
|---|---|---|
| `-m`, `--markers` | needed | The panel |
| `-r`, `--reference` | needed | The reference, with a single record |
| `-l`, `--input-list` | one of the three | List of samples |
| `-i`, `--input` | one of the three | One FASTA |
| `--input-files` | one of the three | Several FASTA files |
| `-o`, `--output-prefix` | needed | How the names of the results start |
| `--nested-classification` | off | Gives the deepest sublineage with support, and not only the main lineage |
| `--gff` | none | Annotation of the reference, for `-i`. Adds the gene and the amino acid change |
| `--gff-files` | none | The same for `--input-files`. A single file is used for all of them |
| `--excel` | off | Writes Excel files too |
| `--kmer-size` | `31` | Length of the k-mers, from 1 to 31 |
| `--min-flank-bases` | `10` | The fewest bases on each side of the change. It must be less than half of the k-mer |
| `--output-masked-fasta` | off | Writes the genomes with N at the markers. Only for genomes with the same length as the reference |
| `-t`, `--threads` | all | Processors to use |
| `-v`, `--verbose` | off | More detail on the screen. `-vv` gives even more |

## The three answers of a marker {#states}

{{figure flow-assembly|How each marker is decided. [Try it with real cases](/#marker)}}

- **Present:** the genome has the change. The marker has a row in the main table.
- **Absent:** the place was read and the change is not there. It has no row.
- **Undetermined:** the place could not be read. It has a row in its own table, with [the reason](/output-files/#undetermined).

An exact k-mer fails when there is another change close to the marker. That is why each marker also has two anchors, the bases on each side. In this example a second change hides both k-mers, and the left anchor still reads the marker:

{{figure neighbour|The marker of L4.9 at 2,105 in the invented `sample_B`.}}

Insertions and deletions have no anchors. Only their k-mers can read them.

## The lineage {#lineage}

Each marker counts for its lineage and for the ones above it. A marker of L4.9 is also a marker of L4. Without `--nested-classification` the answer is the lineage with most markers, so it is usually the main one. With it, the answer is the deepest level with support.

{{table lineage_summary}}

## Resistance {#resistance}

pathotypr sees that a panel is a resistance catalogue because it has WHO grades. Then the answer is not a lineage, it is one of these:

| Answer | When |
|---|---|
| `Resistant: INH,RIF` | There is a marker of grade 1 or 2 for each drug in the list |
| `No resistance markers found; uncertain: EMB` | There is no marker of grade 1 or 2, but there is one of grade 3 |
| `No resistance markers found` | There is no marker of grade 1, 2 or 3. Grades 4 and 5 do not count |

{{table resistance_summary only=genome,lineage:count,major_lineage,undetermined,undetermined:count}}

`sample_B` also has a marker of grade 3 for RIF. The answer does not name it, because another drug is resistant. You can see it in the table of markers, where each one has its grade.

:::warn `lineage:count` counts the markers of all the grades.
`sample_C` has `RIF:1`, but that marker is of grade 5, not associated with resistance. The answer is in `major_lineage`.
:::

:::warn No marker found is not the same as susceptible.
Look at `undetermined:count`. If a drug has markers that could not be read, this run does not show that the sample is susceptible to it.
:::

## Gene and amino acid {#annotation}

With a GFF file, the table gets the gene and the amino acid change. pathotypr translates the codon of your genome, so if there are two changes in the same codon you see the real amino acid. The name in the panel could be wrong for that genome.

{{table resistance only=genome,SNPreference,REF,ALT,Gene,AA_Change,evidence}}

The GFF must be the annotation of the **reference**, because the genes are looked for at the positions of the panel. The *M. tuberculosis* ancestor has the same positions as H37Rv, so the annotation of H37Rv works. In a list, write the same GFF on each line.

## What you get {#outputs}

| File | What it has |
|---|---|
| `lineage_summary.tsv` | One row for each sample, with the answer |
| `lineage.tsv` | One row for each marker that is present |
| `lineage_undetermined.tsv` | One row for each marker that could not be read, with the reason |

All the columns are in [Files you get](/output-files/#classify).
