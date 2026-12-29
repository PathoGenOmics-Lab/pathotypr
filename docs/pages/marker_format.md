---
title: Marker panel
lead: A table that says which change defines each lineage, or is known for each drug. You can write one for any organism.
---
## The columns {#columns}

One line for each marker, separated by tabs:

```text
#position	ref	alt	level1	level2	level3
615938	A	G	L1
1799921	C	G	L2
801959	A	G	L2	L2.2
2831482	C	T	L2	L2.2	L2.2.1
```

| Column | What it has |
|---|---|
| 1 | Position in the reference. The first base is 1 |
| 2 | Base or bases of the reference |
| 3 | Base or bases of the marker |
| 4 and next | The lineage, one level in each column, from the most general to the most specific |

The first line can have the names of the columns. If it starts with `#`, both commands always skip it.

:::warn Write one level in each column.
Do not write `L2;L2.2` in one cell. `classify` would understand it, and `split-fastq` would not.
:::

## Gene and mutation {#gene}

You can add them after an **empty column**. That column tells pathotypr where the lineage ends.

```text
#position	ref	alt	level1		gene	mutation
761155	C	T	RIF		rpoB	S450L
2155168	C	G	INH		katG	S315T
```

Without the empty column, `rpoB` and `S450L` would be read as two more levels of the lineage.

## A resistance panel {#resistance}

To get a list of drugs as the answer, use these nine columns, with no empty one:

{{table resistance_markers}}

pathotypr looks at the number of the grade:

| Grade | What it means for the answer |
|---|---|
| 1 or 2 | The sample is called resistant to the drug |
| 3 | Uncertain. The sample is not called resistant. The answer names the drug only if no other drug is resistant |
| 4 or 5 | Not associated with resistance. It does not count |
| Anything else | It does not count, but the marker is in the tables |

At least half of the lines must have a WHO grade in that column. If not, the panel is read as a lineage panel.

## Which changes work {#types}

| Change | Example | classify | split-fastq |
|---|---|---|---|
| One base | `C` to `T` | yes | yes |
| Several bases, same length | `AC` to `GT` | yes | yes |
| Small insertion or deletion | `CA` to `C` | yes | skipped |

With the normal options, `classify` takes changes of up to 11 bases. The k-mer has 31 bases and it needs 10 on each side. Use only A, C, G and T.

## Lines that are skipped {#skipped}

| Line | Why |
|---|---|
| `615938 A G` | It has no lineage |
| `foo A G L1` | The position is not a number |
| `615938 (empty) G L1` | It has no base of the reference |
| `4247431 CC C L1` | It is a deletion, so `split-fastq` skips it |

Run with `-v` to see which lines were skipped and why.

## Before you use your panel {#checklist}

1. The positions belong to the reference that you give with `-r`, and the base in column 2 is the one the reference has there. pathotypr does not check it.
2. Each lineage has two markers or more. With only one, pathotypr cannot use it to find [a second strain](/output-files/#mixture-columns).
3. You tried it with genomes of known lineage. The panels for the *M. tuberculosis* complex are the only ones we validated.
