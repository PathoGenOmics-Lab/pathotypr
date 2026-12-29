/* The five commands and their steps: the metro map draws them, and the page says what each one does. */
export const LINES = {
  train: { name: 'train', colour: 'train', does: 'Learns the lineages from genomes you already know' },
  predict: { name: 'predict', colour: 'predict', does: 'Lineage of a genome, with a trained model' },
  classify: { name: 'classify', colour: 'classify', does: 'Markers of lineage or resistance in an assembly' },
  'split-fastq': { name: 'split-fastq', colour: 'split', does: 'The same markers, straight from the reads' },
  match: { name: 'match', colour: 'match', does: 'The closest genome to your reads' },
};
const [T, P, C, S, M] = ['train', 'predict', 'classify', 'split-fastq', 'match'];

/* number, lines that stop, place, name, small text, where the label goes, and what the page says about it */
export const STATIONS = [
  { n: 1, on: [T, P], x: 300, y: 184, pic: 'cut', name: 'Cut into k-mers', small: '21 bases, one by one', up: 1, say: 'Every genome is cut into all its k-mers, the pieces of k bases that start at each position. A k-mer and its reverse complement count as the same one. The model remembers its k, so predict always cuts as train did.', to: 'algorithms/#boxes' },
  { n: 2, on: [T, P], x: 480, y: 184, pic: 'boxes', name: 'Count them in boxes', small: '1,048,576 boxes', up: 1, say: 'Each k-mer goes to one of 1,048,576 boxes, chosen by its last ten bases. The counts in the boxes describe the genome, and there is no list of k-mers to store.', to: 'algorithms/#boxes' },
  { n: 3, on: [T], x: 670, y: 176, pic: 'forest', name: 'Grow 100 trees', small: 'a random forest', up: 1, say: 'Each tree learns from a random draw of your genomes. The genomes a tree did not see test it, and that gives the out-of-bag accuracy.', to: 'algorithms/#forest' },
  { n: 4, on: [P], x: 850, y: 272, pic: 'ballot', name: 'The trees vote', small: '100 votes for each genome', up: 0, say: 'Every tree gives one vote. The lineage with most votes is the answer, the share of votes is the confidence, and the distance to the second is the margin.', to: 'algorithms/#votes' },
  { n: 5, on: [C, S], x: 300, y: 513, pic: 'words', name: 'Build the k-mers', small: 'two for each marker', up: 1, say: 'For each marker pathotypr takes 31 bases of the reference around it and writes them twice: once with the change and once without it. It also keeps the 30 bases on each side, the anchors.', to: 'algorithms/#marker' },
  { n: 6, on: [C, S], x: 440, y: 513, pic: 'look', name: 'Look for them', small: 'on both strands', up: 1, say: 'classify looks in every contig. split-fastq looks in every read and counts. An exact match is needed, so another change inside the same 31 bases hides the k-mer.', to: 'algorithms/#marker' },
  { n: 7, on: [S], x: 575, y: 521, pic: 'pile', name: 'Enough reads?', small: '10 reads, 95% with it', up: 0, say: 'With reads, a marker is present when at least 10 reads read it and 95% of them carry the change. Both numbers are options: --min-depth and --min-alt-percent.', to: 'split-fastq/#thresholds' },
  { n: 8, on: [C, S], x: 710, y: 513, pic: 'anchor', name: 'Read from the side', small: 'anchors of 30 bases', up: 1, say: 'An anchor stops where the marker starts, so a change on the other side does not hide it. The base next to the anchor is read directly. Only anchors that are unique in the reference are used.', to: 'algorithms/#marker' },
  { n: 9, on: [C, S], x: 850, y: 513, pic: 'cards', name: 'Present, absent', small: 'or not read', up: 0, say: 'A marker that could not be read is not an absent marker. It goes to its own table, with the reason.', to: 'output-files/#undetermined' },
  { n: 10, on: [C], x: 975, y: 505, pic: 'tag', name: 'Name the change', small: 'with a GFF file', up: 1, say: 'With an annotation, classify adds the gene and the amino acid change, read from the codon of your genome and not from the name in the panel.', to: 'classify/#annotation' },
  { n: 11, on: [C, S], x: 1085, y: 513, pic: 'fork', name: 'Lineage or drugs', small: 'count the markers', up: 0, say: 'With a lineage panel, the markers are counted for each lineage. With the WHO resistance catalogue, the answer is the list of drugs with a marker of grade 1 or 2.', to: 'output-files/#summary' },
  { n: 12, on: [C, S], x: 1195, y: 513, pic: 'strains', name: 'One strain or more?', small: 'one lineage or more', up: 1, say: 'The markers are read a second time to ask if one lineage explains all of them. If not, the summary says so and names the lineages. Reads can also be asked the same question at every position of the reference.', to: 'output-files/#mixture-columns' },
  { n: 13, on: [M], x: 300, y: 825, pic: 'abacus', name: 'Count the k-mers', small: 'pieces of 31 bases', up: 1, say: 'All the reads you give are one sample. match counts how many times each k-mer is seen.', to: 'algorithms/#containment' },
  { n: 14, on: [M], x: 520, y: 825, pic: 'books', name: 'Open the genomes', small: 'some at a time', up: 1, say: 'The candidate genomes are read in small groups, so the memory does not grow with the size of your collection.', to: 'algorithms/#containment' },
  { n: 15, on: [M], x: 730, y: 825, pic: 'scales', name: 'Compare the k-mers', small: 'the share that is in each genome', up: 1, say: 'The score of a genome is the share of the k-mers of the reads that it contains.', to: 'algorithms/#containment' },
];
