/* The way of one marker through the flow chart, worked out from what was counted in the genome or the reads.
   build.mjs checks that the end of every way is the answer that pathotypr itself gave. */
const plural = (n, s) => `${n} ${s}${n === 1 ? '' : 's'}`;
const SIDE = { left: 'left', right: 'right' };

export function trail(c) {
  const f = c.found, snp = c.ref.length === c.alt.length, reads = c.kind === 'reads', steps = [], lit = [];
  const add = (ids, title, text, show = {}, answer = null) => { lit.push(...ids); steps.push({ on: [...lit], now: ids.at(-1), title, text, show, answer }); };
  const seen = { sample: 1, words: 1, marks: 1 }, end = { ...seen, answer: 1 };
  const change = snp ? `${c.alt} in place of ${c.ref}` : `${c.ref} becomes ${c.alt}`;
  add(['start'], `The marker at ${c.pos.toLocaleString('en-GB')}`, `The reference has ${c.ref} here. The genomes of ${c.path.split(';').at(-1)} have ${c.alt}. Which one does this sample have?`);
  if (!reads) {
    add(['start-box', 'box'], 'Two k-mers and two anchors', `Each k-mer is 31 bases of the reference around the marker, one with ${c.alt} and one with ${c.ref}. The anchors are the 30 bases on each side${snp ? '' : '. A deletion changes the length, so its anchors are not used'}.`, { words: 1 });
    const usable = snp ? ['left', 'right'].filter(s => f[s] === 1) : [], says = usable.map(s => f[`${s}_read`] === 1);
    if (usable.length) {
      const names = usable.length === 2 ? 'Both anchors are' : `The ${usable[0]} anchor is`;
      add(['box-1', '1'], 'Does an anchor read the base?', `Yes. ${names} in the genome once, and the next base is ${says[0] ? c.alt : c.ref}.${usable.length === 1 ? ' The other one crosses a second change, so it is not found.' : ''}`, seen);
      const agree = says.every(x => x === says[0]);
      add(['1-y', '2'], 'Do both agree?', !agree ? 'No. They read different bases.' : usable.length === 2 ? `Yes. Both read ${says[0] ? c.alt : c.ref}.` : 'Yes. Only one can read it, so nothing disagrees.', seen);
      if (!agree) { add(['2-n', 'disagree'], 'Undetermined', 'There is no way to know which one is right.', end, ['undetermined', 'anchors_disagree']); return steps; }
      if (!says[0]) { add(['2-y', '3', '3-n', 'absent-a'], 'Absent', `It is ${c.ref}, the base of the reference. The genome was read and it does not have the change.`, end, ['absent', '']); return steps; }
      const word = f.alt > 0 && !f.ref;
      add(['2-y', '3', '3-y', 'present-a'], 'Present', word ? `It is ${c.alt}. The whole k-mer with ${c.alt} is there too, so the evidence is kmer.` : `It is ${c.alt}. The second change hides both k-mers, so the evidence is the anchor. Without it this marker would be lost.`, end, ['present', word ? 'kmer' : usable.length === 2 ? 'both_anchors' : `${SIDE[usable[0]]}_anchor`]);
      return steps;
    }
    add(['box-1', '1'], 'Does an anchor read the base?', !snp ? 'No. A deletion has no anchors, so its k-mers decide.' : f.left > 1 || f.right > 1 ? 'No. The anchors are in the genome twice, and it is not clear which copy is the marker.' : 'No. Neither anchor is in the genome.', seen);
    add(['1-n', '4'], 'Are both k-mers there?', f.ref && f.alt ? `Yes. One copy has ${c.alt} and the other has ${c.ref}.` : 'No.', seen);
    if (f.ref && f.alt) { add(['4-y', 'both'], 'Undetermined', 'The genome shows both. pathotypr does not choose, it says so.', end, ['undetermined', 'ambiguous_both_alleles']); return steps; }
    if (f.alt) { add(['4-n', '5', '5-y', 'present-k'], 'Present', `Only the k-mer with the change (${change}) is in the genome.`, end, ['present', 'kmer']); return steps; }
    add(['4-n', '5'], 'Only the one with the change?', 'No. It is not in the genome.', seen);
    if (f.ref) { add(['5-n', '6', '6-y', 'absent-k'], 'Absent', 'The k-mer without the change is there.', end, ['absent', '']); return steps; }
    add(['5-n', '6'], 'Only the one without it?', 'No. It is not there either.', seen);
    add(['6-n', 'lost'], 'Undetermined', 'This part is missing from the assembly. A marker that could not be read is not an absent marker.', end, ['undetermined', 'not_found']);
    return steps;
  }
  const total = f.ref + f.alt, share = total ? (100 * f.alt) / total : 0;
  add(['start-box', 'box'], 'Count the reads', `One k-mer has ${c.alt} and the other has ${c.ref}. pathotypr counts the reads that carry each one: ${f.alt} and ${f.ref}.`, seen);
  if (total >= 10) {
    add(['box-1', '1'], '10 reads or more?', `Yes, ${total} reads.`, seen);
    add(['1-y', '2'], `95% with the change?`, share >= 95 ? `Yes, ${plural(f.alt, 'read')} of ${total}.` : `No, ${f.alt ? plural(f.alt, 'read') : 'none'} of ${total}.`, seen);
    if (share >= 95) add(['2-y', 'present'], 'Present', `The sample has ${c.alt}. The evidence is the k-mer itself.`, end, ['present', 'kmer']);
    else add(['2-n', 'absent-s'], 'Absent', 'The place was read, and the change is not there.', end, ['absent', '']);
    return steps;
  }
  add(['box-1', '1'], '10 reads or more?', total ? `No, only ${total}.` : 'No. No read matches either k-mer.', seen);
  add(['1-n', '3'], 'Read by a neighbour?', 'No. No other marker has reads that cover this place.', seen);
  add(['3-n', '4'], 'A unique anchor?', 'Yes. Both anchors occur once in the reference, so pathotypr reads the FASTQ again and looks for them.', seen);
  const [deep, other] = f.left_read >= f.right_read ? ['left', 'right'] : ['right', 'left'], depth = f[`${deep}_read`];
  if (depth < 10) {
    add(['4-y', '5'], '10 reads on one side?', depth ? `No. The deeper side has ${depth}.` : 'No. No read has either anchor.', seen);
    add(['5-n', 'few'], 'Undetermined', depth ? `Every read shows ${c.alt}, but they are too few to call it. The reason is low_depth. More sequencing would settle it.` : 'No read covers this place, so the marker is not called absent.', end, ['undetermined', depth ? 'low_depth' : 'not_found']);
    return steps;
  }
  add(['4-y', '5'], '10 reads on one side?', f[deep] > depth ? `Yes. ${plural(f[deep], 'read')} have the ${deep} anchor, and ${depth} of them show the base next to it.` : `Yes. ${plural(depth, 'read')} have the ${deep} anchor and the base next to it.`, seen);
  add(['5-y', '6'], 'Do both sides agree?', f[other] ? 'Yes.' : `Yes. A second change breaks the ${other} anchor, so it has no reads and cannot disagree.`, seen);
  add(['6-y', '2'], '95% with the change?', `Yes. All ${depth} reads show ${c.alt}.`, seen);
  add(['2-y', 'present'], 'Present', 'The k-mers saw nothing here. The reads of the anchor did.', end, ['present', `${deep}_anchor`]);
  return steps;
}

export const CASES = {
  assembly: [['word', 'The change is there'], ['absent', 'It is not there'], ['neighbour', 'A second change beside it'], ['lost', 'The region is missing'], ['copies', 'Two copies'], ['deletion', 'A deletion']],
  reads: [['r_word', 'Enough reads with it'], ['r_absent', 'Enough reads without it'], ['r_neighbour', 'A second change beside it'], ['r_few', 'Too few reads'], ['r_lost', 'No reads']],
};
