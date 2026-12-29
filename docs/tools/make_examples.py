#!/usr/bin/env python3
"""Run pathotypr on small invented genomes and save what the figures and tables show.

Usage: python3 docs/tools/make_examples.py PATHOTYPR WORK_DIR

Writes docs/data/examples.json and docs/data/help.json. Every genome is invented
and seeded, so the same binary gives the same files. The counts that pathotypr
does not print, such as the reads of an absent marker, are counted here and
compared with its tables wherever a table has them.
"""
import json
import random
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'data'
K = 31
COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def fasta(path):
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:]
            out[name] = []
        else:
            out[name].append(line)
    return {k: ''.join(v) for k, v in out.items()}


def fastq(path):
    return Path(path).read_text().splitlines()[1::4]


def table(path):
    rows = [line.split('\t') for line in Path(path).read_text().splitlines()]
    return {'head': rows[0], 'rows': rows[1:]}


def write_fasta(path, records):
    Path(path).write_text(''.join(f'>{n}\n{s}\n' for n, s in records))


def make_reads(rng, genome, depth, length=100):
    reads = []
    for _ in range(round(len(genome) * depth / length)):
        start = rng.randrange(0, len(genome) - length + 1)
        read = genome[start:start + length]
        reads.append(rc(read) if rng.random() < 0.5 else read)
    return reads


def write_fastq(path, name, reads):
    Path(path).write_text(''.join(f'@{name}_{i}\n{r}\n+\n{"I" * len(r)}\n' for i, r in enumerate(reads, 1)))


def words(ref, pos, r, a):
    """The two words and the two anchors of a marker, built as pathotypr builds them."""
    p = pos - 1
    left = p - (K - max(len(r), len(a))) // 2
    n = p - left
    tail = p + len(r)
    return {
        'ref': ref[left:p] + r + ref[tail:tail + K - n - len(r)],
        'alt': ref[left:p] + a + ref[tail:tail + K - n - len(a)],
        'left': ref[p - K + 1:p],
        'right': ref[tail:tail + K - 1],
    }


def count(seqs, word):
    """How many times a word is in the sequences, on both strands."""
    total = 0
    for s in seqs:
        for w in {word, rc(word)}:
            at = s.find(w)
            while at >= 0:
                total += 1
                at = s.find(w, at + 1)
    return total


AMINO = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def first_page(run, app):
    """Twelve invented genomes. The typewriter of the first page types some, and the pictures of the app show them all."""
    (app / 'genomes').mkdir(parents=True, exist_ok=True)
    rng, size = random.Random(20261230), 30000
    base = [rng.choice('ACGT') for _ in range(size)]
    sense = [c for c, a in AMINO.items() if a != '*']
    # invented genes: name, first base, codons, strand, and the changes that the panel knows (codon, from, to, drug, grade)
    genes = [
        ('geneI', 3001, 420, '+', [(315, 'S', 'T', 'INH', '1) Assoc w R'), (120, 'A', 'V', 'INH', '3) Uncertain significance')]),
        ('geneR', 9001, 520, '+', [(450, 'S', 'L', 'RIF', '1) Assoc w R'), (435, 'D', 'V', 'RIF', '2) Assoc w R - Interim')]),
        ('geneS', 14401, 125, '-', [(43, 'K', 'R', 'STR', '1) Assoc w R')]),
        ('geneE', 19801, 480, '+', [(306, 'M', 'V', 'EMB', '1) Assoc w R'), (380, 'A', 'T', 'EMB', '4) Not assoc w R - Interim')]),
        ('geneQ', 25201, 400, '-', [(94, 'D', 'G', 'FQ', '1) Assoc w R'), (90, 'A', 'V', 'FQ', '1) Assoc w R')]),
    ]
    resistance, taken = {}, []
    for name, start, codons, strand, changes in genes:
        list_ = ['ATG'] + [rng.choice(sense) for _ in range(codons - 2)] + ['TAA']
        for number, a, b, drug, grade in changes:
            near = [(c, d) for c in AMINO for d in AMINO if AMINO[c] == a and AMINO[d] == b and sum(x != y for x, y in zip(c, d)) == 1]
            old, now = near[0]
            list_[number - 1] = old
            i = next(k for k in range(3) if old[k] != now[k])
            at = (number - 1) * 3 + i
            pos = start + at if strand == '+' else start + codons * 3 - 1 - at
            pair = (old[i], now[i]) if strand == '+' else (rc(old[i]), rc(now[i]))
            resistance[f'{name}_{a}{number}{b}'] = (pos, *pair, drug, grade, name, f'{a}{number}{b}')
            taken.append(pos)
        text = ''.join(list_)
        base[start - 1:start - 1 + len(text)] = list(text if strand == '+' else rc(text))
    ref = ''.join(base)
    assert all(ref[p - 1] == r for p, r, *_ in resistance.values())
    paths = ['L1', 'L2', 'L2;L2.2', 'L3', 'L4', 'L4;L4.9', 'L5', 'L6']
    free = [p for p in range(300, size - 300, 90) if all(abs(p - t) > 80 for t in taken)]
    spots, lineage = rng.sample(free, 8 * len(paths)), []
    for i, path in enumerate(paths):
        for pos in sorted(spots[i * 8:i * 8 + 8]):
            lineage.append((pos, ref[pos - 1], rng.choice([b for b in 'ACGT' if b != ref[pos - 1]]), path))
    taken += [x[0] for x in lineage]
    samples = {
        'sample_01': ('L3', ['geneI_S315T']), 'sample_02': ('L2;L2.2', ['geneI_S315T', 'geneR_S450L']),
        'sample_03': ('L4;L4.9', []), 'sample_04': ('L1', ['geneS_K43R']), 'sample_05': ('L5', []),
        'sample_06': ('L4;L4.9', ['geneI_S315T', 'geneR_S450L', 'geneQ_D94G']), 'sample_07': ('L2;L2.2', ['geneI_S315T', 'geneR_D435V', 'geneS_K43R', 'geneQ_A90V']),
        'sample_08': ('L3', ['geneE_A380T']), 'sample_09': ('L4', ['geneR_S450L', 'geneE_M306V']), 'sample_10': ('L1', []),
        'sample_11': ('L2;L2.2', ['geneI_A120V']), 'sample_12': ('L6', []),
    }
    for name, (leaf, changes) in samples.items():
        s = list(ref)
        for pos, _, a, path in lineage:
            if leaf == path or leaf.startswith(path + ';'):
                s[pos - 1] = a
        for c in changes:
            s[resistance[c][0] - 1] = resistance[c][2]
        # some changes of its own, far from the markers
        for pos in rng.sample([p for p in range(100, size - 100) if all(abs(p - t) > 45 for t in taken)], 20):
            s[pos - 1] = rng.choice([b for b in 'ACGT' if b != s[pos - 1]])
        write_fasta(app / 'genomes' / f'{name}.fasta', [(name, ''.join(s))])
    write_fasta(app / 'invented_reference.fasta', [('invented_reference', ref)])
    (app / 'lineage_markers.tsv').write_text('position\tref_base\talt_base\tlineage1\tlineage2\n' + ''.join(
        '\t'.join([str(p), r, a, *path.split(';')]) + '\n' for p, r, a, path in sorted(lineage)))
    (app / 'dr_markers.tsv').write_text('#pos\tref\talt\tdrug\tresistance\tmarker_name\tgrade\tgene\tmutation\n' + ''.join(
        '\t'.join([str(p), r, a, drug, f'{drug}-R', name, grade, gene, change]) + '\n'
        for name, (p, r, a, drug, grade, gene, change) in sorted(resistance.items(), key=lambda x: x[1][0])))
    (app / 'annotation.gff').write_text('##gff-version 3\n' + ''.join(
        f'invented_reference\tinvented\tCDS\t{start}\t{start + codons * 3 - 1}\t.\t{strand}\t0\tID=cds-{name};gene={name};locus_tag=INV_{i:04d}\n'
        for i, (name, start, codons, strand, _) in enumerate(genes, 1)))
    (app / 'samples.tsv').write_text(''.join(f'{n}\tgenomes/{n}.fasta\tannotation.gff\n' for n in samples))
    for out in ('lineage', 'dr'):
        run(app, 'classify', '-l', 'samples.tsv', '-r', 'invented_reference.fasta', '-m', f'{out}_markers.tsv', '-o', out)
    run(app, 'classify', '-l', 'samples.tsv', '-r', 'invented_reference.fasta', '-m', 'lineage_markers.tsv', '-o', 'nested', '--nested-classification')
    # the same run as the desktop app does it, for its pictures (app_pictures.mjs)
    (app / 'results').mkdir(exist_ok=True)
    for i, panel in enumerate(('lineage_markers', 'dr_markers'), 1):
        run(app, 'classify', '--input-files', *[f'genomes/{n}.fasta' for n in samples], '-r', 'invented_reference.fasta',
            '-m', f'{panel}.tsv', '--gff-files', 'annotation.gff', '-o', f'results/december_{i}_{panel}')
    # every genome has to come out with the lineage and the drugs that were written in it
    column = lambda name: {r[0]: r[t['head'].index('major_lineage')] for t in [table(app / f'{name}_summary.tsv')] for r in t['rows']}
    lineages, drugs = column('nested'), column('dr')
    for name, (leaf, changes) in samples.items():
        strong = sorted({resistance[c][3] for c in changes if resistance[c][4][0] in '12'})
        assert lineages[name] == leaf and (strong == sorted(drugs[name].replace('Resistant: ', '').split(',')) if strong else 'Resistant' not in drugs[name]), (name, lineages[name], drugs[name])
    return [[n, lineages[n], drugs[n]] for n in samples]


def genes(run, folder):
    """Two invented genes, and one thing done to them in each of five genomes. The page of lof shows what it says of each."""
    folder.mkdir(parents=True, exist_ok=True)
    rng, size = random.Random(20261231), 4000
    base = [rng.choice('ACGT') for _ in range(size)]
    sense = [c for c, a in AMINO.items() if a != '*']
    # name, first base, codons, strand, drug, grade
    table_ = [('geneK', 801, 200, '+', 'INH', 1), ('geneP', 2401, 150, '-', 'PZA', 1)]
    for _, start, codons, strand, *_ in table_:
        text = ''.join(['ATG'] + [rng.choice(sense) for _ in range(codons - 2)] + ['TAA'])
        base[start - 1:start - 1 + len(text)] = list(text if strand == '+' else rc(text))
    ref = ''.join(base)
    write_fasta(folder / 'reference.fasta', [('invented_reference', ref)])
    (folder / 'genes.tsv').write_text('gene\tstart\tend\tstrand\tdrug\tgrade\n' + ''.join(
        f'{n}\t{s}\t{s + 3 * c - 1}\t{d}\t{drug}\t{g}\n' for n, s, c, d, drug, g in table_))

    def lose(s, pos, n):
        return s[:pos - 1] + s[pos - 1 + n:]

    def put(s, pos, b):
        return s[:pos - 1] + b + s[pos - 1 + len(b):]

    k, p = 801, 2850  # the first base of geneK, and the one of geneP, that is read from right to left
    lost, stop = k + 12 * 30 + 25, 61  # the base that genome_1 lost, between two anchors, and the codon of genome_2 that is a stop
    long = ''.join(rng.choice('ACGT') for _ in range(1355))
    made = {
        'genome_1': lose(ref, lost, 1),
        'genome_2': lose(put(ref, p - 3 * stop + 1, rc('TAG')), k + 3 * 70, 3),
        # an IS6110 has 1,355 bases, and the three where it gets in are there twice
        'genome_3': (lambda s: s[:k + 299] + long + s[k + 296:])(lose(ref, p - 3 * 150 + 1 - 50, 450 + 100)),
        'genome_4': put(lose(ref, p - 3 * 150 + 1 - 500, 450 + 1000), k + 1, 'C'),
        'genome_5': ref,
    }
    cut = {'genome_5': 2600}  # the assembly of genome_5 has two contigs, and geneP is in both
    for n, s in made.items():
        at = cut.get(n, len(s))
        write_fasta(folder / f'{n}.fasta', [(f'contig_{i}', x) for i, x in enumerate((s[:at], s[at:]), 1) if x])
        write_fastq(folder / f'{n}.fastq', n, make_reads(rng, s, 40, 150))
    (folder / 'genomes.tsv').write_text(''.join(f'{n}\t{n}.fasta\n' for n in made))
    (folder / 'reads.tsv').write_text(''.join(f'{n}\t{n}.fastq\n' for n in made))
    run(folder, 'lof', '-l', 'genomes.tsv', '-g', 'genes.tsv', '-r', 'reference.fasta', '-o', 'run1')
    run(folder, 'lof', '--reads-list', 'reads.tsv', '-g', 'genes.tsv', '-r', 'reference.fasta', '-o', 'run2')
    said = {}
    for kind in ('run1', 'run2'):
        t = table(folder / f'{kind}_lof.tsv')
        for r in t['rows']:
            said.setdefault((r[0], r[1]), []).append(r[t['head'].index('verdict')])
    # what was done, and what the page says that pathotypr answers
    cases = [
        ('genome_5', 'geneK', 'Nothing', 'no_length_change', 'length_only_no_change'),
        ('genome_1', 'geneK', '1 base lost', 'frameshift', 'frameshift'),
        ('genome_2', 'geneK', '3 bases lost', 'in_frame_indel', 'in_frame_indel'),
        ('genome_3', 'geneK', '1,358 bases gained, as with an IS6110', 'frameshift', 'undetermined'),
        ('genome_2', 'geneP', f'A stop at codon {stop} of 150', 'premature_stop', 'length_only_no_change'),
        ('genome_4', 'geneK', 'The start codon changed', 'start_lost', 'undetermined'),
        ('genome_3', 'geneP', 'The gene lost, with 50 bases on each side', 'gene_deleted', 'undetermined'),
        ('genome_4', 'geneP', 'The gene lost, with 500 bases on each side', 'undetermined', 'undetermined'),
        ('genome_5', 'geneP', 'The gene cut between two contigs', 'undetermined', 'length_only_no_change'),
    ]
    for genome, gene, what, *expected in cases:
        assert said[genome, gene] == expected, (genome, gene, what, said[genome, gene])
    assert len(cases) == len(said) - 1 and said['genome_1', 'geneP'] == ['no_length_change', 'length_only_no_change']
    # the stretch of geneK that the figure shows: from one anchor to the next one
    found = table(folder / 'run1_lof.tsv')
    left = next(int(r[2]) for r in table(folder / 'run1_lof_segments.tsv')['rows'] if r[0] == 'genome_1')
    # where pathotypr puts the anchors of geneK: one every 30 bases, and one more flush with the end of the gene
    last = k + 3 * table_[0][2] - 21
    inner = list(range(k, last + 1, 30)) + ([] if (last - k) % 30 == 0 else [last])
    total = next(int(r[5]) for r in found['rows'] if r[0] == 'genome_1' and r[1] == 'geneK')
    assert len(inner) == total, (len(inner), total)
    assert inner[inner.index(left) + 1] == left + 30 and left + 21 <= lost < left + 30
    # the codon that stops the protein of geneP in genome_2. That genome is 3 bases shorter before this gene
    start, codons, shift = table_[1][1], table_[1][2], 3
    coding = rc(made['genome_2'][start - 1 - shift:start - 1 - shift + 3 * codons])
    assert len(coding) == 3 * codons and coding[:3] == 'ATG'
    every = [coding[i:i + 3] for i in range(0, len(coding), 3)]
    assert [i + 1 for i, c in enumerate(every) if c in ('TAA', 'TAG', 'TGA')] == [stop, codons]
    return {
        'tables': {'genes_given': table(folder / 'genes.tsv'), 'genes': found, 'genes_segments': table(folder / 'run1_lof_segments.tsv'),
                   'genes_reads': table(folder / 'run2_lof.tsv')},
        'cases': [[what, *expected] for _, _, what, *expected in cases],
        'figure': {'name': 'geneK', 'genome': 'genome_1', 'other': ['geneP', 'in genome_2'], 'start': k, 'end': k + 3 * table_[0][2] - 1, 'step': 30,
                   'inner': inner, 'anchors': [left, left + 30], 'bases': ref[left - 1:left + 50], 'lost': lost,
                   'codons': codons, 'stop': stop, 'stopCodon': every[stop - 1]},
    }


def main():
    binary, work = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]).resolve()
    toy, mix = work / 'toy', work / 'mixture'
    toy.mkdir(parents=True, exist_ok=True)
    mix.mkdir(parents=True, exist_ok=True)
    out = {'version': subprocess.run([binary, '--version'], capture_output=True, text=True, check=True).stdout.split()[-1]}

    def run(folder, *args):
        done = subprocess.run([binary, *args], cwd=folder, capture_output=True, text=True)
        if done.returncode:
            sys.exit(f'pathotypr {" ".join(args)}\n{done.stderr}')
        return done.stderr

    # 1. The dataset of the documentation, and every command on it
    subprocess.run([sys.executable, str(HERE / 'make_dataset.py'), str(toy)], check=True, stdout=subprocess.DEVNULL)
    panel = ['-r', 'reference.fasta', '-m', 'lineage_markers.tsv']
    run(toy, 'classify', '-l', 'samples.tsv', *panel, '-o', 'lineage')
    run(toy, 'classify', '-l', 'samples.tsv', *panel, '-o', 'nested', '--nested-classification')
    run(toy, 'classify', '-l', 'samples.tsv', '-r', 'reference.fasta', '-m', 'resistance_markers.tsv', '-o', 'resistance')
    run(toy, 'split-fastq', '-l', 'reads.tsv', *panel, '-o', 'reads')
    run(toy, 'match', '-i', 'reads/sample_B.fastq', '-r', 'references.fasta', '-o', 'match.tsv')
    run(toy, 'train', '-i', 'training.fasta', '-o', 'model.pathotypr.zst')
    run(toy, 'predict', '-i', 'queries.fasta', '-m', 'model.pathotypr.zst', '-o', 'predictions.tsv')
    names = ['lineage', 'lineage_summary', 'lineage_undetermined', 'nested_summary', 'resistance', 'resistance_summary',
             'reads_sample_A_mutations', 'reads_sample_B_mutations', 'reads_sample_C_mutations', 'reads_sample_C_undetermined',
             'reads_summary', 'match', 'predictions', 'lineage_markers', 'resistance_markers']
    out['tables'] = {n: table(toy / f'{n}.tsv') for n in names}
    for n in ('model.pathotypr.importance', 'model.pathotypr.importance.coords'):
        t = table(toy / f'{n}.tsv')
        out['tables'][n] = {'head': t['head'], 'rows': t['rows'][:3], 'total': len(t['rows'])}

    # 2. The share of the reads of sample_B in each reference, one at a time
    out['match'] = []
    for name, seq in fasta(toy / 'references.fasta').items():
        write_fasta(toy / 'one_reference.fasta', [(name, seq)])
        run(toy, 'match', '-i', 'reads/sample_B.fastq', '-r', 'one_reference.fasta', '-o', 'one_match.tsv')
        out['match'].append([name.split()[0], table(toy / 'one_match.tsv')['rows'][0][2]])

    # 3. Two more invented samples: a genome with a second copy of a region, and very few reads
    ref = next(iter(fasta(toy / 'reference.fasta').values()))
    genome = {n: next(iter(fasta(toy / 'genomes' / f'sample_{n}.fasta').values())) for n in 'ABC'}
    first = fasta(toy / 'references.fasta')['ref_L4 invented L4 representative']
    genome['D'] = [first, ref[2004:2205]]
    write_fasta(toy / 'genomes' / 'sample_D.fasta', [('contig_1', first), ('contig_2', ref[2004:2205])])
    (toy / 'extra_samples.tsv').write_text('sample_D\tgenomes/sample_D.fasta\n')
    run(toy, 'classify', '-l', 'extra_samples.tsv', *panel, '-o', 'extra')
    few = make_reads(random.Random(7), genome['A'], 6)
    write_fastq(toy / 'reads' / 'sample_A_few.fastq', 'few', few)
    (toy / 'extra_reads.tsv').write_text('sample_A_few\treads/sample_A_few.fastq\n')
    run(toy, 'split-fastq', '-l', 'extra_reads.tsv', *panel, '-o', 'few')
    for n in ('extra', 'extra_undetermined', 'few_sample_A_few_undetermined', 'few_sample_A_few_mutations'):
        out['tables'][n] = table(toy / f'{n}.tsv')

    # 4. The cases of the step by step figure: what is in the sample at one marker
    markers = {int(r[0]): (r[1], r[2], ';'.join(x for x in r[3:] if x)) for r in out['tables']['lineage_markers']['rows']}
    reads = {n: fastq(toy / 'reads' / f'sample_{n}.fastq') for n in 'ABC'}
    reads['few'] = few

    def case(kind, sample, pos):
        r, a, path = markers[pos]
        w = words(ref, pos, r, a)
        seqs = reads[sample] if kind == 'reads' else genome[sample] if isinstance(genome[sample], list) else [genome[sample]]
        found = {name: count(seqs, word) for name, word in w.items()}
        # an anchor reads the marker only when the base next to it is in the same read
        found['left_read'], found['right_read'] = count(seqs, w['left'] + a), count(seqs, a + w['right'])
        return {'kind': kind, 'sample': sample, 'pos': pos, 'ref': r, 'alt': a, 'path': path, 'words': w, 'found': found}

    cases = {
        'word': case('assembly', 'A', 1103), 'absent': case('assembly', 'A', 2606), 'neighbour': case('assembly', 'B', 2105),
        'lost': case('assembly', 'C', 2105), 'deletion': case('assembly', 'B', 2207), 'copies': case('assembly', 'D', 2105),
        'r_word': case('reads', 'A', 1103), 'r_absent': case('reads', 'A', 2606), 'r_neighbour': case('reads', 'B', 2105),
        'r_lost': case('reads', 'C', 2105), 'r_few': case('reads', 'few', 1103),
    }

    def rows(name, column, value):
        t = out['tables'][name]
        i = t['head'].index(column)
        return [dict(zip(t['head'], r)) for r in t['rows'] if r[i] == value]

    # what pathotypr wrote for each case has to agree with the counts
    def written(prefix, sample, pos):
        hit = [r for r in rows(prefix, 'SNPreference', str(pos)) if r['genome'] == sample]
        lost = [r for r in rows(prefix + '_undetermined', 'SNPreference', str(pos)) if r['genome'] == sample]
        return ('present', hit[0]['evidence']) if hit else ('undetermined', lost[0]['reason']) if lost else ('absent', '')

    for key, name, prefix in (('word', 'sample_A', 'lineage'), ('absent', 'sample_A', 'lineage'), ('neighbour', 'sample_B', 'lineage'),
                              ('lost', 'sample_C', 'lineage'), ('deletion', 'sample_B', 'lineage'), ('copies', 'sample_D', 'extra')):
        cases[key]['answer'] = written(prefix, name, cases[key]['pos'])
    for key, name in (('r_word', 'reads_sample_A'), ('r_absent', 'reads_sample_A'), ('r_neighbour', 'reads_sample_B'),
                      ('r_lost', 'reads_sample_C'), ('r_few', 'few_sample_A_few')):
        c = cases[key]
        hit = [r for r in table(toy / f'{name}_mutations.tsv')['rows'] if r[0] == str(c['pos'])]
        lost = [r for r in table(toy / f'{name}_undetermined.tsv')['rows'] if r[0] == str(c['pos'])]
        if hit:
            c['answer'] = ('present', hit[0][7])
            c['row'] = hit[0]
        elif lost:
            c['answer'] = ('undetermined', lost[0][6])
            c['row'] = lost[0]
        else:
            c['answer'] = ('absent', '')
        if hit or lost:
            # the row holds the reads of the words, or of the deeper anchor when the words could not settle it
            settled = [c['found']['ref'], c['found']['alt']] if c['answer'][1] == 'kmer' else [0, max(c['found']['left_read'], c['found']['right_read'])]
            assert [int(c['row'][3]), int(c['row'][4])] == settled, (key, c)
    expected = {'word': 'present kmer', 'absent': 'absent ', 'neighbour': 'present left_anchor', 'lost': 'undetermined not_found',
                'deletion': 'present kmer', 'copies': 'undetermined ambiguous_both_alleles', 'r_word': 'present kmer', 'r_absent': 'absent ',
                'r_neighbour': 'present left_anchor', 'r_lost': 'undetermined not_found', 'r_few': 'undetermined low_depth'}
    for key, text in expected.items():
        assert ' '.join(cases[key]['answer']) == text, (key, cases[key])
    # the 31 bases of the sample at the marker, aligned to the reference
    for key, c in cases.items():
        p, left = c['pos'] - 1, 15
        c['window'] = ref[p - left:p + 16]
        if key in ('lost', 'r_lost'):
            c['bases'] = '.' * 31
        elif key == 'deletion':
            c['bases'] = ref[p - left:p + 1] + '-' + ref[p + 2:p + 16]
        else:
            s = genome['A' if c['sample'] == 'few' else c['sample']]
            s = s[0] if isinstance(s, list) else s
            c['bases'] = s[p - left:p + 16]
            assert sum(x != y for x, y in zip(c['bases'], c['window'])) <= 2, key
    out['cases'] = cases

    # 5. Two strains in one tube, with a panel big enough to tell them apart
    rng = random.Random(20261229)
    size = 30000
    mref = ''.join(rng.choice('ACGT') for _ in range(size))
    paths = ['L1', 'L2', 'L2;L2.2', 'L3', 'L4', 'L4;L4.9']
    spots = rng.sample(range(300, size - 300, 120), 8 * len(paths))
    mpanel = []
    for i, path in enumerate(paths):
        for pos in sorted(spots[i * 8:i * 8 + 8]):
            r = mref[pos - 1]
            mpanel.append((pos, r, rng.choice([b for b in 'ACGT' if b != r]), path))
    write_fasta(mix / 'reference.fasta', [('mix_ref', mref)])
    (mix / 'markers.tsv').write_text('position\tref_base\talt_base\tlineage1\tlineage2\n' + ''.join(
        '\t'.join([str(p), r, a, *path.split(';')]) + '\n' for p, r, a, path in mpanel))

    def strain(leaf):
        s = list(mref)
        for p, _, a, path in mpanel:
            if leaf == path or leaf.startswith(path + ';'):
                s[p - 1] = a
        return ''.join(s)

    main_strain, second = strain('L4;L4.9'), strain('L2;L2.2')
    out['mixture'] = {'depth': 100, 'bases': size, 'markers': len(mpanel), 'panel': [[p, path] for p, _, _, path in mpanel], 'runs': []}
    listing = []
    for share in (0, 3, 10, 50):
        name = f'second_{share:02d}'
        r = make_reads(rng, main_strain, 100 - share) + make_reads(rng, second, share)
        write_fastq(mix / f'{name}.fastq', name, r)
        listing.append(f'{name}\t{name}.fastq')
        index = {}
        for i, (p, ra, aa, _) in enumerate(mpanel):
            w = words(mref, p, ra, aa)
            for j, key in enumerate(('ref', 'alt')):
                index[w[key]] = (i, j)
                index[rc(w[key])] = (i, j)
        counts = [[0, 0] for _ in mpanel]
        for read in r:
            for at in range(len(read) - K + 1):
                hit = index.get(read[at:at + K])
                if hit:
                    counts[hit[0]][hit[1]] += 1
        out['mixture']['runs'].append({'share': share, 'name': name, 'counts': counts})
    (mix / 'reads.tsv').write_text('\n'.join(listing) + '\n')
    run(mix, 'split-fastq', '-l', 'reads.tsv', '-r', 'reference.fasta', '-m', 'markers.tsv', '-o', 'mix')
    summary = table(mix / 'mix_summary.tsv')
    for one, row in zip(out['mixture']['runs'], summary['rows']):
        one['summary'] = dict(zip(summary['head'], row))
        assert one['summary']['genome'] == one['name']
        called = {int(r[0]): (int(r[3]), int(r[4])) for r in table(mix / f"mix_{one['name']}_mutations.tsv")['rows']}
        for (pos, *_), pair in zip(mpanel, one['counts']):
            present = sum(pair) >= 10 and pair[1] / sum(pair) >= 0.95
            assert present == (pos in called) and (not present or called[pos] == tuple(pair)), (one['name'], pos, pair, called.get(pos))
    write_fasta(mix / 'both.fasta', [('strain_1', main_strain), ('strain_2', second)])
    (mix / 'both_samples.tsv').write_text('two_genomes\tboth.fasta\n')
    run(mix, 'classify', '-l', 'both_samples.tsv', '-r', 'reference.fasta', '-m', 'markers.tsv', '-o', 'both')
    t = table(mix / 'both_summary.tsv')
    out['mixture']['assembly'] = dict(zip(t['head'], t['rows'][0]))

    # 6. The genomes of the first page: name, lineage and drugs, as pathotypr wrote them
    out['first_page'] = first_page(run, work / 'app')

    # 7. The genes of the page of lof
    lof = genes(run, work / 'genes')
    out['tables'].update(lof.pop('tables'))
    out['genes'] = lof

    DATA.mkdir(exist_ok=True)
    (DATA / 'examples.json').write_text(json.dumps(out, indent=1) + '\n')

    # 8. The options of each command, as --help prints them
    helps = {}
    for command in ('train', 'predict', 'classify', 'split-fastq', 'match', 'lof', 'interpret'):
        text = subprocess.run([binary, command, '--help'], capture_output=True, text=True, check=True).stdout
        options = {}
        for block in re.split(r'\n(?=\s{2,6}-)', text.split('Options:')[1]):
            m = re.match(r'\s*(?:-(\w), )?\s*--([\w-]+)(\.\.\.)?( <[^>]+>)?(\.\.\.)?', block)
            if not m:
                continue
            default = re.search(r'\[default: ([^\]]+)\]', block)
            options[m[2]] = {'short': m[1] or '', 'value': bool(m[4]), 'default': default[1] if default else ''}
        helps[command] = {'usage': re.search(r'Usage: (.*)', text)[1], 'options': options}
    (DATA / 'help.json').write_text(json.dumps({'version': out['version'], 'commands': helps}, indent=1) + '\n')
    print('examples.json and help.json written for pathotypr', out['version'])


if __name__ == '__main__':
    main()
