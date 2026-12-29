#!/usr/bin/env python3
"""How many reads lof needs to see one base lost in a gene.

    python3 benchmarks/lof_depth.py REFERENCE.fasta GENES.tsv [--binary target/release/pathotypr]

One base goes away at a random place inside each gene of the table, and the reads of that
sample are made at several depths, with and without sequencing errors. A gene is found when
the verdict is frameshift. The counts go to benchmarks/results_lof_depth.json, and the page
of lof reads them. Only the reads around the genes are made: no other read reaches a gene.
"""
import argparse
import collections
import hashlib
import json
import pathlib
import random
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
PAIR = str.maketrans('ACGT', 'TGCA')
MARGIN = 500  # bases of each side of a gene that the reads cover


def read_fasta(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>')).upper()


def read_genes(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    head = [x.strip().lower() for x in rows[0]]
    get = lambda r, name: r[head.index(name)].strip()
    return [(get(r, 'gene'), int(get(r, 'start')), int(get(r, 'end')), get(r, 'strand')) for r in rows[1:]]


def windows(genes):
    """The genes, in groups that share a stretch of the genome. Two genes can overlap."""
    out = []
    for gene, start, end, strand in sorted(genes, key=lambda g: g[1]):
        if out and start - MARGIN <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], end + MARGIN), out[-1][2] + [(gene, start, end, strand)])
        else:
            out.append((start - MARGIN, end + MARGIN, [(gene, start, end, strand)]))
    return out


def one_sample(reference, places, depth, errors, length, seed):
    """The reads of one sample, and the base that went away in each gene."""
    rng = random.Random(seed)
    reads, gone = [], {}
    for left, right, genes in places:
        for gene, start, end, _ in genes:
            gone[gene] = rng.randrange(start, end + 1)
        piece = reference[left - 1:right]
        for at in sorted((gone[g] for g, *_ in genes), reverse=True):
            piece = piece[:at - left] + piece[at - left + 1:]
        for _ in range(round(len(piece) * depth / length)):
            p = rng.randrange(0, len(piece) - length + 1)
            text = piece[p:p + length]
            if errors:
                text = ''.join(rng.choice('ACGT'.replace(b, '')) if rng.random() < errors else b for b in text)
            reads.append(text[::-1].translate(PAIR) if rng.random() < 0.5 else text)
    return reads, gone


def run(job):
    """One depth and one error rate: the samples, the run of lof, and what it said of each gene."""
    binary, reference, genes, places, depth, errors, length, samples, edge = job
    said, near, missed = collections.Counter(), 0, 0
    with tempfile.TemporaryDirectory() as folder:
        work = pathlib.Path(folder)
        (work / 'genes.tsv').write_text('gene\tstart\tend\tstrand\n' + ''.join(f'{g}\t{a}\t{b}\t{d}\n' for g, a, b, d in genes))
        (work / 'reference.fasta').write_text('>reference\n' + '\n'.join(reference[i:i + 70] for i in range(0, len(reference), 70)) + '\n')
        names, where = [], {}
        for i in range(samples):
            name = f'sample_{i + 1}'
            names.append(name)
            reads, gone = one_sample(reference, places, depth, errors, length, hash((depth, errors, i)) % 10 ** 9)
            for gene, at in gone.items():
                where[name, gene] = at
            (work / f'{name}.fastq').write_text(''.join(f'@{name}_{j}\n{r}\n+\n{"I" * len(r)}\n' for j, r in enumerate(reads)))
        (work / 'samples.tsv').write_text(''.join(f'{n}\t{n}.fastq\n' for n in names))
        done = subprocess.run([binary, 'lof', '-r', 'reference.fasta', '-g', 'genes.tsv', '--reads-list', 'samples.tsv', '-o', 'out'],
                              cwd=work, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(done.stderr or done.stdout)
        rows = [l.rstrip('\n').split('\t') for l in open(work / 'out_lof.tsv')][1:]
    ends = {g: (a, b) for g, a, b, _ in genes}
    for r in rows:
        said[r[9]] += 1
        if r[9] == 'frameshift':
            continue
        missed += 1
        # no pair of anchors goes around a base that is lost in the first or the last k bases of the gene
        start, end = ends[r[1]]
        at = where[r[0], r[1]]
        if at - start < edge or end - at < edge:
            near += 1
    return {'depth': depth, 'errors': errors, 'genes': sum(said.values()), 'found': said['frameshift'],
            'verdicts': dict(sorted(said.items(), key=lambda x: -x[1])), 'missed': missed, 'missed_at_the_ends': near}


def main():
    ask = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ask.add_argument('reference')
    ask.add_argument('genes')
    ask.add_argument('--binary', default=str(HERE.parent / 'target/release/pathotypr'))
    ask.add_argument('--out', default=str(HERE / 'results_lof_depth.json'))
    ask.add_argument('--samples', type=int, default=60)
    ask.add_argument('--read-length', type=int, default=150)
    ask.add_argument('--kmer-size', type=int, default=21)
    ask.add_argument('--depths', default='5,10,15,20,30,50')
    ask.add_argument('--errors', default='0,0.005')
    args = ask.parse_args()

    reference, genes = read_fasta(args.reference), read_genes(args.genes)
    places = windows(genes)
    jobs = [(args.binary, reference, genes, places, depth, errors, args.read_length, args.samples, args.kmer_size)
            for errors in [float(x) for x in args.errors.split(',')] for depth in [int(x) for x in args.depths.split(',')]]
    start = time.time()
    with ProcessPoolExecutor() as pool:
        runs = list(pool.map(run, jobs))
    for r in runs:
        print(f"depth {r['depth']:3}x, errors {r['errors']:<6} {r['found']:5} of {r['genes']} found ({100 * r['found'] / r['genes']:.1f}%), "
              f"{r['missed_at_the_ends']} of the {r['missed']} missed lost the base in the first or the last {args.kmer_size} bases  {r['verdicts']}")

    out = {
        'reference': {'file': pathlib.Path(args.reference).name, 'bases': len(reference),
                      'md5': hashlib.md5(open(args.reference, 'rb').read()).hexdigest()},
        'genes': [g for g, _, _, _ in genes],
        'read_length': args.read_length, 'kmer_size': args.kmer_size, 'samples': args.samples,
        'what': 'one base lost at a random place inside each gene; found means the verdict is frameshift',
        'runs': runs,
    }
    pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + '\n')
    print(f'{args.out} written in {time.time() - start:.0f} s')


if __name__ == '__main__':
    main()
