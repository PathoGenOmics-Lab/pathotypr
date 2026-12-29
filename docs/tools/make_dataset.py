"""Build the small invented dataset the documentation examples are run on.

Everything is synthetic and seeded: a 4,000 bp reference, a seven-marker lineage
panel, a WHO-shaped resistance panel over two invented genes, three assemblies
built on lineage backgrounds, error-free reads, a training FASTA and three match
references.
"""
import random
import sys
from pathlib import Path

OUT = Path(sys.argv[1])
rng = random.Random(20261101)
BASES = 'ACGT'
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
STOPS = {'TAA', 'TAG', 'TGA'}
SENSE = [a + b + c for a in BASES for b in BASES for c in BASES if a + b + c not in STOPS]

def rc(s):
    return ''.join(COMP[b] for b in reversed(s))

L = 4000
ref = [rng.choice(BASES) for _ in range(L)]

def put(pos, s):
    for i, b in enumerate(s):
        ref[pos - 1 + i] = b

# geneR: + strand, 3001..3600, 200 codons, ATG ... TAA, no stop in between.
codons = ['ATG'] + [rng.choice(SENSE) for _ in range(198)] + ['TAA']
codons[50 - 1] = 'TCG'   # S50
codons[70 - 1] = 'GCG'   # A70
put(3001, ''.join(codons))
put(2986, 'C')           # c.-15
# geneI: - strand, 3701..3898, 66 codons read right to left.
icodons = ['ATG'] + [rng.choice(SENSE) for _ in range(64)] + ['TGA']
icodons[15 - 1] = 'AGC'  # S15
put(3701, rc(''.join(icodons)))
put(2206, 'TCAG')        # the L4.9 deletion drops the A of TCAG

LIN = [(301, 'L1'), (702, 'L1;L1.1'), (1103, 'L2'), (1504, 'L2;L2.2'),
       (2105, 'L4;L4.9'), (2207, 'L4;L4.9'), (2606, 'L4')]
lin_markers = []
for pos, path in LIN:
    r = ref[pos - 1]
    if pos == 2207:
        lin_markers.append((pos, 'CA', 'C', path))
    else:
        lin_markers.append((pos, r, rng.choice([b for b in BASES if b != r]), path))

def mut(pos, alt):
    return (pos, ref[pos - 1], alt)
RES = [
    (mut(2986, 'T'), 'RIF', 'geneR_c.-15C>T', '5) Not assoc w R', 'geneR', 'c.-15C>T'),
    (mut(3149, 'T'), 'RIF', 'geneR_S50L', '1) Assoc w R', 'geneR', 'S50L'),
    (mut(3209, 'T'), 'RIF', 'geneR_A70V', '3) Uncertain significance', 'geneR', 'A70V'),
    (mut(3855, 'G'), 'INH', 'geneI_S15T', '1) Assoc w R', 'geneI', 'S15T'),
]
REF = ''.join(ref)
assert REF[2205:2209] == 'TCAG' and all(REF[p - 1] == 'C' for p in (2986, 3149, 3209, 3855))

def wrap(s, n=60):
    return '\n'.join(s[i:i + n] for i in range(0, len(s), n))

def apply(seq, changes):
    """changes: (pos, ref, alt) on reference coordinates, applied right to left."""
    s = list(seq)
    for pos, r, a in sorted(changes, key=lambda c: -c[0]):
        assert ''.join(s[pos - 1:pos - 1 + len(r)]) == r, (pos, r)
        s[pos - 1:pos - 1 + len(r)] = list(a)
    return ''.join(s)

def lm(pos):
    m = next(x for x in lin_markers if x[0] == pos)
    return (m[0], m[1], m[2])

def rm(name):
    return next(x for x in RES if x[2] == name)[0]

# Lineage backgrounds: the lineage's markers plus 15 SNPs every member shares.
# No SNP lands within 40 bases of a marker, so none touches a marker's k-mer
# or anchors.
protected = {p for p, *_ in lin_markers} | {2111, 2986, 3149, 3209, 3855}
used = set()
def free_pos():
    while True:
        p = rng.randrange(50, 3950)
        if p not in used and all(abs(p - t) > 40 for t in protected):
            used.add(p)
            return p
def snp(p):
    r = REF[p - 1]
    return (p, r, rng.choice([b for b in BASES if b != r]))
BACK = {}
for lin, top in [('L1', [301, 702]), ('L2', [1103, 1504]), ('L4', [2105, 2606])]:
    BACK[lin] = [lm(p) for p in top] + [snp(free_pos()) for _ in range(15)]

samples = {
    'sample_A': BACK['L2'] + [rm('geneR_S50L')],
    'sample_B': BACK['L4'] + [(2111, REF[2110], next(b for b in BASES if b != REF[2110])),
                              lm(2207), rm('geneI_S15T'), rm('geneR_A70V')],
    'sample_C': [c for c in BACK['L4'] if c[0] != 2105] + [rm('geneR_c.-15C>T')],
}
genomes = {name: apply(REF, ch) for name, ch in samples.items()}
# sample_C lost the 201 bases 2050..2250, where the L4.9 markers sit.
gC = genomes['sample_C']
genomes['sample_C'] = gC[:2050 - 1] + gC[2250:]

(OUT / 'genomes').mkdir(parents=True, exist_ok=True)
(OUT / 'reads').mkdir(exist_ok=True)
(OUT / 'reference.fasta').write_text(f'>toy_ref invented example reference\n{wrap(REF)}\n')
for name, g in genomes.items():
    (OUT / 'genomes' / f'{name}.fasta').write_text(f'>{name}\n{wrap(g)}\n')

with open(OUT / 'lineage_markers.tsv', 'w') as f:
    f.write('position\tref_base\talt_base\tlineage1\tlineage2\n')
    for pos, r, a, path in lin_markers:
        f.write('\t'.join([str(pos), r, a] + path.split(';')) + '\n')
with open(OUT / 'resistance_markers.tsv', 'w') as f:
    f.write('#pos\tref\talt\tdrug\tresistance\tmarker_name\tgrade\tgene\tmutation\n')
    for (pos, r, a), drug, name, grade, gene, m in RES:
        f.write('\t'.join([str(pos), r, a, drug, drug + '-R', name, grade, gene, m]) + '\n')
with open(OUT / 'annotation.gff', 'w') as f:
    f.write('##gff-version 3\n')
    f.write('toy_ref\tinvented\tCDS\t3001\t3600\t.\t+\t0\tID=cds-geneR;gene=geneR;locus_tag=TOY_0001\n')
    f.write('toy_ref\tinvented\tCDS\t3701\t3898\t.\t-\t0\tID=cds-geneI;gene=geneI;locus_tag=TOY_0002\n')
with open(OUT / 'samples.tsv', 'w') as f:
    for name in genomes:
        f.write(f'{name}\tgenomes/{name}.fasta\tannotation.gff\n')

def reads(name, g, depth=30, rl=100):
    """Error-free single-end reads, half of them reverse-complemented."""
    n = len(g) * depth // rl
    with open(OUT / 'reads' / f'{name}.fastq', 'w') as f:
        for i in range(n):
            s = rng.randrange(0, len(g) - rl + 1)
            r = g[s:s + rl]
            if rng.random() < 0.5:
                r = rc(r)
            f.write(f'@{name}_read{i + 1:04d}\n{r}\n+\n{"I" * rl}\n')
for name, g in genomes.items():
    reads(name, g)
with open(OUT / 'reads.tsv', 'w') as f:
    for name in genomes:
        f.write(f'{name}\treads/{name}.fastq\n')

# Training: ten genomes per lineage, each its background plus 3 private SNPs.
with open(OUT / 'training.fasta', 'w') as f:
    for lin in ['L1', 'L2', 'L4']:
        for i in range(1, 11):
            priv = [snp(free_pos()) for _ in range(3)]
            f.write(f'>{lin} toy_{lin}_{i:02d}\n{wrap(apply(REF, BACK[lin] + priv))}\n')
with open(OUT / 'references.fasta', 'w') as f:
    for lin in ['L1', 'L2', 'L4']:
        f.write(f'>ref_{lin} invented {lin} representative\n{wrap(apply(REF, BACK[lin]))}\n')
with open(OUT / 'queries.fasta', 'w') as f:
    for name in genomes:
        f.write(f'>{name}\n{wrap(genomes[name])}\n')
    f.write(f'>masked_1 all bases masked\n{wrap("N" * 300)}\n')
print('reference', len(REF), 'genomes', {k: len(v) for k, v in genomes.items()})
