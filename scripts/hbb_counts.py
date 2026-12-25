import gzip
from collections import defaultdict

meta = {}
with open('metadata/pop_8pops.tsv') as f:
    next(f)
    for line in f:
        sid, pop, _ = line.rstrip().split('\t')
        meta[sid] = pop

targets = {
    5248232: 'HbS (rs334)',
    5248155: 'HbE (rs33950507)',
    5248159: 'IVS-I-5 (rs33915217)',
}

pops = ['GIH', 'PJL', 'BEB', 'STU', 'ITU', 'CEU', 'CHB', 'YRI']
out_rows = []

with gzip.open('data/hbb_region.vcf.gz', 'rt') as f:
    for line in f:
        if line.startswith('##'):
            continue
        if line.startswith('#CHROM'):
            samples = line.rstrip().split('\t')[9:]
            continue
        fields = line.rstrip().split('\t')
        pos = int(fields[1])
        if pos not in targets:
            continue
        ref, alt = fields[3], fields[4]
        ac = defaultdict(int)
        an = defaultdict(int)
        for s, gt in zip(samples, fields[9:]):
            p = meta[s]
            alleles = gt.split(':')[0].replace('|', '/').split('/')
            for a in alleles:
                if a != '.':
                    an[p] += 1
                    if a != '0':
                        ac[p] += 1
        row = [targets[pos], f'11:{pos}', f'{ref}>{alt}']
        for p in pops:
            row.append(f'{ac[p]}/{an[p]}')
        out_rows.append(row)

header = ['Variant', 'Coord', 'Ref>Alt'] + pops
print('\t'.join(header))
for r in out_rows:
    print('\t'.join(r))

with open('results/tables/hbb_variant_counts.tsv', 'w') as out:
    out.write('\t'.join(header) + '\n')
    for r in out_rows:
        out.write('\t'.join(r) + '\n')
