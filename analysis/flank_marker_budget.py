#!/usr/bin/env python3
"""Per-locus informative-marker budget in the +-20 kb flanks.

likegt-hapmatch needs >=20 informative sites per flank for >=95% assignment accuracy
(measured; sequencing error is irrelevant above that). This asks, for each of the 265 SV
loci, whether the panel has that many usable sites in the flanks - using the delivered
full-genome ARG as the panel proxy. Streams one chunk at a time so memory stays flat.

Output: data/derived/g1k/flank_marker_budget.csv
"""
import gzip, glob, itertools, re
import numpy as np, pandas as pd, tskit

FLANK = 20000
MAC_MIN = 5
BASE = '/home/erikg/demoselex'
BED = f'{BASE}/data/share/g1k-arg/sv265_annotation.bed'
MASKS = f'{BASE}/data/share/g1k-arg/genomicSuperDups_hg38.txt.gz'
OUT = f'{BASE}/data/derived/g1k/flank_marker_budget.csv'


def load_masks():
    seg = {}
    with gzip.open(MASKS, 'rt') as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) > 7:
                try:
                    seg.setdefault(p[1].replace('chr', ''), []).append((int(p[2]), int(p[3])))
                except ValueError:
                    pass
    return seg


def main():
    seg = load_masks()
    bed = pd.read_csv(BED, sep='\t', comment='#', header=None)
    chunks = {}
    for f in sorted(glob.glob(f'{BASE}/data/derived/g1k/chr*_*_*.dated.trees')):
        m = re.search(r'chr(\d+)_(\d+)_(\d+)\.dated\.trees', f)
        chunks.setdefault(int(m.group(1)), []).append((int(m.group(2)), int(m.group(3)), f))

    # group loci by the chunk that covers their midpoint
    groups, no_cov = {}, []
    for r in bed.itertuples():
        chrom = int(str(r[1]).replace('chr', ''))
        start, end, gene = int(r[2]), int(r[3]), r[4]
        mid = (start + end) // 2
        pick = next(((cs, f) for cs, ce, f in chunks.get(chrom, []) if cs <= mid < ce), None)
        if pick is None:
            no_cov.append(dict(locus=gene, chrom=chrom, start=start, end=end, status='NO_COVERAGE'))
        else:
            groups.setdefault(pick[1], (pick[0], []))[1].append((gene, chrom, start, end))

    rows = []
    for n, (f, (cstart, loci)) in enumerate(sorted(groups.items()), 1):
        ts = tskit.TreeSequence.load(f)
        pos = np.asarray(ts.sites_position) + cstart
        for gene, chrom, start, end in loci:
            windows = [(start - FLANK, start), (end, end + FLANK)]
            idx = np.unique(np.concatenate([
                np.flatnonzero((pos >= lo) & (pos < hi)) for lo, hi in windows]))
            counts = []
            if idx.size:
                lo, hi = int(idx[0]), int(idx[-1]) + 1
                G = np.array([v.genotypes for v in itertools.islice(ts.variants(), lo, hi)],
                             dtype=np.int8)
                G = G[np.isin(np.arange(lo, hi), idx)]
                mac = np.minimum(G.sum(1), G.shape[1] - G.sum(1))
                usable = np.sort(pos[idx][mac >= MAC_MIN])
                segs = [(max(a, s), min(b, e)) for s, e in windows
                        for a, b in seg.get(str(chrom), []) if b > s and a < e]
                for lo_w, hi_w in windows:
                    mm = usable[(usable >= lo_w) & (usable < hi_w)]
                    if segs and mm.size:
                        masked = np.fromiter((any(a <= q < b for a, b in segs) for q in mm),
                                             dtype=bool, count=mm.size)
                        counts.append(int((~masked).sum()))
                    else:
                        counts.append(int(mm.size))
            else:
                counts = [0, 0]
            L, R = counts
            rows.append(dict(locus=gene, chrom=chrom, start=start, end=end,
                             markers_left=L, markers_right=R, min_flank=min(L, R),
                             status='OK' if min(L, R) >= 20
                             else ('MARGINAL' if min(L, R) >= 10 else 'INSUFFICIENT')))
        del ts
        print(f'[{n}/{len(groups)}] {f.split("/")[-1]}: {len(loci)} loci', flush=True)

    df = pd.DataFrame(rows + no_cov)
    df.to_csv(OUT, index=False)
    print('\n' + df.status.value_counts().to_string())
    print(f'\nloci with >=20 markers in BOTH flanks: {(df.min_flank >= 20).sum()}/{len(df)}')
    print(f'median of min-flank markers: {df.min_flank.median():.0f}')
    print('\nthinnest 10:')
    print(df.nsmallest(10, 'min_flank')[['locus', 'chrom', 'markers_left', 'markers_right',
                                         'status']].to_string(index=False))
    print(f'\nwrote {OUT}')


if __name__ == '__main__':
    main()
