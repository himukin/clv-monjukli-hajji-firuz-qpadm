#!/usr/bin/env python3
"""Nested qpAdm for PG2004 and four Berezhnovka genomes, with PG2001 and VJ1001 left out of every f-statistic.

  python bp5/verify_bp5.py quick                    refit every model from stored f-statistics (no genotypes needed)
  python bp5/verify_bp5.py full --aadr PREFIX       rebuild the f-statistics from AADR v66.p1 1240K first
Options: --out DIR (must not exist, default out_bp5_quick / out_bp5_full)   --threads N (default 3)
         --parts trio5,main5,akn5,split5,indiv5 (default all five)

Needs the same software as ../verify.py, and uses its sample list and settings.

Parts:  trio5    the published trio panel (Hajji Firuz I2323, I2328, I4241) without PG2001 and VJ1001
        main5    Hajji Firuz I4241, I4349; Sarazm I4290 + I4910; without PG2001 and VJ1001
        akn5     trio5 + Aknashen (I3931.AG.TW, NEO110.SG)
        split5   akn5, with the five genomes split into BRZ (four Berezhnovka) and PG2004
        indiv5   akn5, with each of the five genomes as its own target
Models: T = EHG+CHG(+TTK) + a pair of sources, then one of the pair is removed.
        Pairs: Mon+Haj, Sar+Haj, and Mon+Sar (trio5, main5) or Mon+Akn (akn5, split5, indiv5).
        trio5 and main5 also move Sarazm or Monjukli to the right.
"""
import argparse, csv, gzip, re, shutil, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent))
import verify as V

SITES = ('ALL', 'TV'); PARTS = ('trio5', 'main5', 'akn5', 'split5', 'indiv5')
FIVE = ['I22199.AG.TW', 'I22200.AG', 'I22201.AG.TW', 'I22202.AG', 'PG2004.AG']; EXCLUDED = {'PG2001', 'VJ1001'}
SARAZM = [('I4290.AG', 'Sar'), ('I4910.AG', 'Sar')]; AKNASHEN = [('I3931.AG.TW', 'Akn'), ('NEO110.SG', 'Akn')]
short = lambda i: i.split('.')[0]


def panel(p):                   # [(genome, label)], population order for qpfstats
    trio = [(i, k) for i, k in V.samples('trio') if k != 'PV']; order = [k for k in V.BASIS['trio'] if k != 'PV']
    if p == 'trio5': S, pops = trio, order
    elif p == 'main5':
        pops = V.RIGHT + 'EHG KhvAll CHG TTK Mon Haj Sar BP'.split(); S = [(i, k) for i, k in V.samples('main') if k in pops and k != 'Sar'] + SARAZM
    elif p == 'akn5': S, pops = trio + AKNASHEN, order + ['Akn']
    else:
        name = short if p == 'indiv5' else lambda i: 'PG2004' if i == 'PG2004.AG' else 'BRZ'
        S = [(i, name(i) if k == 'BP' else k) for i, k in trio + AKNASHEN]
        pops = [k for k in order if k != 'BP'] + ['Akn'] + (sorted(map(short, FIVE)) if p == 'indiv5' else ['BRZ', 'PG2004'])
    ids = {short(i) for i, _ in S}
    assert len(ids) == len(S) and {k for _, k in S} == set(pops) and not EXCLUDED & ids and set(FIVE) <= {i for i, _ in S}
    return S, pops


def build(prefix, out, parts, threads):
    import numpy as np
    need = [Path(f'{prefix}{s}') for s in ('.geno', '.snp', '.ind')]
    for f in need:
        if not f.exists(): sys.exit(f'missing {f}')
    with open(need[0], 'rb') as h: head = h.read(48).split()
    if head[0] != b'TGENO': sys.exit('expected the transposed (TGENO) AADR .geno file')
    pos = {l.split()[0]: j for j, l in enumerate(open(need[2]))}; assert len(pos) == int(head[1]), '.ind and .geno disagree'
    arr = np.memmap(need[0], dtype='u1', mode='r', offset=48).reshape(len(pos), -1); snp = []
    with open(need[1]) as h:
        for l in h:
            snp.append(l.rstrip('\n'))
            if len(snp) == V.NSNP: break
    tv = np.array([{*l.split()[4:6]} not in ({'A', 'G'}, {'C', 'T'}) for l in snp]); assert tv.sum() == V.NTV, 'different AADR release?'
    get = lambda i: ((arr[pos[i], :, None] >> np.array([6, 4, 2, 0], dtype='u1')) & 3).ravel()[:V.NSNP]
    g = out/'geno'; g.mkdir(); fs = out/'fstats'; fs.mkdir()
    (g/'ALL.snp').write_text('\n'.join(snp) + '\n'); (g/'TV.snp').write_text('\n'.join(l for l, k in zip(snp, tv) if k) + '\n')
    for p in parts:
        S, pops = panel(p)
        m = np.array(list(b'0129\n'), dtype='u1')[np.vstack([get(i) for i, _ in S] + [np.full(V.NSNP, 4, dtype='u1')]).T]
        m.tofile(g/f'{p}_ALL.geno'); m[tv].tofile(g/f'{p}_TV.geno')
        (g/f'{p}.ind').write_text(''.join(f'{i} U {k}\n' for i, k in S)); (g/f'{p}.pops').write_text('\n'.join(pops) + '\n')

    def go(j):
        p, s = j; f = f'{p}_{s}'
        V.par(g/f'{f}.par', genotypename=f'{f}.geno', snpname=f'{s}.snp', indivname=f'{p}.ind', poplistname=f'{p}.pops', fstatsoutname=f'{f}.fs', inbreed='NO', allsnps='YES', blgsize=0.05)
        V.run(['qpfstats', '-p', f'{f}.par'], g/f'{f}.log', g); shutil.move(g/f'{f}.fs', fs/f'{f}.fs')
    print(f'qpfstats: {2*len(parts)} runs', flush=True)
    with ThreadPoolExecutor(threads) as ex: list(ex.map(go, [(p, s) for s in SITES for p in reversed(parts)]))   # largest first
    for f in g.glob('*.geno'): f.unlink()       # large, and only written by this script
    return fs


def unpack(out, parts):
    fs = out/'fstats'; fs.mkdir()
    for p in parts:
        for s in SITES:
            with gzip.open(HERE/f'fstats/{p}_{s}.fs.gz') as a, open(fs/f'{p}_{s}.fs', 'wb') as b: shutil.copyfileobj(a, b)
    return fs


def tests(p):                   # target, base sources, pair removed one at a time, population added on the right
    T = {'split5': ['BRZ', 'PG2004'], 'indiv5': ['PG2004', 'I22199', 'I22200', 'I22201', 'I22202']}.get(p, ['BP', 'KhvAll']); B = (['EHG', 'CHG', 'TTK'], ['EHG', 'CHG'])
    third = ['Mon', 'Sar'] if p in ('trio5', 'main5') else ['Mon', 'Akn']
    for t in T:
        for b in B:
            for x in (['Mon', 'Haj'], ['Sar', 'Haj'], third): yield t, b, x, ''
        if p in ('trio5', 'main5'): yield t, B[0], ['Mon', 'Haj'], 'Sar'; yield t, B[0], ['Sar', 'Haj'], 'Mon'


def qpadm(a):
    fs, runs, (p, s, t, src, extra) = a; src = src.split('+'); right = V.RIGHT + extra.split()
    S = panel(p)[0]; L = {short(i) for i, k in S if k in {t, *src}}; R = {short(i) for i, k in S if k in right}
    assert not L & R and t not in src and {'SATP', 'AH1', 'AH2', 'AH4'} <= R        # Satsurblia and Tepe Abdul Hosein on the right in every model
    f = runs/f"{p}_{s}_{t}_{'_'.join(src)}{'_right' + extra if extra else ''}"
    Path(f'{f}.left').write_text('\n'.join([t] + src) + '\n'); Path(f'{f}.right').write_text('\n'.join(right) + '\n')
    V.par(Path(f'{f}.par'), fstatsname=fs/f'{p}_{s}.fs', popleft=f'{f}.left', popright=f'{f}.right', inbreed='NO', details='YES', seed=100013)
    V.run(['qpAdm', '-p', f'{f}.par'], f'{f}.out', runs); o = Path(f'{f}.out').read_text(); k = len(src)
    r = re.search(r'^summ:\s+\S+\s+\d+\s+(\S+)\s+(.*)', o, re.M); c = re.search(rf'^f4rank:\s+{k-1}\s+dof:\s+(\d+)\s+chisq:\s+(\S+)', o, re.M)
    return dict(panel=p, sites=s, target=t, sources='+'.join(src), extra_right=extra, dof=c[1], chi2=c[2], p=r[1], weights=' '.join(r[2].split()[:k]), se=' '.join(re.search(r'std\. errors:(.*)', o)[1].split()[:k]))


def models(parts): return list(dict.fromkeys((p, s, t, '+'.join(b + x), e) for p in parts for s in SITES for t, b, xs, e in tests(p) for x in [xs] + [[y for y in xs if y != z] for z in xs]))


KEY = 'panel sites target sources extra_right'.split()
def index(R): return {tuple(r[k] for k in KEY): r for r in R}


def nested(R, parts):
    ix = index(R); N = []
    for p in parts:
        for s in SITES:
            for t, b, xs, e in tests(p):
                full = ix[p, s, t, '+'.join(b + xs), e]
                for x in xs:
                    r = ix[p, s, t, '+'.join(b + [y for y in xs if y != x]), e]
                    N.append(dict(panel=p, sites=s, target=t, base='+'.join(b), pair='+'.join(xs), extra_right=e, removed=x, nested_p=f"{V.nested(full['chi2'], r['chi2']):.3g}", p_full=full['p'], p_without=r['p'],
                                  weights_defined='yes' if max(map(float, full['se'].split())) < 1 else 'no'))
    return N


def report(N):
    val = {(r['panel'], r['sites'], r['target'], r['base'], r['pair'], r['extra_right'], r['removed']): f"{float(r['nested_p']):.2g}" for r in N}
    print('\nNested p for removing each source, all SNPs / transversions (beside EHG + CHG + TTK)')
    for p, t, b, pair, e in dict.fromkeys((r['panel'], r['target'], r['base'], r['pair'], r['extra_right']) for r in N):
        if b == 'EHG+CHG+TTK' and not e and pair != 'Mon+Sar': print(f'  {p:8}{t:8}' + ''.join(f"  without {x} {val[p, 'ALL', t, b, pair, e, x]:>8} / {val[p, 'TV', t, b, pair, e, x]:<8}" for x in pair.split('+')))


def compare(R):
    E = index(csv.DictReader(open(HERE/'expected/fits.csv'))); bad = same = loose = 0
    for k, r in index(R).items():
        e = E[k]; nums = lambda x, c: [float(y) for y in x[c].split()]; same += r == e
        undefined = max(nums(e, 'se')) >= 1; loose += undefined         # sources inseparable: only chi2 is comparable
        if abs(float(r['chi2']) - float(e['chi2'])) > .05 or (not undefined and max(abs(a - b) for a, b in zip(nums(r, 'weights'), nums(e, 'weights'))) > .005): bad += 1; print('DIFFERS', *k, r['chi2'], e['chi2'])
    print(f'\n{len(R)} models: {same} identical, {bad} outside tolerance ({loose} have undefined weights, compared on chi2 only)\n' + ('NOT REPRODUCED' if bad else 'REPRODUCED')); return bad


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('mode', choices=['quick', 'full']); a.add_argument('--aadr'); a.add_argument('--out')
    a.add_argument('--threads', type=int, default=3); a.add_argument('--parts', default=','.join(PARTS)); a = a.parse_args(); parts = a.parts.split(',')
    if not set(parts) <= set(PARTS): sys.exit(f'--parts must be among {",".join(PARTS)}')
    if a.mode == 'full' and not a.aadr: sys.exit('full needs --aadr PREFIX')
    for t in ['qpAdm'] + ['qpfstats']*(a.mode == 'full'):
        if not shutil.which(t): sys.exit(f'{t} is not on PATH')
    out = Path(a.out or f'out_bp5_{a.mode}').resolve(); out.mkdir(parents=True)
    fs = build(a.aadr, out, parts, a.threads) if a.mode == 'full' else unpack(out, parts); runs = out/'runs'; runs.mkdir(); (out/'results').mkdir()
    M = models(parts); print(f'qpAdm: {len(M)} runs', flush=True)
    with ThreadPoolExecutor(a.threads) as ex: R = list(ex.map(qpadm, [(fs, runs, m) for m in M]))
    N = nested(R, parts); V.write(out/'results/fits.csv', R); V.write(out/'results/nested.csv', N); report(N); sys.exit(1 if compare(R) else 0)


if __name__ == '__main__': main()
