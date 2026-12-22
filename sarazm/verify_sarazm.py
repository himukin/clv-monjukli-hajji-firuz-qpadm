#!/usr/bin/env python3
"""Nested qpAdm with Sarazm (Tajikistan, Chalcolithic) beside or instead of Monjukli.

  python sarazm/verify_sarazm.py quick                    refit every model from stored f-statistics (no genotypes needed)
  python sarazm/verify_sarazm.py full --aadr PREFIX       rebuild the f-statistics from AADR v66.p1 1240K first
Options: --out DIR (must not exist, default out_sarazm_quick / out_sarazm_full)   --threads N (default 3)
         --parts trio,main,s4910,s4290,s4910sg (default all five)

Needs the same software as ../verify.py, and uses its sample list and settings.

Parts:  trio     Sarazm I4290 + I4910; Hajji Firuz I2323, I2328, I4241 (the f-statistics already in ../fstats)
        main     Sarazm I4290 + I4910; Hajji Firuz I4241, I4349
        s4910 / s4290 / s4910sg   as trio, with one Sarazm record: I4910.AG / I4290.AG / I4910.SG (shotgun)
Tests:  A    T = EHG+CHG(+TTK)+Sar+Haj, remove Sar | Haj
        B    T = EHG+CHG(+TTK)+Mon+Sar, remove Mon | Sar
        C    T = EHG+CHG+TTK+Mon+Haj,   remove Mon | Haj, Sarazm added on the right
        D    T = EHG+CHG+TTK+Sar+Haj,   remove Sar | Haj, Monjukli added on the right
        E    Sar = TTK+Mon+Haj (also +CHG, +EHG+CHG), remove each: a control with Sarazm as the target
        ref  T = EHG+CHG(+TTK)+Mon+Haj, remove Mon | Haj: the published test on the same f-statistics
"""
import argparse, csv, gzip, re, shutil, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent))
import verify as V

POPS = V.RIGHT + 'EHG KhvAll CHG TTK Mon Haj Sar BP PV'.split()
PARTS = {'trio': None, 'main': ('main', ['I4290.AG', 'I4910.AG']), 's4910': ('trio', ['I4910.AG']), 's4290': ('trio', ['I4290.AG']), 's4910sg': ('trio', ['I4910.SG'])}
SITES = ('ALL', 'TV')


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
        if PARTS[p]: S = [(i, k) for i, k in V.samples(PARTS[p][0]) if k in POPS and k != 'Sar'] + [(i, 'Sar') for i in PARTS[p][1]]; pops = POPS
        else: S = V.samples('trio'); pops = V.BASIS['trio']
        assert len({i.split('.')[0] for i, _ in S}) == len(S) and {k for _, k in S} == set(pops)
        m = np.array(list(b'0129\n'), dtype='u1')[np.vstack([get(i) for i, _ in S] + [np.full(V.NSNP, 4, dtype='u1')]).T]
        m.tofile(g/f'{p}_ALL.geno'); m[tv].tofile(g/f'{p}_TV.geno')
        (g/f'{p}.ind').write_text(''.join(f'{i} U {k}\n' for i, k in S)); (g/f'{p}.pops').write_text('\n'.join(pops) + '\n')

    def go(j):
        p, s = j; f = f'{p}_{s}'
        V.par(g/f'{f}.par', genotypename=f'{f}.geno', snpname=f'{s}.snp', indivname=f'{p}.ind', poplistname=f'{p}.pops', fstatsoutname=f'{f}.fs', inbreed='NO', allsnps='YES', blgsize=0.05)
        V.run(['qpfstats', '-p', f'{f}.par'], g/f'{f}.log', g); shutil.move(g/f'{f}.fs', fs/f'{f}.fs')
    print(f'qpfstats: {2*len(parts)} runs', flush=True)
    with ThreadPoolExecutor(threads) as ex: list(ex.map(go, [(p, s) for s in SITES for p in parts]))
    for f in g.glob('*.geno'): f.unlink()       # large, and only written by this script
    return fs


def unpack(out, parts):
    fs = out/'fstats'; fs.mkdir()
    for p in parts:
        for s in SITES:
            with gzip.open((HERE.parent if p == 'trio' else HERE)/f'fstats/{p}_{s}.fs.gz') as a, open(fs/f'{p}_{s}.fs', 'wb') as b: shutil.copyfileobj(a, b)
    return fs


def tests():                    # test, target, base sources, sources removed one at a time, population added on the right
    for t in V.TARGETS:
        for b in (['EHG', 'CHG'], ['EHG', 'CHG', 'TTK']):
            for test, x in (('A', ['Sar', 'Haj']), ('B', ['Mon', 'Sar']), ('ref', ['Mon', 'Haj'])): yield test, t, b, x, ''
        yield 'C', t, b, ['Mon', 'Haj'], 'Sar'
        yield 'D', t, b, ['Sar', 'Haj'], 'Mon'
    for b in ([], ['CHG'], ['EHG', 'CHG']): yield 'E', 'Sar', b, ['TTK', 'Mon', 'Haj'], ''


def qpadm(a):
    fs, runs, (p, s, t, src, extra) = a; src = src.split('+'); right = V.RIGHT + extra.split()
    assert not {t, *src} & set(right) and t not in src and {'Sat', 'TAH'} <= set(right)
    f = runs/f"{p}_{s}_{t}_{'_'.join(src)}{'_right' + extra if extra else ''}"
    Path(f'{f}.left').write_text('\n'.join([t] + src) + '\n'); Path(f'{f}.right').write_text('\n'.join(right) + '\n')
    V.par(Path(f'{f}.par'), fstatsname=fs/f'{p}_{s}.fs', popleft=f'{f}.left', popright=f'{f}.right', inbreed='NO', details='YES', seed=100013)
    V.run(['qpAdm', '-p', f'{f}.par'], f'{f}.out', runs)
    return parse(Path(f'{f}.out').read_text(), p, s, t, src, extra)


def parse(o, p, s, t, src, extra):
    k = len(src); r = re.search(r'^summ:\s+\S+\s+\d+\s+(\S+)\s+(.*)', o, re.M); c = re.search(rf'^f4rank:\s+{k-1}\s+dof:\s+(\d+)\s+chisq:\s+(\S+)', o, re.M)
    e = re.search(r'std\. errors:(.*)', o)[1].split()[:k]
    return dict(panel=p, sites=s, target=t, sources='+'.join(src), extra_right=extra, dof=c[1], chi2=c[2], p=r[1], weights=' '.join(r[2].split()[:k]), se=' '.join(e))


def models(parts): return list(dict.fromkeys((p, s, t, '+'.join(b + x), e) for p in parts for s in SITES for _, t, b, xs, e in tests() for x in [xs] + [[y for y in xs if y != z] for z in xs]))


KEY = 'panel sites target sources extra_right'.split()
def index(R): return {tuple(r[k] for k in KEY): r for r in R}


def nested(R, parts):
    ix = index(R); N = []
    for p in parts:
        for s in SITES:
            for test, t, b, xs, e in tests():
                full = ix[p, s, t, '+'.join(b + xs), e]
                for x in xs:
                    r = ix[p, s, t, '+'.join(b + [y for y in xs if y != x]), e]
                    N.append(dict(panel=p, sites=s, test=test, target=t, base='+'.join(b), extra_right=e, removed=x, nested_p=f"{V.nested(full['chi2'], r['chi2']):.3g}", p_full=full['p'], p_without=r['p'],
                                  weights_defined='yes' if max(map(float, full['se'].split())) < 1 else 'no'))
    return N


def report(N):
    val = {(r['panel'], r['sites'], r['test'], r['target'], r['base'], r['removed']): f"{float(r['nested_p']):.2g}" for r in N}; seen = list(dict.fromkeys(r['panel'] for r in N))
    for test, xs, head in (('A', ('Sar', 'Haj'), 'A. Sarazm in place of Monjukli'), ('C', ('Mon', 'Haj'), 'C. Monjukli, with Sarazm on the right')):
        print(f'\n{head}: nested p for removing each source, all SNPs / transversions (beside EHG + CHG + TTK)')
        for t in V.TARGETS:
            for p in seen: print(f'  {t:7}{p:9}' + ''.join(f"  without {x} {val[p, 'ALL', test, t, 'EHG+CHG+TTK', x]:>8} / {val[p, 'TV', test, t, 'EHG+CHG+TTK', x]:<8}" for x in xs))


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
    out = Path(a.out or f'out_sarazm_{a.mode}').resolve(); out.mkdir(parents=True)
    fs = build(a.aadr, out, parts, a.threads) if a.mode == 'full' else unpack(out, parts); runs = out/'runs'; runs.mkdir(); (out/'results').mkdir()
    M = models(parts); print(f'qpAdm: {len(M)} runs', flush=True)
    with ThreadPoolExecutor(a.threads) as ex: R = list(ex.map(qpadm, [(fs, runs, m) for m in M]))
    N = nested(R, parts); V.write(out/'results/fits.csv', R); V.write(out/'results/nested.csv', N); report(N); sys.exit(1 if compare(R) else 0)


if __name__ == '__main__': main()
