#!/usr/bin/env python3
"""Monjukli or Hajji Firuz ancestry in the Eneolithic Volga steppe: nested qpAdm test.

  python verify.py quick                     refit every model from the f-statistics in fstats/ (no genotypes needed)
  python verify.py full --aadr PREFIX        rebuild the f-statistics from AADR v66.p1 1240K first, then refit
                                             (PREFIX.geno, PREFIX.snp, PREFIX.ind)
Options: --out DIR (must not exist, default out_quick / out_full)   --threads N (default 3)
         --parts main,trio,single (default all three)

Needs numpy (full only) and ADMIXTOOLS 8.0.2 (qpAdm, qpfstats) on PATH.

Model:  T = EHG + CHG + TTK + Mon + Haj, then the same model without Mon or without Haj.
Right:  Mbuti Ust Tian WHG Anat Nat Sat WSHG AG3 TAH Onge   (identical in every nested pair)
Test:   chi2(model without X) - chi2(full model), 1 degree of freedom; negative differences are set to 0 (p = 1).
"""
import argparse, csv, gzip, math, re, shutil, subprocess as sp, sys, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
RIGHT = 'Mbuti Ust Tian WHG Anat Nat Sat WSHG AG3 TAH Onge'.split()
BASIS = {   # population order for qpfstats; the first is the base population
    'main': RIGHT + 'EHG KhvAll CHG TTK Mon BP PV Haj'.split(),
    'trio': RIGHT + 'EHG KhvAll CHG TTK Mon Haj SehGabi_C Sar Iran Wez BP PV'.split()}
TARGETS = ('BP', 'KhvAll', 'PV')
NSNP = 1150639          # autosomal 1240K sites = the first NSNP rows of the AADR .snp file
NTV = 228560            # of which transversions


def samples(panel):
    return [(r['genetic_id'], r['label']) for r in csv.DictReader(open(HERE/'samples.csv')) if r[f'in_{panel}'] == '1']


def par(path, **kw):
    path.write_text(''.join(f'{k}: {v}\n' for k, v in kw.items()))


def run(cmd, log, cwd):
    with open(log, 'w') as h:
        if sp.run(cmd, cwd=cwd, stdout=h, stderr=sp.STDOUT).returncode: sys.exit(f'{cmd[0]} failed, see {log}')


# ---------- f-statistics from AADR genotypes ----------
def build(prefix, out, parts, threads):
    import numpy as np
    need = [Path(f'{prefix}{s}') for s in ('.geno', '.snp', '.ind')]
    for f in need:
        if not f.exists(): sys.exit(f'missing {f}')
    with open(need[0], 'rb') as h: head = h.read(48).split()
    if head[0] != b'TGENO': sys.exit('expected the transposed (TGENO) AADR .geno file')
    pos = {l.split()[0]: j for j, l in enumerate(open(need[2]))}
    assert len(pos) == int(head[1]), '.ind and .geno disagree'
    arr = np.memmap(need[0], dtype='u1', mode='r', offset=48).reshape(len(pos), -1)
    snp = []
    with open(need[1]) as h:
        for l in h:
            snp.append(l.rstrip('\n'))
            if len(snp) == NSNP: break
    assert {l.split()[1] for l in snp} == {str(c) for c in range(1, 23)}, 'first rows are not the 22 autosomes'
    tv = np.array([{*l.split()[4:6]} not in ({'A', 'G'}, {'C', 'T'}) for l in snp])
    assert tv.sum() == NTV, f'{tv.sum()} transversions, expected {NTV}: different AADR release?'
    get = lambda i: ((arr[pos[i], :, None] >> np.array([6, 4, 2, 0], dtype='u1')) & 3).ravel()[:NSNP]
    g = out/'geno'; g.mkdir(); (g/'ALL.snp').write_text('\n'.join(snp) + '\n')
    (g/'TV.snp').write_text('\n'.join(l for l, k in zip(snp, tv) if k) + '\n')
    fs = out/'fstats'; (fs/'single').mkdir(parents=True); jobs = []

    def job(name, geno, sites, ind, pops):
        (g/f'{name}.pops').write_text('\n'.join(pops) + '\n')
        par(g/f'{name}.par', genotypename=f'{geno}_{sites}.geno', snpname=f'{sites}.snp', indivname=ind, poplistname=f'{name}.pops',
            fstatsoutname=f'{name}.fs', inbreed='NO', allsnps='YES', blgsize=0.05)
        jobs.append((name, fs/('single' if name.startswith('single_') else '.')/f"{name.removeprefix('single_')}.fs"))
    for panel in ('main', 'trio'):
        if panel not in parts and not (panel == 'trio' and 'single' in parts): continue
        S = samples(panel); miss = [i for i, _ in S if i not in pos]; assert not miss, f'not in this AADR release: {miss}'
        assert len({i.split('.')[0] for i, _ in S}) == len(S), 'individual listed twice'
        m = np.array(list(b'0129\n'), dtype='u1')[np.vstack([get(i) for i, _ in S] + [np.full(NSNP, 4, dtype='u1')]).T]
        m.tofile(g/f'{panel}_ALL.geno'); (g/f'{panel}.ind').write_text(''.join(f'{i} U {k}\n' for i, k in S))
        if panel in parts:
            m[tv].tofile(g/f'{panel}_TV.geno')
            for s in ('ALL', 'TV'): job(f'{panel}_{s}', panel, s, f'{panel}.ind', BASIS[panel])
        if panel == 'trio' and 'single' in parts:
            short = lambda i: i.split('.')[0]
            (g/'single.ind').write_text(''.join(f'{i} U {short(i) if k in TARGETS else k}\n' for i, k in S))
            for i, k in S:
                if k in TARGETS: job(f'single_{short(i)}', 'trio', 'ALL', 'single.ind', RIGHT + ['EHG', 'CHG', 'TTK', 'Mon', 'Haj', short(i)])
    print(f'qpfstats: {len(jobs)} runs', flush=True)

    def go(j): run(['qpfstats', '-p', f'{j[0]}.par'], g/f'{j[0]}.log', g); shutil.move(g/f'{j[0]}.fs', j[1])
    with ThreadPoolExecutor(threads) as ex: list(ex.map(go, jobs))
    for f in g.glob('*.geno'): f.unlink()       # large, and only written by this script
    return fs


def unpack(out, parts):
    fs = out/'fstats'; (fs/'single').mkdir(parents=True)
    for f in (HERE/'fstats').glob('*.fs.gz'):
        if f.name.split('_')[0] in parts:
            with gzip.open(f) as a, open(fs/f.name.removesuffix('.gz'), 'wb') as b: shutil.copyfileobj(a, b)
    if 'single' in parts: zipfile.ZipFile(HERE/'fstats/single.zip').extractall(fs/'single')
    return fs


# ---------- qpAdm ----------
def qpadm(a):
    fs, runs, name, t, src = a
    assert not {t, *src} & set(RIGHT) and {'Sat', 'TAH'} <= set(RIGHT)
    f = runs/name; Path(f'{f}.left').write_text('\n'.join([t] + src) + '\n'); Path(f'{f}.right').write_text('\n'.join(RIGHT) + '\n')
    par(Path(f'{f}.par'), fstatsname=fs, popleft=f'{f}.left', popright=f'{f}.right', inbreed='NO', details='YES', seed=100013)
    run(['qpAdm', '-p', f'{f}.par'], f'{f}.out', runs); o = Path(f'{f}.out').read_text(); k = len(src)
    s = re.search(r'^summ:\s+\S+\s+\d+\s+(\S+)\s+(.*)', o, re.M)
    c = re.search(rf'^f4rank:\s+{k-1}\s+dof:\s+(\d+)\s+chisq:\s+(\S+)', o, re.M)
    e = re.search(r'std\. errors:(.*)', o)[1].split()[:k]
    return dict(target=t, sources='+'.join(src), dof=c[1], chi2=c[2], p=s[1], weights=' '.join(s[2].split()[:k]), se=' '.join(e))


def models(ttk): return [['EHG', 'CHG'] + ttk + x for x in ([], ['Mon'], ['Haj'], ['Mon', 'Haj'])]


def nested(full, reduced): return math.erfc(math.sqrt(max(float(reduced) - float(full), 0) / 2))


def write(path, rows):
    with open(path, 'w', newline='') as h: w = csv.DictWriter(h, rows[0]); w.writeheader(); w.writerows(rows)


def fit(fs, out, parts, threads):
    runs = out/'runs'; runs.mkdir(); (out/'results').mkdir(); jobs = []; key = []
    group = {i.split('.')[0]: k for i, k in samples('trio') if k in TARGETS}
    for part in ('main', 'trio'):
        if part in parts:
            for s in ('ALL', 'TV'):
                for t in TARGETS:
                    for ttk in ([], ['TTK']):
                        for src in models(ttk): jobs.append((fs/f'{part}_{s}.fs', runs, f"{part}_{s}_{t}_{'_'.join(src)}", t, src)); key.append((part, s))
    if 'single' in parts:
        for t in group:
            for src in models(['TTK'])[1:]: jobs.append((fs/f'single/{t}.fs', runs, f"single_{t}_{'_'.join(src)}", t, src)); key.append(('single', 'ALL'))
    print(f'qpAdm: {len(jobs)} runs', flush=True)
    with ThreadPoolExecutor(threads) as ex: R = [dict(panel=p, sites=s, **r) for (p, s), r in zip(key, ex.map(qpadm, jobs))]
    write(out/'results/fits.csv', R); ix = {(r['panel'], r['sites'], r['target'], r['sources']): r for r in R}; N = []
    for (p, s, t, src), r in ix.items():
        if not src.endswith('Mon+Haj'): continue
        b = src.removesuffix('+Mon+Haj'); a = {x: ix[p, s, t, f'{b}+{y}'] for x, y in (('Mon', 'Haj'), ('Haj', 'Mon'))}
        N.append(dict(panel=p, sites=s, group=group.get(t, t), target=t, base=b, p_full=r['p'], chi2_full=r['chi2'], chi2_without_Mon=a['Mon']['chi2'], chi2_without_Haj=a['Haj']['chi2'],
                      nested_p_Mon=f"{nested(r['chi2'], a['Mon']['chi2']):.6g}", nested_p_Haj=f"{nested(r['chi2'], a['Haj']['chi2']):.6g}"))
    write(out/'results/nested.csv', N); return R, N


def report(N):
    print('\nNested p-value for removing each source (low = still needed), beside EHG + CHG + TTK')
    for r in N:
        if r['panel'] != 'single' and r['base'].endswith('TTK'):
            print(f"  {r['panel']:5}{r['sites']:4}{r['target']:7} full model p={float(r['p_full']):<8.3g} without Mon p={float(r['nested_p_Mon']):<9.2g} without Haj p={float(r['nested_p_Haj']):.2g}")
    S = [r for r in N if r['panel'] == 'single']
    if S: print('Single genomes (nested p < 0.05)')
    for g in TARGETS:
        c = [(float(r['nested_p_Mon']) < .05, float(r['nested_p_Haj']) < .05) for r in S if r['group'] == g]
        if c: print(f"  {g:7} n={len(c):<3} only Mon {c.count((True, False))}, only Haj {c.count((False, True))}, both {c.count((True, True))}, neither {c.count((False, False))}")


def compare(R):
    E = {(r['panel'], r['sites'], r['target'], r['sources']): r for r in csv.DictReader(open(HERE/'expected/fits.csv'))}
    same = 0; dc = dw = 0.0
    for r in R:
        e = E[r['panel'], r['sites'], r['target'], r['sources']]; same += e == r
        dc = max(dc, abs(float(e['chi2']) - float(r['chi2']))); dw = max(dw, *(abs(float(a) - float(b)) for a, b in zip(e['weights'].split(), r['weights'].split())))
    print(f'\n{same} of {len(R)} fits identical to expected/fits.csv; largest difference: chi2 {dc:.3f}, weight {dw:.3f}')
    ok = dc <= 0.05 and dw <= 0.005; print('REPRODUCED' if ok else 'NOT REPRODUCED within tolerance (chi2 0.05, weight 0.005)'); return ok


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('mode', choices=['quick', 'full']); a.add_argument('--aadr'); a.add_argument('--out'); a.add_argument('--threads', type=int, default=3)
    a.add_argument('--parts', default='main,trio,single'); a = a.parse_args(); parts = a.parts.split(',')
    if not set(parts) <= {'main', 'trio', 'single'}: sys.exit('--parts takes main, trio, single')
    if a.mode == 'full' and not a.aadr: sys.exit('full needs --aadr PREFIX')
    for tool in ['qpAdm'] + ['qpfstats'] * (a.mode == 'full'):
        if not shutil.which(tool): sys.exit(f'{tool} not found on PATH (ADMIXTOOLS)')
    out = Path(a.out or f'out_{a.mode}').resolve()
    if out.exists(): sys.exit(f'{out} already exists; choose a new folder with --out')
    out.mkdir(parents=True)
    fs = build(a.aadr, out, parts, a.threads) if a.mode == 'full' else unpack(out, parts)
    R, N = fit(fs, out, parts, a.threads); report(N); sys.exit(0 if compare(R) else 1)
