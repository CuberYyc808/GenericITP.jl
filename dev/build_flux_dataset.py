#!/usr/bin/env python3
"""Build the separatrix flux dataset files (LISA 0PA layout) from the per-point GSN TOMLs on the Cluster.

    python3 build_flux_dataset.py <outdir>

Grid rows: phase1 production (tasks/20261115_sep_flux_phase1/out_prodA, out_prodB, plus the a = 0 ISCO point C_a000_e000_xp100
from out/) and the 2026-11-21 extension (tasks/20261121_itp_sepflux_ext/out/{tier1,tier2,tier3,rerun1}). One row per grid key
(branch, a, x, e_grid, d); a later source replaces an earlier one: production < tier1/2/3 < tier1 repairs (T1R) < reruns (RR).
Off-grid rows: the 400 Sobol validation points (V*) and the 2026-11-21 calibration batch (cal). Error / skipped points are listed
separately. Columns are documented in README_separatrix_fluxes.md and separatrix_fluxes_metadata.json.
"""
import glob, os, re, sys, json
B = '/resnick/groups/RelativityTheory/yyin/tasks'
P1, EXT = f'{B}/20261115_sep_flux_phase1', f'{B}/20261121_itp_sepflux_ext'
out = sys.argv[1]; os.makedirs(out, exist_ok=True)

def parse(f):
    D = {}
    for l in open(f):
        m = re.match(r'^(\w+) = (.*)$', l.strip())
        if m:
            v = m.group(2)
            D[m.group(1)] = v[1:-1] if v.startswith('"') else v
    return D

def branch(a, x):
    return 'Z' if float(a) == 0 else ('P' if float(x) >= 0 else 'R')

def row(D, batch):
    a, x = float(D['a']), float(D['x'])
    gsn = D.get('GSN', D.get('GSN_commit', ''))[:7]
    modes = D.get('total_modes', D.get('r_total_modes', ''))
    return dict(a=a, p=float(D['p']), e=float(D['e']), x=x,
                E_inf=D['Edot_inf'], E_hor=D['Edot_hor'], Lz_inf=D['Ldot_inf'], Lz_hor=D['Ldot_hor'], Q_inf=D['Qdot_inf'], Q_hor=D['Qdot_hor'],
                total_modes=modes, cost=D.get('seconds', ''), branch=branch(a, x), e_grid=float(D['e_ref']), d=float(D['d']),
                p_sep=float(D['p_sep']), kind=D['kind'], tol=D['tol'], GSN=gsn, batch=batch, label=D['label'])

COLS = ['a', 'p', 'e', 'x', 'E_inf', 'E_hor', 'Lz_inf', 'Lz_hor', 'Q_inf', 'Q_hor', 'total_modes', 'cost',
        'branch', 'e_grid', 'd', 'p_sep', 'kind', 'tol', 'GSN', 'batch']
grid, offgrid, bad = {}, [], []
key = lambda r: (r['branch'], round(r['a'], 6), round(r['x'], 6), round(r['e_grid'], 6), r['d'])
rank = {'valid_ext': -1, 'phase1': 0, 'tier1': 1, 'tier2': 1, 'tier3': 1, 'tier1_repair': 2, 'rerun': 3, 'rerun_9ecae91': 4, 'rerun_7154833': 5}

def take(files, batch_of):
    for f in files:
        D = parse(f); b = batch_of(D)
        if D.get('status') != 'ok':
            bad.append((D.get('label', os.path.basename(f)), b, D.get('status', ''), D.get('error', '')[:150])); continue
        r = row(D, b)
        if D['label'].startswith('V') or b in ('cal', 'valid_ext') or (b == 'rerun' and not D['label'].startswith('RR_T')):
            offgrid.append(r); continue
        k = key(r)
        if k not in grid or rank[b] >= rank[grid[k]['batch']]:
            grid[k] = r

take(glob.glob(f'{P1}/out_prodA/*.toml') + glob.glob(f'{P1}/out_prodB/*.toml') + [f'{P1}/out/C_a000_e000_xp100.toml'], lambda D: 'phase1')
take(glob.glob(f'{EXT}/out/tier1/*.toml'), lambda D: 'tier1_repair' if D['label'].startswith('T1R') else 'tier1')
take(glob.glob(f'{EXT}/out/tier2/*.toml'), lambda D: 'tier2')
take(glob.glob(f'{EXT}/out/tier3/*.toml'), lambda D: 'tier3')
take(glob.glob(f'{EXT}/out/rerun1/*.toml'), lambda D: 'rerun')        # RR_T*: grid points; RR_<cal label>: off-grid
take(glob.glob(f'{EXT}/q9ecae91/out/rerun2_gsnside/*.toml'), lambda D: 'rerun_9ecae91')   # same points computed by the GSN thread
take(glob.glob(f'{EXT}/q9ecae91/out/rerun2/*.toml'), lambda D: 'rerun_9ecae91')   # R9_*: errors and skipped points on GSN 9ecae91
take(glob.glob(f'{EXT}/q7154833_t1/out/rerun3/*.toml') + glob.glob(f'{EXT}/q7154833_t4/out/rerun3/*.toml')
     + glob.glob(f'{EXT}/q7154833_ncheck/out/ncheck/*.toml') + glob.glob(f'{EXT}/q7154833_final/out/final/*.toml'),
     lambda D: 'rerun_7154833')   # RF_*: the last points, 4 threads, 3-day limit   # RA_*: unfinished/error/bad points, RN_*: n-cap check (3x nmax)
take(glob.glob(f'{EXT}/out/cal/*.toml'), lambda D: 'cal')
take(glob.glob(f'{EXT}/q9ecae91/out/valid_ext/*.toml'), lambda D: 'valid_ext')   # off-grid validation of the extension (VE: e 0.7-0.9, VA: a 0.95-0.99)
# grid rows whose error was later fixed are not "bad"
fixed = {re.sub(r'^(RR|R9|RA|RN|RF)_', '', r['label']) for r in grid.values() if r['batch'] in ('rerun', 'rerun_9ecae91', 'rerun_7154833')}
fixed |= {'RR_' + l for l in fixed}
bad = [b for b in bad if b[0] not in fixed]
# points skipped before they finished (Cuber 2026-11-22: e = 0.9 prograde x >= 0.9 until the GSN fix) have no TOML
seen = {b[0] for b in bad} | {r['label'] for r in grid.values()} | fixed
if os.path.exists(f'{EXT}/skipped_e09_highx.csv'):
    for l in open(f'{EXT}/skipped_e09_highx.csv').read().split()[1:]:
        lab = l.split(',')[0]
        if lab not in seen: bad.append((lab, 'tier2', 'skipped', 'cancelled before finishing, rerun after the GSN fix'))

def write(rows, name):
    rows = sorted(rows, key=lambda r: (r['branch'], r['a'], r['x'], r['e_grid'], r['d']))
    with open(os.path.join(out, name), 'w') as f:
        for r in rows:
            f.write('\t'.join(str(r[c]) for c in COLS) + '\n')
    return len(rows)

n1 = write(grid.values(), 'dataset_kerr_separatrix_gsn.dat')
n2 = write(offgrid, 'dataset_kerr_separatrix_gsn_offgrid.dat')
with open(os.path.join(out, 'separatrix_fluxes_missing.tsv'), 'w') as f:
    f.write('label\tbatch\tstatus\terror\n')
    for b in sorted(bad): f.write('\t'.join(b) + '\n')
summ = {'grid_rows': n1, 'offgrid_rows': n2, 'missing_rows': len(bad), 'columns': COLS,
        'grid_rows_by_batch': {b: sum(1 for r in grid.values() if r['batch'] == b) for b in rank}}
json.dump(summ, open(os.path.join(out, 'build_summary.json'), 'w'), indent=1)
print(json.dumps(summ, indent=1))
