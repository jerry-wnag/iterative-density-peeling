"""Recompute manuscript statistics from archived case-level scores (standard library)."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean, median

ROOT = Path(__file__).resolve().parent
H_A = 'H_m4_s4_a0'
H_B = 'H_m4_s5_a1'
PROFILES = ('archive', 'specialist', H_A, H_B)


def rows(name):
    with (ROOT / 'data' / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def by(records, key):
    groups = defaultdict(list)
    for row in records:
        groups[row[key]].append(row)
    return groups


def mean(records, key):
    return fmean(float(row[key]) for row in records)


def count(records, key):
    return sum(int(row[key]) for row in records)


def complete(records, n_cases, n_settings):
    paired = {(row['case'], row['config']) for row in records}
    observed_cases = {row['case'] for row in records}
    settings = {row['config'] for row in records}
    if (len(observed_cases), len(settings), len(paired), len(records)) != (
        n_cases, n_settings, n_cases * n_settings, n_cases * n_settings
    ):
        raise ValueError('Incomplete case by configuration panel')


def score(records):
    return dict(n=len(records), rare_iou=mean(records, 'rare_iou'),
                rare_full=sum(float(row['rare_iou']) == 1.0 for row in records),
                ari=mean(records, 'ari'), exact=count(records, 'exact'),
                coverage=mean(records, 'coverage'))


def dominates(left, right):
    return all(a >= b for a, b in zip(left, right)) and any(a > b for a, b in zip(left, right))


def grid_summary():
    data = rows('grid_per_case.csv')
    complete(data, 495, 74)
    reference = {r['config']: r for r in rows('grid_74_configs.csv')}
    table = {}
    for cfg, records in by(data, 'config').items():
        g = by(records, 'group')
        singles, rings, cd = g['single'], g['iid'] + g['regular'], g['cd4cd8']
        if [len(singles), len(g['iid']), len(g['regular']), len(cd)] != [375, 45, 45, 30]:
            raise ValueError('Unexpected historical cohort sizes')
        strict = sum(int(r['clusters']) == 1 and int(r['rejected']) == 0 for r in singles)
        tolerant = sum(int(r['clusters']) == 1 and int(r['rejected'])*20 <= int(r['n']) for r in singles)
        item = dict(single_ok=strict, single_rate=strict/375, single_95_rate=tolerant/375,
                    ring_iou=mean(rings,'rare_iou'), iid_iou=mean(g['iid'],'rare_iou'),
                    regular_iou=mean(g['regular'],'rare_iou'), cd4_ari=mean(cd,'ari'),
                    cd4_exact=count(cd,'exact'))
        for field, value in item.items():
            if not math.isclose(value, float(reference[cfg][field]), abs_tol=1e-12):
                raise ValueError(f'Archived grid summary mismatch: {cfg} {field}')
        table[cfg] = item
    pareto = {}
    for axis in ('single_rate', 'single_95_rate'):
        xy = {cfg:(v[axis], v['ring_iou']) for cfg,v in table.items()}
        pareto[axis] = dict(front=[cfg for cfg,p in xy.items() if not any(dominates(q,p) for q in xy.values())],
                            competitors_dominated={cfg:sum(dominates(xy[cfg],p) for k,p in xy.items()
                                                            if k not in ('archive','specialist'))
                                                    for cfg in ('archive','specialist')})
    return dict(grid=table, pareto=pareto)


def heldout():
    study = {}
    for file, n in [('sydney_heldout.csv',12),('shell_heldout.csv',64)]:
        data = rows(file)
        complete(data,n,8)
        study[file] = {cfg:score(g) for cfg,g in by(data,'config').items()}
    geometry = rows('shell_geometry.csv')
    ratios = [float(r['rare_D_over_L']) for r in geometry]
    study['rare_shell_connectivity'] = dict(n=len(ratios), passed=count(geometry,'rare_threshold'),
                                            min=min(ratios), median=median(ratios), max=max(ratios))
    return study


def compare(values):
    return dict(wins=sum(x > 1e-12 for x in values), ties=sum(abs(x) <= 1e-12 for x in values),
                losses=sum(x < -1e-12 for x in values))


def empirical():
    data = rows('real_97_per_case.csv')
    complete(data,97,50)
    groups = by(data,'group')
    groups.update(sydney_original=groups['sydney_development'] + groups['sydney_heldout'],
                  flow_binary=groups['flow_binary_historical'] + groups['flow_binary_new'],
                  flow_subtype=groups['flow_subtype_historical'] + groups['flow_subtype_new'],
                  sydney_thin=groups['thin_4'] + groups['thin_8'] + groups['thin_16'])
    out = {}
    for name, records in groups.items():
        cfgs = by(records, 'config')
        agg = {key:score(v) for key,v in cfgs.items()}
        cells = {(r['case'],r['config']):float(r['rare_iou']) for r in records}
        delta = {case:cells[case,'specialist']-cells[case,H_A] for case in sorted(by(records,'case'))}
        h_values = [rec for cfg,rec in agg.items() if cfg.startswith('H_')]
        out[name] = dict(fixed={cfg:agg[cfg] for cfg in PROFILES}, specialist_vs_H_A=compare(delta.values()),
                         hdbscan_grid_max_mean_rare_iou=max(v['rare_iou'] for v in h_values),
                         hdbscan_grid_max_rare_full=max(v['rare_full'] for v in h_values))
        if name == 'sydney_thin':
            scans = defaultdict(list)
            for case,value in delta.items():
                scans[case.split('_')[1]].append(value)
            if sorted(map(len,scans.values())) != [3] * 10:
                raise ValueError('Expected three controlled thinning levels for each source scan')
            out[name]['scan_level_paired_means'] = {scan:fmean(d) for scan,d in scans.items()}
            out[name]['source_scan_wins_ties_losses'] = compare(out[name]['scan_level_paired_means'].values())
    timing = rows('real_timing.csv')
    runs = {(r['case'],r['config'],r['repeat']) for r in timing}
    if len(runs) != 152 or len(timing) != 152 or {r['repeat'] for r in timing} != {'0','1'}:
        raise ValueError('Invalid timing repetition counts')
    groups = by(timing, 'case')
    if len(groups) != 19 or any(any(len([r for r in records if r['config']==c]) != 2 for c in PROFILES)
                                for records in groups.values()):
        raise ValueError('Unpaired timing panel')
    out['timing_median_ms'] = {k:median([float(r['seconds'])*1000 for r in v])
                               for k,v in by(timing,'config').items()}
    for ref in ('archive','specialist'):
        for h in (H_A,H_B):
            ratios = []
            for records in groups.values():
                settings = by(records,'config')
                ratios.append(mean(settings[ref],'seconds') / mean(settings[h],'seconds'))
            out[f'timing_median_paired_ratio_{ref}_over_{h}'] = median(ratios)
    return out


def supporting():
    archive = rows('history_1614.csv')
    targets = [r for r in archive if r['group']=='historical' and r['role']=='target']
    detail = {}
    for cfg in ('archive','specialist'):
        q = [r for r in targets if r['policy']==cfg]
        if len(q) != 785:
            raise ValueError('Unexpected 785-target selection')
        detail[cfg] = dict(n=len(q),rare_iou=mean(q,'rare_iou'),ari=mean(q,'ari'),exact=count(q,'exact'))
    data = [r for r in rows('refit_ablation.csv') if r['phase'] in ('history','fresh','holdout')
            and r['method'] in ('no_refit','spr') and r['exact'] in ('True','False')]
    results = {}
    for family in ('all','six_regular'):
        pool = [r for r in data if family=='all' or r['family']==family]
        pairs = defaultdict(dict)
        for r in pool:
            pairs[r['phase'],r['case']][r['method']] = int(r['exact']=='True')
        if any(set(x) != {'spr','no_refit'} for x in pairs.values()):
            raise ValueError('Unpaired historical intervention')
        results[family] = dict(n=len(pairs), no_refit=sum(p['no_refit'] for p in pairs.values()),
                               refit=sum(p['spr'] for p in pairs.values()),
                               paired=compare([p['spr']-p['no_refit'] for p in pairs.values()]))
    stability = rows('ring_stability.csv')
    return dict(historical_targets=detail, earlier_fixed_partition_ablation=results,
                specialist_stability=dict(n=len(stability),seed_same=count(stability,'seed_same'),
                                          order_same=count(stability,'order_same')))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='Write JSON to this path instead of the terminal.')
    args = parser.parse_args()
    for line in (ROOT / 'SHA256SUMS.txt').read_text().splitlines():
        digest, filename = line.split('  ',1)
        if hashlib.sha256((ROOT/filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Checksum mismatch for {filename}')
    report = dict(historical=grid_summary(), heldout=heldout(), real=empirical(), supporting=supporting())
    contents = json.dumps(report,indent=2,sort_keys=True,allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(contents,encoding='utf-8')
    else:
        print(contents,end='')


if __name__ == '__main__':
    main()
