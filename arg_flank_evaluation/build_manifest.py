#!/usr/bin/env python3
"""Build a manifest from known development layout without recursive `find` over results/."""
from __future__ import annotations
import argparse
import csv
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--assemblies', type=Path, required=True, help='results/assemblies')
    p.add_argument('--out', type=Path, required=True, help='New TSV path')
    p.add_argument('--include', nargs='*', default=None, help='Optional exact strategy directory names')
    a = p.parse_args()
    if a.out.exists():
        p.error(f'Refusing to overwrite {a.out}')
    strategy_dirs = ([a.assemblies / s for s in a.include] if a.include else
                     sorted(d for d in a.assemblies.iterdir() if d.is_dir() and d.name != 'excluded'))
    rows = []
    missing = []
    for strategy_dir in strategy_dirs:
        if not strategy_dir.is_dir():
            missing.append(f'Missing strategy directory: {strategy_dir}')
            continue
        for folder in sorted(strategy_dir.glob('sample_*')):
            if not folder.is_dir():
                continue
            contigs = folder / (folder.name + '.fasta')
            if not contigs.is_file():
                missing.append(f'Missing contigs: {contigs}')
                continue
            # Each run's own original seeds. Do not substitute the full PanRes database.
            candidates = sorted(folder.glob('*.argx_work/seeds.fasta'))
            candidates += sorted(folder.glob('*.work/seeds.fasta'))
            candidates += ([folder / 'seeds.fasta'] if (folder / 'seeds.fasta').is_file() else [])
            candidates = sorted(set(p.resolve() for p in candidates))
            if len(candidates) != 1:
                missing.append(f'{folder}: expected exactly one seeds FASTA, found {len(candidates)}')
                continue
            rows.append(dict(sample=folder.name, strategy=strategy_dir.name,
                             contigs=str(contigs.resolve()), seeds=str(candidates[0])))
    if missing:
        print('\n'.join(missing))
        print(f'REFUSING TO WRITE: {len(missing)} incomplete runs. Supply missing seed paths explicitly.')
        raise SystemExit(1)
    if not rows:
        p.error('No runs found')
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['sample','strategy','contigs','seeds'], delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print(f'Wrote {len(rows)} runs from {len(strategy_dirs)} strategy directories to {a.out}')


if __name__ == '__main__':
    main()
