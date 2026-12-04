"""Check the release dataset and build its final integrity manifest."""
import argparse
import csv
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.final_v3 import BASE, OUT, report, table


def lines(path, compressed=False):
    opener = gzip.open if compressed else open
    with opener(path, 'rt', encoding='utf-8', newline='') as stream:
        rows = csv.reader(stream)
        next(rows)
        return sum(1 for _ in rows)


def main():
    arguments = argparse.ArgumentParser(description=__doc__)
    arguments.add_argument('--pack-csv', action='store_true', help='produce deterministic compressed copies of raw trials')
    args = arguments.parse_args()
    for stem in ('risk_trials', 'finalist_risk_trials'):
        source, target = OUT/(stem+'.csv'), OUT/(stem+'.csv.gz')
        if args.pack_csv and source.exists():
            with source.open('rb') as inp, target.open('wb') as compressed:
                with gzip.GzipFile(filename='', fileobj=compressed, mode='wb', mtime=0) as dest:
                    shutil.copyfileobj(inp, dest)
    legacy = OUT/'legacy_regression'
    raw = {}
    for stem in ('risk_trials', 'finalist_risk_trials'):
        path = OUT/(stem+'.csv.gz')
        parts = sorted(OUT.glob(stem+'_part*.csv.gz'))
        if parts:
            raw[stem] = sum(lines(part, True) for part in parts)
        else:
            raw[stem] = lines(path, True) if path.exists() else lines(OUT/(stem+'.csv'))
    historical = [lines(path) for path in (legacy/'samples').glob('*.csv')]
    assert len(historical) == 72 and sum(historical) == 72000
    assert raw['risk_trials'] == 144000 and raw['finalist_risk_trials'] == 12000
    base = OUT/'m04_m03_baseline.csv'
    with base.open(encoding='utf-8') as stream:
        regression = list(csv.DictReader(stream))
    assert len(regression) == 144 and all(row['passed']=='True' for row in regression)
    protected = ['model.py', 'coupled_model.py', 'deployment.py', 'risk_framework.py', 'gait_coupling.py',
                 'energy_accounting.py', 'exoskeleton_scenarios.json', 'results/experiments',
                 'results/m01', 'results/m02', 'results/m03', 'results/biomechanics']
    status = subprocess.run(['git', 'diff', '--exit-code', BASE, '--', *protected], cwd=ROOT,
                            capture_output=True, text=True, check=False)
    assert status.returncode == 0, status.stdout + status.stderr
    (OUT/'frozen_integrity.txt').write_text(f'PASS. Protected paths unchanged from {BASE}.\n', encoding='utf-8')
    report('final_status', dict(candidate='V3.0-rc1', source_baseline=BASE,
        gates={'A': {'status':'PASS','reason':'frozen paths and selected numerical regressions checked'},
               'B': {'status':'CONDITIONAL','reason':'finite gait phase evidence and no continuous duty hardware validation'},
               'C': {'status':'CONDITIONAL','reason':'four modeled answers; incomplete route or exposure coverage remains explicit'},
               'D': {'status':'PASS','reason':'historical, reference and finalist scoped trials present'},
               'E': {'status':'CONDITIONAL','reason':'rendered and page counted; team academic review pending'}},
        raw_trials=raw, legacy_trials=sum(historical), historical_cells=len(historical),
        conditional_operating_decision='no unconditional procurement or dispatch'))
    files = [p for p in OUT.rglob('*') if p.is_file() and not p.name.endswith('.tmp')]
    table('experiment_index', [dict(file=p.relative_to(OUT).as_posix(), bytes=p.stat().st_size)
          for p in sorted(files) if p.suffix in ('.csv','.gz','.json') and p.name!='experiment_index.csv'])
    sources = [ROOT/'requirements-final-v3.txt', ROOT/'tests/test_final_v3.py', ROOT/'experiments/final_v3.py',
               *ROOT.glob('experiments/v3_*.py'), *ROOT.glob('docs/final/*.md'),
               *ROOT.glob('output/pdf/FINAL_PAPER_DRAFT.pdf'), *ROOT.glob('figures/final_v3/*'),
               ROOT/'docs/modeling/V3_FINAL_M04_M08_TASKBOOK.md']
    entries = []
    for path in sorted(set([*files, *sources, OUT/'experiment_index.csv'])):
        if not path.is_file() or path.name=='SHA256SUMS.txt':
            continue
        if path.suffix in ('.txt', '.md', '.csv', '.json', '.svg', '.py'):
            original = path.read_bytes()
            canonical = original.replace(b'\r\n', b'\n')
            if canonical != original:
                path.write_bytes(canonical)
        with path.open('rb') as stream:
            entries.append(f"{file_digest(stream,'sha256').hexdigest()}  {path.relative_to(ROOT).as_posix()}")
    (OUT/'SHA256SUMS.txt').write_text('\n'.join(entries)+'\n', encoding='utf-8')
    print(json.dumps(dict(files=len(entries), final_trials=raw, historical_trials=sum(historical)), indent=2))


if __name__ == '__main__':
    main()
