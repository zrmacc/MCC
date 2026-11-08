"""Remove generated observations and intermediate fits, retaining final summaries.

Run with --apply after reviewing the default dry-run totals. No simulation is
rerun; the deletion inventory records paths and sizes, never observations.
"""
from pathlib import Path
import argparse
import json
import shutil

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--apply', action='store_true')
args = parser.parse_args()
remove = set()
studies = [ROOT / n for n in ('exact_derivative_study_20261107', 'high_frailty_followup_20261107')]
for run in studies:
    for name in ('data', 'results', 'libraries', 'logs', 'checks/pdf_previews', 'checks/font_cache', 'checks/post_save_replay'):
        remove.add(run / name)
    for path in (run / 'tables').glob('*'):
        if path.suffix == '.rds' or 'replicate' in path.name or path.name in ('analysis_diagnostics.csv.gz', 'conditions.csv.gz'):
            remove.add(path)
    remove.add(run / 'inputs/inherited_results.rds')
    for name in ('generated_dataset_audit.csv', 'new_dataset_audit.csv', 'fontconfig.xml', 'svg_backend_fallback_plot.pdf', 'figure_contact_sheet.png'):
        remove.add(run / 'checks' / name)
    for path in (run / 'checks').glob('*'):
        if path.suffix == '.log' or path.name.startswith('completed_'):
            remove.add(path)
    for path in (run / 'snapshots').rglob('*'):
        if path.is_file() and (path.suffix in ('.o', '.so', '.dll', '.dylib') or path.name in ('.Rhistory', '.DS_Store', 'symbols.rds')):
            remove.add(path)
# Earlier proof-verification simulations are kept locally, with generated
# observations, sampling shards, Monte Carlo caches and per-fit outputs removed.
for run in (ROOT / 'proof_verification/runs').glob('*'):
    for name in ('sampling', 'flagged', 'checkpoints', 'interrupted_sampling_namespace', 'library'):
        remove.add(run / name)
    for path in run.rglob('*.rds'):
        if 'seed' not in path.name:
            remove.add(path)
    for name in ('estimates.csv', 'sampling_diagnostics.csv'):
        remove.add(run / 'tables' / name)
    for path in (run / 'snapshot').rglob('*'):
        if path.is_file() and (path.suffix in ('.o', '.so') or path.name in ('.Rhistory', '.DS_Store')):
            remove.add(path)
remove = sorted((p for p in remove if p.exists() or p.is_symlink()), key=lambda p: (len(p.parts), str(p)))
roots = []
for path in remove:
    if not any(parent in path.parents for parent in roots):
        roots.append(path)
inventory = []
for path in roots:
    files = path.rglob('*') if path.is_dir() and not path.is_symlink() else [path]
    for item in files:
        if item.is_file() and not item.is_symlink():
            inventory.append({'path': str(item.relative_to(ROOT)), 'bytes': item.stat().st_size})
print({'files': len(inventory), 'bytes': sum(r['bytes'] for r in inventory), 'apply': args.apply})
if args.apply and inventory:
    for run in studies:
        old = run / 'checks/artifact_manifest.json'
        archive = run / 'checks/execution_artifact_manifest.json'
        if old.exists() and not archive.exists():
            shutil.copy2(old, archive)
    for path in roots:
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        else:
            path.unlink()
    destination = ROOT / 'simulation_cleanup.json'
    previous = json.loads(destination.read_text())['removed'] if destination.exists() else []
    combined = {item['path']: item for item in previous + inventory}
    destination.write_text(json.dumps({'reason': 'User requested final results only; raw data and intermediate fits removed.', 'removed': list(combined.values())}, indent=2) + '\n')
