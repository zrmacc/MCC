from pathlib import Path
import hashlib, json
RUN=Path(__file__).resolve().parents[1]
parent=RUN.parent/'exact_derivative_study_20261107'
if not parent.exists():parent=Path(json.loads((RUN/'inputs/configuration.json').read_text())['parent'])
manifest=json.loads((parent/'checks/artifact_manifest.json').read_text())
failures=[]
for rel,expected in manifest.items():
    path=parent/rel
    if not path.exists() or path.stat().st_size!=expected['bytes']:
        failures.append(rel);continue
    sha=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):sha.update(block)
    if sha.hexdigest()!=expected['sha256']:failures.append(rel)
out={'artifacts_checked':len(manifest),'changed_or_missing':failures,'passed':not failures}
(RUN/'checks/original_study_preservation.json').write_text(json.dumps(out,indent=2)+'\n')
print('Original study preservation:',out)
if failures:raise SystemExit(1)
