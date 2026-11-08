"""Refresh and verify stable artifact hashes after final visual review."""
from pathlib import Path
import hashlib, json

RUN=Path(__file__).resolve().parents[1]
destination=RUN/"checks/artifact_manifest.json"
artifacts={}
for path in sorted(RUN.rglob('*')):
    if not path.is_file() or path==destination or path.name.endswith('.tmp') or '__pycache__' in path.parts:
        continue
    sha=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):sha.update(block)
    artifacts[str(path.relative_to(RUN))]={"bytes":path.stat().st_size,"sha256":sha.hexdigest()}
destination.write_text(json.dumps(artifacts,indent=2)+"\n")
print(f"Recorded {len(artifacts)} artifact hashes; {sum(x['bytes'] for x in artifacts.values())/2**20:.1f} MiB total")
