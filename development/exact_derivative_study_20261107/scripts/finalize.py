"""Wait for the fixed run (or its cutoff), then summarize and render artifacts."""
from pathlib import Path
import datetime, hashlib, json, os, shutil, subprocess, sys, time

RUN=Path(__file__).resolve().parents[1]
deadline=datetime.datetime.fromisoformat(os.environ.get("MCC_STUDY_DEADLINE_UTC","2026-11-08 16:00:00"))
if deadline.tzinfo is None:deadline=deadline.replace(tzinfo=datetime.timezone.utc)
deadline=deadline.timestamp()
while True:
    files=list((RUN/"results").glob("*/batch_*.rds"))
    status=json.loads((RUN/"runner_status.json").read_text()) if (RUN/"runner_status.json").exists() else {}
    attempts=sum(x.get("stage")=="analyze" for x in status.get("completed_commands",[]))
    if len(files)>=480 or attempts>=480 or time.time()>=deadline:break
    time.sleep(15)
with (RUN/"logs/finalization.log").open('a') as log:
    for script in ("audit_generation.R","summarize.R","validate_outputs.R","report_data.R","figures.R"):
        subprocess.run(["Rscript",str(RUN/"scripts"/script),str(RUN)],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
    artifact_python=os.environ.get("MCC_STUDY_ARTIFACT_PYTHON",
      "/Users/zmccaw/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3")
    subprocess.run([artifact_python,str(RUN/"scripts/pdf_atlas.py")],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,str(RUN/"scripts/report.py")],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
artifacts={}
for path in sorted(RUN.rglob('*')):
    if not path.is_file() or path.name.endswith('.tmp') or '__pycache__' in path.parts:continue
    if path==RUN/"checks/artifact_manifest.json":continue
    sha=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):sha.update(block)
    artifacts[str(path.relative_to(RUN))]={"bytes":path.stat().st_size,"sha256":sha.hexdigest()}
(RUN/"checks/artifact_manifest.json").write_text(json.dumps(artifacts,indent=2)+"\n")
print(f"Finalized {len(artifacts)} files",flush=True)
