from pathlib import Path
import datetime, json, os, subprocess, sys, time
RUN=Path(__file__).resolve().parents[1]
cutoff=datetime.datetime.fromisoformat(os.environ.get('MCC_STUDY_DEADLINE_UTC','2026-11-08 16:00:00'))
if cutoff.tzinfo is None:cutoff=cutoff.replace(tzinfo=datetime.timezone.utc)
while True:
    count=len(list((RUN/'results').glob('*/batch_*.rds')))
    status=json.loads((RUN/'runner_status.json').read_text()) if (RUN/'runner_status.json').exists() else {}
    if count>=1500 or status.get('finished') or time.time()>=cutoff.timestamp():break
    time.sleep(15)
with (RUN/'logs/finalization.log').open('a') as log:
    for script in ('context.R','summarize.R','validate.R','figures.R'):
        subprocess.run(['Rscript',str(RUN/'scripts'/script),str(RUN)],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
    python=os.environ.get('MCC_STUDY_ARTIFACT_PYTHON','/Users/zmccaw/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3')
    subprocess.run([python,str(RUN/'scripts/pdf_atlas.py')],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,str(RUN/'scripts/report.py')],cwd=RUN,stdout=log,stderr=subprocess.STDOUT,check=True)
print('Follow-up finalization complete',flush=True)
