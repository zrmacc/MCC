"""Restartable high-frailty follow-up, stopping at the inherited cutoff."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, csv, datetime, hashlib, json, os, resource, subprocess, time

RUN=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4)
parser.add_argument('--tasks',type=int,nargs='*');args=parser.parse_args()
cutoff=datetime.datetime.fromisoformat(os.environ.get('MCC_STUDY_DEADLINE_UTC','2026-11-08 16:00:00'))
if cutoff.tzinfo is None:cutoff=cutoff.replace(tzinfo=datetime.timezone.utc)
DEADLINE=cutoff.timestamp()
with (RUN/'inputs/tasks.csv').open() as f:tasks=list(csv.DictReader(f))
if args.tasks:tasks=[t for t in tasks if int(t['task']) in args.tasks]
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
history=[]
if (RUN/'runner_status.json').exists():history=json.loads((RUN/'runner_status.json').read_text()).get('commands',[])
start=time.time()
def checkpoint(finished=False):
    s={'updated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'workers':args.workers,
       'elapsed_seconds':time.time()-start,'commands':history,'finished':finished,
       'peak_child_rss_bytes':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
    tmp=RUN/'runner_status.tmp';tmp.write_text(json.dumps(s,indent=2)+'\n');tmp.replace(RUN/'runner_status.json')
def execute(script,task,version=None):
    if time.time()>=DEADLINE:return {'stage':script,'task':task,'version':version,'cutoff':True}
    command=['Rscript',str(RUN/'scripts'/f'{script}.R'),str(RUN)]
    if version:command.append(version)
    command.append(str(task));began=time.time()
    with (RUN/'logs'/f'{script}_{version or "data"}_{task:03d}.log').open('a') as log:
        p=subprocess.Popen(command,cwd=RUN,env=env,stdout=log,stderr=subprocess.STDOUT)
        try:code=p.wait(timeout=max(1,DEADLINE-time.time()))
        except subprocess.TimeoutExpired:
            p.terminate()
            try:p.wait(timeout=10)
            except subprocess.TimeoutExpired:p.kill()
            code=-15
    return {'stage':script,'task':task,'version':version,'returncode':code,'seconds':time.time()-began}
for stage in ('generate','analyze'):
    work=[]
    for t in tasks:
        i=int(t['task']);data=RUN/'data'/f'batch_{i:03d}.rds'
        if stage=='generate':
            if t['phase']!='replay' and not data.exists():work.append((stage,i,None))
        elif t['phase']=='replay' or data.exists():
            for v in (('updated','baseline') if t['phase']=='primary' else ('updated',)):
                if not (RUN/'results'/v/f'batch_{i:03d}.rds').exists():work.append((stage,i,v))
    print(stage,len(work),'tasks',flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(execute,*w) for w in work]
        for j,future in enumerate(as_completed(futures),1):
            result=future.result();history.append(result);checkpoint()
            if j%10==0 or result.get('returncode',0):print(stage,j,'/',len(work),result,flush=True)
    if time.time()>=DEADLINE:break
checkpoint(True)
print('Runner finished',flush=True)
