"""Restartable fixed-budget runner. All child artifacts remain in this study."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse, datetime, json, os, resource, subprocess, time

RUN = Path(__file__).resolve().parents[1]
deadline = datetime.datetime.fromisoformat(os.environ.get("MCC_STUDY_DEADLINE_UTC", "2026-11-08 16:00:00"))
if deadline.tzinfo is None:
    deadline = deadline.replace(tzinfo=datetime.timezone.utc)
DEADLINE = deadline.timestamp()
parser = argparse.ArgumentParser()
parser.add_argument("--workers", type=int, default=4)
parser.add_argument("--tasks", type=int, nargs="*", default=list(range(1, 241)))
args = parser.parse_args()
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")

def execute(script, task, version=None):
    if time.time() >= DEADLINE:
        return {"task": task, "version": version, "status": "cutoff"}
    label = f"{script}_{version or 'data'}_{task:03d}"
    cmd = ["Rscript", str(RUN / "scripts" / f"{script}.R"), str(RUN)]
    if version:
        cmd.append(version)
    cmd.append(str(task))
    start = time.time()
    with (RUN / "logs" / f"{label}.log").open("a") as log:
        proc = subprocess.Popen(cmd, cwd=RUN, env=env, stdout=log, stderr=subprocess.STDOUT)
        try:
            code = proc.wait(timeout=max(1, DEADLINE - time.time()))
        except subprocess.TimeoutExpired:
            proc.terminate()
            try: proc.wait(timeout=10)
            except subprocess.TimeoutExpired: proc.kill()
            code = -15
    return {"task": task, "version": version, "stage": script, "returncode": code,
            "seconds": time.time()-start}

start = time.time()
history = []
if (RUN / "runner_status.json").exists():
    history = json.loads((RUN / "runner_status.json").read_text()).get("completed_commands", [])
def checkpoint():
    state = {"started_utc": datetime.datetime.fromtimestamp(start, datetime.timezone.utc).isoformat(),
             "updated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
             "elapsed_seconds": time.time()-start, "workers": args.workers,
             "completed_commands": history,
             "children_peak_rss_bytes": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
    temp = RUN / "runner_status.tmp"
    temp.write_text(json.dumps(state, indent=2)+"\n")
    temp.replace(RUN / "runner_status.json")

for stage in ("generate", "analyze"):
    work = []
    for task in args.tasks:
        if stage == "generate":
            if not (RUN / "data" / f"batch_{task:03d}.rds").exists(): work.append((stage,task,None))
        elif (RUN / "data" / f"batch_{task:03d}.rds").exists():
            for version in ("updated", "baseline"):
                if not (RUN / "results" / version / f"batch_{task:03d}.rds").exists():
                    work.append((stage,task,version))
    print(f"Starting {stage}: {len(work)} batches, {args.workers} workers",flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(execute,*entry) for entry in work]
        for count, future in enumerate(as_completed(futures),1):
            result=future.result(); history.append(result); checkpoint()
            if count % 10 == 0 or result.get("returncode",0):
                print(f"{stage} {count}/{len(work)}: {result}",flush=True)
    if time.time() >= DEADLINE: break
checkpoint()
print("Runner finished",flush=True)
