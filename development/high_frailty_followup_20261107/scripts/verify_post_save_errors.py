"""Replay saved complete batches affected by the validation-edit parse error."""
from pathlib import Path
import os, subprocess
RUN=Path(__file__).resolve().parents[1]
VERIFY=RUN/'checks/post_save_replay'
VERIFY.mkdir(exist_ok=True)
for version in ('updated','baseline'):(VERIFY/'results'/version).mkdir(parents=True,exist_ok=True)
for name in ('data','inputs','scripts'):
    path=VERIFY/name
    if not path.exists():path.symlink_to(RUN/name,target_is_directory=True)
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
for task,version in ((23,'updated'),(22,'baseline'),(24,'updated'),(23,'baseline')):
    with (VERIFY/f'{version}_{task}.log').open('a') as log:
        subprocess.run(['Rscript',str(RUN/'scripts/analyze.R'),str(VERIFY),version,str(task)],
            cwd=RUN,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
subprocess.run(['Rscript',str(RUN/'scripts/verify_post_save_results.R'),str(RUN)],cwd=RUN,check=True)
