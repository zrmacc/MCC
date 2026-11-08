"""Freeze inputs and build isolated packages; run from the MCC checkout."""
from pathlib import Path
import argparse, datetime, hashlib, json, os, shutil, subprocess

ROOT = Path(__file__).resolve().parents[3]
parser = argparse.ArgumentParser()
parser.add_argument("--run", type=Path, default=ROOT / "development/exact_derivative_study_20261107")
parser.add_argument("--updated-source", type=Path, default=ROOT)
parser.add_argument("--baseline-source", type=Path,
    default=Path(__file__).resolve().parents[1] / "snapshots/baseline")
args = parser.parse_args()
RUN = args.run.resolve()
RUN.mkdir(parents=True, exist_ok=True)
if RUN != Path(__file__).resolve().parents[1]:
    shutil.copytree(Path(__file__).resolve().parent, RUN / "scripts", dirs_exist_ok=True)
for name in ("inputs", "snapshots", "libraries", "data", "results", "tables", "figures", "logs", "checks"):
    (RUN / name).mkdir(exist_ok=True)
sources = {
    "updated": args.updated_source.resolve(),
    "baseline": args.baseline_source.resolve(),
}
cutoff = datetime.datetime.fromisoformat(os.environ.get("MCC_STUDY_DEADLINE_UTC", "2026-11-08 16:00:00"))
if cutoff.tzinfo is None:
    cutoff = cutoff.replace(tzinfo=datetime.timezone.utc)
manifest = {
    "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "deadline_utc": cutoff.astimezone(datetime.timezone.utc).isoformat(),
    "deadline_pacific": "2026-11-08T08:00:00-08:00" if not os.environ.get("MCC_STUDY_DEADLINE_UTC") else "See deadline_utc override",
    "root": str(ROOT), "run": str(RUN), "sources": {},
    "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
}
plan = ROOT / "development/docs/exact_derivative_simulation_plan_2026-11-07.md"
shutil.copy2(plan, RUN / "inputs/plan.md")
shutil.copy2(ROOT / "tests/testthat/test-empirical-derivatives.R", RUN / "inputs/empirical_derivative_tests.R")
for version, source in sources.items():
    dest = RUN / "snapshots" / version
    if dest.exists():
        raise RuntimeError(f"Refusing to overwrite frozen snapshot: {dest}")
    dest.mkdir()
    for name in ("DESCRIPTION", "NAMESPACE", "R", "src", "man"):
        src, out = source / name, dest / name
        if src.is_dir():
            shutil.copytree(src, out, ignore=shutil.ignore_patterns("*.o", "*.so", ".DS_Store", ".Rhistory", ".RData"))
        else:
            shutil.copy2(src, out)
    manifest["sources"][version] = {
        "source": str(source),
        "files": {str(p.relative_to(dest)): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(dest.rglob("*")) if p.is_file()},
    }
    library = RUN / "libraries" / version
    library.mkdir(exist_ok=True)
    with (RUN / "logs" / f"install_{version}.log").open("w") as log:
        subprocess.run(["R", "CMD", "INSTALL", "--preclean", f"--library={library}", str(dest)],
                       cwd=RUN, stdout=log, stderr=subprocess.STDOUT, check=True)
    print(f"Built {version}", flush=True)
manifest["plan_sha256"] = hashlib.sha256(plan.read_bytes()).hexdigest()
(RUN / "inputs/manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
subprocess.run(["Rscript", str(RUN / "scripts/configuration.R"), str(RUN)], cwd=RUN, check=True)
