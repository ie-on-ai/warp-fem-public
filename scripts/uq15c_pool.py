"""Campaign 15 part C: run a job file with at most 2 workers of 1 thread each (brief: 15C share of the parallel budget).

  .venv/bin/python scripts/uq15c_pool.py JOBS.jsonl OUT_PREFIX LOG --est-gb 0.4 [--workers 2]

Enforced here: workers <= 2; the sum of the estimated peaks of the running workers <= 2 GB; an estimate above the 1 GB per-solve budget is refused.
Each worker writes OUT_PREFIX.w<i>.jsonl (resumable: finished job ids are skipped on a restart).
"""
import argparse
import json
import os
import subprocess
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = str(_REPO)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jobs"); ap.add_argument("prefix"); ap.add_argument("log")
    ap.add_argument("--est-gb", type=float, required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    if a.est_gb > 1.0:
        sys.exit(f"estimated peak {a.est_gb} GB exceeds the 1 GB per-solve budget: not started")
    nw = max(1, min(a.workers, 2, int(2.0 // a.est_gb)))
    jobs = [l for l in open(a.jobs) if l.strip()]
    chunks = [jobs[i::nw] for i in range(nw)]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    env.pop("VIRTUAL_ENV", None)
    procs = []
    for i, ch in enumerate(chunks):
        if not ch:
            continue
        jp = f"{a.prefix}.w{i}.jobs"
        open(jp, "w").writelines(ch)
        procs.append(subprocess.Popen([f"{ROOT}/.venv/bin/python", f"{ROOT}/scripts/uq15c_worker.py", jp, f"{a.prefix}.w{i}.jsonl", a.log, str(i)], cwd=ROOT, env=env))
    rcs = [p.wait() for p in procs]
    print(json.dumps(dict(workers=len(procs), threads=1, jobs=len(jobs), rc=rcs)))
    sys.exit(max(rcs) if rcs else 0)


if __name__ == "__main__":
    main()
