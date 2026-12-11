"""Campaign 14: run a job file with up to 3 workers of 4 threads each (brief: memory and run rules).

  .venv/bin/python scripts/uq14_pool.py CAMPAIGN JOBS.jsonl OUT_PREFIX LOG --est-gb 3.6 [--workers 3]

Rules enforced here: workers <= 3; the sum of the estimated peaks of the running workers <= 24 GB (the number of workers is
cut to floor(24 / est)); an estimate above 8 GB means one worker alone with 6 threads; an estimate above the 8 GB per-solve
budget is refused. Each worker writes OUT_PREFIX.w<i>.jsonl (resumable: finished job ids are skipped on a restart).
"""
import argparse
import json
import os
import subprocess
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = str(_REPO)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("camp"); ap.add_argument("jobs"); ap.add_argument("prefix"); ap.add_argument("log")
    ap.add_argument("--est-gb", type=float, required=True)
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    if a.est_gb > 8.0:
        sys.exit(f"estimated peak {a.est_gb} GB exceeds the 8 GB per-solve budget: not started")
    nw = max(1, min(a.workers, 3, int(24.0 // a.est_gb)))
    threads = 4 if nw > 1 else 6
    jobs = [l for l in open(a.jobs) if l.strip()]
    chunks = [jobs[i::nw] for i in range(nw)]
    procs = []
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads), VECLIB_MAXIMUM_THREADS=str(threads))
    env.pop("VIRTUAL_ENV", None)
    for i, ch in enumerate(chunks):
        if not ch:
            continue
        jp = f"{a.prefix}.w{i}.jobs"
        open(jp, "w").writelines(ch)
        procs.append(subprocess.Popen([f"{ROOT}/.venv/bin/python", f"{ROOT}/scripts/uq14_worker.py", a.camp, jp, f"{a.prefix}.w{i}.jsonl", a.log, str(i)],
                                      cwd=ROOT, env=env))
    rcs = [p.wait() for p in procs]
    print(json.dumps(dict(workers=len(procs), threads=threads, jobs=len(jobs), rc=rcs)))
    sys.exit(max(rcs) if rcs else 0)


if __name__ == "__main__":
    main()
