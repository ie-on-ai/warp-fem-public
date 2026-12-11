"""Campaign 15A: run a job file with up to 3 workers of 4 threads each (brief: 15A share 16 GB in flight, 8 GB per solve).

  .venv/bin/python scripts/uq15a_pool.py JOBS.jsonl OUT_PREFIX LOG --est-gb 2.5 [--workers 3]

Workers <= 3 and floor(16 / est) at most; an estimate above 8 GB is refused. Each worker writes OUT_PREFIX.w<i>.jsonl (resumable).
Exit code is non-zero if any worker had a failed job, so a `&&` chain stops (campaign 14's A2 lesson).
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
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    if a.est_gb > 8.0:
        sys.exit(f"estimated peak {a.est_gb} GB exceeds the 8 GB per-solve budget: not started")
    nw = max(1, min(a.workers, 3, int(16.0 // a.est_gb)))
    threads = 4 if nw > 1 else 6
    jobs = [l for l in open(a.jobs) if l.strip()]
    chunks = [jobs[i::nw] for i in range(nw)]
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads), VECLIB_MAXIMUM_THREADS=str(threads))
    env.pop("VIRTUAL_ENV", None)
    procs = []
    for i, ch in enumerate(chunks):
        if ch:
            jp = f"{a.prefix}.w{i}.jobs"
            open(jp, "w").writelines(ch)
            procs.append(subprocess.Popen([f"{ROOT}/.venv/bin/python", f"{ROOT}/scripts/uq15a_worker.py", jp, f"{a.prefix}.w{i}.jsonl", a.log, str(i)], cwd=ROOT, env=env))
    rcs = [p.wait() for p in procs]
    print(json.dumps(dict(workers=len(procs), threads=threads, jobs=len(jobs), rc=rcs)))
    sys.exit(max(rcs) if rcs else 0)


if __name__ == "__main__":
    main()
