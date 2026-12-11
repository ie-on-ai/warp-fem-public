"""Campaign 16: worker. Runs the jobs of one JSONL file one after another, appends one record per job to OUT.jsonl.

  .venv/bin/python scripts/ve16_worker.py JOBS.jsonl OUT.jsonl LOG WORKER_ID

A job: {"id", "protocol": "16-hashed", "tv": "TV1", "setting": "primary" | ..., "n": 12, "n_steps": 120}. Before each start the worker asserts the
protocol label, that the setting is one of ve16_inputs.settings() and that the job's values (tv, n, n_steps) are allowed: the primary setting
for studies (n_steps in 30/60/120/240, n in 8/12/16), n = 12 and n_steps = 120 for every other setting. A failed assertion is an error record and
the worker exits with rc 1 (campaign 14's A2 lesson). `memory_pressure` must show >= 45 % free (polled every 30 s).
Log lines: HH:MM:SS start <id> free=<n>% :: ...   HH:MM:SS done <id> rc=<n> rss=<GB> :: ...
"""
import json
import os
import resource
import subprocess
import sys
import time
import traceback

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import ve16_cheng as V
from ve16_inputs import BETA, KAPPA1, KAPPA2, N_STEPS, TAU, settings

PROTOCOL = "16-hashed"
SET = None


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return int(out.split(":")[-1].strip().rstrip("%"))


def log(path, line):
    with open(path, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {line}\n")


def check_job(job):
    assert job.get("protocol") == PROTOCOL, f"protocol label {job.get('protocol')!r} != {PROTOCOL!r}"
    assert job["tv"] in ("TV1", "TV2", "TV3"), job["tv"]
    s = SET.get(job["setting"])
    assert s is not None, f"unknown setting {job['setting']!r}"
    if job["setting"] == "primary" and (job["n"], job["n_steps"]) != (12, N_STEPS):
        assert job["tv"] == "TV1" and job["n"] in (8, 12, 16) and job["n_steps"] in (30, 60, 120, 240), f"study job not allowed: {job}"
    elif job["setting"] != "primary":
        assert (job["n"], job["n_steps"]) == (12, N_STEPS), f"non-primary setting at n = {job['n']}, n_steps = {job['n_steps']}"
    assert job.get("expect") == {k: float(v) for k, v in s.items()}, f"job values {job.get('expect')} differ from setting {job['setting']} {s}"


_CACHE = {}


def get(tv, n):
    key = (tv, n)
    if key not in _CACHE:
        while len(_CACHE) >= 3:
            _CACHE.pop(next(iter(_CACHE)))
        st = V.make(tv, n=n)
        base = V.cw.Staged.run(st, V.cw.THETA0, need=("S3",))
        _CACHE[key] = (st, base["u"])
    return _CACHE[key]


def main():
    global SET
    jobs_path, out_path, log_path, wid = sys.argv[1:5]
    SET = settings()
    V.init()
    done = set()
    if os.path.exists(out_path):
        done = {json.loads(l)["id"] for l in open(out_path) if l.strip()}
    failed = 0
    for line in open(jobs_path):
        if not line.strip():
            continue
        job = json.loads(line)
        if job["id"] in done:
            continue
        while True:
            fp = free_pct()
            if fp >= 45:
                break
            log(log_path, f"wait {job['id']} free={fp}% (< 45 %), polling 30 s")
            time.sleep(30)
        args = {k: v for k, v in job.items() if k != "id"}
        log(log_path, f"start {job['id']} free={fp}% :: w{wid} {json.dumps(args)}")
        t0 = time.perf_counter()
        rc, rec = 0, dict(id=job["id"], args=args)
        try:
            check_job(job)
            s = SET[job["setting"]]
            ve = V.VEParams(E0=s["E0"], beta=BETA, tau=TAU, kappa1=KAPPA1, kappa2=KAPPA2, Tr=s["Tr"])
            st, fields = get(job["tv"], job["n"])
            r = st.run_ve(ve, n_steps=job["n_steps"], t_cool=s["t_cool"], fields_s=fields)
            rec["res"] = dict(W=r["W"], ptp=r["ptp"], rel_residual=r["rel_residual"], timing=r["timing"], dofs=r["dofs"])
            summ = f"W={r['W']:.4f} um factor={r['timing'].get('n_factor')} cg={r['timing'].get('cg_iters')}"
        except Exception:
            rc, failed = 1, failed + 1
            rec["error"] = traceback.format_exc()
            summ = rec["error"].strip().splitlines()[-1]
        rec["wall_s"] = time.perf_counter() - t0
        rec["rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
        with open(out_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        log(log_path, f"done {job['id']} rc={rc} rss={rec['rss_gb']:.2f}GB :: w{wid} {rec['wall_s']:.1f} s {summ}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
