"""Campaign 15A: worker. Runs the jobs of one JSONL file one after another, appends one record per job to OUT.jsonl.

  .venv/bin/python scripts/uq15a_worker.py JOBS.jsonl OUT.jsonl LOG WORKER_ID

A job: {"id", "protocol": "15A-hashed", "x": {input: value}, "n": 12, "ncool": 120, "nl": false}. nl = true runs 07's nonlinear
viscoelastic plate (h = 7.5 mm) instead of the 3-D wafer. Before each start the worker asserts the protocol label and that every
input value is one of the two ends of that input's k = 1 interval in uq15a_inputs (campaign 14's A2 lesson); a failed assertion is
recorded as an error and the worker exits with rc 1 at the end. `memory_pressure` must show >= 45 % free (polled every 30 s).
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
import uq15a_chen as M
from uq15a_inputs import SCENARIOS  # noqa: F401

PROTOCOL = "15A-hashed"


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return int(out.split(":")[-1].strip().rstrip("%"))


def log(path, line):
    with open(path, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {line}\n")


def check_job(job):
    assert job.get("protocol") == PROTOCOL, f"protocol label {job.get('protocol')!r} != {PROTOCOL!r}"
    for n, v in job["x"].items():
        lo, hi = M.SPECS[n].interval(1.0)
        assert min(abs(v - lo), abs(v - hi)) <= 1e-12 * max(1.0, abs(v)), f"{n}={v} is not an end of the k = 1 interval [{lo}, {hi}]"
    parts = job["id"].split("-")
    if len(parts) >= 3 and parts[0] == "15A" and parts[-1] in ("lo", "hi") and parts[1] in M.SPECS:
        n, end = parts[1], parts[-1]
        lo, hi = M.SPECS[n].interval(1.0)
        assert list(job["x"]) == [n] and abs(job["x"][n] - (lo if end == "lo" else hi)) <= 1e-12 * max(1.0, abs(lo)), f"end job {job['id']} does not match its end"


def main():
    jobs_path, out_path, log_path, wid = sys.argv[1:5]
    M.init()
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
        args = {k: v for k, v in job.items() if k not in ("id", "x")}
        log(log_path, f"start {job['id']} free={fp}% :: w{wid} {json.dumps(args)} nx={len(job['x'])}")
        t0 = time.perf_counter()
        rc, rec = 0, dict(id=job["id"], x=job["x"], args=args)
        try:
            check_job(job)
            if job.get("nl"):
                rec["res"] = M.run_nl(job["x"], h=job.get("h", 7.5), ncool=job.get("ncool", 60))
            else:
                rec["res"] = M.run(job["x"], n=job.get("n", 12), ncool=job.get("ncool", 120))
            st = rec["res"]["steps"]
            summ = " ".join(f"{k}={st[k]['W']:+.5f}" for k in ("step1", "step2", "step3"))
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
