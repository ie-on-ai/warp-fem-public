"""Campaign 14: worker. Runs the jobs of one JSONL file one after another, appends one record per job to OUT.jsonl.

  .venv/bin/python scripts/uq14_worker.py CAMPAIGN JOBS.jsonl OUT.jsonl LOG WORKER_ID

CAMPAIGN: 03 | 04. A 03 job: {"id", "x": {input: value}, "vehicles": ["TV1", ...], "grad": bool, "n": 12}.
A 04 job: {"id", "x": {...}, "h": 50, "grad": bool, "final": "step5"}.
Before each start `memory_pressure` must show >= 45 % free (polled every 30 s). One log line per event:
  HH:MM:SS start <id> free=<n>% :: <args>      HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>
rss is the process's peak resident size so far (getrusage), in GB.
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


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return int(out.split(":")[-1].strip().rstrip("%"))


def log(path, line):
    with open(path, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {line}\n")


def main():
    camp, jobs_path, out_path, log_path, wid = sys.argv[1:6]
    if camp == "03":
        import uq14_cheng as M
    else:
        import uq14_hu as M
    M.init()
    done = set()
    if os.path.exists(out_path):
        done = {json.loads(l)["id"] for l in open(out_path) if l.strip()}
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
            if camp == "03":
                rec["res"] = {tv: M.run(job["x"], tv, grad=job.get("grad", False), n=job.get("n", 12)) for tv in job["vehicles"]}
                summ = " ".join(f"{tv}={r['W']:.4f}" for tv, r in rec["res"].items())
            else:
                rec["res"] = M.run(job["x"], h=job.get("h", 50.0), grad=job.get("grad", False), final=job.get("final"))
                st = rec["res"]["steps"]
                summ = f"step5 D={st['5']['D']:.2f}" + (f" final={rec['res'].get('final')}" if job.get("grad") else "")
        except Exception:
            rc = 1
            rec["error"] = traceback.format_exc()
            summ = rec["error"].strip().splitlines()[-1]
        rec["wall_s"] = time.perf_counter() - t0
        rec["rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
        with open(out_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        log(log_path, f"done {job['id']} rc={rc} rss={rec['rss_gb']:.2f}GB :: w{wid} {rec['wall_s']:.1f} s {summ}")


if __name__ == "__main__":
    main()
