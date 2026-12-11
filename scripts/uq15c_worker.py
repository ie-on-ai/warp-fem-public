"""Campaign 15 part C: worker. Runs the jobs of one JSONL file one after another, appends one record per job to OUT.jsonl.

  .venv/bin/python scripts/uq15c_worker.py JOBS.jsonl OUT.jsonl LOG WORKER_ID

A job: {"id", "kind", "x": {input: value}}; kind is nominal | end-<input>-<lo|hi> | corner | vertex | sc-<scenario>. The vector is asserted against the
protocol (uq15c_model.assert_vector) before the run and the resolved overrides of 11's parameters are written to the log and to the record.
Before each start `memory_pressure` must show >= 45 % free (polled every 30 s). One log line per event:
  HH:MM:SS start <id> free=<n>% :: <args>      HH:MM:SS done <id> rc=<n> rss=<GB> :: <result>
rss is the process's peak resident size so far (getrusage), in GB. Finished job ids are skipped on a restart.
"""
import json
import os
import resource
import subprocess
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return int(out.split(":")[-1].strip().rstrip("%"))


def log(path, line):
    with open(path, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {line}\n")


def main():
    jobs_path, out_path, log_path, wid = sys.argv[1:5]
    import uq15c_model as M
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
        log(log_path, f"start {job['id']} free={fp}% :: w{wid} kind={job['kind']} x={json.dumps(job['x'], sort_keys=True)[:300]}")
        t0 = time.perf_counter()
        rc, rec = 0, dict(id=job["id"], kind=job["kind"], x=job["x"])
        try:
            res = M.run(job["x"], job["kind"])
            rec.update(res)
            summ = f"P1_total={res['q']['P1_total']:.5f} Tret={res['q']['Tret_mean']:.5f} flux={res['q']['flux_mean']:.5f} overrides={json.dumps(res['overrides'], sort_keys=True)[:200]}"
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
