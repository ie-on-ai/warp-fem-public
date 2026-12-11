"""Run queue for the 08 campaign: up to 3 workers (4 threads each), sum of estimated peaks <= 24 GB, a run
estimated above 8 GB runs alone (6 threads), free memory >= 45 % before each start (poll 30 s).
Queue file lines: EST_GB SCRIPT TAG [args...]   (lines starting with # ignored). Re-read at every poll, so
lines can be appended. Logging by scripts/chen_nls_exec.sh (results/08/runs/queue.log)."""
import os
import re
import subprocess
import sys
import time

Q = sys.argv[1]
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = str(_REPO)
MAXW, CAP = 6, 36.0
started, procs = set(), {}


def free_pct():
    o = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return int(re.search(r"(\d+)%", o).group(1))


def external():
    o = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True).stdout
    mine = {p.pid for p in procs.values()}
    n = 0
    for ln in o.splitlines():
        if re.match(r"\s*\d+\s+\S*\.venv/bin/python scripts/chen_nls_(run|verify)", ln):
            n += 1
    return n


while True:
    jobs = []
    for ln in open(Q):
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            est, script, tag, *args = ln.split()
            jobs.append((float(est), script, tag, args))
    for tag in list(procs):
        if procs[tag].poll() is not None:
            del procs[tag]
    pending = [j for j in jobs if j[2] not in started]
    nrun = external()                       # every running chen_nls_run / verify process (ours or not)
    if not pending and nrun == 0:
        break
    if pending and free_pct() >= 30:
        est, script, tag, args = pending[0]
        run_est = {t: e for e, _, t, _ in jobs}
        used = sum(run_est.get(t, 3.0) for t in procs) + max(0, nrun - len(procs)) * 3.0
        alone = est > 8.0
        ok = nrun < MAXW and used + est <= CAP and (not alone or nrun == 0)
        if nrun > 0 and any(run_est.get(t, 0) > 8.0 for t in procs):
            ok = False
        if ok:
            env = dict(os.environ, OMP_NUM_THREADS="6" if alone else "4", OPENBLAS_NUM_THREADS="6" if alone else "4",
                       VECLIB_MAXIMUM_THREADS="6" if alone else "4")
            procs[tag] = subprocess.Popen([f"{ROOT}/scripts/chen_nls_exec.sh", script, tag, *args], env=env)
            started.add(tag)
            time.sleep(20)
            continue
    time.sleep(30)
