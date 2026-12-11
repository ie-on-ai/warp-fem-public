"""Scheduler of the 00-07 re-run (results-rerun/BRIEF.md "Memory and run rules").

Usage: .venv/bin/python scripts/rerun_sched.py JOBFILE
JOBFILE lines (|-separated, '#' comments):  NN|id|est_gb|threads|fam|after|command
  after = comma list of ids that must have finished rc=0 ('-' for none); command is split with shlex, run from the
  workdir without a shell; {out} = results-rerun/NN.  stdout -> results-rerun/NN/id.log, stderr (and /usr/bin/time -l)
  -> results-rerun/NN/id.time.  A job with results-rerun/NN/id.done (rc 0) is skipped.
Rules: >= 45 % free memory before each start (poll 30 s); running estimates + new <= 24 GB; <= 3 workers;
an estimate > 8 GB runs alone (6 threads); a failed run is retried once (protocol rule 2.5); a measured peak more
than 30 % above its estimate raises the estimates of the remaining jobs of the same family.
Log: results-rerun/queue.log, one line per start and done.
"""
import os
import re
import shlex
import subprocess
import sys
import time
from datetime import datetime

ROOT = "../warp-fem"
RR = f"{ROOT}/results-rerun"
LOG = f"{RR}/queue.log"
MAXW, BUDGET, ALONE = 3, 24.0, 8.0


def log(s):
    with open(LOG, "a") as fh:
        fh.write(f"{datetime.now():%H:%M:%S} {s}\n")


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    m = re.search(r"(\d+)%", out)
    return int(m.group(1)) if m else 0


def parse(path):
    jobs = []
    for ln in open(path):
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        nn, jid, est, thr, fam, after, cmd = [x.strip() for x in ln.split("|", 6)]
        jobs.append(dict(nn=nn, id=jid, est=float(est), thr=int(thr), fam=fam,
                         after=[] if after == "-" else after.split(","), cmd=cmd, tries=0))
    return jobs


def done_path(j):
    return f"{RR}/{j['nn']}/{j['id']}.done"


def finished_ok(jid, jobs):
    for j in jobs:
        if j["id"] == jid:
            return os.path.exists(done_path(j)) and open(done_path(j)).read().split()[0] == "0"
    return os.path.exists(f"{RR}/{jid}.done")


def main():
    jobs = parse(sys.argv[1])
    pending = [j for j in jobs if not finished_ok(j["id"], jobs)]
    running = []  # (proc, job, t0)
    failed = set()
    scale = {}
    while pending or running:
        # reap
        for r in list(running):
            p, j, t0 = r
            if p.poll() is None:
                continue
            running.remove(r)
            rc = p.returncode
            tm = open(f"{RR}/{j['nn']}/{j['id']}.time").read()
            m = re.search(r"(\d+)\s+maximum resident", tm)
            rss = int(m.group(1)) / 1e9 if m else 0.0
            lines = open(f"{RR}/{j['nn']}/{j['id']}.log").read().strip().splitlines()
            last = lines[-1][:200] if lines else ""
            log(f"done {j['id']} rc={rc} rss={rss:.2f}GB est={j['est']:.1f}GB wall={time.time() - t0:.0f}s :: {last}")
            if rss > 1.3 * j["est"]:
                f = rss / j["est"]
                scale[j["fam"]] = max(scale.get(j["fam"], 1.0), f)
                log(f"note {j['id']} peak {rss:.1f} GB exceeds estimate by >30 %; family {j['fam']} estimates x{f:.2f}")
            if rc == 0:
                open(done_path(j), "w").write(f"0 {rss:.2f} {time.time() - t0:.0f}\n")
            elif j["tries"] < 2:
                log(f"retry {j['id']} (protocol rule 5: one retry)")
                pending.insert(0, j)
            else:
                open(done_path(j), "w").write(f"{rc} {rss:.2f} {time.time() - t0:.0f}\n")
                failed.add(j["id"])
                log(f"FAILED {j['id']} twice: not reproduced")
        # start
        started = False
        for j in list(pending):
            if any(a in failed for a in j["after"]):
                pending.remove(j)
                open(done_path(j), "w").write("dep-failed 0 0\n")
                log(f"skip {j['id']} (dependency failed)")
                continue
            if not all(finished_ok(a, jobs) for a in j["after"]):
                continue
            est = j["est"] * scale.get(j["fam"], 1.0)
            used = sum(r[1]["est"] * scale.get(r[1]["fam"], 1.0) for r in running)
            alone_run = any(r[1]["est"] * scale.get(r[1]["fam"], 1.0) > ALONE for r in running)
            cap = 30.0 if j["fam"].startswith("h125") else 12.0   # the author 2026-12-11: the five 04 h12.5 runs up to 30 GB, alone
            if est > cap:
                log(f"REFUSED {j['id']}: estimate {est:.1f} GB above the {cap:.0f} GB budget")
                pending.remove(j)
                open(done_path(j), "w").write("over-budget 0 0\n")
                failed.add(j["id"])
                continue
            if est > ALONE:
                ok = not running
            else:
                ok = len(running) < MAXW and used + est <= BUDGET and not alone_run
            if not ok:
                if est > ALONE:
                    break  # keep order: a big run waits for the queue ahead of it to drain
                continue
            fr = free_pct()
            if fr < 45:
                break
            thr = 6 if est > ALONE else min(j["thr"], 4)
            env = dict(os.environ, OMP_NUM_THREADS=str(thr), OPENBLAS_NUM_THREADS=str(thr),
                       VECLIB_MAXIMUM_THREADS=str(thr), PYTHONDONTWRITEBYTECODE="1")
            env.pop("VIRTUAL_ENV", None)
            cmd = j["cmd"].replace("{out}", f"results-rerun/{j['nn']}")
            os.makedirs(f"{RR}/{j['nn']}", exist_ok=True)
            j["tries"] += 1
            toks = shlex.split(cmd)
            while toks and re.match(r"^[A-Z_]+=", toks[0]):
                k, v = toks.pop(0).split("=", 1)
                env[k] = v
            argv = ["/usr/bin/time", "-l"] + toks
            p = subprocess.Popen(argv, cwd=ROOT, env=env, stdin=subprocess.DEVNULL,
                                 stdout=open(f"{RR}/{j['nn']}/{j['id']}.log", "w"),
                                 stderr=open(f"{RR}/{j['nn']}/{j['id']}.time", "w"))
            running.append((p, j, time.time()))
            pending.remove(j)
            log(f"start {j['id']} free={fr}% est={est:.1f}GB workers={len(running)} :: {cmd}")
            started = True
            break
        if not started:
            time.sleep(15)
    log(f"sched {os.path.basename(sys.argv[1])} finished; failed={sorted(failed)}")


if __name__ == "__main__":
    main()
