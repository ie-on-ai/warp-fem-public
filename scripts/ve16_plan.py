"""Campaign 16: job lists (written before the runs).

  .venv/bin/python scripts/ve16_plan.py main | studies | mesh16
main    -> results/16/jobs/main.jsonl: 11 settings (primary, the eight range-end settings E0 reading x Tr reading x cooling time, the two scenarios
           beside) x TV1, TV2, TV3 at N = 12, 120 sub-steps per cooling.
studies -> results/16/jobs/studies.jsonl: TV1 primary with 30, 60, 240 sub-steps (N = 12), and N = 8 (120 sub-steps).
mesh16  -> results/16/jobs/mesh16.jsonl: TV1 primary at N = 16 only if the peak memory extrapolated from the N = 8 and N = 12 runs is <= 8 GB;
           otherwise no file and a line in results/16/mesh-not-run.txt (N = 24 and 32 are above the budget by 03's own sizes).
"""
import json
import math
import os
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
from ve16_inputs import N_STEPS, settings

R16 = Path(os.environ.get("VE16_R", str(_REPO / "results/16")))
PROTO = "16-hashed"


def job(jid, tv, name, S, n=12, n_steps=N_STEPS):
    return dict(id=jid, protocol=PROTO, tv=tv, setting=name, n=n, n_steps=n_steps, expect={k: float(v) for k, v in S[name].items()})


def main():
    (R16 / "jobs").mkdir(parents=True, exist_ok=True)
    S = settings()
    c = sys.argv[1]
    if c == "main":
        rows = [job(f"16-{tv}-{name}", tv, name, S) for name in S for tv in ("TV1", "TV2", "TV3")]
    elif c == "studies":
        rows = [job(f"16-TV1-primary-ns{ns}", "TV1", "primary", S, n_steps=ns) for ns in (30, 60, 240)] + [job("16-TV1-primary-N8", "TV1", "primary", S, n=8)]
    elif c == "mesh16":
        import glob
        rss = {}
        for f in glob.glob(str(R16 / "runs/*.jsonl")):
            for l in open(f):
                r = json.loads(l)
                if r["id"] in ("16-TV1-primary", "16-TV1-primary-N8") and "res" in r:
                    rss[r["id"]] = (r["res"]["dofs"], r["rss_gb"])
        (d12, m12), (d8, m8) = rss["16-TV1-primary"], rss["16-TV1-primary-N8"]
        p = math.log(m12 / m8) / math.log(d12 / d8)
        d16 = 81675
        est = m12 * (d16 / d12) ** p
        if est <= 8.0:
            rows = [job("16-TV1-primary-N16", "TV1", "primary", S, n=16)]
            print(f"N = 16: extrapolated peak {est:.2f} GB (exponent {p:.2f}) <= 8 GB: run")
        else:
            rows = []
            (R16 / "mesh-not-run.txt").write_text(f"N = 16 not run: extrapolated peak {est:.2f} GB (exponent {p:.2f} from N = 8 {m8:.2f} GB and N = 12 {m12:.2f} GB) exceeds the 8 GB budget; N = 24 and N = 32 are larger.\n")
            print("N = 16 not run, est", est)
        with open(R16 / "jobs/mesh16.jsonl", "w") as fh:
            for r in rows:
                fh.write(json.dumps(r) + "\n")
        print(c, "written", len(rows)); return
    else:
        sys.exit("usage")
    with open(R16 / "jobs" / f"{c}.jsonl", "w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    print(c, "written", len(rows))


if __name__ == "__main__":
    main()
