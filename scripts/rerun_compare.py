"""Compare stored and re-run outputs under results-rerun/protocol.md rule 2.

  rerun_compare.py json STORED RERUN      every number in the two JSON files, by path
  rerun_compare.py text STORED RERUN      numeric tokens of two text files, line by line (as printed)
Rule 2: floats equal at relative 1e-6 (absolute 1e-9 where the stored value is below 1e-6 in magnitude).
Keys whose names mark a timing, memory, path or clock value are skipped (rule 4: recorded, not compared) and counted.
Prints: compared / reproduced / different / skipped counts and every difference with both values.
"""
import json
import math
import re
import sys

_SKIP_I = re.compile(r"^(.*(time|timing|wall|seconds|elapsed).*|.*_s|secs?|assemble|factor|rss|kernel_cache|out|cmd|log|note|date|ts|stamp)$", re.I)
_SKIP_S = re.compile(r"^s$")   # lower-case s only: seconds in timing dicts; upper-case S is a physical value


class _Skip:
    @staticmethod
    def search(k):
        return bool(_SKIP_I.search(k) or _SKIP_S.search(k))


SKIP = _Skip()   # 'path' (load paths) is no longer skipped (fix 2026-12-11)


def walk(a, b, path, res):
    if isinstance(a, dict):
        if not isinstance(b, dict):
            res["diff"].append((path, "dict", type(b).__name__)); return
        for k in a:
            if SKIP.search(str(k)):
                res["skip"] += 1; continue
            if k not in b:
                res["diff"].append((f"{path}.{k}", "present", "MISSING")); continue
            walk(a[k], b[k], f"{path}.{k}", res)
        for k in b:
            if k not in a and not SKIP.search(str(k)):
                res.setdefault("extra", []).append(f"{path}.{k}")
    elif isinstance(a, list) and a and isinstance(a[0], dict) and "record" in a[0] and isinstance(b, list) and len(a) != len(b):
        kf = lambda d: (d.get("n"), d.get("record"), d.get("phi"), d.get("nu"))
        bm = {kf(d): d for d in b}
        for i, d in enumerate(a):
            if kf(d) not in bm:
                res["diff"].append((f"{path}[{i}]", kf(d), "MISSING")); continue
            walk(d, bm[kf(d)], f"{path}[{kf(d)}]", res)
        am = {kf(d) for d in a}
        res.setdefault("extra", []).extend(f"{path}[{kf(d)}]" for d in b if kf(d) not in am)
    elif isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            res["diff"].append((path, f"list[{len(a)}]", f"list[{len(b) if isinstance(b, list) else b}]")); return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", res)
    elif isinstance(a, bool) or a is None or isinstance(a, str):
        if isinstance(a, str) and re.fullmatch(r"[-+0-9.eE]+", a.strip() or "x"):
            try:
                return walk(float(a), float(b), path, res)
            except Exception:
                pass
        res["n"] += 1
        if a == b:
            res["ok"] += 1
        else:
            res["diff"].append((path, a, b))
    else:
        res["n"] += 1
        try:
            x, y = float(a), float(b)
        except Exception:
            res["diff"].append((path, a, b)); return
        if (math.isnan(x) and math.isnan(y)) or x == y:
            res["ok"] += 1; return
        tol = 1e-9 if abs(x) < 1e-6 else 1e-6 * abs(x)
        if abs(x - y) <= tol:
            res["ok"] += 1
        else:
            res["diff"].append((path, a, b))


def cmp_json(sa, sb):
    a, b = json.load(open(sa)), json.load(open(sb))
    res = dict(n=0, ok=0, skip=0, diff=[])
    walk(a, b, "", res)
    return res


NUM = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")


DROP = re.compile(r"^(Module |Warp 1|   CUDA|   Devices|     \"cpu\"|   Kernel cache|     /|warp 1\.|warm-up|.*function calls|   AD timings|   forward only|   FD cost|   cost )")
TIMING = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?\s*(?:ms|s)\b(?!\w)|\(\d+\.?\d*\s*s\)|\bwall\b.*$")


def norm(path):
    out = []
    for ln in open(path).read().splitlines():
        if DROP.match(ln):
            continue
        out.append(TIMING.sub("<t>", ln))
    return out


def cmp_text(sa, sb):
    la, lb = norm(sa), norm(sb)
    res = dict(n=0, ok=0, skip=0, diff=[])
    if len(la) != len(lb):
        res["diff"].append(("lines", len(la), len(lb)))
    for i, (x, y) in enumerate(zip(la, lb)):
        nx, ny = NUM.findall(x), NUM.findall(y)
        if len(nx) != len(ny):
            res["diff"].append((f"line {i + 1}", x[:160], y[:160])); continue
        for u, v in zip(nx, ny):
            res["n"] += 1
            if u == v:
                res["ok"] += 1
            else:
                res["diff"].append((f"line {i + 1}", u, v))
    return res


if __name__ == "__main__":
    mode, sa, sb = sys.argv[1:4]
    r = (cmp_json if mode == "json" else cmp_text)(sa, sb)
    ex = r.get("extra", [])
    print(f"{sa}: compared {r['n']}, reproduced {r['ok']}, different {len(r['diff'])}, skipped(timing etc.) {r['skip']}"
          + (f", extra keys in re-run only {len(ex)} (e.g. {ex[0]})" if ex else ""))
    for d in r["diff"][:int(sys.argv[4]) if len(sys.argv) > 4 else 40]:
        print("   ", *d)
    if len(r["diff"]) > 40:
        print(f"    ... {len(r['diff']) - 40} more")
