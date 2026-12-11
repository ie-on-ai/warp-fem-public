"""Numbers for the site guide's verification charts, read from the committed results (warp-fem 865ca63).
Each value keeps its source file and line. Run from warp-fem/: python3 -I viz/site/verification/derive.py"""
import json, re
R = "results/"

def rows01(name):
    d = json.load(open(R + name))
    return [{"dofs": r["dofs"], "rel_err": r["rel_err_bottom"]} for r in d["rows"]]

def line(path, n, must):
    s = open(R + path, encoding="utf-8").read().splitlines()[n - 1]
    assert must in s, (path, n, must, s)
    return s

def triple(s, after):
    m = re.search(re.escape(after) + r"\**\s*([-\d.]+) / ([-\d.]+) / ([-\d.]+)", s)
    assert m, (after, s)
    return [float(x) for x in m.groups()]

out = {"note": "Derived by viz/site/verification/derive.py from warp-fem results at 865ca63; source file:line per block."}
out["convergence"] = {
    "source": "results/01-main-ps-q2.json, 01-q1-locking.json, 01-q2-nonaligned.json (.rows[].dofs, .rel_err_bottom)",
    "q2_aligned": rows01("01-main-ps-q2.json"),
    "q1_aligned": rows01("01-q1-locking.json"),
    "q2_nonaligned": rows01("01-q2-nonaligned.json"),
}
cost = []
for n in range(161, 166):
    c = [x.strip().strip("*").replace(",", "") for x in line("02-bilayer-gradients.md", n, "|").split("|")[1:-1]]
    cost.append({"dofs": int(c[1]), "ad_all9_s": float(c[3]), "fd4_s": float(c[6]), "fd9_s": float(c[7])})
assert [r["dofs"] for r in cost] == [r["dofs"] for r in json.load(open(R + "02-main.json"))["rows"]]
acc = line("02-bilayer-gradients.md", 10, "2.3e-11 to 2.0e-8")
line("02-bilayer-gradients.md", 13, "1.9e-7 to 2.3e-4")
out["gradient_cost"] = {"source": "results/02-bilayer-gradients.md:161-165 (AD total; FD 4 parameters; FD all 9)",
                        "rows": cost, "ad_rel_err": [2.3e-11, 2.0e-8], "fd_rel_err": [1.9e-7, 2.3e-4],
                        "accuracy_source": "results/02-bilayer-gradients.md:10,13"}
out["chen_wafer"] = {
    "source": "results/07-chen-nonlinear.md:26-28 (measured, 05 linear, 07 nonlinear plate), results/08-chen-nl-solid.md:23 (08 solid, VE)",
    "steps": ["1: after PI cure and cooling", "2: after moulding and cooling", "3: after grinding"],
    "steps_source": "results/05-chen2022-fowlp.md:113-117",
    "measured": triple(line("07-chen-nonlinear.md", 26, "measured"), "W (mm) against"),
    "linear_05": triple(line("07-chen-nonlinear.md", 27, "05 linear"), "05 linear:"),
    "nonlinear_plate_07": triple(line("07-chen-nonlinear.md", 28, "free, nonlinear"), "free, nonlinear:"),
    "nonlinear_solid_08": triple(line("08-chen-nl-solid.md", 23, "VE 0.127494"), "VE"),
}
h = {n: line("06-hu-nonlinear.md", n, "") for n in range(30, 36)}
num = lambda s, pat: float(re.search(pat, s).group(1))
pins = re.search(r"RDL up / down \(assumed\): \*\*([\d.]+) / ([\d.]+) mm", h[34])
out["hu_panel"] = {
    "source": "results/06-hu-nonlinear.md:30-35 (step-5 corner warpage D, mm)",
    "measured": num(h[30], r"against ([\d.]+) mm measured"),
    "linear": num(h[30], r"and ([\d.]+) mm linear"),
    "nonlinear_free": num(h[31], r"\*\*([\d.]+) mm\*\*"),
    "flat_table_rdl_up": num(h[32], r"\*\*([\d.]+) mm\*\*"),
    "flat_table_rdl_down": num(h[33], r"\*\*([\d.]+) mm\*\*"),
    "corner_pins_rdl_up": float(pins.group(1)), "corner_pins_rdl_down": float(pins.group(2)),
}
json.dump(out, open("viz/site/verification/data.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k in ("chen_wafer", "hu_panel")}, indent=None)[:900])
print([r for r in cost])
