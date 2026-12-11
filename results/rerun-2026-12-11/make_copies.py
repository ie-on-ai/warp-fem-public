"""Make scripts/rerun_<name>.py from scripts/<name>.py, changing only output (and own-campaign input) paths."""
import sys, re
W = "../warp-fem"
# name: [(old, new), ...]
SPEC = {
 "cheng_valley_posthoc": [(f"{W}/results/03/", f"{W}/results-rerun/03/")],
 "cheng_export_render": [(f"{W}/viz/", f"{W}/results-rerun/03/viz/")],
 "chen_run": [(f"{W}/results/05/runs", f"{W}/results-rerun/05/runs")],
 "chen_summary": [(f"{W}/results/05\"", f"{W}/results-rerun/05\"")],
 "chen_export_render": [(f"{W}/results/05/runs", f"{W}/results-rerun/05/runs"), (f"{W}/viz/", f"{W}/results-rerun/05/viz/")],
 "chen_nl_run": [(f"{W}/results/07/runs", f"{W}/results-rerun/07/runs")],
 "chen_nl_summary": [(f"{W}/results/07\"", f"{W}/results-rerun/07\""), (f"{W}/results/05/runs", f"{W}/results-rerun/05/runs")],
 "chen_nl_export_render": [(f"{W}/results/07/runs", f"{W}/results-rerun/07/runs"), (f"{W}/viz/", f"{W}/results-rerun/07/viz/")],
 "hu_compare": [(f"{W}/results/04\"", f"{W}/results-rerun/04\"")],
 "hu_nl_compare": [(f"{W}/results/06\"", f"{W}/results-rerun/06\""), (f"{W}/results/04/runs/P-h12.5.json", f"{W}/results-rerun/04/runs/P-h12.5.json")],
 "hu_export_render": [(f"{W}/viz/hu-field-P-h12.5.npz", f"{W}/results-rerun/04/viz/hu-field-P-h12.5.npz"), (f"{W}/results/04/runs/P-h12.5.json", f"{W}/results-rerun/04/runs/P-h12.5.json"), (f"{W}/viz/hu-render.npz", f"{W}/results-rerun/04/viz/hu-render.npz")],
 "render_blender_hu": [(f"{W}/viz/hu-render.npz", f"{W}/results-rerun/04/viz/hu-render.npz")],
 "hu_nl_branches": [(f"{W}/results/06/laminate.json", f"{W}/results-rerun/06/laminate.json")],

 "render_blender_cheng": [(f"{W}/viz/cheng-field.npz", f"{W}/results-rerun/03/viz/cheng-field.npz")],
 "render_blender_cheng_large": [(f"{W}/viz/cheng-field.npz", f"{W}/results-rerun/03/viz/cheng-field.npz")],
 "render_blender_hu_nl": [(f"{W}/viz/hu-nl-render.npz", f"{W}/results-rerun/06/viz/hu-nl-render.npz")],
}
def make(name, subs):
    s = open(f"{W}/scripts/{name}.py").read()
    for a, b in subs:
        assert a in s, (name, a)
        s = s.replace(a, b)
    open(f"{W}/scripts/rerun_{name}.py", "w").write(s)
    print("wrote scripts/rerun_%s.py" % name)
if __name__ == "__main__":
    exec(open(f"{W}/results-rerun/copies-spec.py").read()) if False else None
    for n in (sys.argv[1:] or SPEC):
        make(n, SPEC[n])
