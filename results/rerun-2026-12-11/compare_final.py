"""Bulk comparison behind REPORT.md section 2 (run from the workdir: .venv/bin/python results-rerun/compare_final.py)."""
import json,glob,os,sys,re
sys.path.insert(0,"scripts")
import rerun_compare as rc
W="results"; R="results-rerun"
TIM=re.compile(r"rss|peak|assemble|^\.forward|^\.ad\.|fd_over_ad|wall|setup|\.stats\.factor|\.s$|\.s\.|\.s\[")
tot={}
def add(c,name,res,flt=None):
    t=tot.setdefault(c,dict(files=0,n=0,ok=0,timing=0,diff=[],extra=0))
    t["files"]+=1; t["n"]+=res["n"]; t["ok"]+=res["ok"]; t["extra"]+=len(res.get("extra",[]))
    for d in res["diff"]:
        if TIM.search(str(d[0])) or (flt and flt(d)): t["timing"]+=1
        else: t["diff"].append((name,)+tuple(d))
def J(c,s,r):
    if not os.path.exists(r): print("MISSING",r); return
    add(c,os.path.basename(s),rc.cmp_json(s,r))
def T(c,s,r,flt=None):
    if not os.path.exists(r): print("MISSING",r); return
    add(c,os.path.basename(s),rc.cmp_text(s,r),flt)
S="<scratch>"
for p in ["diffusion","diffusion-warm","mixed-elast","mixed-elast-warm","contact-2","contact-5"]: T("00",f"{S}/a-{p}.txt",f"{S}/b-{p}.txt")
for f in glob.glob(f"{W}/01-*.json"): J("01",f,f"{R}/01/{os.path.basename(f)}")
for p in ["01-check-fp64-literals","01-check-roundoff"]: T("01",f"{W}/{p}.log",f"{R}/01/{p}.log")
T("01",f"{W}/01-summary.txt",f"{R}/01/01-summary.txt",lambda d: True)
J("02",f"{W}/02-main.json",f"{R}/02/02-main.json")
T("02",f"{W}/02-fd-step-sweep.log",f"{R}/02/02-fd-step-sweep-c.log"); T("02",f"{W}/02-cold-compile.log",f"{R}/02/02-cold-compile-c.log")
T("02",f"{W}/02-summary.txt",f"{R}/02/02-summary.txt",lambda d: True)
for p in ["crosscheck-n12","gradients-n12-TV1","gradients-n12-TV2","gradients-n12-TV3","timing-n12-TV1","staged-check","calib-A","calib-B","valley-posthoc"]: J("03",f"{W}/03/{p}.json",f"{R}/03/{p}.json")
for p in ["poisson-edge","check-field-grad","solver-roundoff-n12","struct-pitfall","staged-check"]: T("03",f"{W}/03/{p}.log",f"{R}/03/{p}.log")
T("03",f"{W}/03/skfem-ref-n12.log",f"{R}/03/skfem-ref-n12.log",lambda d: "line" in str(d[0]) and float(d[1])>50)
a=json.load(open(f"{W}/03/mesh-study-a.json"))["runs"]
for f in ("mesh-study-a-partial","probe-n8","probe-n16"):
    for r in json.load(open(f"{R}/03/{f}.json"))["runs"]:
        m=[x for x in a if x["mode"]==r["mode"] and x["n"]==r["n"] and x["nz"]==r["nz"]][0]
        res=dict(n=0,ok=0,skip=0,diff=[]); rc.walk(m,r,"",res); add("03",f+":"+r["mode"]+str(r["n"]),res)
for f in glob.glob(f"{W}/04/runs/*.json"):
    if os.path.exists(f"{R}/04/runs/{os.path.basename(f)}"): J("04",f,f"{R}/04/runs/{os.path.basename(f)}")
for p in ["staged-check","solver-diag","gradients-P-h25","skfem-ref-P-h50"]: J("04",f"{W}/04/{p}.json",f"{R}/04/{p}.json")
T("04",f"{W}/04/hand-estimate.log",f"{R}/04/hand-estimate.log",lambda d: str(d[0])=="lines")
for p in ["summary"]:
    if os.path.exists(f"{R}/04/{p}.json"): J("04",f"{W}/04/{p}.json",f"{R}/04/{p}.json")
for f in glob.glob(f"{W}/05/runs/*.json"): J("05",f,f"{R}/05/runs/{os.path.basename(f)}")
for p in ["check-n8","check-n12","smoke-check-n4","ve-verify","patch-h1.0","patch-h1.5","patch-h2","patch-h3","patch-ve-h3","timing-n12","summary"]: J("05",f"{W}/05/{p}.json",f"{R}/05/{p}.json")
for f in glob.glob(f"{W}/06/*.json"):
    b=os.path.basename(f); r={"verify-square.json":"verify-square-n60.json","nl-q-h20.json":"nl-q-h20-eig0.json"}.get(b,b)
    J("06",f,f"{R}/06/{r}")
for f in glob.glob(f"{W}/07/runs/*.json"):
    if os.path.exists(f"{R}/07/runs/{os.path.basename(f)}"): J("07",f,f"{R}/07/runs/{os.path.basename(f)}")
for f in glob.glob(f"{W}/07/verify-disc-*.json")+[f"{W}/07/fig-shape.json",f"{W}/07/summary.json"]: J("07",f,f"{R}/07/{os.path.basename(f)}")
for c in sorted(tot):
    t=tot[c]; print(f"{c}: files {t['files']}, numbers compared {t['n']}, reproduced {t['ok']}, timing/memory differences {t['timing']}, other differences {len(t['diff'])}, keys only in re-run {t['extra']}")
    for d in t["diff"][:60]: print("   ",*[str(x)[:80] for x in d])
