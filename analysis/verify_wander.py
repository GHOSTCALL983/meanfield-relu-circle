"""Recomputes the verdicts of the wandering test from the raw logs.
Usage: python verify_wander.py [logs_dir]   (default: ../data/logs/wander)
"""
import json, glob, os, sys
os.chdir(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "logs", "wander"))
sys.stdout.reconfigure(encoding="utf-8")
rows = {}
for f in glob.glob("**/*.log", recursive=True):
    d = json.load(open(f, encoding="utf-8")); txt = "".join(e.get("data", "") for e in d)
    for l in txt.splitlines():
        if l.startswith('{"teacher"'):
            o = json.loads(l); key = (o["teacher"], o["init"], o["seed"])
            rows.setdefault(key, {})[o["t"]] = (o, f)
for key in sorted(rows, key=lambda k: k[2]):
    R = rows[key]; ts = sorted(R); last = ts[-1]; o = R[last][0]
    late = [R[t][0]["E_rel"] for t in ts if t >= 1000]
    first_conv = next((t for t in ts if R[t][0]["E_rel"] < 1e-5), None)
    print(f"run seed={key[2]} {key[0]}/{key[1]}: t_last={last} E_rel_last={o['E_rel']:.3e} tD/E_last={last*o['DoverE']:.2f} "
          f"min_E_rel[t>=1000]={min(late):.2e} (crit i needs >1e-3) nonmono={o['nonmono']} first E_rel<1e-5 at t={first_conv} sources={sorted(set(R[t][1] for t in ts))}")
