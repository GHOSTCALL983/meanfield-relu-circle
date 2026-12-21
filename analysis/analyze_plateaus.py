"""Plateau analysis for Experiments E1 and E2, with the pre-registered rule: a plateau is a maximal run of at
least 3 consecutive checkpoints with t >= 2 and p = t D / E < 0.2; its energy is the median energy over the run,
which is compared with the predicted stationary energies (10% tolerance).
Usage: python analyze_plateaus.py ../data/logs/e1/*/*.log ../data/logs/e2/*/*.log
Note: the script run in 2026 took the upper middle value for windows of even length; this version uses the true
median (statistics.median), as the pre-registration specifies and as Table 2 of the paper reports.
"""
import statistics
import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
pi = math.pi
def E_On(n):
    a = (4 / pi) * (1 - math.cos(pi / n)) / (pi / n + math.sin(pi / n))
    return (2 / pi ** 2) * (1 - n * a)
PRED = {
    "P1": [0.148679],
    "P2": [0.00212206, 0.00219638, 0.02350312, 0.08232296, 0.57760062],
    "P3": [4.1407e-4, 4.5613e-4, 4.58e-4, 1.80852e-3, 2.21889e-3, 3.83181e-2, 3.865391e-2],
    "P4": [E_On(n) for n in range(1, 400)],
    "P5": [0.0322784, 0.0454034, 0.00211472, 0.00168499, 3.91533e-4, 3.10944e-4, 1.05202e-4, 1.09966e-4,
           4.3028e-5, 4.44204e-5, 2.08505e-5, 2.11229e-5],
}
LOWCUT = {"P5": 1.5e-5, "Q5": 1.5e-5}
for q, p in {"Q1": "P1", "Q2": "P4", "Q3": "P4", "Q4": "P3", "Q5": "P5", "Q6": "P2"}.items(): PRED[q] = PRED[p]
TARGET = {"Q1": 0.148679, "Q2": 0.0019168, "Q3": 3.5627e-4, "Q4": 0.00221889, "Q5": 0.00168499, "Q6": 0.08232296}
recs = {}; ezero = {}
for path in sys.argv[1:]:
    raw = open(path, encoding="utf-8").read()
    try:
        d = json.loads(raw)
        lines = "".join(e.get("data", "") for e in d).splitlines() if isinstance(d, list) else []
    except Exception:
        lines = raw.splitlines()
    for l in lines:
        if not l.startswith('{"run"'): continue
        o = json.loads(l)
        if "E_zero" in o: ezero[o["run"]] = o["E_zero"]; continue
        recs.setdefault(o["run"], []).append(o)
summary = {}
for run in sorted(recs):
    S = sorted(recs[run], key=lambda r: r["t"])
    preds = PRED[run] + [ezero.get(run, float("nan"))]
    flags = [(r["t"] >= 2 and r["p"] < 0.2) for r in S]
    plateaus = []; i = 0
    while i < len(S):
        if flags[i]:
            j = i
            while j + 1 < len(S) and flags[j + 1]: j += 1
            if j - i + 1 >= 3:
                Em = statistics.median(r["E"] for r in S[i:j + 1])
                best = min(preds, key=lambda e: abs(math.log(Em / e)) if e > 0 else 1e9)
                rel = abs(Em - best) / best
                tested = Em >= LOWCUT.get(run, 0)
                plateaus.append(dict(t_from=S[i]["t"], t_to=S[j]["t"], E_median=Em, nearest_pred=best, rel_err=rel,
                                     tested=tested, match=(rel <= 0.10) if tested else None, peaks_mid=S[(i + j) // 2]["peaks"]))
            i = j + 1
        else:
            i += 1
    last = S[-1]
    first = plateaus[0] if plateaus else None
    tgt = TARGET.get(run)
    if tgt and first: print(f"   TARGET {tgt:.6g}: first plateau E={first['E_median']:.6g} rel_err_to_target={abs(first['E_median']-tgt)/tgt:.3%}")
    summary[run] = dict(t_end=last["t"], E_rel_end=last["E_rel"], H2_converged=last["E_rel"] < 1e-5,
                        H3_nonmono=last["nonmono"], p_end=last["p"], n_plateaus=len(plateaus),
                        H1_all_match=all(p["match"] for p in plateaus if p["tested"]), plateaus=plateaus)
    print(f"== {run}: t_end={last['t']} E_rel_end={last['E_rel']:.3e} p_end={last['p']:.2f} nonmono={last['nonmono']}")
    for p in plateaus:
        print(f"   plateau t=[{p['t_from']},{p['t_to']}] E={p['E_median']:.6g} nearest={p['nearest_pred']:.6g} rel={p['rel_err']:.3%} tested={p['tested']} match={p['match']} peaks={p['peaks_mid']}")
json.dump(summary, open("plateau_summary.json", "w"), indent=1)
for r, s in summary.items():
    h1 = "untested (no plateau)" if s["n_plateaus"] == 0 else ("pass" if s["H1_all_match"] else "FAIL")
    h2 = ("pass" if s["H2_converged"] else "FAIL") if r.startswith("P") else "not a hypothesis of E2"
    h3 = "pass" if s["H3_nonmono"] == 0 else "FAIL"
    print(f"VERDICT {r}: H1 plateau energies within 10%: {h1}; H2 E(t_end)/E(0) < 1e-5: {h2}; H3 monotone energy: {h3}")
