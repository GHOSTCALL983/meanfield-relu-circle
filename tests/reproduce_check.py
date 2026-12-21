"""Reproduction check for the released code.

Reruns every simulation of the paper from the scripts in ../experiments up to t = 3 and compares the energy at
each logged checkpoint with the raw logs (values stored in expected_t3.json, extracted from ../data/logs), then
reruns ../checks/checks2.py and compares all of its outputs with its original log.

Usage:  python reproduce_check.py          (needs a CUDA GPU: the random starts use the CUDA generator)
Exit code 0 means every comparison passed.
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RTOL = 1e-9  # relative tolerance; different GPU models may differ in the last digits of float64 reductions

expected = json.load(open(os.path.join(HERE, "expected_t3.json")))
failures = []
worst = 0.0


def run(script, args):
    out = subprocess.run([sys.executable, script] + args, capture_output=True, text=True, check=True).stdout
    return [json.loads(line) for line in out.splitlines() if line.startswith("{")]


def close(a, b):
    global worst
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or isinstance(b, str):
        return a == b
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        d = abs(a - b) / max(abs(b), 1e-300) if abs(b) > 1e-12 else abs(a - b)
        worst = max(worst, d)
        return d <= RTOL or abs(a - b) <= 1e-14
    return a == b


def compare_series(label, got, exp):
    for t, E in exp:
        match = [Eg for tg, Eg in got if abs(tg - t) < 1e-6]
        if not match:
            failures.append(f"{label}: checkpoint t={t} missing")
        elif not close(match[0], E):
            failures.append(f"{label}: t={t} E={match[0]!r} expected {E!r}")


import torch  # noqa: E402

if not torch.cuda.is_available():
    sys.exit("A CUDA GPU is required for bit-level reproduction of the random starts.")

with tempfile.TemporaryDirectory() as td:
    for kind, script in (("e1", "wfr_e1.py"), ("e2", "wfr_e2.py")):
        recs = run(os.path.join(ROOT, "experiments", script), ["--t-end", "3", "--outdir", td])
        got = {}
        for r in recs:
            if "E" in r and "run" in r:
                got.setdefault(r["run"], []).append([r["t"], r["E"]])
        for name, ser in expected[kind].items():
            compare_series(f"{kind} {name}", got.get(name, []), ser)
        print(f"{kind}: compared {sum(len(v) for v in expected[kind].values())} checkpoints", flush=True)

recs = run(os.path.join(ROOT, "experiments", "wfr_wander.py"), ["--t-end", "3"])
got = {}
for r in recs:
    if "E" in r and "seed" in r:
        got.setdefault(str(r["seed"]), []).append([r["t"], r["E"]])
for seed, ser in expected["wander"].items():
    compare_series(f"wander seed {seed}", got.get(seed, []), ser)
print(f"wander: compared {sum(len(v) for v in expected['wander'].values())} checkpoints", flush=True)

recs = run(os.path.join(ROOT, "checks", "checks2.py"), [])
exp_c = {list(o)[0]: list(o.values())[0] for o in expected["checks2"]}
got_c = {list(o)[0]: list(o.values())[0] for o in recs}
for k, v in exp_c.items():
    if k not in got_c or not close(got_c[k], v):
        failures.append(f"checks2 {k}: {got_c.get(k)!r} expected {v!r}")
print(f"checks2: compared {len(exp_c)} outputs", flush=True)

print(json.dumps({"failures": failures, "max_relative_difference": worst}, indent=1))
print("REPRODUCTION CHECK:", "PASS" if not failures else "FAIL")
sys.exit(1 if failures else 0)
