import os, json, math
base = open("acc_main/wfr_paper.py", encoding="utf-8").read()
base = base.replace("Paper experiment E1 (pre-registered: world/prereg_plateau_energies.md, SHA 05b7fbfb...)",
                    "Paper experiment E2 (pre-registered: world/prereg_plateau_E2.md, SHA 6ada72d9...)")
# custom bump init with full-support dust (total 1e-6)
inject = '''
def init_bumps(bumps, M, g):
    k = torch.arange(M, device=DEV) * math.pi / M + 1e-3 * torch.rand(M, generator=g, device=DEV)
    m = torch.full((M,), 1e-6 / M, device=DEV)
    for (c, mass, w) in bumps:
        d = torch.remainder(k - c + math.pi / 2, math.pi) - math.pi / 2
        b = torch.exp(-(d / w) ** 2); m = m + mass * b / b.sum()
    return k, m
'''
base = base.replace("def run(name, tk, seed,", inject + "\ndef run(name, tk, seed,")
base = base.replace('def run(name, tk, seed, M=3000, DT=0.02, T_END=5000.0):', 'def run(name, tk, seed, bumps, M=3000, DT=0.02, T_END=1000.0):')
base = base.replace('k, m = init("randbumps", M, g)', 'k, m = init_bumps(bumps, M, g)')
base = base.replace("for name, tk, seed in RUNS:\n        run(name, tk, seed)", "for name, tk, seed, bumps in RUNS:\n        run(name, tk, seed, bumps)")
assert "init_bumps(bumps" in base and "run(name, tk, seed, bumps)" in base
pi = math.pi; d2r = pi / 180
Q = {
 "Q1": ("J1", 31, [(0.7 + pi/2 + 0.05, 0.6, 0.03)]),
 "Q2": ("uniform", 32, [(0.4, 0.4, 0.03), (0.4 + pi/2 + 0.3, 0.4, 0.03)]),
 "Q3": ("uniform", 33, [(0.3, 0.33, 0.03), (0.3 + pi/3 + 0.1, 0.33, 0.03), (0.3 + 2*pi/3 - 0.05, 0.33, 0.03)]),
 "Q4": ("sym4", 34, [(pi/8 + 0.05, 0.5, 0.03), (5*pi/8 - 0.03, 0.5, 0.03)]),
 "Q5": ("dense11", 35, [(69.814*d2r + 0.05, 0.49, 0.03), (153.984*d2r - 0.04, 0.50, 0.03)]),
 "Q6": ("J3", 36, [(8.269*d2r + 0.05, 2.3, 0.03)]),
}
splits = {"e2_main": ["Q1", "Q2"], "e2_98366": ["Q3", "Q4"], "e2_983": ["Q5", "Q6"]}
ids = {"e2_main": "kaggle-account-1/wfr-paper-e2a", "e2_98366": "kaggle-account-2/wfr-paper-e2b", "e2_983": "kaggle-account-3/wfr-paper-e2c"}
for d, names in splits.items():
    os.makedirs(d, exist_ok=True)
    runs = "[" + ", ".join(f'("{n}", "{Q[n][0]}", {Q[n][1]}, {Q[n][2]!r})' for n in names) + "]"
    src = base.replace(base[base.index("RUNS = "):base.index("\n", base.index("RUNS = "))], "RUNS = " + runs)
    open(f"{d}/wfr_paper.py", "w", encoding="utf-8").write(src)
    json.dump({"id": ids[d], "title": ids[d].split("/")[1], "code_file": "wfr_paper.py", "language": "python", "kernel_type": "script",
               "is_private": True, "enable_gpu": True, "enable_tpu": False, "enable_internet": False,
               "dataset_sources": [], "competition_sources": [], "kernel_sources": []}, open(f"{d}/kernel-metadata.json", "w"))
print("ok")
