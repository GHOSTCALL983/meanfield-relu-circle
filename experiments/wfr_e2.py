"""Experiment E2 of the paper: WFR flow started near known stationary states (pre-registered).

Same model and discretization as wfr_e1.py (alpha = 4, 3000 particles, dt = 0.02, float64), t in [0, 1000].
Each start is a sum of narrow bumps (center in radians, mass, width) placed near a stationary state, plus a
uniform background of total mass 1e-6 so that every position carries mass.

Runs (name, teacher, seed, bumps): Q1 single neuron near f_A; Q2, Q3 uniform near O_2, O_3; Q4 four symmetric
atoms near a 2-atom state; Q5 random density near a 2-atom state; Q6 random J=3 near a 1-atom state.
Usage:
    python wfr_e2.py                       # all six runs, as in the paper (GPU recommended)
    python wfr_e2.py --runs Q1 --t-end 3   # a short smoke test
"""
import json, math, time, os, torch, numpy as np
RUNS = [("Q1", "J1", 31, [(2.3207963267948966, 0.6, 0.03)]), ("Q2", "uniform", 32, [(0.4, 0.4, 0.03), (2.2707963267948963, 0.4, 0.03)]),
        ("Q3", "uniform", 33, [(0.3, 0.33, 0.03), (1.4471975511965978, 0.33, 0.03), (2.3443951023931953, 0.33, 0.03)]), ("Q4", "sym4", 34, [(0.44269908169872413, 0.5, 0.03), (1.9334954084936207, 0.5, 0.03)]),
        ("Q5", "dense11", 35, [(1.2684841639873212, 0.49, 0.03), (2.6475277953909484, 0.5, 0.03)]), ("Q6", "J3", 36, [(0.1943212758474111, 2.3, 0.03)])]
OUTDIR = "/kaggle/working" if os.path.isdir("/kaggle/working") else "."
DEV = "cuda" if torch.cuda.is_available() else "cpu"
torch.set_default_dtype(torch.float64)
NX = 4096
TH = torch.arange(NX, device=DEV) * math.pi / NX
def feats(k):
    return torch.abs(torch.sin(TH[:, None] - k[None, :]))
def teacher(kind):
    if kind == "J1":
        k = torch.tensor([0.7], device=DEV); m = torch.tensor([1.0], device=DEV)
    elif kind == "J3":
        g = np.random.default_rng(3); kt = np.sort(g.uniform(0, math.pi, 3)); mt = 0.5 + g.uniform(0, 1, 3)
        k = torch.tensor(kt, device=DEV); m = torch.tensor(mt, device=DEV)
    elif kind == "sym4":
        k = torch.arange(4, device=DEV) * math.pi / 4; m = torch.full((4,), 0.25, device=DEV)
    elif kind == "uniform":
        k = torch.arange(2048, device=DEV) * math.pi / 2048; m = torch.full((2048,), 1.0 / 2048, device=DEV)
    elif kind == "dense11":
        g = np.random.default_rng(11); a = g.uniform(-0.15, 0.15, 3); b = g.uniform(-0.15, 0.15, 3)
        s = np.arange(2048) * math.pi / 2048
        rho = (1 + sum(a[j] * np.cos(2 * (j + 1) * s) + b[j] * np.sin(2 * (j + 1) * s) for j in range(3))) / math.pi
        k = torch.tensor(s, device=DEV); m = torch.tensor(rho * math.pi / 2048, device=DEV)
    return k, m
def init(kind, M, g):
    k = torch.arange(M, device=DEV) * math.pi / M + 1e-3 * torch.rand(M, generator=g, device=DEV)
    if kind == "flat":
        m = torch.full((M,), 0.3 / M, device=DEV)
    elif kind == "twobump":
        c1, c2 = 0.4, 0.4 + math.pi / 2 + 0.3          # deliberately asymmetric bumps + tiny dust
        d1 = torch.remainder(k - c1 + math.pi / 2, math.pi) - math.pi / 2
        d2 = torch.remainder(k - c2 + math.pi / 2, math.pi) - math.pi / 2
        m = 0.5 * torch.exp(-(d1 / 0.03) ** 2) + 0.5 * torch.exp(-(d2 / 0.03) ** 2)
        m = m / m.sum() * 0.8 + 1e-6 / M
    else:  # randbumps
        m = torch.full((M,), 1e-6 / M, device=DEV)
        for _ in range(3):
            c = torch.rand(1, generator=g, device=DEV) * math.pi
            d = torch.remainder(k - c + math.pi / 2, math.pi) - math.pi / 2
            m = m + torch.rand(1, generator=g, device=DEV) * torch.exp(-(d / 0.05) ** 2)
        m = m / m.sum() * 0.8
    return k, m
def cluster_angles(k, m, thr=0.05):
    # local maxima of binned mass histogram (period pi), mass-weighted circular means of the top bins
    nb = 360; idx = torch.floor(torch.remainder(k, math.pi) / math.pi * nb).long().clamp(0, nb - 1)
    h = torch.zeros(nb, device=DEV).index_add_(0, idx, m)
    tot = h.sum()
    peaks = [i for i in range(nb) if h[i] >= h[i - 1] and h[i] >= h[(i + 1) % nb] and h[i] > thr * tot / 10]
    peaks = sorted(peaks, key=lambda i: -h[i].item())[:8]
    return [round((i + 0.5) * 180.0 / nb, 2) for i in sorted(peaks)], [round(h[i].item() / tot.item(), 4) for i in sorted(peaks)]

def init_bumps(bumps, M, g):
    k = torch.arange(M, device=DEV) * math.pi / M + 1e-3 * torch.rand(M, generator=g, device=DEV)
    m = torch.full((M,), 1e-6 / M, device=DEV)
    for (c, mass, w) in bumps:
        d = torch.remainder(k - c + math.pi / 2, math.pi) - math.pi / 2
        b = torch.exp(-(d / w) ** 2); m = m + mass * b / b.sum()
    return k, m

def run(name, tk, seed, bumps, M=3000, DT=0.02, T_END=1000.0):
    g = torch.Generator(device=DEV); g.manual_seed(seed)
    ks, ms = teacher(tk); fstar = feats(ks) @ ms
    E_zero = 0.5 * (fstar * fstar).mean().item()
    k, m = init_bumps(bumps, M, g)
    NSTEP = int(round(T_END / DT))
    cks = sorted(set([int(round(10 ** (j / 16) / DT)) for j in range(0, 60)] + [NSTEP]))
    cks = [c for c in cks if c <= NSTEP]
    ck = 0; t = 0.0; step = 0; prevE = None; nonmono = 0; t0 = time.time(); E0 = None; series = []
    print(json.dumps(dict(run=name, teacher=tk, seed=seed, E_zero=E_zero)), flush=True)
    while True:
        F = feats(k); f = F @ m; r = f - fstar
        E = 0.5 * (r * r).mean().item()
        if E0 is None: E0 = E
        if prevE is not None and E > prevE * (1 + 1e-10) + 1e-15: nonmono += 1
        prevE = E
        Psi = (F * r[:, None]).mean(0)
        S = torch.sign(torch.sin(TH[:, None] - k[None, :])) * torch.cos(TH[:, None] - k[None, :])
        dPsi = -(S * r[:, None]).mean(0)
        if ck < len(cks) and step == cks[ck]:
            D = ((dPsi ** 2 + 4 * Psi ** 2) * m).sum().item()
            ang, mass = cluster_angles(k, m)
            rec = dict(run=name, t=round(t, 4), E=E, E_rel=E / E0, p=t * D / max(E, 1e-300), mass=m.sum().item(),
                       nonmono=nonmono, peaks=ang, peak_mass=mass, wall=round(time.time() - t0, 1))
            series.append(rec); print(json.dumps(rec), flush=True)
            ck += 1
        if step >= NSTEP: break
        k = torch.remainder(k - DT * dPsi, math.pi)
        m = m * torch.exp(-4 * DT * Psi)
        t += DT; step += 1
    json.dump(dict(run=name, teacher=tk, seed=seed, E_zero=E_zero, series=series,
                   final_k=k.cpu().tolist(), final_m=m.cpu().tolist()), open(os.path.join(OUTDIR, name + ".json"), "w"))
if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Experiment E2 (see module docstring).")
    ap.add_argument("--runs", nargs="*", default=[r[0] for r in RUNS], help="run names (default: all)")
    ap.add_argument("--t-end", type=float, default=1000.0, help="final time (paper: 1000)")
    ap.add_argument("--outdir", default=OUTDIR, help="where <run>.json is written")
    args = ap.parse_args()
    OUTDIR = args.outdir
    os.makedirs(OUTDIR, exist_ok=True)
    print(json.dumps(dict(info="start", device=DEV)), flush=True)
    for name, tk, seed, bumps in RUNS:
        if name in args.runs:
            run(name, tk, seed, bumps, T_END=args.t_end)
