"""Wandering test of the paper: can the flow drift along continua of stationary states? (pre-registered)

Same model and discretization as wfr_e1.py (alpha = 4, 3000 particles, dt = 0.02, float64), t in [0, 10^4],
checkpoints t = 10^(j/8). Teachers: uniform (2048 atoms), four symmetric atoms, and a generic four-atom control
(drawn from the CUDA random generator). Starts: two bumps, three random bumps, or flat.
Runs are identified by their seed 0-5. Usage:
    python wfr_wander.py                       # all six runs, as in the paper (GPU recommended)
    python wfr_wander.py --seeds 3 --t-end 3   # a short smoke test
"""
import json, math, time, torch
DEV = "cuda" if torch.cuda.is_available() else "cpu"
torch.set_default_dtype(torch.float64)
NX = 4096
TH = torch.arange(NX, device=DEV) * math.pi / NX
def feats(k):                       # NX x M
    return torch.abs(torch.sin(TH[:, None] - k[None, :]))
def teacher(kind, g):
    if kind == "uniform":
        k = torch.arange(2048, device=DEV) * math.pi / 2048; m = torch.full((2048,), 1.0 / 2048, device=DEV)
    elif kind == "sym4":
        k = torch.arange(4, device=DEV) * math.pi / 4; m = torch.full((4,), 0.25, device=DEV)
    else:  # generic4
        k = torch.rand(4, generator=g, device=DEV) * math.pi; m = 0.15 + 0.2 * torch.rand(4, generator=g, device=DEV)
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
def run(tk, ik, seed, M=3000, DT=0.02, T_END=10000.0):
    g = torch.Generator(device=DEV); g.manual_seed(seed)
    ks, ms = teacher(tk, g); fstar = feats(ks) @ ms
    k, m = init(ik, M, g)
    tag = dict(teacher=tk, init=ik, seed=seed)
    cks = sorted(set([int(round(10 ** (j / 8) / DT)) for j in range(0, 33)] + [int(T_END / DT)]))
    ck = 0; t = 0.0; step = 0; prevE = None; nonmono = 0; t0 = time.time(); E0 = None
    while t < T_END - 1e-9:
        F = feats(k); f = F @ m; r = f - fstar
        E = 0.5 * (r * r).mean().item()
        if E0 is None: E0 = E
        if prevE is not None and E > prevE * (1 + 1e-10) + 1e-15: nonmono += 1
        prevE = E
        Psi = (F * r[:, None]).mean(0)
        S = torch.sign(torch.sin(TH[:, None] - k[None, :])) * torch.cos(TH[:, None] - k[None, :])
        dPsi = -(S * r[:, None]).mean(0)                  # d/dk |sin(th-k)| = -sign(sin)cos
        if ck < len(cks) and step == cks[ck]:
            D = ((dPsi ** 2 + 4 * Psi ** 2) * m).sum().item()
            ang, mass = cluster_angles(k, m)
            print(json.dumps(dict(**tag, t=round(t, 2), E=E, E_rel=E / E0, DoverE=D / max(E, 1e-300),
                                  min_Psi=Psi.min().item(), nonmono=nonmono, peaks=ang, peak_mass=mass,
                                  wall=round(time.time() - t0, 1))), flush=True)
            ck += 1
        k = torch.remainder(k - DT * dPsi, math.pi)
        m = m * torch.exp(-4 * DT * Psi)
        t += DT; step += 1
RUNS = [("uniform", "twobump", 0), ("uniform", "randbumps", 1), ("uniform", "flat", 2),
        ("sym4", "twobump", 3), ("sym4", "randbumps", 4), ("generic4", "randbumps", 5)]
if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Wandering test (see module docstring).")
    ap.add_argument("--seeds", nargs="*", type=int, default=[r[2] for r in RUNS], help="run seeds (default: all)")
    ap.add_argument("--t-end", type=float, default=10000.0, help="final time (paper: 10^4)")
    args = ap.parse_args()
    print(json.dumps(dict(info="start", device=DEV)), flush=True)
    for tk, ik, seed in RUNS:
        if seed in args.seeds:
            run(tk, ik, seed, T_END=args.t_end)
