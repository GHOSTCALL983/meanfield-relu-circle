"""Exploratory run for inputs on S^2 and S^3 (pre-registered; outside the scope of the theorems; Appendix C).
WFR (conic) flow of the nonnegative even ReLU model of Chizat-Colombo-Colombo-Fernandez-Real (eq. 1.15),
input dimension d (data uniform on S^d, Monte-Carlo quadrature), sparse teacher.
Particles: positions b_i in S^d, weights m_i >= 0.  f(x) = sum_i m_i |b_i.x| ;  Psi(b) = E_x[|b.x| r(x)].
db/dt = -grad_S Psi(b),  dm/dt = -4 Psi(b) m.  Logs energy, dissipation, and mass-cluster structure.
"""
import json, math, time, sys
import torch
DEV = "cuda" if torch.cuda.is_available() else "cpu"
torch.set_default_dtype(torch.float32)

def sphere(n, d, g):
    z = torch.randn(n, d + 1, generator=g, device=DEV)
    return z / z.norm(dim=1, keepdim=True)

def clusters(b, m, rad=0.15):
    # greedy clustering on projective sphere (b ~ -b); returns list of (mass, rms_angle, n_particles)
    b = b.clone(); m = m.clone()
    order = torch.argsort(m, descending=True)
    b, m = b[order], m[order]
    alive = torch.ones(len(m), dtype=torch.bool, device=DEV)
    out = []
    tot = m.sum().item()
    while alive.any() and len(out) < 40:
        i = torch.nonzero(alive)[0].item()
        c = torch.abs(b @ b[i]).clamp(max=1.0)
        ang = torch.arccos(c)
        mem = alive & (ang < rad)
        mm = m[mem]
        out.append(dict(mass=round(mm.sum().item() / tot, 5),
                        rms=round(math.sqrt(((ang[mem] ** 2) * mm).sum().item() / max(mm.sum().item(), 1e-30)), 4),
                        n=int(mem.sum().item())))
        alive &= ~mem
        if sum(o["mass"] for o in out) > 0.999:
            break
    return out

def run(d, J, seed, M=4000, NX=20000, DT=0.05, T_END=3000.0):
    g = torch.Generator(device=DEV); g.manual_seed(seed)
    X = sphere(NX, d, g)
    U = sphere(J, d, g)
    mstar = 0.5 + torch.rand(J, generator=g, device=DEV)
    fstar = (torch.abs(X @ U.T) * mstar).sum(1)
    b = sphere(M, d, g)
    m = torch.full((M,), 0.2 / M, device=DEV)
    t, step = 0.0, 0
    cks = sorted(set([int(round(10 ** (k / 8) / DT)) for k in range(0, 30)] + [int(T_END / DT)]))
    ck = 0; prevE = None; nonmono = 0; t0 = time.time()
    tag = dict(d=d, J=J, seed=seed)
    print(json.dumps(dict(info="teacher", **tag, U=U.tolist(), mstar=mstar.tolist())), flush=True)
    while t < T_END - 1e-9:
        A = X @ b.T                       # NX x M
        absA = torch.abs(A)
        f = absA @ m
        r = f - fstar
        E = 0.5 * (r * r).mean().item()
        if prevE is not None and E > prevE + 1e-9: nonmono += 1
        prevE = E
        Psi = (absA * r[:, None]).mean(0)                   # M
        G = ((torch.sign(A) * r[:, None]).T @ X) / NX       # M x (d+1)
        G = G - (G * b).sum(1, keepdim=True) * b
        if ck < len(cks) and step == cks[ck]:
            D = ((G * G).sum(1) * m + 4 * Psi * Psi * m).sum().item()
            # teacher-site potentials
            At = torch.abs(X @ U.T)
            PsiT = (At * r[:, None]).mean(0).tolist()
            print(json.dumps(dict(**tag, t=round(t, 2), E=E, D=D, mass=m.sum().item(), nonmono=nonmono,
                                  min_Psi=Psi.min().item(), PsiT=[round(p, 6) for p in PsiT],
                                  clusters=clusters(b, m), wall=round(time.time() - t0, 1))), flush=True)
            ck += 1
        b = b - DT * G
        b = b / b.norm(dim=1, keepdim=True)
        m = m * torch.exp(-4 * DT * Psi)
        t += DT; step += 1
    torch.save(dict(b=b.cpu(), m=m.cpu(), U=U.cpu(), mstar=mstar.cpu()), f"final_d{d}_J{J}_s{seed}.pt")

print(json.dumps(dict(info="start", device=DEV)), flush=True)
for (d, J, seed) in [(2, 3, 0), (2, 3, 1), (2, 6, 2), (2, 6, 3), (3, 4, 4), (3, 8, 5)]:
    run(d, J, seed)
