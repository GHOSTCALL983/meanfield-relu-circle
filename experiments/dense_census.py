"""Dense census of the paper: numerical search for stationary states of random positive densities (pre-registered).

For six random positive densities rho = (1/pi)(1 + sum_{k<=3} a_k cos 2k theta + b_k sin 2k theta) and the uniform
control, multi-start least squares solves Psi = Psi' = 0 at n free atoms (n = 1..8; control n <= 6), deduplicates,
and reports energies, Jacobian singular values and gap lengths. The search is capped in wall-clock time (1800 s per
teacher, 900 s for the control), so the number of starts completed depends on the machine.
Usage: python dense_census.py   (uses all CPU cores; about 30 minutes on 4 cores)
"""
import json, math, time
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import quad
PI = math.pi
def rep(k, v): print(json.dumps({k: v}), flush=True)
def red(x): return np.mod(np.asarray(x, float) + PI/2, PI) - PI/2
def kap(x):
    a = np.abs(red(x)); return ((PI - 2*a)*np.cos(a) + 2*np.sin(a))/(2*PI)
def kap1(x):
    x = red(x); a = np.abs(x); return np.sign(x)*(-(PI - 2*a)*np.sin(a)/(2*PI))
# Fourier coefficients: int_T kappa(u) cos(2ku) du  (T = [-pi/2, pi/2))
KH = [quad(lambda u: float(kap(u))*math.cos(2*k*u), -PI/2, PI/2, limit=400, points=[0.0])[0] for k in range(4)]
rep("kappa_hat", KH)

class Teacher:
    def __init__(self, a, b):  # rho = (1/pi)(1 + sum a_k cos 2ks + b_k sin 2ks)
        self.a, self.b = np.array(a), np.array(b)
    def pot(self, th):        # int kappa(th - s) rho(s) ds
        th = np.asarray(th, float); v = np.full(th.shape, KH[0]/PI)
        for k in range(1, 4):
            v = v + KH[k]/PI*(self.a[k-1]*np.cos(2*k*th) + self.b[k-1]*np.sin(2*k*th))
        return v
    def pot1(self, th):
        th = np.asarray(th, float); v = np.zeros(th.shape)
        for k in range(1, 4):
            v = v + KH[k]/PI*2*k*(-self.a[k-1]*np.sin(2*k*th) + self.b[k-1]*np.cos(2*k*th))
        return v
    def rho(self, s):
        s = np.asarray(s, float); v = np.ones(s.shape)
        for k in range(1, 4): v = v + self.a[k-1]*np.cos(2*k*s) + self.b[k-1]*np.sin(2*k*s)
        return v/PI

def Psi(th, ks, cs, T): return (cs[None, :]*kap(th[:, None] - ks[None, :])).sum(1) - T.pot(th)
def Psi1(th, ks, cs, T): return (cs[None, :]*kap1(th[:, None] - ks[None, :])).sum(1) - T.pot1(th)
def resid(z, T):
    n = len(z)//2; ks = z[:n]; cs = np.exp(z[n:]); return np.concatenate([Psi(ks, ks, cs, T), Psi1(ks, ks, cs, T)])
def Fx(x, T):
    n = len(x)//2; ks, cs = x[:n], x[n:]; return np.concatenate([Psi(ks, ks, cs, T), Psi1(ks, ks, cs, T)])
def jac(fun, x, h=1e-6):
    f0 = fun(x); J = np.zeros((len(f0), len(x)))
    for i in range(len(x)):
        e = np.zeros(len(x)); e[i] = h; J[:, i] = (fun(x + e) - fun(x - e))/(2*h)
    return J
def canon(ks, cs, tol=1e-5):
    ks = np.mod(ks, PI); o = np.argsort(ks); ks, cs = ks[o], cs[o]; K, C = [], []
    for k, c in zip(ks, cs):
        if K and min(abs(k - K[-1]), PI - abs(k - K[-1])) < tol: C[-1] += c
        else: K.append(k); C.append(c)
    if len(K) > 1 and PI - (K[-1] - K[0]) < tol: C[0] += C.pop(); K.pop()
    return np.array(K), np.array(C)
TH = np.linspace(0, PI, 40000, endpoint=False); TH4 = np.linspace(0, PI, 4096, endpoint=False)
def energy(ks, cs, T):
    f = (cs[None, :]*np.abs(np.sin(TH4[:, None] - ks[None, :]))).sum(1)
    S = np.linspace(0, PI, 4096, endpoint=False); w = T.rho(S)*PI/4096
    fs = (np.abs(np.sin(TH4[:, None] - S[None, :]))*w[None, :]).sum(1)
    return 0.5*np.mean((f - fs)**2)

def census(name, T, rng, nmax=8, starts=250, tmax=1800):  # returns (res, t0)
    t0 = time.time(); sols = []
    for n in range(1, nmax + 1):
        for _ in range(starts):
            if time.time() - t0 > tmax: break
            z0 = np.concatenate([rng.uniform(0, PI, n), np.log(rng.uniform(0.02, 1.0, n))])
            try: r = least_squares(resid, z0, args=(T,), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            except Exception: continue
            if np.max(np.abs(r.fun)) > 1e-11: continue
            cs = np.exp(r.x[n:])
            if np.min(cs) < 1e-6 or np.max(cs) > 1e3: continue
            ks, cs = canon(r.x[:n], cs)
            if np.max(np.abs(Fx(np.concatenate([ks, cs]), T))) > 1e-9: continue
            if not any(len(s[0]) == len(ks) and np.allclose(s[0], ks, atol=1e-6) and np.allclose(s[1], cs, atol=1e-6) for s in sols):
                sols.append((ks, cs))
    res = []
    for ks, cs in sols:
        x = np.concatenate([ks, cs]); J = jac(lambda v: Fx(v, T), x)
        ps = Psi(TH, ks, cs, T)
        res.append({"n": len(ks), "k_deg": [round(float(v)*180/PI, 3) for v in ks], "c": [round(float(v), 6) for v in cs],
                    "E": float(energy(ks, cs, T)), "minsv_J": float(np.linalg.svd(J, compute_uv=False).min()),
                    "max_Psi": float(ps.max()), "zero_frac": float(np.mean(np.abs(ps) < 1e-9)),
                    "gaps_deg": [round(float(v)*180/PI, 3) for v in np.diff(np.concatenate([ks, [ks[0] + PI]]))]})
    res.sort(key=lambda r: (r["n"], r["E"]))
    return res, t0

def summarize(name, res, t0):
    by_n = {}
    for r in res: by_n[r["n"]] = by_n.get(r["n"], 0) + 1
    summ = {"num": len(res), "count_by_n": by_n,
            "min_sv": min([r["minsv_J"] for r in res]) if res else None,
            "max_Psi": max([r["max_Psi"] for r in res]) if res else None,
            "max_zero_frac": max([r["zero_frac"] for r in res]) if res else None,
            "secs": round(time.time() - t0, 1)}
    return summ

def task(args):
    name, a, b, seed, nmax, starts, tmax = args
    res, t0 = census(name, Teacher(a, b), np.random.default_rng(seed), nmax, starts, tmax)
    return name, summarize(name, res, t0), res

if __name__ == "__main__":
    import os
    from multiprocessing import Pool
    tasks = [("uniform_control", [0, 0, 0], [0, 0, 0], 1000, 6, 150, 900)]
    for seed in range(11, 17):
        g = np.random.default_rng(seed); a = g.uniform(-0.15, 0.15, 3); b = g.uniform(-0.15, 0.15, 3)
        rep(f"teacher_{seed}", {"a": a.tolist(), "b": b.tolist(), "min_rho_times_pi": float(Teacher(a, b).rho(TH).min()*PI)})
        tasks.append((f"seed{seed}", a.tolist(), b.tolist(), 1000 + seed, 8, 250, 1800))
    rep("cpus", os.cpu_count())
    allsum = {}
    with Pool(os.cpu_count() or 4) as pool:
        for name, summ, res in pool.imap_unordered(task, tasks):
            rep(name + "_summary", summ); rep(name + "_solutions", res); allsum[name] = summ
    gen = [v for k, v in allsum.items() if k != "uniform_control" and v["num"] > 0]
    verdict = {"P1_isolation_generic": all(v["min_sv"] > 1e-8 for v in gen),
               "P1_control_singular": allsum["uniform_control"]["min_sv"] is not None and allsum["uniform_control"]["min_sv"] < 1e-8,
               "P2_sign": all(v["max_Psi"] <= 1e-10 for v in allsum.values() if v["num"] > 0),
               "P3_no_zero_segments": all(v["max_zero_frac"] <= 1e-3 for v in allsum.values() if v["num"] > 0)}
    rep("VERDICT", verdict)
