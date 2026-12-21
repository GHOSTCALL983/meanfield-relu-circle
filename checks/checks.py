"""Computer checks, part 1 (Appendix B): exact checks of the kernel, Y, (K1), the Polya identity and the length-pi
determinant (Part A), then the time-capped numerical search for stationary states of sparse teachers (Part B,
Table "Numerical census of stationary states for sparse teachers"). Part B takes about 2 hours.
Usage: python checks.py
"""
import json, math, time
import numpy as np, sympy as sp
from scipy.optimize import least_squares
from scipy.integrate import quad
PI = math.pi
out = {}
def rep(k, v): out[k] = v; print(json.dumps({k: v}), flush=True)

# ---------- Part A: symbolic checks ----------
th, d, l, t0, ph = sp.symbols('theta delta l theta0 phi', real=True)
yf = sp.Function('y')
# A1 kappa closed form: (1/pi) int_0^pi |sin th| |sin(th-d)| dth, d in (0, pi/2); sin(th-d) < 0 on (0, d)
I = (sp.integrate(sp.sin(th)*(-sp.sin(th-d)), (th, 0, d)) + sp.integrate(sp.sin(th)*sp.sin(th-d), (th, d, sp.pi)))/sp.pi
kap = ((sp.pi-2*d)*sp.cos(d) + 2*sp.sin(d))/(2*sp.pi)
rep("A1_kappa_closed_form_diff", str(sp.simplify(I - kap)))
rep("A2_kappa_prime_diff", str(sp.simplify(sp.diff(kap, d) - (-(sp.pi-2*d)*sp.sin(d)/(2*sp.pi)))))
# A3 L kappa = 0 on (0, pi/2), L = (D^2+1)^2
rep("A3_L_kappa_off_0", str(sp.simplify(sp.diff(kap, d, 4) + 2*sp.diff(kap, d, 2) + kap)))
# A4 kappa even: kappa'(0)=0; jump of kappa''' at 0 = 2 kappa'''(0+)
rep("A4_kappa1_at0_and_kappa3_jump", [str(sp.simplify(sp.diff(kap, d).subs(d, 0))), str(sp.simplify(2*sp.diff(kap, d, 3).subs(d, 0)))])
# A4b smoothness at d = pi/2 (even, period pi): odd derivatives must vanish there
rep("A4b_odd_derivs_at_pi_over_2", [str(sp.simplify(sp.diff(kap, d, n).subs(d, sp.pi/2))) for n in (1, 3)])
# A5 Y = (sin - ph cos)/2 solves L Y = 0, Y(0)=Y'(0)=Y''(0)=0, Y'''(0)=1
Y = (sp.sin(ph) - ph*sp.cos(ph))/2
rep("A5_LY", str(sp.simplify(sp.diff(Y, ph, 4) + 2*sp.diff(Y, ph, 2) + Y)))
rep("A5_Y_initial_data", [str(sp.simplify(sp.diff(Y, ph, n).subs(ph, 0))) for n in range(4)])
grid = np.linspace(1e-4, PI, 200001); Yn = (np.sin(grid) - grid*np.cos(grid))/2
rep("A6_min_Y_over_phi3_on_(0,pi]", float(np.min(Yn/grid**3)))
rep("A6_first_positive_zero_of_Y", float(sp.nsolve(sp.tan(ph) - ph, 4.49)))
# A7 K1 determinant: kernel elements with a double zero at 0 are b(sin - th cos) + c th sin
y1 = sp.sin(th) - th*sp.cos(th); y2 = th*sp.sin(th)
M = sp.Matrix([[y1.subs(th, l), y2.subs(th, l)], [sp.diff(y1, th).subs(th, l), sp.diff(y2, th).subs(th, l)]])
det = sp.simplify(M.det()); rep("A7_det", str(det))
rep("A7_det_over_(sin^2-l^2)", str(sp.simplify(det/(sp.sin(l)**2 - l**2))))
ls = np.linspace(1e-3, PI, 100001); rep("A7_max_of_sin2_minus_l2_on_(0,pi]", float(np.max(np.sin(ls)**2 - ls**2)))
# A8 Polya factorisation: (D^2+1) y = (1/w) D[w^2 D(y/w)], w = sin(th - th0)
w = sp.sin(th - t0); f = yf(th)
rep("A8_polya_identity_residual", str(sp.simplify(sp.diff(w**2*sp.diff(f/w, th), th)/w - (sp.diff(f, th, 2) + f))))
# A9 length-pi edge case: y(0)=y(pi)=0 and a double zero at s in (0, pi) force y = 0?
a, b, c, e, s = sp.symbols('a b c e s', real=True)
gen = a*sp.cos(th) + b*sp.sin(th) + c*th*sp.cos(th) + e*th*sp.sin(th)
eqs = [gen.subs(th, 0), gen.subs(th, sp.pi), gen.subs(th, s), sp.diff(gen, th).subs(th, s)]
Mm = sp.Matrix([[sp.diff(q, v) for v in (a, b, c, e)] for q in eqs])
dets = sp.simplify(Mm.det()); rep("A9_det_lengthpi", str(dets))
ss = np.linspace(1e-3, PI-1e-3, 20001); fd = sp.lambdify(s, dets, 'numpy')
rep("A9_min_abs_det_on_(0,pi)", float(np.min(np.abs(fd(ss)))))

# ---------- Part B: numerical model ----------
def red(x): return np.mod(np.asarray(x, float) + PI/2, PI) - PI/2
def kap_n(x):
    a = np.abs(red(x)); return ((PI - 2*a)*np.cos(a) + 2*np.sin(a))/(2*PI)
def kap1(x):
    x = red(x); a = np.abs(x); return np.sign(x)*(-(PI - 2*a)*np.sin(a)/(2*PI))
errs = []
for dd in np.linspace(-3, 3, 13):
    q = quad(lambda u: abs(math.sin(u))*abs(math.sin(u - dd)), 0, PI, limit=200, points=[dd % PI])[0]/PI
    errs.append(abs(q - float(kap_n(dd))))
rep("B0_kappa_vs_quadrature_maxerr", max(errs))
def Psi(kk, ks, cs, kt, mt):
    return (cs[None, :]*kap_n(kk[:, None] - ks[None, :])).sum(1) - (mt[None, :]*kap_n(kk[:, None] - kt[None, :])).sum(1)
def Psi1(kk, ks, cs, kt, mt):
    return (cs[None, :]*kap1(kk[:, None] - ks[None, :])).sum(1) - (mt[None, :]*kap1(kk[:, None] - kt[None, :])).sum(1)
def resid(z, kt, mt):
    n = len(z)//2; ks = z[:n]; cs = np.exp(z[n:])
    return np.concatenate([Psi(ks, ks, cs, kt, mt), Psi1(ks, ks, cs, kt, mt)])
def F_x(x, kt, mt):
    n = len(x)//2; ks, cs = x[:n], x[n:]
    return np.concatenate([Psi(ks, ks, cs, kt, mt), Psi1(ks, ks, cs, kt, mt)])
def jac(fun, x, h=1e-6):
    f0 = fun(x); J = np.zeros((len(f0), len(x)))
    for i in range(len(x)):
        ee = np.zeros(len(x)); ee[i] = h; J[:, i] = (fun(x + ee) - fun(x - ee))/(2*h)
    return J
TH4 = np.linspace(0, PI, 4096, endpoint=False)
def energy(ks, cs, kt, mt):
    r = (cs[None, :]*np.abs(np.sin(TH4[:, None] - ks[None, :]))).sum(1) - (mt[None, :]*np.abs(np.sin(TH4[:, None] - kt[None, :]))).sum(1)
    return 0.5*np.mean(r**2)
def canon(ks, cs, tol=1e-5):
    ks = np.mod(ks, PI); o = np.argsort(ks); ks, cs = ks[o], cs[o]
    K, C = [], []
    for k, c in zip(ks, cs):
        if K and min(abs(k - K[-1]), PI - abs(k - K[-1])) < tol: C[-1] += c
        else: K.append(k); C.append(c)
    if len(K) > 1 and PI - (K[-1] - K[0]) < tol: C[0] += C.pop(); K.pop()
    return np.array(K), np.array(C)
def max_per_gap(ks, kt):
    kts = np.sort(np.mod(kt, PI)); cnt = {}
    for k in ks:
        if np.min(np.abs(red(k - kts))) < 1e-5: continue
        g = int(np.searchsorted(kts, k)) % len(kts); cnt[g] = cnt.get(g, 0) + 1
    return max(cnt.values()) if cnt else 0
THf = np.linspace(0, PI, 20000, endpoint=False)

def survey(name, kt, mt, nmax, starts, rng, tmax):
    t_start = time.time(); sols = []
    for n in range(1, nmax + 1):
        for _ in range(starts):
            if time.time() - t_start > tmax: break
            z0 = np.concatenate([rng.uniform(0, PI, n), np.log(rng.uniform(0.02, 1.0, n)*mt.sum())])
            try: r = least_squares(resid, z0, args=(kt, mt), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            except Exception: continue
            if np.max(np.abs(r.fun)) > 1e-11: continue
            cs = np.exp(r.x[n:])
            if np.min(cs) < 1e-6 or np.max(cs) > 1e3: continue
            ks, cs = canon(r.x[:n], cs)
            if np.max(np.abs(F_x(np.concatenate([ks, cs]), kt, mt))) > 1e-9: continue
            if not any(len(s0[0]) == len(ks) and np.allclose(s0[0], ks, atol=1e-6) and np.allclose(s0[1], cs, atol=1e-6) for s0 in sols):
                sols.append((ks, cs))
    res = []
    for ks, cs in sols:
        x = np.concatenate([ks, cs])
        Jx = jac(lambda v: F_x(v, kt, mt), x)
        coinc = bool(np.min(np.abs(red(ks[:, None] - kt[None, :]))) < 1e-5)
        Jp = jac(lambda p: F_x(x, p[:len(kt)], p[len(kt):]), np.concatenate([kt, mt]))
        ps = Psi(THf, ks, cs, kt, mt)
        res.append({"n": len(ks), "k_deg": [round(float(v)*180/PI, 4) for v in ks], "c": [round(float(v), 6) for v in cs],
                    "E": float(energy(ks, cs, kt, mt)), "coincident": coinc, "max_atoms_per_gap": max_per_gap(ks, kt),
                    "minsv_Jx": float(np.linalg.svd(Jx, compute_uv=False).min()),
                    "minsv_joint": float(np.linalg.svd(np.hstack([Jx, Jp]), compute_uv=False).min()),
                    "Psi_zero_fraction": float(np.mean(np.abs(ps) < 1e-9)),
                    "min_Psi_at_teacher": float(np.min(Psi(kt, ks, cs, kt, mt)))})
    res.sort(key=lambda r: r["E"])
    nc = [r for r in res if not r["coincident"]]
    summ = {"teacher_k_deg": [round(float(v)*180/PI, 3) for v in kt], "teacher_m": [round(float(v), 4) for v in mt],
            "num_distinct_stationary": len(res), "num_noncoincident": len(nc),
            "max_atoms_per_gap": max([r["max_atoms_per_gap"] for r in res] or [0]),
            "noncoincident_min_sv_Jx": min([r["minsv_Jx"] for r in nc]) if nc else None,
            "noncoincident_min_sv_joint": min([r["minsv_joint"] for r in nc]) if nc else None,
            "any_zero_segment": any(r["Psi_zero_fraction"] > 0.001 for r in res),
            "E_values": sorted(set(round(r["E"], 10) for r in res)),
            "secs": round(time.time() - t_start, 1)}
    rep(name + "_summary", summ); rep(name + "_solutions", res)

rng = np.random.default_rng(0)
# B1: J = 1 (Theorem B): expect only f* (E = 0) and f_A (one atom at k* + 90 deg, c_A = 2/pi * m*); "0" has no atoms
survey("B1_J1", np.array([0.7]), np.array([1.0]), nmax=4, starts=400, rng=rng, tmax=600)
rep("B1_expected_cA", 2/PI)
# B2: generic teachers J = 2, 3
for J, seed in [(2, 1), (2, 2), (3, 3), (3, 4)]:
    g = np.random.default_rng(seed); kt = np.sort(g.uniform(0, PI, J)); mt = 0.5 + g.uniform(0, 1, J)
    survey(f"B2_J{J}_seed{seed}", kt, mt, nmax=2*J, starts=300, rng=rng, tmax=1500)
# B3: symmetric (non-generic) teacher sym4: not covered by Theorem C; look for rank-deficient solutions
survey("B3_sym4", np.arange(4)*PI/4, np.full(4, 0.25), nmax=8, starts=300, rng=rng, tmax=2400)
rep("done", True)
