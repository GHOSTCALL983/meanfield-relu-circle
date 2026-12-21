"""Computer checks, part 2 (Appendix B, Table "Computer checks of explicit formulas"): the Green kernel H, its
integral h, the clamped solution g, the n-gon masses, the Fourier coefficients of kappa, E(f_A) and the sym4 mass.
Runs in about a minute. Usage: python checks2.py
"""
import json, math
import sympy as sp
import numpy as np
from scipy.integrate import quad
def rep(k, v): print(json.dumps({k: v}), flush=True)
x, l, s, ph = sp.symbols('x l s phi', positive=True)
Lop = lambda f, v: sp.diff(f, v, 4) + 2 * sp.diff(f, v, 2) + f
Y = (sp.sin(ph) - ph * sp.cos(ph)) / 2
# H_l(s): boundary Green kernel
H = (l * (l - s) * sp.sin(s) - s * sp.sin(l) * sp.sin(l - s)) / (l**2 - sp.sin(l)**2)
rep("C1_L_s_H", str(sp.simplify(Lop(H, s))))
rep("C1_H_bc[H(0),H'(0),H(l),H'(l)]", [str(sp.simplify(e)) for e in (H.subs(s, 0), sp.diff(H, s).subs(s, 0), H.subs(s, l), sp.diff(H, s).subs(s, l))])
# representation u''(0+) = int H f: verify against exact clamped solutions for f = 1, f = cos(s), f = s
A, B, C, D = sp.symbols('A B C D')
def clamped(fpart):  # particular solution fpart of L u = f; add kernel, impose clamped BCs on [0,l]
    u = fpart + A*sp.cos(x) + B*sp.sin(x) + C*x*sp.cos(x) + D*x*sp.sin(x)
    sol = sp.solve([u.subs(x, 0), sp.diff(u, x).subs(x, 0), u.subs(x, l), sp.diff(u, x).subs(x, l)], [A, B, C, D], dict=True)[0]
    return u.subs(sol)
for name, f, fp in [("f=1", sp.Integer(1), sp.Integer(1)), ("f=s", s, x)]:
    u = clamped(fp)
    lhs = sp.diff(u, x, 2).subs(x, 0)
    rhs = sp.integrate(H * f, (s, 0, l))
    vals = [float((lhs - rhs).subs(l, lv)) for lv in (0.3, 1.0, 2.0, 3.0, math.pi)]
    rep("C2_uxx0_minus_intHf_" + name, vals)
hfun = (l - sp.sin(l)) / (l + sp.sin(l))
rep("C3_intH_minus_h", [float((sp.integrate(H, (s, 0, l)) - hfun).subs(l, lv)) for lv in (0.3, 1.0, 2.0, 3.0, math.pi)])
rep("C3_hprime_minus_4Y/(l+sin)^2", str(sp.simplify(sp.diff(hfun, l) - 4 * Y.subs(ph, l) / (l + sp.sin(l))**2)))
# positivity of H on a grid
Hn = sp.lambdify((l, s), H, 'numpy')
mins = []
for lv in np.linspace(0.05, math.pi, 64):
    ss = np.linspace(lv * 1e-3, lv * (1 - 1e-3), 400); mins.append(float(np.min(Hn(lv, ss))))
rep("C4_min_H_grid_positive", min(mins) > 0)
# g_l: clamped solution of L g = 1
g = clamped(sp.Integer(1))
rep("C5_g'''(0+)_minus_formula", [float((sp.diff(g, x, 3).subs(x, 0) + 2*(1 - sp.cos(l))/(l + sp.sin(l))).subs(l, lv)) for lv in (0.3, 1.0, 2.0, math.pi)])
rep("C5_g''(0)_minus_h", [float((sp.diff(g, x, 2).subs(x, 0) - hfun).subs(l, lv)) for lv in (0.3, 1.0, 2.0, math.pi)])
gpi = sp.simplify(g.subs(l, sp.pi))
rep("C6_g_pi'_minus_(pi-2x)sinx/pi", str(sp.simplify(sp.diff(gpi, x) - (sp.pi - 2*x)*sp.sin(x)/sp.pi)))
# unimodality: sign changes of g_l' on (0,l)
gp = sp.lambdify((x, l), sp.diff(g, x), 'numpy')
sc = []
for lv in (0.3, 0.5, 1.0, math.pi/3, math.pi/2, 2.5, math.pi):
    xs = np.linspace(lv*1e-3, lv*(1-1e-3), 4001); v = gp(xs, lv); sc.append(int(np.sum(np.diff(np.sign(v)) != 0)))
rep("C7_sign_changes_g'_(expect_1)", sc)
# n-gon masses: closed form vs kappa-sum, n <= 12
pi = math.pi
kap = lambda a: ((pi - 2*abs(a))*math.cos(a) + 2*math.sin(abs(a))) / (2*pi)
red = lambda a: (a + pi/2) % pi - pi/2
err = []
for n in range(1, 13):
    a1 = (4/pi)*(1 - math.cos(pi/n))/(pi/n + math.sin(pi/n))
    a2 = (4/pi**2)/sum(kap(red(j*pi/n)) for j in range(n))
    err.append(abs(a1 - a2)/a2)
rep("C8_ngon_mass_relerr_n1..12", err)
# kappa-hat_m vs c1/(1-4m^2)^2, m = 0..3 (Lebesgue convolution on T = [-pi/2, pi/2))
c1 = 4/pi
kh = [quad(lambda u: kap(u)*math.cos(2*m*u), -pi/2, pi/2, points=[0.0], limit=400)[0] for m in range(4)]
rep("C9_kappahat_m0..3", kh); rep("C9_relerr_vs_c1/(1-4m^2)^2", [abs(kh[m] - c1/(1-4*m*m)**2)/(c1/(1-4*m*m)**2) for m in range(4)])
# E(f_A) and sym4 coincident mass
rep("C10_E(f_A)_m*=1", 0.25 - 0.5*(2/pi)*kap(pi/2))  # 2E = ||f*||^2 - <f_A,f*>, ||f*||^2 = 1/2, <f_A,f*> = (2/pi) kappa(pi/2)
rep("C11_sym4_coincident_mass", 0.5*sum(kap(red(j*pi/4)) for j in range(4)))
rep("done", True)
