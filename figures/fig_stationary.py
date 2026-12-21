"""Figure 1: stationary states and the Green kernel, drawn from the paper's closed-form formulas (m* = 1).
Before plotting, it asserts the stationarity conditions and identities it illustrates."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PI = np.pi
C1 = 4 / PI


def kappa(d):
    """kappa(delta) = ((pi - 2|delta|) cos(delta) + 2 sin|delta|) / (2 pi), extended pi-periodically."""
    d = (np.asarray(d, dtype=float) + PI / 2) % PI - PI / 2
    a = np.abs(d)
    return ((PI - 2 * a) * np.cos(d) + 2 * np.sin(a)) / (2 * PI)


def dkappa(d, h=1e-6):
    return (kappa(d + h) - kappa(d - h)) / (2 * h)


def a_n(n, m=1.0):
    x = PI / n
    return (4 * m / PI) * (1 - np.cos(x)) / (x + np.sin(x))


def H(ell, s):
    num = ell * (ell - s) * np.sin(s) - s * np.sin(ell) * np.sin(ell - s)
    return num / (ell**2 - np.sin(ell) ** 2)


def h(ell):
    return (ell - np.sin(ell)) / (ell + np.sin(ell))


# (a) single-neuron teacher at k* = 0 and the antipodal stationary atom (mass 2/pi) at pi/2
psi_A = lambda k: (2 / PI) * kappa(k - PI / 2) - kappa(k)
assert abs(psi_A(PI / 2)) < 1e-12 and abs(dkappa(0.0)) < 1e-6
assert abs(psi_A(0.0) - (-2 * 0.148679)) < 1e-5          # identity (I2): Psi(k*) = -2 E(f_A)
# (b) uniform teacher, 3-gon with masses a_3
a3 = a_n(3)
psi_3 = lambda k: a3 * sum(kappa(k - j * PI / 3) for j in range(3)) - C1 / PI
for j in range(3):
    kj = j * PI / 3
    assert abs(psi_3(kj)) < 1e-12
    assert abs(a3 * sum(dkappa(kj - i * PI / 3) for i in range(3))) < 1e-6
assert abs(psi_3(PI / 6) - psi_3(PI / 6 + PI / 3)) < 1e-12
# (c), (d) Green kernel positivity and its integral h
for ell in (PI / 4, PI / 2, 3 * PI / 4, PI):
    s = np.linspace(0, ell, 20001)[1:-1]
    assert H(ell, s).min() > 0
    integral = np.sum(H(ell, s)) * (s[1] - s[0])
    assert abs(integral - h(ell)) < 1e-6, (ell, integral, h(ell))

INK, MUTED, SHADE, TEACH = "#1f4e8c", "#6b6b6b", "#dfe8f5", "#b0472f"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9})
fig, ax = plt.subplots(2, 2, figsize=(10.0, 6.4), constrained_layout=True)


def style(a):
    a.grid(True, color="#ebebeb", lw=0.6)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)


def pi_ticks(a, lo, hi, step=0.25):
    t = np.arange(lo, hi + 1e-9, step)
    a.set_xticks(t * PI)
    lab = {0: "0", 0.25: r"$\pi/4$", 0.5: r"$\pi/2$", -0.25: r"$-\pi/4$", -0.5: r"$-\pi/2$",
           0.75: r"$3\pi/4$", 1: r"$\pi$", 1 / 6: r"$\pi/6$", 1 / 3: r"$\pi/3$", 2 / 3: r"$2\pi/3$"}
    lab = {round(key, 6): val for key, val in lab.items()}
    a.set_xticklabels([lab.get(round(v, 6), f"{v:g}") for v in t])


# (a)
k = np.linspace(-PI / 2, PI / 2, 2001)
y = psi_A(k)
c = 0.15
a = ax[0, 0]
a.fill_between(k, -0.32, 0.12, where=y < -c, color=SHADE, lw=0)
a.axhline(0, color=MUTED, lw=0.8)
a.plot(k, y, color=INK, lw=2)
a.plot([0], [psi_A(0)], "o", color=TEACH, ms=6, zorder=5)
a.annotate(r"teacher site $k^*$" "\n" r"$\bar\Psi(k^*)=-2E(f_A)<0$", (0, psi_A(0)), (0.17 * PI, -0.27),
           fontsize=8, color=TEACH, arrowprops=dict(arrowstyle="-", color=TEACH, lw=0.8))
for x in (-PI / 2, PI / 2):
    a.plot([x], [0], "o", color=INK, ms=6, zorder=5)
a.text(0.5 * PI, 0.025, "student atom\n(double zero)", ha="right", va="bottom", fontsize=8, color=INK)
a.text(0, -0.035, "trap\n" r"$\{\bar\Psi<-c\}$", ha="center", va="top", fontsize=8, color=MUTED)
a.set_ylim(-0.32, 0.12)
pi_ticks(a, -0.5, 0.5)
a.set_xlabel(r"kink position $k$  (period $\pi$)")
a.set_ylabel(r"potential $\bar\Psi(k)$")
a.set_title(r"(a) Single-neuron teacher: the antipodal state $f_A$")
style(a)

# (b)
k = np.linspace(0, PI, 3001)
y = 1e3 * psi_3(k)
c3 = 0.6 * abs(y.min())
a = ax[0, 1]
a.fill_between(k, y.min() * 1.5, 0.25 * abs(y.min()), where=(y < -c3) & (k < PI / 3), color=SHADE, lw=0)
a.axhline(0, color=MUTED, lw=0.8)
a.plot(k, y, color=INK, lw=2)
for j in range(4):
    a.plot([j * PI / 3], [0], "o", color=INK, ms=6, zorder=5, clip_on=False)
a.text(PI / 3, 0.04 * abs(y.min()), r"atoms of mass $a_3$ at $\varphi+j\pi/3$", ha="left", va="bottom",
       fontsize=8, color=INK)
a.text(PI / 6, y.min() * 1.06, r"moving trap $U_t$", ha="center", va="top", fontsize=8, color=MUTED)
a.annotate("", (PI / 6 + 0.3, y.min() * 1.38), (PI / 6 - 0.3, y.min() * 1.38),
           arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.0))
a.text(PI / 6 + 0.36, y.min() * 1.38, r"moves with the phase along $O_3$", ha="left", va="center", fontsize=7.5, color=MUTED)
a.set_ylim(y.min() * 1.5, 0.25 * abs(y.min()))
pi_ticks(a, 0, 1, 1 / 3)
a.set_xlabel(r"kink position $k$")
a.set_ylabel(r"potential $\bar\Psi(k)$  ($\times 10^{-3}$)")
a.set_title(r"(b) Uniform teacher: a stationary 3-gon (a point of $O_3$)")
style(a)

# (c)
a = ax[1, 0]
ells = [PI / 4, PI / 2, 3 * PI / 4, PI]
shades = ["#9db7dc", "#6c93c8", "#3f6faa", "#1f4e8c"]
names = [r"$\ell=\pi/4$", r"$\ell=\pi/2$", r"$\ell=3\pi/4$", r"$\ell=\pi$"]
for ell, col, nm in zip(ells, shades, names):
    s = np.linspace(0, ell, 801)
    a.plot(s, H(ell, s), color=col, lw=2)
    i = np.argmax(H(ell, s))
    dx = 0.12 if ell < PI / 3 else 0.0
    a.text(s[i] + dx, H(ell, s)[i] + 0.012, nm, ha="center", va="bottom", fontsize=8, color="#333333")
a.axhline(0, color=MUTED, lw=0.8)
a.set_ylim(-0.02, 0.68)
pi_ticks(a, 0, 1)
a.set_xlabel(r"distance $s$ from the left end of a gap of length $\ell$")
a.set_ylabel(r"$H_\ell(s)$")
a.set_title(r"(c) Boundary Green kernel: $H_\ell>0$ on $(0,\ell)$")
style(a)

# (d)
a = ax[1, 1]
L = np.linspace(1e-3, PI, 1000)
a.plot(L, h(L), color=INK, lw=2, label=r"$h(\ell)=\int_0^\ell H_\ell$")
a.plot(L, L**2 / 12, color=MUTED, lw=1.2, ls=(0, (4, 3)), label=r"$\ell^2/12$")
for n in (1, 2, 3, 4):
    a.plot([PI / n], [h(PI / n)], "o", color=INK, ms=5)
    a.text(PI / n, h(PI / n) + 0.04, f"$n={n}$", ha="center", va="bottom", fontsize=8, color="#333333")
a.set_ylim(0, 1.15)
pi_ticks(a, 0, 1)
a.set_xlabel(r"gap length $\ell$")
a.set_ylabel(r"$h(\ell)$")
a.set_title(r"(d) $h$ is strictly increasing: equal gaps for the uniform teacher")
a.legend(frameon=False, loc="upper left", fontsize=8)
style(a)

fig.savefig("fig_stationary.pdf")
fig.savefig("fig_stationary.png", dpi=150)
print("checks passed; a_3 =", a3, "; Psi_A(k*) =", psi_A(0.0), "; min Psi_3 =", psi_3(PI / 6))
