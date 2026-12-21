"""All data figures of the paper except Figure 1 (fig_stationary.py).

Every curve is read from the raw run outputs in the supplementary package (LOGS below) or computed
from closed-form expressions; nothing is fitted or smoothed. Run: python make_figs.py
Outputs: fig_model.pdf, fig_q1.pdf, fig_e1.pdf, fig_e2.pdf, fig_wander.pdf, fig_census.pdf
"""
import glob
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LOGS = os.environ.get("LOGS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "logs"))

# Categorical slots in fixed order (validated: adjacent CVD dE >= 9.1, normal-vision dE >= 19.6).
# Three slots are below 3:1 contrast on white, so every figure also uses direct labels and
# distinct markers or line styles.
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
INK, MUTED, GRID, SHADE = "#1a1a1a", "#6b6b6b", "#e6e6e6", "#eef3fa"
LS = ["-", (0, (5, 2)), (0, (1, 1.5)), (0, (6, 2, 1, 2)), (0, (3, 1, 1, 1, 1, 1)), (0, (8, 3))]

plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.labelcolor": INK, "text.color": INK, "legend.frameon": False, "legend.fontsize": 8,
})


def tidy(ax, grid=True):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if grid:
        ax.grid(True, which="major", color=GRID, lw=0.5)
        ax.set_axisbelow(True)


def label_end(ax, x, y, text, color, dy=0.0):
    ax.annotate(text, (x, y), xytext=(4, dy), textcoords="offset points", va="center", fontsize=7.5, color=INK)
    ax.plot([x], [y], "o", ms=3, color=color, zorder=5)


def plateaus(S):
    """Pre-registered rule: maximal runs of >= 3 consecutive checkpoints with t >= 2 and p < 0.2."""
    flags = [(r["t"] >= 2 and r["p"] < 0.2) for r in S]
    out, i = [], 0
    while i < len(S):
        if flags[i]:
            j = i
            while j + 1 < len(S) and flags[j + 1]:
                j += 1
            if j - i + 1 >= 3:
                out.append((S[i]["t"], S[j]["t"]))
            i = j + 1
        else:
            i += 1
    return out


def load_series(path):
    return [r for r in json.load(open(path))["series"] if r["t"] > 0]


def kappa(d):
    d = np.mod(d, math.pi)
    d = np.minimum(d, math.pi - d)
    return ((math.pi - 2 * d) * np.cos(d) + 2 * np.sin(d)) / (2 * math.pi)


# ----------------------------------------------------------------------------- model
def fig_model():
    th = np.linspace(0, math.pi, 1201)
    fig, axs = plt.subplots(1, 3, figsize=(6.5, 2.05), constrained_layout=True)
    ax = axs[0]
    for i, k in enumerate([0.5, 1.6, 2.6]):
        ax.plot(th, np.abs(np.sin(th - k)), color=C[i], lw=1.6, ls=LS[i])
        ax.annotate(rf"$k={k}$", (k, -0.13), ha="center", va="center", fontsize=7.5, color=INK)
        ax.plot([k], [0], "v", color=C[i], ms=4)
    ax.set_title(r"(a) one neuron: $|\sin(\theta-k)|$")
    ax.set_xlabel(r"input angle $\theta$")
    ax.set_ylim(-0.22, 1.12)
    ax.set_yticks([0, 0.5, 1])
    ax = axs[1]
    ks, ms = np.array([0.4, 1.2, 1.5, 2.5]), np.array([0.3, 0.5, 0.25, 0.45])
    f = sum(m * np.abs(np.sin(th - k)) for k, m in zip(ks, ms))
    ax.plot(th, f, color=C[0], lw=1.8)
    ax.vlines(ks, 0, ms, color=C[1], lw=2)
    ax.plot(ks, ms, "o", color=C[1], ms=4)
    ax.text(2.55, 0.62, r"$\mu$ (masses)", color=INK, fontsize=7.5)
    ax.text(0.05, 1.2, r"output $f_\mu$", color=INK, fontsize=7.5)
    ax.set_ylim(-0.03, 1.32)
    ax.set_title(r"(b) a network is a measure $\mu$")
    ax.set_xlabel(r"$\theta$ and kink position $k$")
    ax = axs[2]
    d = np.linspace(-math.pi / 2, math.pi / 2, 1201)
    ax.plot(d, kappa(d), color=C[0], lw=1.8)
    ax.set_title(r"(c) the kernel $\kappa(\delta)$")
    ax.set_xlabel(r"$\delta$")
    ax.set_xticks([-math.pi / 2, 0, math.pi / 2], [r"$-\pi/2$", "0", r"$\pi/2$"])
    for a in axs[:2]:
        a.set_xticks([0, math.pi / 2, math.pi], ["0", r"$\pi/2$", r"$\pi$"])
    for a in axs:
        tidy(a)
    fig.savefig("fig_model.pdf")


# ----------------------------------------------------------------------------- Q1 story
def fig_q1():
    S = load_series(os.path.join(LOGS, "e2", "a", "Q1.json"))
    t = [r["t"] for r in S]
    kstar = math.degrees(0.7)
    EA = 0.25 - 1 / math.pi ** 2
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 3.6), sharex=True, constrained_layout=True,
                                 gridspec_kw={"height_ratios": [1, 1.25]})
    for a, b in plateaus(S):
        a1.axvspan(a, b, color=SHADE, lw=0)
        a2.axvspan(a, b, color=SHADE, lw=0)
    a1.axhline(EA, color=MUTED, lw=1, ls=(0, (4, 3)))
    a1.text(990, EA / 1.4, r"$E(f_A)=\frac{1}{4}-\frac{1}{\pi^2}$ (predicted)", fontsize=7.5, color=INK, ha="right", va="top")
    a1.plot(t, [r["E"] for r in S], color=C[0], lw=1.8)
    a1.set_yscale("log")
    a1.set_ylabel(r"energy $E(\mu_t)$")
    a1.set_title("(a) energy: a plateau near the predicted value, then a steady decrease")
    for r in S:
        a2.scatter([r["t"]] * len(r["peaks"]), r["peaks"], s=[220 * m for m in r["peak_mass"]],
                   color=C[0], alpha=0.55, lw=0)
    a2.axhline(kstar, color=C[1], lw=1.2)
    a2.axhline(kstar + 90, color=MUTED, lw=1, ls=(0, (4, 3)))
    a2.text(990, kstar - 6, r"teacher site $k^*$", fontsize=7.5, ha="right", va="top")
    a2.text(990, kstar + 93, r"antipodal state $k^*+90^\circ$", fontsize=7.5, ha="right", va="bottom")
    a2.set_ylim(0, 180)
    a2.set_yticks([0, 45, 90, 135, 180])
    a2.set_ylabel(r"position of mass (degrees)")
    a2.set_xlabel(r"time $t$")
    a2.set_xscale("log")
    a2.set_xlim(1, 1000)
    a2.set_title("(b) where the mass sits (heaviest histogram peaks; area proportional to mass)")
    tidy(a1)
    tidy(a2)
    fig.savefig("fig_q1.pdf")


# ----------------------------------------------------------------------------- E1
def fig_e1():
    names = {"J1": "single neuron", "J3": "random $J=3$", "sym4": "four symmetric atoms",
             "uniform": "uniform", "dense11": "random density"}
    runs = []
    for f in sorted(glob.glob(os.path.join(LOGS, "e1", "*", "P*.json"))):
        d = json.load(open(f))
        runs.append((d["run"], d["teacher"], [r for r in d["series"] if r["t"] > 0]))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.5, 2.9), layout="constrained")
    for i, (run, tk, S) in enumerate(runs):
        t = [r["t"] for r in S]
        a1.plot(t, [r["E_rel"] for r in S], color=C[i], lw=1.5, ls=LS[i], label=names[tk])
        a2.plot(t, [r["p"] for r in S], color=C[i], lw=1.5, ls=LS[i], label=names[tk])
    a1.set_xscale("log"); a1.set_yscale("log")
    a1.set_xlabel(r"time $t$"); a1.set_ylabel(r"$E(\mu_t)/E(\mu_0)$")
    a1.set_title("(a) relative energy")
    a2.axhline(0.2, color=MUTED, lw=1, ls=(0, (4, 3)))
    a2.axvspan(1, 2, color=SHADE, lw=0)
    a2.text(2.2, 0.08, r"$p=0.2$", fontsize=7, color=INK)
    a2.set_xscale("log"); a2.set_xlim(1, 5000); a2.set_ylim(0, 4)
    a2.set_xlabel(r"time $t$"); a2.set_ylabel(r"local exponent $p(t)=tD_t/E_t$")
    a2.set_title(r"(b) local exponent $p(t)$")
    fig.legend(*a1.get_legend_handles_labels(), loc="outside lower center", ncol=5, fontsize=7, handlelength=2.6)
    tidy(a1); tidy(a2)
    fig.savefig("fig_e1.pdf")


# ----------------------------------------------------------------------------- E2 (restyled)
def fig_e2():
    RUNS = [("a", "Q1", r"Q1: single neuron, $f_A$", 0.148679),
            ("a", "Q2", r"Q2: uniform, $O_2$", 1.91680e-3),
            ("b", "Q3", r"Q3: uniform, $O_3$", 3.5627e-4),
            ("b", "Q4", r"Q4: four symmetric atoms", 2.2189e-3),
            ("c", "Q5", r"Q5: random density", 1.6850e-3),
            ("c", "Q6", r"Q6: random $J=3$", 8.2323e-2)]
    fig, axes = plt.subplots(2, 3, figsize=(6.5, 3.9), constrained_layout=True)
    for ax, (sub, q, title, Ep) in zip(axes.ravel(), RUNS):
        S = load_series(os.path.join(LOGS, "e2", sub, q + ".json"))
        for a, b in plateaus(S):
            ax.axvspan(a, b, color=SHADE, lw=0)
        ax.axhline(Ep, color=MUTED, lw=1, ls=(0, (4, 3)))
        ax.plot([r["t"] for r in S], [r["E"] for r in S], color=C[0], lw=1.6)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1, 1000)
        ax.set_title(title)
        tidy(ax)
    axes[0, 0].text(0.96, 0.93, "predicted\nstationary energy", transform=axes[0, 0].transAxes,
                    ha="right", va="top", fontsize=7.5, color=INK)
    for ax in axes[1]:
        ax.set_xlabel(r"time $t$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"energy $E(\mu_t)$")
    fig.savefig("fig_e2.pdf")


# ----------------------------------------------------------------------------- wandering test
def fig_wander():
    rows = {}
    for f in glob.glob(os.path.join(LOGS, "wander", "**", "*.log"), recursive=True):
        txt = "".join(e.get("data", "") for e in json.load(open(f, encoding="utf-8")))
        for line in txt.splitlines():
            if line.startswith('{"teacher"'):
                o = json.loads(line)
                rows.setdefault((o["seed"], o["teacher"], o["init"]), {})[o["t"]] = o["E_rel"]
    names = {"uniform": "uniform", "sym4": "four symmetric atoms", "generic4": "generic control"}
    inits = {"twobump": "two bumps", "randbumps": "random bumps", "flat": "flat"}
    fig, ax = plt.subplots(figsize=(6.5, 3.2), layout="constrained")
    ax.add_patch(plt.Rectangle((1e3, 1e-3), 9e3, 1.0, color="#fbe9e0", lw=0, zorder=0))
    ax.text(1.1e3, 2e-3, "wandering would need\nthe curve to stay here", fontsize=7.5, color=INK)
    ax.axhline(1e-5, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(1.05, 1.4e-5, "convergence criterion", fontsize=7.5, color=INK)
    for i, key in enumerate(sorted(rows)):
        R = rows[key]
        ts = sorted(R)
        lab = f"{names[key[1]]}, {inits[key[2]]}"
        ax.plot(ts, [R[t] for t in ts], color=C[i], lw=1.5, ls=LS[i], label=lab)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1, 1e4); ax.set_ylim(1e-13, 2)
    ax.set_xlabel(r"time $t$"); ax.set_ylabel(r"$E(\mu_t)/E(\mu_0)$")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=3, fontsize=7, handlelength=2.6)
    tidy(ax)
    fig.savefig("fig_wander.pdf")


# ----------------------------------------------------------------------------- dense census
def fig_census():
    txt = "".join(e.get("data", "") for e in json.load(open(os.path.join(LOGS, "dense-teacher-census.log"), encoding="utf-8")))
    sols = {}
    for line in txt.splitlines():
        if line.startswith("{"):
            o = json.loads(line)
            k = list(o)[0]
            if k.endswith("_solutions") and not k.startswith("uniform"):
                sols[k.replace("_solutions", "")] = o[k]
    n = np.arange(1, 8)
    a = (4 / math.pi) * (1 - np.cos(math.pi / n)) / (math.pi / n + np.sin(math.pi / n))
    EOn = (2 / math.pi ** 2) * (1 - n * a)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.5, 2.9), layout="constrained")
    a1.axhline(0, color=INK, lw=1)
    marks = ["o", "s", "^", "D", "v", "P"]
    for i, (name, S) in enumerate(sorted(sols.items())):
        off = (i - 2.5) * 0.06
        a1.plot([s["n"] + off for s in S], [100 * (s["E"] / EOn[s["n"] - 1] - 1) for s in S], marks[i], color=C[i],
                ms=3.5, ls="none", label=f"density {name.replace('seed', '')}")
        for s in S:
            ell = np.array(s["gaps_deg"]) / (180 / s["n"])
            a2.plot([s["n"] + off] * len(ell), ell, marks[i], color=C[i], ms=3, ls="none")
    a1.set_xlabel(r"number of atoms $n$"); a1.set_ylabel(r"energy vs.\ $E(O_n)$ of the uniform teacher (%)")
    a1.set_title(r"(a) two stationary states found for each $n$")
    fig.legend(*a1.get_legend_handles_labels(), loc="outside lower center", ncol=6, fontsize=7, handletextpad=0.2)
    a2.axhline(1, color=INK, lw=1)
    a2.axhspan(0.82, 1.18, color=SHADE, lw=0, zorder=0)
    a2.set_ylim(0.7, 1.3)
    a2.set_xlabel(r"number of atoms $n$"); a2.set_ylabel(r"gap length $/\,(\pi/n)$")
    a2.set_title(r"(b) the states are perturbed regular $n$-gons")
    for a_ in (a1, a2):
        a_.set_xticks(n)
        tidy(a_)
    fig.savefig("fig_census.pdf")


if __name__ == "__main__":
    for fn in (fig_model, fig_q1, fig_e1, fig_e2, fig_wander, fig_census):
        fn()
        print("saved", fn.__name__)
