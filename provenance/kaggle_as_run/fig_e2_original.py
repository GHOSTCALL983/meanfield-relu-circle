"""Figure for Experiment E2 (prereg_plateau_E2.md). Plateau windows are computed with the pre-registered rule:
maximal runs of >= 3 consecutive checkpoints with t >= 2 and p = t D / E < 0.2. Reads a/Q1.json ... c/Q6.json."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = [("a/Q1.json", r"Q1: single neuron, $f_A$", 0.148679),
        ("a/Q2.json", r"Q2: uniform, $O_2$", 0.0019168),
        ("b/Q3.json", r"Q3: uniform, $O_3$", 3.5627e-4),
        ("b/Q4.json", r"Q4: four symmetric atoms, 2-atom state", 0.00221889),
        ("c/Q5.json", r"Q5: random density, $n=2$ state", 0.00168499),
        ("c/Q6.json", r"Q6: random $J=3$, 1-atom state", 0.08232296)]

def plateaus(S):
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

INK, PRED, SHADE = "#1f4e8c", "#6b6b6b", "#e8eef7"
fig, axes = plt.subplots(2, 3, figsize=(10.5, 5.6), constrained_layout=True)
for ax, (f, title, Ep) in zip(axes.ravel(), RUNS):
    S = [r for r in json.load(open(f))["series"] if r["t"] > 0]
    for a, b in plateaus(S):
        ax.axvspan(a, b, color=SHADE, lw=0)
    ax.axhline(Ep, color=PRED, lw=1.2, ls=(0, (4, 3)))
    ax.plot([r["t"] for r in S], [r["E"] for r in S], color=INK, lw=2)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(title, fontsize=9.5)
    ax.set_xlim(1, 1000); ax.grid(True, which="major", color="#e5e5e5", lw=0.6)
    for sp_ in ("top", "right"):
        ax.spines[sp_].set_visible(False)
    if f.endswith("Q1.json"):
        ax.text(0.97, 0.95, "predicted\nstationary energy", transform=ax.transAxes, ha="right", va="top", fontsize=8, color=PRED)
for ax in axes[1]:
    ax.set_xlabel("time $t$")
for ax in axes[:, 0]:
    ax.set_ylabel(r"energy $E(\mu_t)$")
fig.savefig("fig_e2.pdf"); fig.savefig("fig_e2.png", dpi=130)
print("saved; plateau windows:", {f: plateaus([r for r in json.load(open(f))["series"] if r["t"] > 0]) for f, _, _ in RUNS})
