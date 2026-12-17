"""What does the escape result actually rest on?

Section 4 of the README said the escape result rests on one chosen number: the
tumour's glucose-affinity advantage. That is half right, and the half that is
missing changes what the sensitivity analysis shows.

Write the tumour equation out:

    dN/dt = r·f_T(G)·N·(1 − N/K) − k·T·f_E(G)·N

with f_T(G) = G/(G + Km_tumour) and f_E(G) = G/(G + Km_Tcell). Growth beats
killing when

    f_T(G)/f_E(G) > (k·T/r) / (1 − N/K)

With equal affinities the ratio on the left is exactly 1, and the defaults put
k·T/r at 0.4/0.3 = 1.33, so the inequality fails at every tumour size and every
glucose level. The "no escape with equal affinity" result is therefore an
identity of the parameter choice, not an outcome of competition: f(G) cancels,
and the glucose dynamics never enter.

This script maps the real boundary in the two numbers that decide it.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import tme_glucose as M

TCELL_KM = 3.0
SIZES = list(range(1, 151, 5))
KM_RATIOS = [1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
KILLS = [0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.040, 0.045, 0.050]
OUT = "figures/escape_boundary.json"


def escaping(km_ratio, kill):
    tkm = TCELL_KM / km_ratio
    n = 0
    for n0 in SIZES:
        p = M.with_changes(tumor_km=tkm, tcell_km=TCELL_KM, kill_rate=kill,
                           initial_tumor=float(n0))
        if M.simulate(p)["tumor"][-1] > n0:
            n += 1
    return n


def main():
    os.makedirs("figures", exist_ok=True)
    if os.path.exists(OUT):
        grid = np.array(json.load(open(OUT))["n_escaping"])
    else:
     grid = np.zeros((len(KILLS), len(KM_RATIOS)), dtype=int)
     for i, k in enumerate(KILLS):
        for j, q in enumerate(KM_RATIOS):
            grid[i, j] = escaping(q, k)
        print(f"kill {k:.3f}: {grid[i].tolist()}", flush=True)
     json.dump({"km_ratios": KM_RATIOS, "kills": KILLS, "sizes": SIZES,
                "n_escaping": grid.tolist()}, open(OUT, "w"), indent=1)

    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap="BuPu",
                   extent=[-0.5, len(KM_RATIOS) - 0.5, -0.5, len(KILLS) - 0.5])
    ax.set_xticks(range(len(KM_RATIOS)))
    ax.set_xticklabels([f"{q:g}" for q in KM_RATIOS])
    ax.set_yticks(range(len(KILLS)))
    ax.set_yticklabels([f"{k:.3f}" for k in KILLS])
    ax.set_xlabel("affinity advantage  (T-cell Km ÷ tumour Km)")
    ax.set_ylabel("kill rate  k")
    # the algebraic line for equal affinity: k·T = r
    ax.axhline(KILLS.index(0.030), color="#CC79A7", lw=1.6, ls="--")
    ax.annotate("k·T = r — below this line even equal affinity escapes,\nby algebra alone: f(G) cancels out of the tumour equation",
                xy=(1.1, KILLS.index(0.030)), xytext=(1.1, len(KILLS) - 1.35),
                fontsize=8, color="#CC79A7",
                arrowprops=dict(arrowstyle="->", color="#CC79A7", lw=1.2))
    ax.scatter([KM_RATIOS.index(3.0)], [KILLS.index(0.040)], s=90,
               facecolor="none", edgecolor="#1d1422", lw=1.8, zorder=5)
    ax.annotate("the model's defaults", (KM_RATIOS.index(3.0) - 0.3, KILLS.index(0.040) + 0.35),
                fontsize=8, color="#1d1422")
    fig.colorbar(im, ax=ax, label=f"starting sizes that escape (of {len(SIZES)} tested)")
    ax.set_title("Escape needs the affinity ratio to beat the kill-to-growth ratio",
                 fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig("figures/fig7_escape_boundary.png", dpi=150)
    print("wrote figures/fig7_escape_boundary.png")


if __name__ == "__main__":
    main()
