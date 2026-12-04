"""fig_trajectories.py - figure: HNR across repeated productions of /a/ 

Input : results/lme_hnr/lme_results.xlsx  (R/run_lme.R)
Output: results/figures/fig_trajectories.pdf / .png

Run (from the repository root):  python python/fig_trajectories.py [input.xlsx] [output_dir]
"""
from pathlib import Path
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
F_IN = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results" / "lme_hnr" / "lme_results.xlsx"
OUT = (Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures") / "fig_trajectories"
ALPHA = 0.05
INTERVAL = "se"                                 

GROUPS = ["Benign", "Dysplasia", "Cancer"]
LABEL = {"Benign": "Benign lesions", "Dysplasia": "Dysplasia", "Cancer": "Cancer"}
COLOR = {"Benign": "#3B75AF", "Dysplasia": "#D9A21B", "Cancer": "#B2182B"}
PRIORITY = {"Cancer - Dysplasia": 0, "Cancer - Benign": 1, "Dysplasia - Benign": 2}   


def tex_name(f):
    """HNR_b4_sub -> HNR$_{b4,\\mathrm{sub}}$"""
    parts = f.split("_")[1:]
    sub = ",".join("\\mathrm{" + p + "}" if p in ("overall", "sub") else p for p in parts)
    return f"HNR$_{{{sub}}}$"


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*"


def main():
    x = pd.read_excel(F_IN, sheet_name=None)
    emm, cc = x["EMM"], x["change_contrasts"]
    sig = cc[cc["q_FDR"] < ALPHA]
    order = list(dict.fromkeys(emm["feature"]))            
    feats = [f for f in order if f in set(sig["feature"])]
    feats = sorted(feats, key=lambda f: (f != "HNR_overall", order.index(f)))
    if not feats:
        raise SystemExit("No significant differences in change (q < 0.05).")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    nbr = int(sig.groupby("feature").size().reindex(feats).max()) 
    xmin, xmax = 0.85, 3.15 + 0.32 * nbr + 0.2                         
    xc = (2 - xmin) / (xmax - xmin)                                  
    n = len(feats)
    ncol = min(n, 3)
    nrow = -(-n // ncol)
    fig = plt.figure(figsize=(3.5 * ncol, 3.0 * nrow))
    gs = fig.add_gridspec(nrow, 2 * ncol)                
    axes = []
    for i in range(n):
        r, c = divmod(i, ncol)
        m = min(ncol, n - r * ncol)                       
        start = (ncol - m) + 2 * c
        axes.append(fig.add_subplot(gs[r, start:start + 2]))

    for i, f in enumerate(feats):
        ax = axes[i]
        e = emm[emm["feature"] == f]
        last = {}
        for g in GROUPS:
            d = e[e["diagnosis"] == g].sort_values("repetition")
            if INTERVAL == "se":
                lo, hi = d["emmean"] - d["SE"], d["emmean"] + d["SE"]
            else:
                lo, hi = d["lower.CL"], d["upper.CL"]
            ax.fill_between(d["repetition"], lo, hi, color=COLOR[g], alpha=0.14, lw=0)
            ax.plot(d["repetition"], d["emmean"], color=COLOR[g], marker="o", ms=4.5,
                    lw=2.2 if g == "Cancer" else 1.6, label=LABEL[g], zorder=3)
            last[g] = d["emmean"].iloc[-1]

        rows = []
        for r in sig[sig["feature"] == f].itertuples():
            ctr, step = r.contrast.split(" | ")
            g1, g2 = [g.strip() for g in ctr.split(" - ")]
            rows.append((PRIORITY.get(ctr, 9), g1, g2, step.replace("->", "\u2013"), r.q_FDR))
        rows.sort()                                       
        for k, (_, g1, g2, step, q) in enumerate(rows):
            xb = 3.18 + 0.32 * k
            y1, y2 = last[g1], last[g2]
            ax.plot([xb - 0.05, xb, xb, xb - 0.05], [y1, y1, y2, y2], color="0.25", lw=0.9,
                    clip_on=False)
            ax.text(xb + 0.04, (y1 + y2) / 2, f"{stars(q)}\n{step}", va="center", ha="left",
                    fontsize=7.5, color="0.15", linespacing=1.1, clip_on=False)

        ax.set_xticks([1, 2, 3])
        ax.set_xticklabels(["1st", "2nd", "3rd"])
        ax.set_xlim(xmin, xmax)
        ax.spines["bottom"].set_bounds(1, 3)
        ax.set_xlabel("Production")
        ax.xaxis.set_label_coords(xc, -0.13)               
        ax.set_title(tex_name(f), fontsize=10, x=xc)
        ax.spines[["top", "right"]].set_visible(False)
        if i % ncol == 0:
            ax.set_ylabel("HNR (dB)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(OUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
    print("Features in the figure:", ", ".join(feats))
    print("Saved:", OUT.with_suffix(".pdf"), "and .png")


if __name__ == "__main__":
    main()
