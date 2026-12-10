#!/usr/bin/env python3
"""Draw the row-wise decomposition figure used in the report (Figure 1 of the
proposal): the global grid split into one block of rows per MPI rank, and one
rank in detail showing its ghost rows and the OpenMP threads inside it."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow

RANK = ["#dce7f5", "#cfe0f0", "#ece4cf", "#ecd9ec"]
GHOST = "#d8d8d8"
THREAD = "#e8f0fa"

fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.4),
                           gridspec_kw={"width_ratios": [1, 1.45]})
for ax in (a, b):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)

# ---- left: the global grid, one block per rank -----------------------------
a.set_title("Global grid", fontsize=11, weight="bold")
a.set_xlim(0, 10); a.set_ylim(0, 8.6)
for i in range(4):
    y = 6.6 - i * 1.65
    a.add_patch(Rectangle((1.6, y), 6.8, 1.65, facecolor=RANK[i],
                          edgecolor="#5a6472", lw=1.1))
    a.text(5.0, y + 0.82, f"Rank {i}", ha="center", va="center", fontsize=10)
a.add_patch(Rectangle((1.6, 4.95), 6.8, 1.65, facecolor="none",
                      edgecolor="#1f3a60", lw=2.4))
a.text(5.0, 0.35, "rows split into p blocks, one per MPI process",
       ha="center", fontsize=8.3, style="italic", color="#444")

# ---- right: rank 1 in detail ------------------------------------------------
b.set_title("Rank 1 in detail", fontsize=11, weight="bold")
b.set_xlim(0, 12); b.set_ylim(0, 8.6)
X, W = 0.6, 7.0

b.add_patch(Rectangle((X, 6.9), W, 0.85, facecolor=GHOST,
                      edgecolor="#5a6472", lw=1.1))
b.text(X + W/2, 7.32, "ghost row", ha="center", va="center", fontsize=9.5)
b.text(X + W + 0.35, 7.32, "refreshed from rank 0\nbefore every step",
       va="center", fontsize=8.3, color="#333")

for t in range(4):
    y = 5.75 - t * 1.0
    b.add_patch(Rectangle((X, y), W, 1.0, facecolor=THREAD,
                          edgecolor="#9aa6b5", lw=0.9,
                          linestyle=(0, (4, 3)) if t else "solid"))
    b.text(X + W/2, y + 0.5, f"OpenMP thread {t}", ha="center", va="center",
           fontsize=9.5)
b.add_patch(Rectangle((X, 2.75), W, 4.0, facecolor="none",
                      edgecolor="#1f3a60", lw=2.0))
b.text(X + W + 0.35, 4.75, "rows owned and\nupdated by rank 1",
       va="center", fontsize=8.3, color="#333")

b.add_patch(Rectangle((X, 1.85), W, 0.85, facecolor=GHOST,
                      edgecolor="#5a6472", lw=1.1))
b.text(X + W/2, 2.27, "ghost row", ha="center", va="center", fontsize=9.5)
b.text(X + W + 0.35, 2.27, "refreshed from rank 2\nbefore every step",
       va="center", fontsize=8.3, color="#333")

a.annotate("", xy=(10.4, 5.8), xytext=(8.7, 5.8), annotation_clip=False,
           arrowprops=dict(arrowstyle="-|>", lw=1.6, color="#555"))
fig.tight_layout()
os.makedirs("figures/plots", exist_ok=True)
fig.savefig("figures/plots/decomposition.png", dpi=150, bbox_inches="tight",
            facecolor="white")
print("figures/plots/decomposition.png")
