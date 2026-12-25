"""Regenerate the README graphs from the measured benchmark numbers.

The numbers below are the measured results reported in README.md
(K = 128 segments, 5% strand dropout). This script only plots them;
run benchmark.py to re-measure.

    python3 make_graphs.py

Needs matplotlib. The codec and demo themselves need nothing.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets")
os.makedirs(ASSETS, exist_ok=True)

# (label, recovery %, trials, density bits/nt primers counted)
ROWS = [
    ("enzymatic\n15x cov, 25% red", 100, "30/30", 1.20),
    ("nanopore 8% indel\n30x cov, 30% red", 100, "7/7", 1.15),
    ("nanopore 15% indel\n30x cov, 45% red", 100, "7/7", 1.03),
    ("nanopore 15% indel\n15x cov, 60% red", 86, "6/7", 0.94),
    ("nanopore 15% indel\n15x cov, 30% red", 0, "0/7", 1.15),
    ("enzymatic\n10x cov, 15% red", 0, "no recovery", 1.30),
]

labels = [r[0] for r in ROWS]
recovery = [r[1] for r in ROWS]
trials = [r[2] for r in ROWS]
density = [r[3] for r in ROWS]
colors = ["#2e7d32" if v >= 85 else "#c62828" for v in recovery]

fig, ax = plt.subplots(figsize=(10, 4.6))
bars = ax.bar(range(len(ROWS)), recovery, color=colors, width=0.62)
for bar, pct, trial in zip(bars, recovery, trials):
    ax.text(bar.get_x() + bar.get_width() / 2, pct + 2,
            f"{pct}%  ({trial})", ha="center", fontsize=10, fontweight="bold")
ax.set_xticks(range(len(ROWS)))
ax.set_xticklabels(labels, fontsize=9)
ax.set_ylabel("Recovery rate (%)")
ax.set_ylim(0, 118)
ax.set_title("Recovery by setting  (K=128 segments, 5% strand dropout)",
             fontsize=12, fontweight="bold")
ax.spines[["top", "right"]].set_visible(False)
ax.yaxis.grid(True, alpha=0.25)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(os.path.join(ASSETS, "recovery.png"), dpi=160)
plt.close(fig)

# Density vs payload size: longer strands look denser on paper,
# but screening accept rate and recovery collapse.
payload = [32, 48, 64, 80, 96]
dens = [1.11, 1.30, 1.39, 1.45, 1.49]
accept = [12.5, 6.3, 3.4, 1.4, 0.6]
rec = [None, 100, 80, 27, 0]

fig, ax = plt.subplots(figsize=(8.5, 4.4))
ax.plot(payload, dens, marker="o", color="#1565c0", linewidth=2,
        label="Net density, primers counted (bits/nt)")
ax.set_xlabel("Payload per strand (bytes)")
ax.set_ylabel("Net density (bits/nt)", color="#1565c0")
ax.tick_params(axis="y", labelcolor="#1565c0")
ax.set_ylim(0.9, 1.65)
ax2 = ax.twinx()
ax2.plot(payload, accept, marker="s", color="#ef6c00", linewidth=2,
         label="Screening accept rate (%)")
known = [(p, r) for p, r in zip(payload, rec) if r is not None]
ax2.plot([p for p, _ in known], [r for _, r in known], marker="^",
         color="#2e7d32", linewidth=2, label="Recovery (%)")
ax2.set_ylabel("Accept rate / recovery (%)")
ax2.set_ylim(-5, 115)
ax.axvline(48, color="grey", linestyle="--", alpha=0.6)
ax.text(49, 1.58, "48 B: balance point", fontsize=9, color="grey")
ax.set_title("Longer strands: denser on paper, worse in practice",
             fontsize=12, fontweight="bold")
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, fontsize=9, loc="center right")
ax.spines[["top"]].set_visible(False)
ax2.spines[["top"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(ASSETS, "density.png"), dpi=160)
plt.close(fig)

print("wrote", os.path.join(ASSETS, "recovery.png"))
print("wrote", os.path.join(ASSETS, "density.png"))
