"""Compact scaling summary for the README pitch.

Reads results/mpi_scaling.csv and results/multinode_20k_scaling.csv and
writes results/pitch/scaling_summary.png.
"""
import csv
import os

import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read(name):
    with open(os.path.join(ROOT, "results", name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


single = read("mpi_scaling.csv")
multi = read("multinode_20k_scaling.csv")

ranks = [int(r["mpi_processes"]) for r in single]
sp1 = [float(r["speedup"]) for r in single]
nodes = [int(r["nodes"]) for r in multi]
force = [float(r["force_speedup"]) for r in multi]
total = [float(r["total_speedup"]) for r in multi]
f = float(multi[0]["median_force_seconds"]) / float(multi[0]["median_total_seconds"])
limit = 1.0 / (1.0 - f)

BLUE, ORANGE, GREY = "#2a6fdb", "#e07a1f", "#8a8f98"
fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6))

a.plot(ranks, ranks, "--", color=GREY, lw=1.2, label="ideal")
a.plot(ranks, sp1, "o-", color=BLUE, lw=2, ms=6, label="force loop")
a.text(5.0, 2.6, f"{sp1[-1]:.1f}x on {ranks[-1]} ranks\n({sp1[-1] / ranks[-1]:.0%} efficiency)", color=BLUE)
a.set(title="2,000 flakes, 1 node", xlabel="MPI ranks", ylabel="speedup",
      xticks=ranks, yticks=[1, 2, 4, 6, 8])
a.legend(frameon=False, loc="upper left")

b.plot(nodes, nodes, "--", color=GREY, lw=1.2, label="ideal")
b.plot(nodes, force, "o-", color=BLUE, lw=2, ms=6, label="force loop")
b.plot(nodes, total, "o-", color=ORANGE, lw=2, ms=6, label="whole step")
b.axhline(limit, color=ORANGE, ls=":", lw=1.2)
b.text(2.4, limit + 0.03, f"Amdahl limit {limit:.2f}x", color=ORANGE, fontsize=9, va="bottom")
b.annotate(f"{force[-1]:.1f}x", (nodes[-1], force[-1]), xytext=(-6, 6),
           textcoords="offset points", ha="right", color=BLUE)
b.annotate(f"{total[-1]:.1f}x", (nodes[-1], total[-1]), xytext=(-6, -16),
           textcoords="offset points", ha="right", color=ORANGE)
b.set(title="20,000 flakes, 1-4 nodes", ylabel="speedup", xlabel="nodes (8 OpenMP threads each)",
      xticks=nodes, ylim=(0.9, 4.1))
b.legend(frameon=False, loc="upper left")

for ax in (a, b):
    ax.grid(alpha=0.25)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

fig.tight_layout()
out = os.path.join(ROOT, "results", "pitch", "scaling_summary.png")
fig.savefig(out, dpi=160)
print(out, f"force fraction {f:.3f}, limit {limit:.3f}")
