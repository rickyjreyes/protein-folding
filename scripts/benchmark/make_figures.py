#!/usr/bin/env python3
"""Draw figures/benchmark_*.png|pdf from results/benchmark/*.json. Computes nothing new."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from make_figures import BLUE, GRID, MUTED, ROOT, plt, save  # noqa: E402

GREY = "#8a8a8a"
load = lambda n: json.loads((ROOT / "results/benchmark" / f"test_{n}.json").read_text())


def dots(ax, rows):
    for y, (name, r, color) in enumerate(reversed(rows)):
        ax.plot(r["ci95"], [y, y], color=color, lw=2, solid_capstyle="round")
        ax.plot(r["mean"], y, "o", color=color, ms=7)
        ax.annotate(f"{r['mean']:.2f}".replace("-", "−"), (r["ci95"][r["mean"] > 0], y),
                    (6 if r["mean"] > 0 else -6, 0), textcoords="offset points", va="center",
                    ha="left" if r["mean"] > 0 else "right", fontsize=8)
    ax.set_yticks(range(len(rows)), [r[0] for r in reversed(rows)])
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)


p, r, h = load("primary")["mean_spearman"], load("robustness"), load("posthoc")
fig, ax = plt.subplots(figsize=(7.2, 3.6), layout="constrained")
dots(ax, [("Anisotropic network", p["anm"], GREY), ("Gaussian network", p["gnm"], GREY),
          ("Distance from centroid", p["centroid_distance"], GREY), ("Contact number", p["contact_number"], GREY),
          ("Learned from κ and |τ| (post hoc)", h["learned_from_development"]["inputs_of_h"], GREY),
          ("WCT, ⅔(κ² + τ²)", p["wct"], BLUE), ("Torsion only", p["tau_only"], GREY),
          ("Attractive −κ²/4", p["attractive_shifted"], GREY), ("Shape-blind free chain", p["free_chain"], GREY),
          ("Curvature only", p["kappa_only"], GREY)])
ax.set(xlim=(-0.18, 0.7), xlabel="mean Spearman ρ with Cα B-factors (95% interval, 593 test families)",
       title="WCT predicts B-factors weakly; contact-based models do far better")
save(fig, "benchmark_predictors")

fig, ax = plt.subplots(figsize=(7.2, 2.9), layout="constrained")
dots(ax, [("As registered, one site per residue", r["baseline"], BLUE), ("Coordinate noise 0.3 Å", r["noise_0.3A"], GREY),
          ("Fixed ends", r["dirichlet_ends"], GREY), ("Potential only, no operator", r["potential_only_no_operator"], GREY),
          ("Shuffled potential", r["null_shuffled_potential"], GREY), ("Spline, 4 points per residue", r["spline_4_per_residue"], GREY),
          ("Spline, 8 points per residue", r["spline_8_per_residue"], GREY)])
ax.set(xlim=(-0.06, 0.17), xlabel="mean Spearman ρ with Cα B-factors (95% interval)",
       title="The WCT signal survives noise but not a finer mesh")
save(fig, "benchmark_robustness")
