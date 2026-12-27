#!/usr/bin/env python3
"""Draw figures/*.png|pdf and write results/tables.md, table5.csv from results/*.json.

    python scripts/make_figures.py

No number is computed here beyond ratios for display; run scripts/reproduce.py first.
"""
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
FIVE = ("1CRN", "1UBQ", "1J85", "1Z3H", "1XD3")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": MUTED, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 10, "axes.titlelocation": "left", "axes.linewidth": 0.7,
    "legend.frameon": False, "pdf.fonttype": 42,
})


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def save(fig, name):
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / f"{name}.png", dpi=200, metadata={"Software": None})
    fig.savefig(ROOT / "figures" / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)
    print(f"figures/{name}.png, .pdf")


def plain_log(axis):
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def refinement(ms, ct):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained")
    t = ms["table3_knot_refinement"]
    n = sorted(map(int, t))
    a.plot(n, [t[str(i)]["k1"] for i in n], "o-", color=BLUE, lw=2, ms=6)
    a.set(xscale="log", xlabel="mesh points N", ylabel="$k_1$", ylim=(24.90, 25.02),
          title="Torus knots T(2,3)/T(3,4): converges")
    a.set_xticks(n, [str(i) for i in n])
    a.xaxis.set_minor_formatter(NullFormatter())
    for i in n:
        a.annotate(f"{t[str(i)]['k1']:.3f}", (i, t[str(i)]["k1"]), (0, 8), textcoords="offset points",
                   ha="center", fontsize=8)
    xs = [1, 4, 8, 16, 32]
    for pid in FIVE:
        v = ct["backbones"][pid]
        base = v["frame_weights"]["equal_triad"]["k1"]
        y = [base] + [v["spline_refinement"][str(m)]["k1"] for m in xs[1:]]
        b.plot(xs, y, "o-", color=BLUE, lw=1.6, ms=4.5)
        dy = {"1J85": 6, "1CRN": 1, "1UBQ": -6}.get(pid, 0)
        b.annotate(pid, (32, y[-1]), (7, dy), textcoords="offset points", va="center", fontsize=8)
    b.set(xscale="log", yscale="log", xlabel="mesh cells per residue", ylabel="$k_1$", xlim=(0.85, 62),
          title="Backbones: leaves the per-residue value")
    b.set_xticks(xs, ["1\n(Table 5)", "4", "8", "16", "32"])
    b.xaxis.set_minor_formatter(NullFormatter())
    plain_log(b.yaxis)
    for ax in (a, b):
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    save(fig, "refinement")


def replicates(ct):
    rows = [(p, [v["k1"] for v in ct["crystallographic_copies"][p].values()
                 if p != "4LRV" or v["n_ca"] == 72]) for p in ("1Z3H", "1XD3", "3MLG", "4LRV")]
    labels = {"1Z3H": "1Z3H, 2 chains", "1XD3": "1XD3, 2 chains", "3MLG": "3MLG, 2 chains",
              "4LRV": "4LRV, 9 chains"}
    fig, ax = plt.subplots(figsize=(6.6, 3.5), layout="constrained")
    y, ticks = 0, []
    for pid in FIVE:
        v = ct["backbones"][pid]
        q = v["coordinate_noise"]["0.1"]["k1"]
        ax.plot([q["p2.5"], q["p97.5"]], [y, y], color=BLUE, lw=2, solid_capstyle="round",
                label="95% of 400 draws, 0.1 Å coordinate noise" if not y else None)
        ax.plot(v["frame_weights"]["equal_triad"]["k1"], y, "o", color=INK, ms=6, mec="white", mew=1,
                label="Table 5 value" if not y else None)
        ticks.append((y, pid))
        y += 1
    y += 0.4
    for i, (pid, ks) in enumerate(rows):
        ax.plot(ks, [y] * len(ks), "D", color=ORANGE, ms=6, mec="white", mew=0.8, ls="",
                label="copies in the same crystal" if not i else None)
        ticks.append((y, labels[pid]))
        y += 1
    ax.set_yticks(*zip(*ticks))
    ax.invert_yaxis()
    ax.set(xscale="log", xlabel="$k_1$ (log scale)")
    plain_log(ax.xaxis)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    fig.legend(loc="outside upper left", ncols=3, fontsize=8, handletextpad=0.5)
    save(fig, "k1_replicates")


def permutation(ct):
    fig, ax = plt.subplots(figsize=(6.0, 2.7), layout="constrained")
    for y, pid in enumerate(FIVE):
        g = ct["backbones"][pid]["permutation_null"]["gap0"]
        ax.plot([g["null_p2.5"], g["null_p97.5"]], [y, y], color=BLUE, lw=2, solid_capstyle="round",
                label="central 95% after shuffling along the chain" if not y else None)
        ax.plot(g["observed"], y, "o", color=ORANGE, ms=7, mec="white", mew=1,
                label="observed" if not y else None)
        ax.annotate(f"p = {g['p_two_sided']:.3f}", (1.01, y), xycoords=("axes fraction", "data"),
                    va="center", fontsize=8)
    ax.set_yticks(range(5), FIVE)
    ax.invert_yaxis()
    ax.set_xlabel(r"lowest mode gap $\sqrt{\lambda_0}$ (Å$^{-1}$)")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    fig.legend(loc="outside upper left", ncols=2, fontsize=8, handletextpad=0.5)
    save(fig, "permutation_null")


def knot_energies(lg):
    k = lg["synthetic_knots"]
    fig, ax = plt.subplots(figsize=(6.0, 2.7), layout="constrained")
    for y, (name, v) in enumerate(k.items()):
        wrong = v["computed_type"] != v["label_in_script"]
        ax.barh(y, v["curvature_energy"], height=0.55, color=ORANGE if wrong else BLUE)
        ax.annotate(f"{v['curvature_energy']:.2f}", (v["curvature_energy"], y), (4, 0),
                    textcoords="offset points", va="center", fontsize=8)
    ax.set_yticks(range(len(k)), [
        f"{n}: labelled {v['label_in_script']}, computed {v['computed_type']}"
        for n, v in k.items()])
    ax.invert_yaxis()
    ax.set(xlabel=r"historical proxy $\int\kappa^2\,ds$ at the script's chosen size", xlim=(0, 43))
    ax.tick_params(axis="y", length=0)
    save(fig, "legacy_knot_energies")


def tables(ms, ct, tp):
    printed = json.loads((ROOT / "data" / "manuscript_reference.json").read_text())["table5_backbones"]
    with (ROOT / "results" / "table5.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdb_id", "n_ca", "gap0_per_angstrom", "gap1_per_angstrom", "tau_rms_per_angstrom", "k1"])
        for p in FIVE:
            v = ms["table5_backbones"][p]
            w.writerow([p, v["n_ca"], *(f"{v[c]:.9f}" for c in ("gap0", "gap1", "tau_rms", "k1"))])
    out = ["# Result tables", "", "Generated by `scripts/make_figures.py` from `results/*.json`. Do not edit.", "",
           "## Backbone spectra (manuscript Table 5)", "",
           "| PDB, chain A | Cα | √λ₀ (Å⁻¹) | √λ₁ (Å⁻¹) | τ rms (Å⁻¹) | k₁ | k₁ printed |",
           "|---|---:|---:|---:|---:|---:|---:|"]
    for p in FIVE:
        v = ms["table5_backbones"][p]
        out.append(f"| {p} | {v['n_ca']} | {v['gap0']:.6f} | {v['gap1']:.6f} | {v['tau_rms']:.6f} "
                   f"| {v['k1']:.6f} | {printed[p][-1]} |")
    out += ["", "## Stability of k₁", "",
            "| PDB | k₁ | 95% range, 0.1 Å noise | 32 cells per residue | null p (√λ₀) | null p (k₁) |",
            "|---|---:|---:|---:|---:|---:|"]
    for p in FIVE:
        v = ct["backbones"][p]
        q, n = v["coordinate_noise"]["0.1"]["k1"], v["permutation_null"]
        out.append(f"| {p} | {n['k1']['observed']:.1f} | {q['p2.5']:.0f}–{q['p97.5']:.0f} "
                   f"| {v['spline_refinement']['32']['k1']:.0f} | {n['gap0']['p_two_sided']:.3f} "
                   f"| {n['k1']['p_two_sided']:.3f} |")
    out += ["", "## Computed topology of all committed structures (chain A)", "",
            "50 random sphere closures each; missing segments are bridged by straight lines.", "",
            "| PDB | Modal type | Share of closures | Breaks bridged | Cα in longest segment | √λ₀ | k₁ |",
            "|---|---|---:|---:|---:|---:|---:|"]
    for p, v in tp["structures"].items():
        m = v["modal_type"]
        out.append(f"| {p} | {m} | {v['closure_distribution'][m]:.0%} | {v['chain_breaks_bridged']} "
                   f"| {v['n_ca_contiguous']} | {v['gap0']:.4f} | {v['k1']:.1f} |")
    (ROOT / "results" / "tables.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("results/tables.md, results/table5.csv")


if __name__ == "__main__":
    ms, ct, tp, lg = map(load, ("manuscript_tables", "controls", "topology", "legacy_audit"))
    refinement(ms, ct)
    replicates(ct)
    permutation(ct)
    knot_energies(lg)
    tables(ms, ct, tp)
