#!/usr/bin/env python3
"""Reproduce every reported number from the committed inputs (offline, CPU).

    python scripts/reproduce.py                 rerun everything, rewrite results/
    python scripts/reproduce.py --check         rerun and compare with results/
    python scripts/reproduce.py manuscript      one stage: manuscript|controls|topology|legacy

Comparison tolerance: relative 1e-6 (absolute 1e-9). Quantities whose name ends in
``_roundoff`` are floating-point noise; they are only required to stay below 1e-9.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]
from wct_protein import backbone, controls, curves, knots, pdb  # noqa: E402

RESULTS = ROOT / "results"
FIVE = ("1CRN", "1UBQ", "1J85", "1Z3H", "1XD3")
FRAMES = {
    "equal_triad": (2 / 3, 2 / 3),
    "tangent_only": (1, 0),
    "normal_only": (1, 1),
    "binormal_only": (0, 1),
}


def segment(pid, chain="A", model=None):
    return pdb.longest_segment(pdb.read_ca(pdb.structure_path(pid), chain, model))


def matches(value, printed):
    digits = len(printed.partition(".")[2])
    return bool(abs(value - float(printed)) <= 0.5 * 10**-digits * (1 + 1e-6))


def manuscript():
    ref = json.loads((ROOT / "data" / "manuscript_reference.json").read_text())
    k1 = backbone.winding_frequency
    t2 = {}
    for b, printed in ref["table2_planar_curves"].items():
        g, _ = curves.solve_closed_curve(curves.ellipse(float(b), 2048), cutoff=1)
        t2[b] = {"gaps": list(g), "agrees": all(map(matches, g, printed))}

    def pair(n, size=1.0, weights=(2 / 3, 2 / 3)):
        x, rx = curves.solve_closed_curve(curves.torus_knot(2, 3, n), size, 5, weights)
        y, ry = curves.solve_closed_curve(curves.torus_knot(3, 4, n), size, 7, weights)
        return [x[0], y[0], k1(x[0], y[0])], max(rx, ry)

    t3 = {}
    for n, printed in ref["table3_knot_refinement"].items():
        v, r = pair(int(n))
        w, _ = pair(int(n), 10.0)
        t3[n] = {
            "gap_23": v[0], "gap_34": v[1], "k1": v[2],
            "eigen_residual_roundoff": r,
            "k1_change_at_10x_roundoff": abs(v[2] - w[2]),
            "agrees": all(map(matches, v, printed)),
        }
    t4 = {}
    for name, printed in ref["table4_frame_weights"].items():
        v, _ = pair(2048, weights=FRAMES[name])
        t4[name] = {"values": v, "agrees": all(map(matches, v, printed))}
    t5 = {}
    for pid, printed in ref["table5_backbones"].items():
        x = segment(pid)
        s, s10 = backbone.spectrum(x), backbone.spectrum(10 * x)
        dense = backbone.spectrum_dense(x)
        t5[pid] = {
            "n_ca": s.n_sites, "gap0": s.gaps[0], "gap1": s.gaps[1],
            "tau_rms": s.tau_rms, "k1": s.k1,
            "scaling_error_at_10x_roundoff": np.max(np.abs(10 * s10.gaps / s.gaps - 1)),
            "independent_solver_difference_roundoff": np.max(np.abs(dense / s.gaps - 1)),
            "agrees": s.n_sites == int(printed[0])
            and all(map(matches, (s.gaps[0], s.tau_rms, s.k1), printed[1:])),
        }
    circle = np.sqrt([2 / 3, 5 / 3, 5 / 3])
    return {
        "table2_planar_curves": t2,
        "circle_max_abs_error": np.max(np.abs(np.array(t2["1"]["gaps"]) - circle)),
        "table3_knot_refinement": t3,
        "table4_frame_weights": t4,
        "table5_backbones": t5,
        "all_printed_values_agree": all(
            row["agrees"] for t in (t2, t3, t4, t5) for row in t.values()
        ),
    }


def control_analyses():
    out = {"backbones": {}}
    for i, pid in enumerate(FIVE):
        x = segment(pid)
        out["backbones"][pid] = {
            "invariance": controls.invariance(x, seed=i),
            "bounds": controls.potential_bounds(x),
            "frame_weights": {
                n: dict(zip(("gap0", "k1"), controls.stat(x, w))) for n, w in FRAMES.items()
            },
            "coordinate_noise": {
                str(s): controls.noise(x, s, 400, seed=100 + i) for s in (0.05, 0.1, 0.3)
            },
            "permutation_null": controls.permutation_null(x, 2000, seed=200 + i),
            "terminal_trim": controls.trim(x, (0, 2, 5, 10)),
            "spline_refinement": controls.spline_refinement(x),
            "modes": controls.localisation(x),
            "attractive_minus_kappa2_over_4_lambda0": controls.attractive_ground(x),
        }
    out["isospectral_folds"] = {p: controls.isospectral_folds(segment(p)) for p in ("1CRN", "1UBQ", "1J85")}
    rep = {}
    for pid, chains in {"1Z3H": "AB", "1XD3": "AC", "3MLG": "AB", "4LRV": "ABCDEFGHIJKLMNOP"}.items():
        rows = {}
        for c in chains:
            x = segment(pid, c)
            g, k = controls.stat(x)
            rows[c] = {"n_ca": len(x), "gap0": g, "k1": k}
        rep[pid] = rows
    out["crystallographic_copies"] = rep
    same = [v for v in rep["4LRV"].values() if v["n_ca"] == 72]
    out["copies_4LRV_72_residue_summary"] = controls.describe([(v["gap0"], v["k1"]) for v in same])
    nmr = [controls.stat(segment("2PTL", model=m)) for m in range(1, 22)]
    out["nmr_models_2PTL"] = controls.describe(nmr)
    return out


def topology():
    """Computed knot types and the corrected E/L comparison for all 12 structures."""
    import legacy_cpu

    legacy = legacy_cpu.load("archive/wct_protein_spectral.py")
    out = {}
    for i, pid in enumerate(sorted(pdb.load_manifest()["structures"])):
        path = pdb.structure_path(pid)
        full = pdb.read_ca(path)
        dist = knots.closure_distribution(full, 50, seed=i)
        seg = pdb.longest_segment(full)
        g, k = controls.stat(seg)
        energy, length = legacy_final(legacy, seg)
        out[pid] = {
            "closure_distribution": dist,
            "modal_type": next(iter(dist)),
            "chain_breaks_bridged": len(pdb.split_contiguous(full)) - 1,
            "n_ca_contiguous": len(seg),
            "gap0": g, "k1": k,
            "legacy_energy_per_length": energy / length,
        }
    knotted = [v["legacy_energy_per_length"] for v in out.values() if v["modal_type"] != "0_1"]
    plain = [v["legacy_energy_per_length"] for v in out.values() if v["modal_type"] == "0_1"]
    return {
        "structures": out,
        "knotted_vs_unknotted_energy_per_length": controls.exact_rank_test(knotted, plain),
    }


def legacy_final(module, x, steps=3000, dt=5e-7):
    loop = module.SpectralLoop(np.vstack([x, x[:1]]))
    for _ in range(steps):
        loop.step(dt)
    return float(loop.curvature_energy()), float(loop.length())


def legacy():
    """Rerun the historical headline results and record what they establish."""
    import csv

    import legacy_cpu

    out = {}
    spectral = legacy_cpu.load("archive/wct_protein_spectral.py")
    rows = {}
    for r in csv.DictReader((ROOT / "wct_results.csv").open()):
        x = np.asarray(spectral.load_ca_trace(pdb.structure_path(r["PDB"][:4])))
        e0 = spectral.SpectralLoop(np.vstack([x, x[:1]]))
        e, length = legacy_final(spectral, x)
        rows[r["PDB"][:4]] = {
            "label_in_csv": r["Topology"],
            "initial_energy": float(e0.curvature_energy()),
            "final_energy": e, "final_length": length, "energy_per_length": e / length,
            "ca_atoms_read_all_chains": len(x),
            "max_relative_difference_from_csv_roundoff": max(
                abs(e / float(r["FinalEnergy"]) - 1), abs(length / float(r["FinalLength"]) - 1)
            ),
        }
    out["wct_results_csv"] = rows

    ks = legacy_cpu.load("wct_knot_spectrum.py", "legacy_knots")
    table = {}
    for name, fn, label in (
        ("unknot", ks.unknot, "0_1"), ("trefoil", ks.trefoil_knot, "3_1"),
        ("figure-8", ks.figure_eight_knot, "4_1"), ("cinquefoil", ks.cinquefoil_knot, "5_1"),
        ("three-twist", ks.three_twist_knot, "5_2"),
    ):
        x = fn(400)
        final, _ = ks.evolve_curvature_flow(x, steps=300, dt=5e-5)
        table[name] = {
            "label_in_script": label,
            "computed_type": knots.identify(x),
            "curvature_energy": float(ks.wct_mass_proxy(x)),
            "curvature_energy_at_double_size": float(ks.wct_mass_proxy(2 * x)),
            "curvature_energy_times_length": float(ks.wct_mass_proxy(x) * ks.arc_length(x)),
            "writhe": float(ks.writhe_gauss(x)),
            "max_vertex_displacement_in_flow": float(np.linalg.norm(final - x, axis=1).max()),
            "in_results_summary_table": name != "three-twist",
        }
    out["synthetic_knots"] = table

    flow = legacy_cpu.load("wct_topology_flow.py", "legacy_flow")
    knot = np.asarray(flow.trefoil())
    out["topology_flow"] = {
        "max_abs_returned_gradient_roundoff": float(np.abs(flow.energy_gradient(knot)).max()),
        "note": "bulk-translation derivative, proved identically zero in Lean",
    }

    link = legacy_cpu.load("wct_linking_analysis.py", "legacy_link")
    a, b = link.hopf_link_torus(200)
    out["linking"] = {
        "hopf_link": float(link.linking_number(*link.hopf_link(200))),
        "hopf_link_torus": float(link.linking_number(a, b)),
        "hopf_link_torus_minimum_distance_roundoff": float(
            np.linalg.norm(a[:, None] - b[None], axis=2).min()
        ),
        "note": "hopf_link_torus curves intersect, so its value near 1/2 is not a linking number",
    }

    data = json.loads((ROOT / "wct_protein_analysis_v2" / "metrics_data_v2.json").read_text())
    valid = np.array([d["mass_proxy_quadratic"] for d in data if d["is_valid"]])
    v2 = legacy_cpu.load("archive/protein_topology_wct_v2.py", "legacy_v2")
    rng = np.random.default_rng(0)
    logs = np.log(valid)
    null = [
        int(v2.fit_gmm_with_bic(rng.lognormal(logs.mean(), logs.std(), len(valid)))["optimal_k"])
        for _ in range(40)
    ]
    out["synthetic_74_curves"] = {
        "all_identifiers_synthetic": all(
            d["pdb_id"].split("_")[0] in {"ALPHA", "BETA", "COILED", "TREFOIL", "FIG8", "RANDOM"}
            for d in data
        ),
        "n_total": len(data), "n_valid": len(valid),
        "mean": float(valid.mean()), "sd": float(valid.std()),
        "platform_sensitive": {
            "gmm_bic_components": int(v2.fit_gmm_with_bic(valid)["optimal_k"]),
            "null_fraction_selecting_2_or_more": float(np.mean(np.array(null) > 1)),
            "null_component_counts": null,
        },
        "null": "40 single-lognormal (unimodal) samples matched in log-mean, log-SD and size",
    }
    return out


STAGES = {
    "manuscript": ("manuscript_tables.json", manuscript),
    "controls": ("controls.json", control_analyses),
    "topology": ("topology.json", topology),
    "legacy": ("legacy_audit.json", legacy),
}


def plain(o):
    if isinstance(o, dict):
        return {str(k): plain(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [plain(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    return float(o) if isinstance(o, np.floating) else o


def differences(new, old, path="", key=""):
    if key == "platform_sensitive":
        return []
    if isinstance(new, dict) and isinstance(old, dict):
        if new.keys() != old.keys():
            return [f"{path}: keys differ"]
        return [d for k in new for d in differences(new[k], old[k], f"{path}/{k}", k)]
    if isinstance(new, list) and isinstance(old, list):
        if len(new) != len(old):
            return [f"{path}: length {len(new)} vs {len(old)}"]
        return [d for i, (a, b) in enumerate(zip(new, old)) for d in differences(a, b, f"{path}[{i}]", key)]
    if key.endswith("_roundoff"):
        return [] if new < 1e-9 else [f"{path}: {new} is not round-off"]
    if isinstance(new, float) and isinstance(old, (int, float)):
        return [] if math.isclose(new, old, rel_tol=1e-6, abs_tol=1e-9) else [f"{path}: {new} vs {old}"]
    return [] if new == old else [f"{path}: {new!r} vs {old!r}"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", nargs="?", choices=[*STAGES, "all"], default="all")
    ap.add_argument("--check", action="store_true", help="compare with committed results")
    args = ap.parse_args()
    RESULTS.mkdir(exist_ok=True)
    failed = False
    for name in STAGES if args.stage == "all" else [args.stage]:
        filename, fn = STAGES[name]
        new, path = plain(fn()), RESULTS / filename
        if args.check:
            diff = differences(new, json.loads(path.read_text()))
            failed |= bool(diff)
            print(f"{name}: {'OK' if not diff else f'{len(diff)} difference(s)'}")
            for d in diff[:20]:
                print("   ", d)
        else:
            path.write_text(json.dumps(new, indent=1) + "\n", encoding="utf-8")
            print(f"{name}: wrote results/{filename}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
