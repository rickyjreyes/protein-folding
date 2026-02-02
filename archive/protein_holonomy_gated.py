#!/usr/bin/env python3
"""
WCT Curvature–Holonomy Evolution with Curvature-Gated Confinement
===============================================================

Key addition:
    μ_eff = μ * (⟨κ⟩ / κ_c)^p

Below κ_c  → spectrum (proteins / quarks / turbulence)
Above κ_c  → holonomy locks (leptons / particles)

Author: Ricky Reyes
"""

import cupy as cp
import numpy as np

# ============================================================
# Geometry
# ============================================================

def curvature(points):
    d1 = cp.gradient(points, axis=0)
    d2 = cp.gradient(d1, axis=0)
    num = cp.linalg.norm(cp.cross(d1, d2), axis=1)
    den = cp.linalg.norm(d1, axis=1)**3 + 1e-12
    return num / den

def torsion(points):
    d1 = cp.gradient(points, axis=0)
    d2 = cp.gradient(d1, axis=0)
    d3 = cp.gradient(d2, axis=0)

    num = cp.sum(cp.cross(d1, d2) * d3, axis=1)
    den = cp.linalg.norm(cp.cross(d1, d2), axis=1)**2 + 1e-12
    return num / den

# ============================================================
# Holonomy
# ============================================================

def holonomy(tau, ds):
    return cp.sum(tau) * ds

def winding_number(H):
    return cp.round(H / (2 * cp.pi))

# ============================================================
# Energy with curvature-gated holonomy
# ============================================================

def energy(points, ds, lam, mu, kappa_c, p):
    kappa = curvature(points)
    tau = torsion(points)

    kappa_mean = cp.mean(kappa)
    H = holonomy(tau, ds)
    n = winding_number(H)

    # --- Core energies ---
    E_k = cp.sum(kappa**2) * ds
    E_t = lam * cp.sum(tau**2) * ds

    # --- Curvature-gated confinement ---
    gate = (kappa_mean / kappa_c)**p
    mu_eff = mu * gate

    E_h = mu_eff * (H - 2 * cp.pi * n)**2

    return E_k + E_t + E_h, H, n, kappa_mean, mu_eff

# ============================================================
# Evolution step
# ============================================================

def evolve(points, ds, lam, mu, kappa_c, p, dt):
    E0, H, n, kappa_mean, mu_eff = energy(
        points, ds, lam, mu, kappa_c, p
    )

    grad = cp.zeros_like(points)
    eps = 5e-4

    for i in range(points.shape[0]):
        for j in range(3):
            shift = cp.zeros_like(points)
            shift[i, j] = eps
            E1, *_ = energy(points + shift, ds, lam, mu, kappa_c, p)
            grad[i, j] = (E1 - E0) / eps

    grad = cp.clip(grad, -10.0, 10.0)
    points = points - dt * grad

    return points, float(E0), float(H), int(n), float(kappa_mean), float(mu_eff)

# ============================================================
# Driver
# ============================================================

def run_wct(initial_curve,
            steps=300,
            lam=0.3,
            mu=5.0,
            kappa_c=0.35,
            p=4,
            dt=5e-3):

    points = cp.asarray(initial_curve, dtype=cp.float64)
    ds = cp.mean(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

    print("\n=== WCT CURVATURE–GATED HOLONOMY EVOLUTION ===")
    print("step | energy | <κ> | μ_eff | holonomy | n | ΔH")
    print("-" * 70)

    for step in range(steps):
        points, E, H, n, kappa_mean, mu_eff = evolve(
            points, ds, lam, mu, kappa_c, p, dt
        )

        delta = H - 2 * np.pi * n

        if step % 10 == 0:
            print(f"{step:4d} | {E:7.2f} | {kappa_mean:5.3f} | "
                  f"{mu_eff:6.2f} | {H:8.3f} | {n:2d} | {delta: .2e}")

        # Saturation condition
        if step > 40 and abs(delta) < 5e-3 and mu_eff > mu:
            print(f"\nSATURATED at step {step}")
            print(f"  winding n = {n}")
            print(f"  <κ> = {kappa_mean:.4f}")
            print(f"  μ_eff = {mu_eff:.2f}")
            break

    return cp.asnumpy(points)

# ============================================================
# Seeds
# ============================================================

def electron_seed(N=300):
    t = cp.linspace(0, 8 * cp.pi, N)
    return cp.stack([
        cp.cos(t),
        cp.sin(t),
        0.25 * t
    ], axis=1)

def muon_seed(N=350):
    t = cp.linspace(0, 10 * cp.pi, N)
    return cp.stack([
        (1 + 0.25 * cp.cos(5 * t)) * cp.cos(t),
        (1 + 0.25 * cp.cos(5 * t)) * cp.sin(t),
        t
    ], axis=1)

def quark_seed(N=300):
    t = cp.linspace(0, 2 * cp.pi, N)
    return cp.stack([
        cp.sin(t),
        cp.sin(2 * t),
        cp.sin(3 * t)
    ], axis=1)

# ============================================================
# Main
# ============================================================

if __name__ == "__main__":

    # Choose ONE
    curve = electron_seed()
    # curve = muon_seed()
    # curve = quark_seed()

    run_wct(
        curve,
        steps=400,
        lam=0.3,
        mu=5.0,
        kappa_c=0.35,   # critical curvature
        p=4,            # sharpness of transition
        dt=5e-3
    )
