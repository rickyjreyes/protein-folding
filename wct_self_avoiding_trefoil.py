#!/usr/bin/env python3
"""
WCT Self-Avoiding Trefoil Test (CuPy)
====================================

Goal:
    Determine whether a non-trivial knot (trefoil) survives
    curvature-gated holonomy evolution when self-intersection
    is forbidden.

Physics:
    • Curvature confinement
    • Torsion holonomy locking
    • Topological protection via self-avoidance

If WCT is correct:
    • Unknot → vacuum (n = 0)
    • Trefoil → stable n ≠ 0, non-zero energy plateau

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
# Self-avoidance (topological protection)
# ============================================================

def self_avoidance_energy(points, epsilon=1e-2, power=6, cutoff=0.5):
    """
    Short-range repulsive potential to forbid self-intersection.
    """
    E = 0.0
    N = points.shape[0]

    for i in range(N):
        diff = points[i] - points
        r = cp.linalg.norm(diff, axis=1)
        mask = (r > 1e-6) & (r < cutoff)
        E += cp.sum(epsilon / (r[mask]**power))

    return E

# ============================================================
# Energy functional (FULL WCT)
# ============================================================

def energy(points, ds, lam, mu, kappa_c, p,
           eps_repel=1e-2):

    kappa = curvature(points)
    tau = torsion(points)

    kappa_mean = cp.mean(kappa)
    H = holonomy(tau, ds)
    n = winding_number(H)

    # Curvature + torsion
    E_k = cp.sum(kappa**2) * ds
    E_t = lam * cp.sum(tau**2) * ds

    # Curvature-gated holonomy
    activation = cp.tanh((kappa_mean / kappa_c)**2)
    mu_eff = mu * activation
    E_h = mu_eff * (H - 2 * cp.pi * n)**2

    # Self-avoidance
    E_rep = self_avoidance_energy(points, eps_repel)

    return E_k + E_t + E_h + E_rep, H, n, kappa_mean, mu_eff

# ============================================================
# Evolution step
# ============================================================

def evolve(points, ds, lam, mu, kappa_c, p,
           dt=2e-3):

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

    grad = cp.clip(grad, -5.0, 5.0)
    points = points - dt * grad

    return points, float(E0), float(H), int(n), float(kappa_mean), float(mu_eff)

# ============================================================
# Seeds
# ============================================================

def trefoil_seed(N=300, scale=5.0):
    t = cp.linspace(0, 2 * cp.pi, N)
    x = cp.sin(t) + 2 * cp.sin(2 * t)
    y = cp.cos(t) - 2 * cp.cos(2 * t)
    z = -cp.sin(3 * t)
    return scale * cp.stack([x, y, z], axis=1)

def unknot_seed(N=300):
    t = cp.linspace(0, 2 * cp.pi, N)
    return cp.stack([cp.cos(t), cp.sin(t), cp.zeros_like(t)], axis=1)

# ============================================================
# Driver
# ============================================================

def run(curve,
        steps=400,
        lam=0.3,
        mu=10.0,
        kappa_c=0.8,
        p=4):

    points = cp.asarray(curve, dtype=cp.float64)
    ds = cp.mean(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

    print("\n=== SELF-AVOIDING WCT TREFOIL TEST ===")
    print("step | energy | <κ> | μ_eff | holonomy | n | ΔH")
    print("-" * 75)

    for step in range(steps):
        points, E, H, n, km, mu_eff = evolve(
            points, ds, lam, mu, kappa_c, p
        )

        delta = H - 2 * np.pi * n

        if step % 10 == 0:
            print(f"{step:4d} | {E:8.2f} | {km:5.3f} | "
                  f"{mu_eff:6.2f} | {H:8.3f} | {n:2d} | {delta: .2e}")

        # Stability condition
        if step > 100 and abs(delta) < 5e-3:
            print("\nLOCKED STATE DETECTED")
            print(f"  winding n = {n}")
            print(f"  <κ> = {km:.4f}")
            print(f"  μ_eff = {mu_eff:.2f}")
            break

    return cp.asnumpy(points)

# ============================================================
# Main
# ============================================================

if __name__ == "__main__":

    # Choose one
    curve = trefoil_seed()
    # curve = unknot_seed()

    run(curve)
