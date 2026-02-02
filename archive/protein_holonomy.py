#!/usr/bin/env python3
import cupy as cp
import numpy as np

# ============================================================
# Geometry utilities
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

def nearest_integer_winding(H):
    return cp.round(H / (2 * cp.pi))

# ============================================================
# Energy functional (WCT core)
# ============================================================

def energy(points, ds, lam, mu):
    kappa = curvature(points)
    tau = torsion(points)

    H = holonomy(tau, ds)
    n = nearest_integer_winding(H)

    E_k = cp.sum(kappa**2) * ds
    E_t = lam * cp.sum(tau**2) * ds
    E_h = mu * (H - 2 * cp.pi * n)**2

    return E_k + E_t + E_h, H, n

# ============================================================
# Evolution step (finite-difference gradient)
# ============================================================

def evolve(points, ds, lam=0.3, mu=5.0, dt=5e-3):
    E0, H, n = energy(points, ds, lam, mu)
    grad = cp.zeros_like(points)

    eps = 5e-4

    for i in range(points.shape[0]):
        for j in range(3):
            shift = cp.zeros_like(points)
            shift[i, j] = eps
            E1, _, _ = energy(points + shift, ds, lam, mu)
            grad[i, j] = (E1 - E0) / eps

    # Stabilization
    grad = cp.clip(grad, -10.0, 10.0)
    points = points - dt * grad

    return points, float(E0), float(H), int(n)

# ============================================================
# Simulation driver
# ============================================================

def run_wct(initial_curve, steps=300, lam=0.3, mu=5.0):
    points = cp.asarray(initial_curve, dtype=cp.float64)
    ds = cp.mean(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

    history = []

    print("\n=== WCT CURVATURE–HOLONOMY EVOLUTION ===")
    print("step | energy      | holonomy    | n | ΔH")
    print("-" * 50)

    for step in range(steps):
        points, E, H, n = evolve(points, ds, lam, mu)

        delta = H - 2 * np.pi * n
        history.append((step, E, H, n, delta))

        if step % 10 == 0:
            print(f"{step:4d} | {E:10.4f} | {H:10.4f} | {n:2d} | {delta: .3e}")

        if step > 30 and abs(delta) < 5e-3:
            print(f"\nSATURATED at step {step} → winding n = {n}")
            break

    return cp.asnumpy(points), history

# ============================================================
# Initial conditions
# ============================================================

def photon_seed(N=200):
    x = cp.linspace(0, 100, N)
    return cp.stack([x, cp.zeros(N), cp.zeros(N)], axis=1)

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

    # Choose ONE seed at a time
    curve = electron_seed()
    # curve = photon_seed()
    # curve = muon_seed()
    # curve = quark_seed()

    final_curve, history = run_wct(
        curve,
        steps=300,
        lam=0.3,
        mu=5.0
    )

    print("\nFinal state:")
    print("  Energy   :", history[-1][1])
    print("  Holonomy :", history[-1][2])
    print("  Winding  :", history[-1][3])
