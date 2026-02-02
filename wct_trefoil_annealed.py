import cupy as cp
import numpy as np

# ============================================================
# Utilities
# ============================================================

def normalize(v):
    return v / (cp.linalg.norm(v, axis=1, keepdims=True) + 1e-12)

def arc_length(points):
    return cp.sum(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

def curvature(points):
    d1 = cp.gradient(points, axis=0)
    d2 = cp.gradient(d1, axis=0)
    num = cp.linalg.norm(cp.cross(d1, d2), axis=1)
    den = cp.linalg.norm(d1, axis=1)**3 + 1e-12
    return num / den

# ============================================================
# Energy terms
# ============================================================

def curvature_energy(points):
    k = curvature(points)
    ds = cp.mean(cp.linalg.norm(cp.diff(points, axis=0), axis=1))
    return cp.sum(k**2) * ds

def length_penalty(points, L0, nu):
    L = arc_length(points)
    return nu * (L - L0)**2

def total_energy(points, L0, nu):
    return curvature_energy(points) + length_penalty(points, L0, nu)

# ============================================================
# Self-avoidance (soft, local)
# ============================================================

def self_avoidance(points, eps=0.1):
    N = points.shape[0]
    V = 0.0
    for i in range(N):
        diff = points[i] - points
        r = cp.linalg.norm(diff, axis=1)
        mask = (r > 0) & (r < eps)
        V += cp.sum((eps - r[mask])**2)
    return V

# ============================================================
# Trefoil seed (topologically protected)
# ============================================================

def trefoil_seed(N=400, scale=4.0):
    t = cp.linspace(0, 2 * cp.pi, N)
    x = cp.sin(t) + 2 * cp.sin(2 * t)
    y = cp.cos(t) - 2 * cp.cos(2 * t)
    z = -cp.sin(3 * t)
    return scale * cp.stack([x, y, z], axis=1)

# ============================================================
# Evolution step (gradient + noise)
# ============================================================

def evolve(points, L0, nu, dt, T):
    E0 = total_energy(points, L0, nu)
    grad = cp.zeros_like(points)
    eps = 1e-4

    # finite-difference gradient
    for i in range(points.shape[0]):
        for j in range(3):
            shift = cp.zeros_like(points)
            shift[i, j] = eps
            E1 = total_energy(points + shift, L0, nu)
            grad[i, j] = (E1 - E0) / eps

    # gradient descent
    points -= dt * grad

    # stochastic exploration (annealed)
    if T > 0:
        noise = cp.random.normal(0, cp.sqrt(T), points.shape)
        points += noise

    return points, E0

# ============================================================
# Main experiment
# ============================================================

def run():
    cp.random.seed(0)

    points = trefoil_seed()
    L0 = arc_length(points)
    nu = 10.0          # length stiffness
    dt = 5e-4
    T0 = 1e-2          # initial temperature
    steps = 300

    print("\n=== WCT TREFOIL (LENGTH + ANNEALING) ===")
    print(f"Initial energy: {float(total_energy(points, L0, nu)):.6f}")
    print("step | energy | <κ> | L | T")
    print("-" * 60)

    for step in range(steps):
        T = T0 * (1 - step / steps)   # linear annealing
        points, E = evolve(points, L0, nu, dt, T)
        if step % 25 == 0:
            k = curvature(points)
            L = arc_length(points)
            print(f"{step:4d} | {float(E):7.3f} | {float(cp.mean(k)):.4f} | {float(L):6.2f} | {T:.2e}")

    print(f"\nFinal energy: {float(total_energy(points, L0, nu)):.6f}")
    return points

# ============================================================
if __name__ == "__main__":
    run()
