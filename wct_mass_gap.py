import cupy as cp
import numpy as np

# ============================================================
# WCT PARAMETERS (DO NOT TUNE BETWEEN RUNS)
# ============================================================

N = 128
steps = 6000
dt = 5e-8

alpha = 1.0
beta_uv = 0.02
beta_contact = 0.15

r0 = 1.2
sigma_a = 0.35
sigma_r = 0.15

cp.random.seed(0)

# ============================================================
# HELPERS
# ============================================================

def roll(x, k):
    return cp.roll(x, k, axis=0)

# ============================================================
# ENERGY TERMS
# ============================================================

def curvature(x):
    dx = roll(x, -1) - x
    ddx = roll(x, -1) - 2*x + roll(x, 1)
    cross = cp.linalg.norm(cp.cross(dx, ddx), axis=1)
    denom = cp.linalg.norm(dx, axis=1)**3 + 1e-8
    return cross / denom

def curvature_energy(x):
    k = curvature(x)
    return cp.mean(k**2)

def spectral_uv_energy(x):
    Xk = cp.fft.rfft(x, axis=0)
    k = cp.arange(Xk.shape[0])[:, None]
    return beta_uv * cp.sum((k**6) * cp.abs(Xk)**2)

def contact_energy(x):
    d = cp.linalg.norm(x[:, None, :] - x[None, :, :], axis=2) + 1e-6

    rho = curvature(x)
    rho = rho - cp.mean(rho)

    W = (
        cp.exp(-((d - r0)/sigma_a)**2)
        - 1.5 * cp.exp(-(d/sigma_r)**2)
    )

    return beta_contact * cp.mean((rho[:,None] * rho[None,:]) * W)

def total_energy(x):
    return (
        alpha * curvature_energy(x)
        + spectral_uv_energy(x)
        + contact_energy(x)
    )

# ============================================================
# INITIAL CONDITIONS
# ============================================================

def make_unknot():
    t = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    x = cp.stack([
        cp.cos(t),
        cp.sin(t),
        cp.zeros_like(t)
    ], axis=1)
    x -= cp.mean(x, axis=0)
    return x

def make_trefoil():
    t = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    x = cp.stack([
        (2 + cp.cos(3*t)) * cp.cos(2*t),
        (2 + cp.cos(3*t)) * cp.sin(2*t),
        cp.sin(3*t)
    ], axis=1)
    x /= cp.max(cp.linalg.norm(x, axis=1))
    x -= cp.mean(x, axis=0)
    return x

# ============================================================
# EVOLUTION (FINITE-DIFFERENCE GRADIENT)
# ============================================================

def evolve(label, x):
    print(f"\n=== {label.upper()} TEST ===")
    print("Initial energy:", float(total_energy(x)))

    eps = 1e-5

    for step in range(steps):
        grad = cp.zeros_like(x)

        for j in range(3):
            dx = cp.zeros_like(x)
            dx[:, j] = eps
            grad[:, j] = (
                total_energy(x + dx) - total_energy(x - dx)
            ) / (2 * eps)

        x -= dt * grad
        x -= cp.mean(x, axis=0)

        if step % 500 == 0:
            print(f"step {step:5d} | E = {float(total_energy(x)):.6f}")

    E_final = float(total_energy(x))
    print("Final energy:", E_final)
    return E_final

# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":
    unknot = make_unknot()
    trefoil = make_trefoil()

    E0 = evolve("Unknot", unknot)
    E1 = evolve("Trefoil", trefoil)

    print("\n=== MASS GAP RESULT ===")
    print(f"Unknot energy : {E0:.6f}")
    print(f"Trefoil energy: {E1:.6f}")
    print(f"Gap ΔE        : {E1 - E0:.6f}")
