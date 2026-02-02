import cupy as cp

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

def arc_length(points):
    return cp.mean(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

# ============================================================
# Seeds
# ============================================================

def linked_loops(N=300, R=6.0, sep=3.5):
    t = cp.linspace(0, 2 * cp.pi, N)

    # Loop A (xy plane)
    A = cp.stack([
        R * cp.cos(t),
        R * cp.sin(t),
        cp.zeros_like(t)
    ], axis=1)

    # Loop B (xz plane, shifted)
    B = cp.stack([
        R * cp.cos(t),
        cp.zeros_like(t),
        R * cp.sin(t) + sep
    ], axis=1)

    return A, B

# ============================================================
# Holonomy
# ============================================================

def holonomy(points, ds):
    tau = torsion(points)
    return cp.sum(tau) * ds

def nearest_winding(H):
    return cp.round(H / (2 * cp.pi))

# ============================================================
# Energies
# ============================================================

def self_energy(points, ds, lam, mu):
    k = curvature(points)
    tau = torsion(points)
    H = holonomy(points, ds)
    n = nearest_winding(H)

    E_k = cp.sum(k**2) * ds
    E_t = lam * cp.sum(tau**2) * ds
    E_h = mu * (H - 2 * cp.pi * n)**2

    return E_k + E_t + E_h, H, n

def mutual_repulsion(A, B, eps=0.5):
    diff = A[:, None, :] - B[None, :, :]
    dist = cp.linalg.norm(diff, axis=-1) + 1e-6
    return cp.sum(cp.exp(-dist / eps))

# ============================================================
# Gradient (finite difference, stable)
# ============================================================

def gradient(points, energy_fn, eps=1e-4):
    grad = cp.zeros_like(points)
    base = energy_fn(points)

    for i in range(points.shape[0]):
        for j in range(3):
            shift = cp.zeros_like(points)
            shift[i, j] = eps
            grad[i, j] = (energy_fn(points + shift) - base) / eps

    return grad

# ============================================================
# Evolution
# ============================================================

def evolve_two_loops(A, B,
                     steps=300,
                     dt=5e-4,
                     lam=0.2,
                     mu_base=20.0,
                     mu_max=800.0,
                     kappa_c=1.5):

    dsA = arc_length(A)
    dsB = arc_length(B)

    print("\n=== TWO-LOOP WCT EVOLUTION ===")
    print("step | energy | H_A | n_A | H_B | n_B")

    for step in range(steps):

        # curvature-gated stiffness
        kA = cp.mean(curvature(A))
        kB = cp.mean(curvature(B))
        k_mean = 0.5 * (kA + kB)

        activation = cp.tanh((k_mean / kappa_c)**2)
        mu_eff = mu_base + (mu_max - mu_base) * activation

        def EA(X):
            return self_energy(X, dsA, lam, mu_eff)[0]

        def EB(X):
            return self_energy(X, dsB, lam, mu_eff)[0]

        gradA = gradient(A, EA)
        gradB = gradient(B, EB)

        # mutual confinement
        rep = mutual_repulsion(A, B)
        A -= dt * (gradA + 0.02 * rep)
        B -= dt * (gradB + 0.02 * rep)

        if step % 20 == 0:
            EA_val, HA, nA = self_energy(A, dsA, lam, mu_eff)
            EB_val, HB, nB = self_energy(B, dsB, lam, mu_eff)
            print(f"{step:4d} | {(EA_val+EB_val):7.2f} | {HA:6.2f} | {int(nA):2d} | {HB:6.2f} | {int(nB):2d}")

    return A, B

# ============================================================
# Run
# ============================================================

if __name__ == "__main__":
    A, B = linked_loops()
    A, B = evolve_two_loops(A, B)
