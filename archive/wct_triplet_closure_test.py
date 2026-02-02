import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

N_POINTS = 512
STEPS = 1          # one loop is sufficient
cp.random.seed(0)

# ============================================================
# GEOMETRY (CLOSED LOOP)
# ============================================================

def make_loop():
    s = cp.linspace(0, 2*cp.pi, N_POINTS, endpoint=False)
    x = cp.stack([
        cp.cos(s),
        cp.sin(s),
        cp.zeros_like(s)
    ], axis=1)
    return x, s

# ============================================================
# SPINOR TRANSPORT
# ============================================================

def spin_transport(s, phi):
    """
    Spinorial transport:
    phase advances at half the geometric rate.
    """
    ds = cp.diff(s, append=s[:1] + 2*cp.pi)
    phi += 0.5 * ds
    return phi

# ============================================================
# SPIN HOLONOMY DEFECT
# ============================================================

def spin_holonomy(phi):
    """
    Frame mismatch after one geometric loop.
    Geometry closes at 2π, spin closes at 4π.
    Residual π indicates obstruction.
    """
    return float((phi[-1] - phi[0]) - cp.pi)

# ============================================================
# COMPOSITE BUILDER
# ============================================================

def composite(N):
    phases = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    _, s = make_loop()

    phis = []
    for p in phases:
        phi = cp.zeros(N_POINTS) + p
        for _ in range(STEPS):
            phi = spin_transport(s, phi)
        phis.append(phi)

    return phis

# ============================================================
# EXPERIMENT
# ============================================================

def run(N):
    phis = composite(N)

    local = cp.array([spin_holonomy(phi) for phi in phis])
    global_defect = float(cp.sum(local))

    return local.get(), global_defect

def main():
    print("\n=== WCT SPIN-HOLONOMY TEST (CORRECTED) ===\n")

    for N in [1, 2, 3, 4]:
        local, global_def = run(N)
        print(f"N = {N}")
        print(f"  Local spin-holonomy ΔΦᵢ:", np.round(local, 4))
        print(f"  ΣΔΦ:", round(global_def, 4))
        print()

    print("Interpretation:")
    print("- Nonzero ΔΦᵢ → spinorial obstruction")
    print("- Valid composite iff ΣΔΦ ≈ 0 (multiple of 2π)\n")

if __name__ == "__main__":
    main()
