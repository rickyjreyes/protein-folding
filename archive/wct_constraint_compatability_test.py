import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

N_POINTS = 256
cp.random.seed(0)

# ============================================================
# CONSTRAINT DEFINITIONS
# ============================================================

def spin_defect():
    # fixed π spin obstruction
    return cp.pi

def orientation_constraint(theta):
    """
    Orientation constraint:
    prefers angles separated by 2π/3
    penalizes others
    """
    return cp.cos(3 * theta)

# ============================================================
# MODE WITH TWO CONSTRAINTS
# ============================================================

def mode(theta):
    return {
        "spin": spin_defect(),
        "theta": theta
    }

# ============================================================
# COMPATIBILITY MEASURE (NON-LINEAR)
# ============================================================

def compatibility(modes):
    """
    Global compatibility functional.
    Zero = compatible.
    Nonzero = frustrated.
    """
    spin_sum = cp.sum(cp.array([m["spin"] for m in modes])) % (2*cp.pi)

    thetas = cp.array([m["theta"] for m in modes])
    orient = cp.sum(orientation_constraint(thetas))

    # non-linear coupling
    return cp.abs(spin_sum) + cp.abs(orient)

# ============================================================
# TEST
# ============================================================

def run(N):
    thetas = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    modes = [mode(theta) for theta in thetas]
    return float(compatibility(modes))

def main():
    print("\n=== WCT CONSTRAINT COMPATIBILITY TEST ===\n")

    for N in [1, 2, 3, 4]:
        C = run(N)
        print(f"N = {N}")
        print(f"  Compatibility measure:", round(C, 4))
        print()

    print("Interpretation:")
    print("- Near zero → compatible composite")
    print("- Large value → frustrated\n")

if __name__ == "__main__":
    main()
