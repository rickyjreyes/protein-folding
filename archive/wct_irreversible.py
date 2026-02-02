import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

N = 256
STEPS = 4000
DT = 5e-4
EPS = 1e-2

cp.random.seed(0)

# ============================================================
# GEOMETRY
# ============================================================

def make_loop():
    t = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    return cp.stack([
        cp.cos(t),
        cp.sin(t),
        cp.zeros_like(t)
    ], axis=1)

def triplet():
    return (
        make_loop()
        + cp.roll(make_loop(), N//3, axis=0)
        + cp.roll(make_loop(), 2*N//3, axis=0)
    )

def trefoil():
    t = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    return cp.stack([
        (2 + cp.cos(3*t)) * cp.cos(2*t),
        (2 + cp.cos(3*t)) * cp.sin(2*t),
        cp.sin(3*t)
    ], axis=1)

# ============================================================
# IRREVERSIBLE CURVATURE FLOW
# ============================================================

def relax(x, steps=STEPS, dt=DT):
    for _ in range(steps):
        dx = cp.roll(x,-1,0) - x
        ddx = cp.roll(x,-1,0) - 2*x + cp.roll(x,1,0)
        grad = cp.cross(dx, ddx)
        grad = cp.clip(grad, -5, 5)
        x -= dt * grad
        x -= cp.mean(x, axis=0)
    return x

# ============================================================
# RETURNABILITY TEST
# ============================================================

def returnability(x0):
    x = relax(x0.copy())
    dist = cp.linalg.norm(x - x0) / cp.linalg.norm(x0)
    return float(dist)

# ============================================================
# MAIN
# ============================================================

def main():
    print("\n=== IRREVERSIBILITY vs TOPOLOGY TEST ===\n")

    loop = make_loop()
    tri  = triplet()
    knot = trefoil()

    d_loop = returnability(loop)
    d_tri  = returnability(tri)
    d_knot = returnability(knot)

    print("Return distance (normalized):")
    print(f"Unknot   : {d_loop:.4e}")
    print(f"Triplet  : {d_tri:.4e}")
    print(f"Trefoil  : {d_knot:.4e}")
    print()

    print("Interpretation:")
    print("- Small distance → reversible under irreversible flow")
    print("- Large distance → irreversible obstruction\n")

if __name__ == "__main__":
    main()
