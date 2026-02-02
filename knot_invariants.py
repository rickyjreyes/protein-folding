import cupy as cp

# ============================================================
# Utility functions
# ============================================================

def close_curve(points):
    """Ensure curve is closed."""
    if cp.linalg.norm(points[0] - points[-1]) > 1e-6:
        points = cp.vstack([points, points[0]])
    return points

def arc_length(points):
    return cp.sum(cp.linalg.norm(cp.diff(points, axis=0), axis=1))

# ============================================================
# Differential geometry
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
# Topological invariants
# ============================================================

def writhe(points, skip=3, eps=1e-12):
    """
    Numerical writhe (Gauss integral)
    """
    points = close_curve(points)
    dγ = points[1:] - points[:-1]
    N = len(dγ)

    Wr = 0.0
    for i in range(N):
        ri = points[i]
        dgi = dγ[i]
        for j in range(i + skip, N):
            rj = points[j]
            dgj = dγ[j]
            R = ri - rj
            Rn = cp.linalg.norm(R) + eps
            Wr += cp.dot(cp.cross(dgi, dgj), R) / (Rn**3)

    return Wr / (4 * cp.pi)

def twist(points):
    """
    Twist = integral of torsion
    """
    tau = torsion(points)
    ds = arc_length(points) / len(points)
    return cp.sum(tau) * ds / (2 * cp.pi)

def holonomy(points):
    """
    Phase holonomy from torsion
    """
    tau = torsion(points)
    ds = arc_length(points) / len(points)
    return cp.sum(tau) * ds

def linking_number(curve1, curve2, eps=1e-12):
    """
    Gauss linking integral for two curves
    """
    curve1 = close_curve(curve1)
    curve2 = close_curve(curve2)

    d1 = curve1[1:] - curve1[:-1]
    d2 = curve2[1:] - curve2[:-1]

    Lk = 0.0
    for i in range(len(d1)):
        for j in range(len(d2)):
            R = curve1[i] - curve2[j]
            Rn = cp.linalg.norm(R) + eps
            Lk += cp.dot(cp.cross(d1[i], d2[j]), R) / (Rn**3)

    return Lk / (4 * cp.pi)

# ============================================================
# Curve generators
# ============================================================

def circle(N=400, R=5.0):
    t = cp.linspace(0, 2 * cp.pi, N)
    x = R * cp.cos(t)
    y = R * cp.sin(t)
    z = cp.zeros_like(t)
    return cp.stack([x, y, z], axis=1)

def trefoil(N=600, scale=3.0):
    t = cp.linspace(0, 2 * cp.pi, N)
    x = cp.sin(t) + 2 * cp.sin(2 * t)
    y = cp.cos(t) - 2 * cp.cos(2 * t)
    z = -cp.sin(3 * t)
    return scale * cp.stack([x, y, z], axis=1)

def hopf_link(N=400, R=4.0, d=2.0):
    t = cp.linspace(0, 2 * cp.pi, N)

    c1 = cp.stack([
        R * cp.cos(t),
        R * cp.sin(t),
        cp.zeros_like(t)
    ], axis=1)

    c2 = cp.stack([
        R * cp.cos(t),
        cp.zeros_like(t),
        R * cp.sin(t) + d
    ], axis=1)

    return c1, c2

# ============================================================
# Demonstration / sanity check
# ============================================================

if __name__ == "__main__":
    print("\n=== NUMERICAL KNOT INVARIANTS (CuPy) ===\n")

    # Unknot
    unknot = circle()
    Wr_u = writhe(unknot)
    Tw_u = twist(unknot)
    Q_u  = Wr_u + Tw_u

    print("Unknot (circle)")
    print(f"  Writhe   : {Wr_u:.6f}")
    print(f"  Twist    : {Tw_u:.6f}")
    print(f"  Q = Wr+Tw: {Q_u:.6f}\n")

    # Trefoil
    knot = trefoil()
    Wr_k = writhe(knot)
    Tw_k = twist(knot)
    Q_k  = Wr_k + Tw_k

    print("Trefoil knot")
    print(f"  Writhe   : {Wr_k:.6f}")
    print(f"  Twist    : {Tw_k:.6f}")
    print(f"  Q = Wr+Tw: {Q_k:.6f}\n")

    # Hopf link
    c1, c2 = hopf_link()
    Lk = linking_number(c1, c2)

    print("Hopf link")
    print(f"  Linking number: {Lk:.6f}\n")
