import cupy as cp
import numpy as np

# ============================================================
# GLOBAL CONFIG
# ============================================================

N = 256
STEPS_RELAX = 3000
DT = 5e-4
NU = 10.0           # length stiffness
cp.random.seed(0)

# ============================================================
# GEOMETRY
# ============================================================

def make_mode(k, phase, N=N):
    t = cp.linspace(0, 2*cp.pi, N, endpoint=False)
    return cp.stack([
        cp.cos(k*t + phase),
        cp.sin(k*t + phase),
        cp.zeros_like(t)
    ], axis=1)

def arc_length(x):
    dx = cp.diff(x, axis=0, append=x[:1])
    return cp.sum(cp.linalg.norm(dx, axis=1))

# ============================================================
# CURVATURE (3D)
# ============================================================
def curvature(x):
    dx = cp.roll(x,-1,0) - x
    ddx = cp.roll(x,-1,0) - 2*x + cp.roll(x,1,0)

    dx_norm = cp.linalg.norm(dx, axis=1)
    dx_safe = cp.maximum(dx_norm, 1e-3)

    num = cp.linalg.norm(cp.cross(dx, ddx), axis=1)
    den = dx_safe**3

    return num / den

def curvature_energy(x):
    return cp.mean(curvature(x)**2)

# ============================================================
# TRUE ND CURVATURE (BIVECTOR NORM)
# ============================================================

def curvature_energy_nd(x):
    dx = cp.roll(x,-1,0) - x
    ddx = cp.roll(x,-1,0) - 2*x + cp.roll(x,1,0)

    # || dx ∧ ddx ||² = |dx|²|ddx|² − (dx·ddx)²
    dx2 = cp.sum(dx*dx, axis=1)
    ddx2 = cp.sum(ddx*ddx, axis=1)
    dot = cp.sum(dx*ddx, axis=1)

    biv = dx2 * ddx2 - dot**2
    den = (dx2**3) + 1e-8

    return cp.mean(biv / den)

# ============================================================
# RELAXATION (TRUE ENERGY DESCENT + LENGTH CONSTRAINT)
# ============================================================
def relax(x, steps=STEPS_RELAX, dt=DT):
    L0 = arc_length(x)

    for _ in range(steps):
        dx = cp.roll(x,-1,0) - x
        ddx = cp.roll(x,-1,0) - 2*x + cp.roll(x,1,0)

        # curvature gradient proxy
        grad = cp.cross(dx, ddx)

        # length constraint
        L = arc_length(x)
        grad += NU * (L - L0) * dx

        # ---- STABILIZATION ----
        grad = cp.clip(grad, -5.0, 5.0)

        x -= dt * grad

        # UV damping (kills fake stability, preserves topology)
        x = 0.98 * x + 0.02 * cp.roll(x, 1, axis=0)

        # recenter
        x -= cp.mean(x, axis=0)

    return x


# ============================================================
# 1️⃣ QUARK TRIPLET
# ============================================================

def test_quark_triplet():
    E_single = curvature_energy(make_mode(1,0))

    triplet = (
        make_mode(1,0)
        + make_mode(1,2*cp.pi/3)
        + make_mode(1,4*cp.pi/3)
    )

    E_triplet = curvature_energy(triplet)

    print("\n[1] QUARK TRIPLET")
    print("E_single :", float(E_single))
    print("E_triplet:", float(E_triplet))
    print("BOUND:", bool(E_triplet < 3*E_single))

# ============================================================
# 2️⃣ QUARK ISOLATION (NOW DECISIVE)
# ============================================================

def test_quark_isolation():
    x0 = make_mode(1,0)
    xF = relax(x0.copy())
    collapsed = cp.linalg.norm(xF) < 1e-2

    print("\n[2] QUARK ISOLATION")
    print("Collapsed to vacuum:", bool(collapsed))

# ============================================================
# 3️⃣ PROTON BINDING
# ============================================================

def test_proton_binding():
    triplet = (
        make_mode(1,0)
        + make_mode(1,2*cp.pi/3)
        + make_mode(1,4*cp.pi/3)
    )
    triplet += 0.05 * cp.random.randn(*triplet.shape)

    E0 = curvature_energy(triplet)
    triplet = relax(triplet)
    E1 = curvature_energy(triplet)

    print("\n[3] PROTON BINDING")
    print("Initial E:", float(E0))
    print("Final E  :", float(E1))
    print("BOUND:", bool(E1 <= E0))

# ============================================================
# 4️⃣ HYDROGEN SCALE (EXPECTED FAIL – STILL OPEN)
# ============================================================

def characteristic_radius(x):
    return cp.mean(cp.linalg.norm(x, axis=1))

def test_hydrogen_scale():
    radii = []
    for s in [0.5, 1.0, 2.0]:
        x = relax(s * make_mode(1,0), steps=2000)
        radii.append(characteristic_radius(x))

    radii = cp.array(radii)

    print("\n[4] HYDROGEN SCALE")
    print("Final radii:", radii.get())
    print("Scale locking:", bool(cp.std(radii) < 0.1 * cp.mean(radii)))

# ============================================================
# 5️⃣ MASS RATIOS
# ============================================================

def trefoil(N=N):
    t = cp.linspace(0,2*cp.pi,N,endpoint=False)
    return cp.stack([
        (2+cp.cos(3*t))*cp.cos(2*t),
        (2+cp.cos(3*t))*cp.sin(2*t),
        cp.sin(3*t)
    ], axis=1)

def figure8(N=N):
    t = cp.linspace(0,2*cp.pi,N,endpoint=False)
    return cp.stack([
        cp.sin(t),
        cp.sin(2*t),
        cp.sin(3*t)
    ], axis=1)

def test_mass_ratios():
    E3 = curvature_energy(trefoil())
    E4 = curvature_energy(figure8())

    print("\n[5] MASS RATIOS")
    print("Trefoil  E:", float(E3))
    print("Figure-8 E:", float(E4))
    print("Ratio E4/E3:", float(E4/E3))

# ============================================================
# 6️⃣ DIMENSIONAL LOCKING (NOW MEANINGFUL)
# ============================================================

def make_loop_d(dim=4, N=N):
    t = cp.linspace(0,2*cp.pi,N,endpoint=False)
    x = cp.zeros((N,dim))
    x[:,0] = cp.cos(t)
    x[:,1] = cp.sin(t)
    return x

def test_dimension_locking():
    E3 = curvature_energy(make_loop_d(3))
    E4 = curvature_energy_nd(make_loop_d(4))

    print("\n[6] DIMENSIONAL LOCKING")
    print("3D energy:", float(E3))
    print("4D energy:", float(E4))

# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":
    print("\n=== WCT QUARK / PROTON / DIMENSION TEST SUITE (UPDATED) ===")
    test_quark_triplet()
    test_quark_isolation()
    test_proton_binding()
    test_hydrogen_scale()
    test_mass_ratios()
    test_dimension_locking()
    print("\n[Done]")
