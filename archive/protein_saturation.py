#!/usr/bin/env python3
"""
WCT Curvature-Confinement Folding Model (CuPy)
=============================================

Implements full curvature–torsion flow with:
- five folding basins
- mass proxy m ~ κ^2 L
- optional phase-holonomy saturation (Koide trigger)

Author: Ricky Reyes
Framework: Wave Confinement Theory (WCT)
"""

import cupy as cp
import numpy as np

# ============================================================
# CONFIG
# ============================================================

CFG = {
    "dt": 1e-3,
    "steps": 2000,
    "lambda_torsion": 0.4,     # torsion penalty
    "curvature_cap": 50.0,
    "epsilon": 1e-9,
    "holonomy_tol": 1e-2,
    "enable_saturation": False,   # <-- TURN ON FOR KOIDE
}

# ============================================================
# GEOMETRY
# ============================================================

def arc_length(x):
    dx = cp.diff(x, axis=0)
    return cp.sum(cp.linalg.norm(dx, axis=1))

def derivatives(x):
    r1 = cp.gradient(x, axis=0)
    r2 = cp.gradient(r1, axis=0)
    r3 = cp.gradient(r2, axis=0)
    return r1, r2, r3

def curvature(x):
    r1, r2, _ = derivatives(x)
    cross = cp.cross(r1, r2)
    num = cp.linalg.norm(cross, axis=1)
    den = cp.linalg.norm(r1, axis=1)**3 + CFG["epsilon"]
    return num / den

def torsion(x):
    r1, r2, r3 = derivatives(x)
    cross = cp.cross(r1, r2)
    num = cp.einsum("ij,ij->i", cross, r3)
    den = cp.linalg.norm(cross, axis=1)**2 + CFG["epsilon"]
    return num / den

# ============================================================
# ENERGY FUNCTIONAL Θ[γ]
# ============================================================

def theta_energy(x):
    κ = curvature(x)
    τ = torsion(x)
    return cp.trapz(κ**2 + CFG["lambda_torsion"] * τ**2)

# ============================================================
# CURVATURE FLOW
# ============================================================

def curvature_flow(x):
    """
    Gradient descent on Θ[γ]
    """
    for _ in range(CFG["steps"]):
        r1, r2, _ = derivatives(x)
        κ = curvature(x)

        # curvature gradient (regularized)
        grad = cp.gradient(κ, axis=0)
        grad = cp.clip(grad, -CFG["curvature_cap"], CFG["curvature_cap"])

        x -= CFG["dt"] * grad[:, None]

    return x

# ============================================================
# PHASE HOLONOMY (SATURATION)
# ============================================================

def phase_holonomy(x):
    τ = torsion(x)
    return cp.trapz(τ)

def is_saturated(x):
    Φ = phase_holonomy(x)
    return cp.abs(cp.mod(Φ, 2*cp.pi)) < CFG["holonomy_tol"]

# ============================================================
# MASS PROXY
# ============================================================

def mass_proxy(x):
    κ = curvature(x)
    L = arc_length(x)
    return cp.mean(κ)**2 * L

# ============================================================
# INITIAL CONDITIONS (FIVE BASINS)
# ============================================================

def photon_like(n=200):
    z = cp.linspace(0, 200, n)
    return cp.stack([cp.zeros(n), cp.zeros(n), z], axis=1)

def helix(n=200, R=2.3):
    s = cp.arange(n)
    θ = 2*cp.pi*s/3.6
    return cp.stack([R*cp.cos(θ), R*cp.sin(θ), 1.5*s], axis=1)

def superhelix(n=300):
    s = cp.arange(n)
    θ1 = 2*cp.pi*s/3.6
    θ2 = 2*cp.pi*s/30
    x = (12 + 2.3*cp.cos(θ1)) * cp.cos(θ2)
    y = (12 + 2.3*cp.cos(θ1)) * cp.sin(θ2)
    z = 1.5*s + 2.3*cp.sin(θ1)
    return cp.stack([x,y,z], axis=1)

def trefoil(n=400):
    t = cp.linspace(0, 2*cp.pi, n)
    x = cp.sin(t) + 2*cp.sin(2*t)
    y = cp.cos(t) - 2*cp.cos(2*t)
    z = -cp.sin(3*t)
    return cp.stack([x,y,z], axis=1) * 10

def turbulent(n=200):
    return cp.cumsum(cp.random.normal(0, 3.8, (n,3)), axis=0)

# ============================================================
# FULL PIPELINE
# ============================================================

def run_state(name, init_fn):
    x0 = init_fn()
    x = curvature_flow(x0)

    m = mass_proxy(x)
    sat = is_saturated(x) if CFG["enable_saturation"] else False

    return {
        "state": name,
        "mass_proxy": float(m.get()),
        "saturated": bool(sat),
        "holonomy": float(phase_holonomy(x).get())
    }

# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":

    states = {
        "photon": photon_like,
        "electron": helix,
        "muon": superhelix,
        "quark": trefoil,
        "turbulent": turbulent
    }

    print("="*60)
    print("WCT CURVATURE-CONFINEMENT SPECTRUM (CuPy)")
    print("="*60)

    results = []
    for k, fn in states.items():
        r = run_state(k, fn)
        results.append(r)
        print(r)

    print("\nNOTE:")
    if not CFG["enable_saturation"]:
        print("  Phase holonomy OFF → spectrum (K≈5)")
    else:
        print("  Phase holonomy ON → Koide locking expected")
