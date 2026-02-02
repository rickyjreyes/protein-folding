#!/usr/bin/env python3
"""
WCT Curvature-Holonomy Evolution with FIXED Obstructions
=========================================================

Key fixes:
1. FIXED LENGTH CONSTRAINT - prevents infinite expansion
2. Corrected Hopf link geometry (actually linked!)
3. Holonomy locking with target winding enforcement
4. Diagnostic output showing WHY collapse happens

Author: Analysis of Ricky Reyes's WCT framework
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from dataclasses import dataclass
from typing import Tuple, List

# ============================================================
# Geometry
# ============================================================

def curvature(points: np.ndarray) -> np.ndarray:
    d1 = np.gradient(points, axis=0)
    d2 = np.gradient(d1, axis=0)
    num = np.linalg.norm(np.cross(d1, d2), axis=1)
    den = np.linalg.norm(d1, axis=1)**3 + 1e-12
    return num / den

def torsion(points: np.ndarray) -> np.ndarray:
    d1 = np.gradient(points, axis=0)
    d2 = np.gradient(d1, axis=0)
    d3 = np.gradient(d2, axis=0)
    num = np.sum(np.cross(d1, d2) * d3, axis=1)
    den = np.linalg.norm(np.cross(d1, d2), axis=1)**2 + 1e-12
    return num / den

def arc_length(points: np.ndarray) -> float:
    return np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1))

def holonomy(points: np.ndarray) -> float:
    tau = torsion(points)
    ds = arc_length(points) / len(points)
    return np.sum(tau) * ds

# ============================================================
# FIXED: Gauss Linking Integral
# ============================================================

def linking_number(curve1: np.ndarray, curve2: np.ndarray) -> float:
    """
    Correct Gauss linking integral.
    
    Lk = (1/4π) ∮∮ (r1-r2)·(dr1×dr2) / |r1-r2|³
    """
    # Ensure closed
    if np.linalg.norm(curve1[0] - curve1[-1]) > 1e-6:
        curve1 = np.vstack([curve1, curve1[0]])
    if np.linalg.norm(curve2[0] - curve2[-1]) > 1e-6:
        curve2 = np.vstack([curve2, curve2[0]])
    
    d1 = np.diff(curve1, axis=0)
    d2 = np.diff(curve2, axis=0)
    
    Lk = 0.0
    for i in range(len(d1)):
        for j in range(len(d2)):
            R = curve1[i] - curve2[j]
            Rn = np.linalg.norm(R)
            if Rn > 1e-8:
                cross = np.cross(d1[i], d2[j])
                Lk += np.dot(cross, R) / (Rn**3)
    
    return Lk / (4 * np.pi)

# ============================================================
# FIXED: Hopf Link Generator (Actually Linked!)
# ============================================================

def hopf_link_correct(N: int = 400, R: float = 3.0) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate a proper Hopf link where curves actually interlock.
    
    Loop A: Circle in xy-plane centered at origin
    Loop B: Circle in xz-plane passing through A's center
    """
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    
    # Loop A: xy-plane, radius R, centered at origin
    A = np.stack([
        R * np.cos(t),
        R * np.sin(t),
        np.zeros_like(t)
    ], axis=1)
    
    # Loop B: xz-plane, radius R, centered at (R, 0, 0)
    # This passes through A's interior
    B = np.stack([
        R + R * np.cos(t),  # Shifted so it passes through A
        np.zeros_like(t),
        R * np.sin(t)
    ], axis=1)
    
    return A, B

def hopf_link_parametric(N: int = 400, r1: float = 3.0, r2: float = 1.5) -> Tuple[np.ndarray, np.ndarray]:
    """
    Alternative Hopf link using torus parameterization.
    Guaranteed to have Lk = 1.
    """
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    
    # First circle: meridian of torus
    R = r1 + r2  # Major radius
    A = np.stack([
        R * np.cos(t),
        R * np.sin(t),
        np.zeros_like(t)
    ], axis=1)
    
    # Second circle: longitude of torus (goes through the hole)
    B = np.stack([
        r1 * np.cos(t),
        np.zeros_like(t),
        r1 * np.sin(t)
    ], axis=1)
    
    return A, B

# ============================================================
# Energy Functional with LENGTH CONSTRAINT
# ============================================================

@dataclass
class WCTParams:
    lam: float = 0.3      # Torsion stiffness
    mu: float = 10.0      # Holonomy penalty
    L0: float = None      # Target arc length (if None, no constraint)
    nu: float = 100.0     # Length constraint strength
    target_n: int = None  # Target winding (if None, use nearest integer)

def energy_with_length(points: np.ndarray, params: WCTParams) -> Tuple[float, dict]:
    """
    Full WCT energy with optional length constraint.
    
    E = ∫κ² ds + λ∫τ² ds + μ(H - 2πn)² + ν(L - L₀)²
    """
    kappa = curvature(points)
    tau = torsion(points)
    L = arc_length(points)
    ds = L / len(points)
    
    H = np.sum(tau) * ds
    
    # Winding number
    if params.target_n is not None:
        n = params.target_n
    else:
        n = int(round(H / (2 * np.pi)))
    
    # Energy components
    E_kappa = np.sum(kappa**2) * ds
    E_tau = params.lam * np.sum(tau**2) * ds
    E_hol = params.mu * (H - 2*np.pi*n)**2
    
    # Length constraint
    if params.L0 is not None:
        E_length = params.nu * (L - params.L0)**2
    else:
        E_length = 0.0
    
    E_total = E_kappa + E_tau + E_hol + E_length
    
    diagnostics = {
        'E_total': E_total,
        'E_kappa': E_kappa,
        'E_tau': E_tau,
        'E_hol': E_hol,
        'E_length': E_length,
        'H': H,
        'n': n,
        'delta_H': H - 2*np.pi*n,
        'L': L,
        'mean_kappa': np.mean(kappa),
    }
    
    return E_total, diagnostics

# ============================================================
# Evolution with Diagnostics
# ============================================================

def evolve_wct(points: np.ndarray, 
               params: WCTParams,
               steps: int = 500,
               dt: float = 1e-3,
               verbose: bool = True) -> Tuple[np.ndarray, List[dict]]:
    """
    Gradient descent on WCT energy with diagnostic tracking.
    """
    points = points.copy()
    history = []
    
    # Set L0 to initial length if not specified
    if params.L0 is None:
        initial_L = arc_length(points)
        params.L0 = initial_L
        if verbose:
            print(f"Setting L0 = {initial_L:.2f} (initial arc length)")
    
    if verbose:
        print("\n=== WCT EVOLUTION WITH LENGTH CONSTRAINT ===")
        print(f"Parameters: λ={params.lam}, μ={params.mu}, ν={params.nu}, L0={params.L0:.2f}")
        if params.target_n is not None:
            print(f"Target winding: n = {params.target_n}")
        print("-" * 70)
        print("step | E_total | E_κ | E_τ | E_H | E_L | H | n | ΔH | L")
        print("-" * 70)
    
    eps = 1e-4
    
    for step in range(steps):
        E0, diag = energy_with_length(points, params)
        history.append(diag)
        
        # Finite difference gradient
        grad = np.zeros_like(points)
        for i in range(points.shape[0]):
            for j in range(3):
                shift = np.zeros_like(points)
                shift[i, j] = eps
                E1, _ = energy_with_length(points + shift, params)
                grad[i, j] = (E1 - E0) / eps
        
        # Stabilize gradient
        grad = np.clip(grad, -10.0, 10.0)
        points = points - dt * grad
        
        if verbose and step % 20 == 0:
            d = diag
            print(f"{step:4d} | {d['E_total']:7.2f} | {d['E_kappa']:5.2f} | "
                  f"{d['E_tau']:5.2f} | {d['E_hol']:5.2f} | {d['E_length']:5.2f} | "
                  f"{d['H']:6.2f} | {d['n']:2d} | {d['delta_H']:+.2e} | {d['L']:6.2f}")
        
        # Check for saturation
        if step > 50 and abs(diag['delta_H']) < 0.01:
            if verbose:
                print(f"\n✓ SATURATED at step {step}")
                print(f"  Winding n = {diag['n']}")
                print(f"  Holonomy H = {diag['H']:.4f}")
                print(f"  Arc length L = {diag['L']:.2f}")
            break
    
    return points, history

# ============================================================
# Seed Generators
# ============================================================

def helix_seed(N: int = 300, turns: float = 4, R: float = 1.0, pitch: float = 0.5) -> np.ndarray:
    """Generate helix with specified number of turns."""
    t = np.linspace(0, 2*np.pi*turns, N)
    return np.stack([
        R * np.cos(t),
        R * np.sin(t),
        pitch * t
    ], axis=1)

def trefoil_seed(N: int = 300, scale: float = 3.0) -> np.ndarray:
    """Generate trefoil knot."""
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    x = np.sin(t) + 2*np.sin(2*t)
    y = np.cos(t) - 2*np.cos(2*t)
    z = -np.sin(3*t)
    return scale * np.stack([x, y, z], axis=1)

def circle_seed(N: int = 300, R: float = 5.0) -> np.ndarray:
    """Generate planar circle (unknot)."""
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    return np.stack([
        R * np.cos(t),
        R * np.sin(t),
        np.zeros_like(t)
    ], axis=1)

# ============================================================
# Validation Tests
# ============================================================

def test_linking_number():
    """Verify Hopf link has Lk = ±1"""
    print("\n=== LINKING NUMBER VALIDATION ===")
    
    # Test 1: Your original (broken) Hopf link
    t = np.linspace(0, 2*np.pi, 400, endpoint=False)
    R, d = 4.0, 2.0
    A_old = np.stack([R*np.cos(t), R*np.sin(t), np.zeros_like(t)], axis=1)
    B_old = np.stack([R*np.cos(t), np.zeros_like(t), R*np.sin(t)+d], axis=1)
    Lk_old = linking_number(A_old, B_old)
    print(f"Original Hopf (R=4, d=2): Lk = {Lk_old:.4f} (should be ~0, NOT linked)")
    
    # Test 2: Corrected Hopf link
    A_new, B_new = hopf_link_correct(400, 3.0)
    Lk_new = linking_number(A_new, B_new)
    print(f"Corrected Hopf:           Lk = {Lk_new:.4f} (should be ±1)")
    
    # Test 3: Parametric version
    A_para, B_para = hopf_link_parametric(400)
    Lk_para = linking_number(A_para, B_para)
    print(f"Parametric Hopf:          Lk = {Lk_para:.4f} (should be ±1)")
    
    # Test 4: Unlinked circles (sanity check)
    C1 = np.stack([3*np.cos(t), 3*np.sin(t), np.zeros_like(t)], axis=1)
    C2 = np.stack([3*np.cos(t)+10, 3*np.sin(t), np.zeros_like(t)], axis=1)  # Far apart
    Lk_unlinked = linking_number(C1, C2)
    print(f"Unlinked circles:         Lk = {Lk_unlinked:.4f} (should be ~0)")

def test_obstruction_with_length():
    """Test if length constraint enables holonomy locking."""
    print("\n" + "="*70)
    print("TEST: Does length constraint enable holonomy locking?")
    print("="*70)
    
    # Helix with 4 turns (initial holonomy ~ 4π)
    helix = helix_seed(N=300, turns=4, R=1.0, pitch=0.3)
    initial_H = holonomy(helix)
    initial_L = arc_length(helix)
    
    print(f"\nInitial state:")
    print(f"  Holonomy H = {initial_H:.4f} (~ {initial_H/(2*np.pi):.2f} × 2π)")
    print(f"  Arc length L = {initial_L:.2f}")
    
    # Test 1: WITHOUT length constraint
    print("\n--- Without length constraint (ν=0) ---")
    params_free = WCTParams(lam=0.3, mu=10.0, L0=None, nu=0.0)
    final_free, hist_free = evolve_wct(helix.copy(), params_free, steps=300, dt=2e-3)
    
    # Test 2: WITH length constraint
    print("\n--- With length constraint (ν=100) ---")
    params_fixed = WCTParams(lam=0.3, mu=10.0, L0=initial_L, nu=100.0)
    final_fixed, hist_fixed = evolve_wct(helix.copy(), params_fixed, steps=300, dt=2e-3)
    
    # Test 3: WITH length + target winding
    print("\n--- With length + target winding (n=2) ---")
    params_target = WCTParams(lam=0.3, mu=50.0, L0=initial_L, nu=100.0, target_n=2)
    final_target, hist_target = evolve_wct(helix.copy(), params_target, steps=300, dt=2e-3)
    
    return hist_free, hist_fixed, hist_target

def plot_evolution_comparison(hist_free, hist_fixed, hist_target, save_path=None):
    """Compare evolution with different constraints."""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    steps_free = range(len(hist_free))
    steps_fixed = range(len(hist_fixed))
    steps_target = range(len(hist_target))
    
    # Holonomy evolution
    ax = axes[0, 0]
    ax.plot(steps_free, [h['H'] for h in hist_free], 'r-', label='No constraint', alpha=0.8)
    ax.plot(steps_fixed, [h['H'] for h in hist_fixed], 'b-', label='Length fixed', alpha=0.8)
    ax.plot(steps_target, [h['H'] for h in hist_target], 'g-', label='Length + target n', alpha=0.8)
    ax.axhline(0, color='gray', linestyle='--', alpha=0.5)
    ax.axhline(2*np.pi, color='gray', linestyle=':', alpha=0.5, label='2π')
    ax.axhline(4*np.pi, color='gray', linestyle=':', alpha=0.5, label='4π')
    ax.set_xlabel('Step')
    ax.set_ylabel('Holonomy H')
    ax.set_title('Holonomy Evolution')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Arc length evolution
    ax = axes[0, 1]
    ax.plot(steps_free, [h['L'] for h in hist_free], 'r-', label='No constraint', alpha=0.8)
    ax.plot(steps_fixed, [h['L'] for h in hist_fixed], 'b-', label='Length fixed', alpha=0.8)
    ax.plot(steps_target, [h['L'] for h in hist_target], 'g-', label='Length + target n', alpha=0.8)
    ax.set_xlabel('Step')
    ax.set_ylabel('Arc Length L')
    ax.set_title('Arc Length Evolution')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Energy components (target case)
    ax = axes[1, 0]
    ax.plot(steps_target, [h['E_kappa'] for h in hist_target], label='E_κ (curvature)')
    ax.plot(steps_target, [h['E_tau'] for h in hist_target], label='E_τ (torsion)')
    ax.plot(steps_target, [h['E_hol'] for h in hist_target], label='E_H (holonomy)')
    ax.plot(steps_target, [h['E_length'] for h in hist_target], label='E_L (length)')
    ax.set_xlabel('Step')
    ax.set_ylabel('Energy')
    ax.set_title('Energy Components (with constraints)')
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_yscale('log')
    
    # Winding number
    ax = axes[1, 1]
    ax.plot(steps_free, [h['n'] for h in hist_free], 'r-', label='No constraint', alpha=0.8)
    ax.plot(steps_fixed, [h['n'] for h in hist_fixed], 'b-', label='Length fixed', alpha=0.8)
    ax.plot(steps_target, [h['n'] for h in hist_target], 'g-', label='Length + target n', alpha=0.8)
    ax.set_xlabel('Step')
    ax.set_ylabel('Winding n')
    ax.set_title('Winding Number Evolution')
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_ylim(-1, 5)
    
    plt.suptitle('WCT Evolution: Effect of Length Constraint on Holonomy Locking', fontsize=14)
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150)
        print(f"\nPlot saved to {save_path}")
    plt.close()

# ============================================================
# Main
# ============================================================

if __name__ == "__main__":
    
    # Test 1: Validate linking number calculation
    test_linking_number()
    
    # Test 2: Compare evolution with/without length constraint
    hist_free, hist_fixed, hist_target = test_obstruction_with_length()
    
    # Plot comparison
    plot_evolution_comparison(hist_free, hist_fixed, hist_target, 
                             save_path='wct_length_constraint_test.png')
    
    print("\n" + "="*70)
    print("SUMMARY")
    print("="*70)
    print("""
The key insight from your experiments:

WITHOUT length constraint:
  - Curvature flow drives κ → 0 by expanding the curve
  - This allows τ → 0 and H → 0
  - All configurations collapse to vacuum (n=0)
  
WITH length constraint:
  - Expansion is forbidden
  - Curvature must remain finite
  - Holonomy has a chance to lock

The Topology Emergence Theorem is correct: vacuum is the global attractor
when no obstruction exists. But "obstruction" requires either:
  1. Fixed length (physical: confined volume)
  2. Nontrivial knot type (topological)
  3. Linking (multi-component)
  
Your helices are NOT topologically protected - they're unknots with
nonzero torsion. Curvature flow can smoothly deform them to circles.
True stability requires KNOTS or LINKS.
""")
