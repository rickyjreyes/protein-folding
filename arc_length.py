"""
WCT Final Test: Correct self-avoidance implementation
=====================================================

Key insight: Self-avoidance should trigger when NON-ADJACENT 
curve segments get closer than some cutoff. 

For a circle, even opposite points are "adjacent" in the sense
that the curve doesn't cross itself.

For a trefoil, there are genuine crossing regions where the
curve passes over/under itself.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def curvature_normal(points):
    r1 = np.gradient(points, axis=0)
    speed = np.linalg.norm(r1, axis=1, keepdims=True) + 1e-12
    T = r1 / speed
    dT = np.gradient(T, axis=0)
    return dT / speed

def arc_length(points):
    return np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1))

def self_avoidance_force(points, cutoff=2.0, strength=10.0):
    """
    Soft repulsion between curve segments.
    Uses a 1/r^2 potential for segments that get too close.
    """
    N = len(points)
    force = np.zeros_like(points)
    
    # Compute all pairwise distances
    diff = points[:, np.newaxis, :] - points[np.newaxis, :, :]
    dist = np.linalg.norm(diff, axis=2) + 1e-12
    
    # Only consider points far apart along curve (>20% of N)
    min_sep = N // 5
    i_idx = np.arange(N)[:, np.newaxis]
    j_idx = np.arange(N)[np.newaxis, :]
    arc_sep = np.minimum(np.abs(i_idx - j_idx), N - np.abs(i_idx - j_idx))
    mask = arc_sep >= min_sep
    
    # Repulsive force for close non-adjacent points
    active = mask & (dist < cutoff)
    
    if not np.any(active):
        return force
    
    # Force magnitude: strength / r^2
    direction = diff / dist[:, :, np.newaxis]
    mag = np.where(active, strength / (dist**2 + 0.1), 0)
    force = np.sum(mag[:, :, np.newaxis] * direction, axis=1)
    
    return np.clip(force, -5, 5)

def min_nonlocal_distance(points):
    """Minimum distance between non-adjacent segments."""
    N = len(points)
    diff = points[:, np.newaxis, :] - points[np.newaxis, :, :]
    dist = np.linalg.norm(diff, axis=2)
    
    min_sep = N // 5
    i_idx = np.arange(N)[:, np.newaxis]
    j_idx = np.arange(N)[np.newaxis, :]
    arc_sep = np.minimum(np.abs(i_idx - j_idx), N - np.abs(i_idx - j_idx))
    mask = arc_sep >= min_sep
    
    if not np.any(mask):
        return float('inf')
    return np.min(dist[mask])

# Curves
def circle(N=100, R=5.0):
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    return np.column_stack([R*np.cos(t), R*np.sin(t), np.zeros(N)])

def trefoil(N=120, scale=5.0):
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    return scale * np.column_stack([
        np.sin(t) + 2*np.sin(2*t),
        np.cos(t) - 2*np.cos(2*t),
        -np.sin(3*t)
    ])

def evolve(points, dt=1e-3, steps=500, use_sa=True, sa_cutoff=2.0):
    """Mean curvature flow with optional self-avoidance."""
    hist_L = [arc_length(points)]
    hist_R = [min_nonlocal_distance(points)]
    
    for step in range(steps):
        kN = curvature_normal(points)
        velocity = kN
        
        if use_sa:
            F_sa = self_avoidance_force(points, cutoff=sa_cutoff, strength=10.0)
            velocity = velocity + F_sa
        
        points = points + dt * velocity
        points -= np.mean(points, axis=0)
        
        hist_L.append(arc_length(points))
        hist_R.append(min_nonlocal_distance(points))
        
        # Early termination if collapsed
        if hist_L[-1] < 0.1 * hist_L[0]:
            break
    
    return points, hist_L, hist_R

print("="*60)
print("WCT TOPOLOGICAL STABILITY - FINAL TEST")
print("="*60)

# Test cases
circ = circle(N=100, R=5.0)
tref = trefoil(N=120, scale=5.0)

print(f"\nCircle initial: L={arc_length(circ):.2f}, R_min={min_nonlocal_distance(circ):.2f}")
print(f"Trefoil initial: L={arc_length(tref):.2f}, R_min={min_nonlocal_distance(tref):.2f}")

# Run with self-avoidance
print("\n--- WITH SELF-AVOIDANCE ---")
_, hist_L_circ, hist_R_circ = evolve(circ.copy(), dt=2e-3, steps=800, use_sa=True, sa_cutoff=1.5)
_, hist_L_tref, hist_R_tref = evolve(tref.copy(), dt=2e-3, steps=800, use_sa=True, sa_cutoff=1.5)

L0_c, Lf_c = hist_L_circ[0], hist_L_circ[-1]
L0_t, Lf_t = hist_L_tref[0], hist_L_tref[-1]

print(f"Circle: L={L0_c:.2f} -> {Lf_c:.2f} ({100*Lf_c/L0_c:.0f}%)")
print(f"Trefoil: L={L0_t:.2f} -> {Lf_t:.2f} ({100*Lf_t/L0_t:.0f}%)")

circ_collapsed = Lf_c < 0.2 * L0_c
tref_stable = Lf_t > 0.5 * L0_t

print(f"\nCircle collapsed: {circ_collapsed}")
print(f"Trefoil stable: {tref_stable}")

# Plot
fig, axes = plt.subplots(1, 3, figsize=(15, 5))

# Arc length
ax = axes[0]
ax.plot(hist_L_circ, 'b-', lw=2, label='Circle')
ax.plot(hist_L_tref, 'g-', lw=2, label='Trefoil')
ax.axhline(0.2*L0_c, color='b', ls='--', alpha=0.3)
ax.axhline(0.2*L0_t, color='g', ls='--', alpha=0.3)
ax.set_xlabel('Step')
ax.set_ylabel('Arc Length')
ax.set_title('Arc Length Evolution')
ax.legend()
ax.grid(True, alpha=0.3)

# Normalized
ax = axes[1]
ax.plot(np.array(hist_L_circ)/L0_c, 'b-', lw=2, label='Circle')
ax.plot(np.array(hist_L_tref)/L0_t, 'g-', lw=2, label='Trefoil')
ax.axhline(0.2, color='red', ls='--', alpha=0.5, label='Collapse')
ax.set_xlabel('Step')
ax.set_ylabel('L / L₀')
ax.set_title('Normalized Arc Length')
ax.legend()
ax.grid(True, alpha=0.3)
ax.set_ylim(0, 1.1)

# Min nonlocal distance
ax = axes[2]
ax.plot(hist_R_circ, 'b-', lw=2, label='Circle')
ax.plot(hist_R_tref, 'g-', lw=2, label='Trefoil')
ax.axhline(1.5, color='red', ls='--', alpha=0.5, label='SA cutoff')
ax.set_xlabel('Step')
ax.set_ylabel('Min Nonlocal Distance')
ax.set_title('Self-Avoidance Trigger')
ax.legend()
ax.grid(True, alpha=0.3)

plt.suptitle('WCT Paper 2: Unknots Collapse, Knots Stabilize\n' +
             f'Circle: {"COLLAPSED" if circ_collapsed else "STABLE"}, Trefoil: {"STABLE" if tref_stable else "COLLAPSED"}',
             fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig('/home/claude/wct_final_result.png', dpi=150, bbox_inches='tight')
print(f"\nPlot saved: /home/claude/wct_final_result.png")

print("\n" + "="*60)
print("CONCLUSION")
print("="*60)
if circ_collapsed and tref_stable:
    print("✓ Paper 2 CONFIRMED: Unknots collapse, Knots stabilize")
elif not circ_collapsed:
    print("✗ Circle did not collapse - SA triggering incorrectly?")
    print(f"   Circle min nonlocal dist: {hist_R_circ[-1]:.2f} (cutoff=1.5)")
elif not tref_stable:
    print("✗ Trefoil collapsed - SA not strong enough?")