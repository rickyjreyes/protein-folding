"""
Longer run to see actual collapse behavior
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

def self_avoidance_force(points, cutoff=1.5, strength=20.0):
    N = len(points)
    force = np.zeros_like(points)
    diff = points[:, np.newaxis, :] - points[np.newaxis, :, :]
    dist = np.linalg.norm(diff, axis=2) + 1e-12
    
    min_sep = N // 5
    i_idx = np.arange(N)[:, np.newaxis]
    j_idx = np.arange(N)[np.newaxis, :]
    arc_sep = np.minimum(np.abs(i_idx - j_idx), N - np.abs(i_idx - j_idx))
    mask = arc_sep >= min_sep
    
    active = mask & (dist < cutoff)
    if not np.any(active):
        return force
    
    direction = diff / dist[:, :, np.newaxis]
    mag = np.where(active, strength / (dist**2 + 0.1), 0)
    force = np.sum(mag[:, :, np.newaxis] * direction, axis=1)
    return np.clip(force, -10, 10)

def min_nonlocal_distance(points):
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

def evolve(points, dt=5e-3, steps=2000, use_sa=True, log_every=200):
    L0 = arc_length(points)
    hist_L = [L0]
    hist_R = [min_nonlocal_distance(points)]
    
    for step in range(1, steps+1):
        kN = curvature_normal(points)
        velocity = kN
        
        if use_sa:
            F_sa = self_avoidance_force(points, cutoff=1.5, strength=20.0)
            velocity = velocity + F_sa
        
        points = points + dt * velocity
        points -= np.mean(points, axis=0)
        
        L = arc_length(points)
        R = min_nonlocal_distance(points)
        hist_L.append(L)
        hist_R.append(R)
        
        if step % log_every == 0:
            sa_status = "SA!" if R < 1.5 else ""
            print(f"  step {step:5d}: L={L:.2f} ({100*L/L0:.0f}%) R_min={R:.2f} {sa_status}")
        
        if L < 0.1 * L0:
            print(f"  COLLAPSED at step {step}")
            break
    
    return points, hist_L, hist_R

print("="*60)
print("LONG RUN TEST")
print("="*60)

print("\n--- CIRCLE ---")
circ = circle(N=80, R=5.0)
L0_c = arc_length(circ)
_, hist_L_c, hist_R_c = evolve(circ.copy(), dt=5e-3, steps=3000, use_sa=True, log_every=300)

print("\n--- TREFOIL ---")
tref = trefoil(N=100, scale=5.0)
L0_t = arc_length(tref)
_, hist_L_t, hist_R_t = evolve(tref.copy(), dt=5e-3, steps=3000, use_sa=True, log_every=300)

# Results
Lf_c, Lf_t = hist_L_c[-1], hist_L_t[-1]
print(f"\n--- RESULTS ---")
print(f"Circle: {L0_c:.2f} -> {Lf_c:.2f} ({100*Lf_c/L0_c:.0f}%)")
print(f"Trefoil: {L0_t:.2f} -> {Lf_t:.2f} ({100*Lf_t/L0_t:.0f}%)")

circ_collapsed = Lf_c < 0.2 * L0_c
tref_collapsed = Lf_t < 0.2 * L0_t

if circ_collapsed and not tref_collapsed:
    print("\n✓ PAPER 2 CONFIRMED")
else:
    print(f"\nCircle collapsed: {circ_collapsed}")
    print(f"Trefoil collapsed: {tref_collapsed}")

# Plot
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

ax1.plot(np.array(hist_L_c)/L0_c, 'b-', lw=2, label='Circle (unknot)')
ax1.plot(np.array(hist_L_t)/L0_t, 'g-', lw=2, label='Trefoil (knot)')
ax1.axhline(0.2, color='red', ls='--', alpha=0.5, label='Collapse threshold')
ax1.set_xlabel('Step')
ax1.set_ylabel('L / L₀')
ax1.set_title('Arc Length (normalized)')
ax1.legend()
ax1.grid(True, alpha=0.3)
ax1.set_ylim(0, 1.1)

ax2.plot(hist_R_c, 'b-', lw=2, label='Circle')
ax2.plot(hist_R_t, 'g-', lw=2, label='Trefoil')
ax2.axhline(1.5, color='red', ls='--', alpha=0.5, label='SA cutoff')
ax2.set_xlabel('Step')
ax2.set_ylabel('Min Nonlocal Distance')
ax2.set_title('Self-Avoidance Trigger\n(SA active when < cutoff)')
ax2.legend()
ax2.grid(True, alpha=0.3)

plt.suptitle('WCT Knot Stability Test', fontsize=14, fontweight='bold')
plt.tight_layout()
plt.savefig('/home/claude/wct_long_run.png', dpi=150, bbox_inches='tight')
print(f"\nPlot: /home/claude/wct_long_run.png")