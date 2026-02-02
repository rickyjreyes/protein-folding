#!/usr/bin/env python3
"""
Protein Topology Analysis for Wave Confinement Theory (WCT) - v2
=================================================================

FIXES FROM v1 CRITIQUE:
1. Arc-length sanity filter (reject L/N > 20 Å/residue)
2. Arc-length computed on ORIGINAL coords, not smoothed curve
3. GMM + BIC model selection instead of forced K=3
4. Koide applied to MASS PROXY (κ²L), not raw curvature
5. Proper mode detection before claiming discrete spectrum

Author: Ricky Reyes 
Framework: Wave Confinement Theory (WCT)
"""

import numpy as np
import warnings
from pathlib import Path
from dataclasses import dataclass, field
from typing import List, Tuple, Optional, Dict, Any
import json

from scipy.interpolate import splprep, splev
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

CONFIG = {
    'smoothing_points': 300,       # Reduced for stability
    'smoothing_factor': 2.0,
    'closure_extension': 50.0,
    'closure_arc_points': 50,
    'gauss_epsilon': 1e-12,
    'output_dir': 'wct_protein_analysis_v2',
    
    # SANITY FILTERS (new)
    'max_arc_per_residue': 15.0,   # Å - reject if L/N > this
    'min_arc_per_residue': 1.0,    # Å - reject if L/N < this
    'max_curvature': 50.0,         # Å⁻¹ - reject outliers
    'min_residues': 10,
    
    # Model selection
    'max_gmm_components': 8,
}

# =============================================================================
# DATA CLASSES
# =============================================================================

@dataclass
class TopologyMetrics:
    """Container for all computed topological metrics."""
    pdb_id: str
    chain_id: str
    num_residues: int
    
    # Arc length (from ORIGINAL coords, not smoothed)
    arc_length: float
    arc_per_residue: float         # L/N sanity check metric
    
    # Curvature metrics
    mean_curvature: float          # σ - analogous to mass density
    total_curvature: float         # ∫κ ds
    curvature_variance: float
    max_curvature: float
    
    # Topological invariants
    gauss_linking: float
    writhe: float
    
    # Torsion
    mean_torsion: float
    total_torsion: float
    
    # Compactness
    gyration_radius: float
    
    # MASS PROXIES (computed, not stored raw)
    # m1 = κ̄ * L  (linear)
    # m2 = κ̄² * L (quadratic - WCT inspired)
    
    # Validity flag
    is_valid: bool = True
    rejection_reason: str = ""
    
    @property
    def mass_proxy_linear(self) -> float:
        """m ∝ κ̄ × L"""
        return self.mean_curvature * self.arc_length
    
    @property
    def mass_proxy_quadratic(self) -> float:
        """m ∝ κ̄² × L (WCT: mass from curvature integral)"""
        return (self.mean_curvature ** 2) * self.arc_length
    
    @property
    def curvature_density(self) -> float:
        """Curvature per unit length."""
        return self.total_curvature / (self.arc_length + 1e-12)
    
    @property
    def topological_charge(self) -> float:
        """Combined topological invariant."""
        return self.gauss_linking + self.writhe / (2 * np.pi)
    
    def to_dict(self) -> dict:
        d = {k: v for k, v in self.__dict__.items()}
        d['mass_proxy_linear'] = self.mass_proxy_linear
        d['mass_proxy_quadratic'] = self.mass_proxy_quadratic
        d['curvature_density'] = self.curvature_density
        return d

# =============================================================================
# CURVE PROCESSING
# =============================================================================

def compute_arc_length_raw(coords: np.ndarray) -> float:
    """
    Compute arc length from RAW coordinates (not smoothed).
    
    This is the physically meaningful length for mass proxy.
    """
    diffs = np.diff(coords, axis=0)
    segment_lengths = np.linalg.norm(diffs, axis=1)
    return np.sum(segment_lengths)

def smooth_curve(coords: np.ndarray, 
                 num_points: int = None, 
                 smoothing: float = None) -> np.ndarray:
    """Smooth backbone curve using B-spline interpolation."""
    num_points = num_points or CONFIG['smoothing_points']
    smoothing = smoothing or CONFIG['smoothing_factor']
    
    if len(coords) < 4:
        return coords
    
    try:
        tck, _ = splprep(coords.T, s=smoothing, k=min(3, len(coords)-1))
        u = np.linspace(0, 1, num_points)
        smooth = np.array(splev(u, tck)).T
        return smooth
    except Exception:
        return coords

def close_curve_at_infinity(coords: np.ndarray, 
                            extension: float = None,
                            arc_points: int = None) -> np.ndarray:
    """Close an open curve by extending tangent rays and connecting at infinity."""
    extension = extension or CONFIG['closure_extension']
    arc_points = arc_points or CONFIG['closure_arc_points']
    
    t_start = coords[1] - coords[0]
    t_end = coords[-1] - coords[-2]
    t_start /= np.linalg.norm(t_start) + 1e-12
    t_end /= np.linalg.norm(t_end) + 1e-12
    
    p1 = coords[0] - extension * t_start
    p2 = coords[-1] + extension * t_end
    
    arc = np.zeros((arc_points, 3))
    for i in range(arc_points):
        t = i / (arc_points - 1)
        arc[i] = (1 - t)**2 * p2 + 2*t*(1-t) * (p1 + p2)/2 + t**2 * p1
    
    closed = np.vstack([coords, arc, coords[0:1]])
    return closed

# =============================================================================
# DIFFERENTIAL GEOMETRY
# =============================================================================

def compute_derivatives(coords: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute first, second, and third derivatives of curve."""
    n = len(coords)
    r1 = np.zeros_like(coords)
    r2 = np.zeros_like(coords)
    r3 = np.zeros_like(coords)
    
    for i in range(1, n-1):
        r1[i] = (coords[i+1] - coords[i-1]) / 2
        r2[i] = coords[i+1] - 2*coords[i] + coords[i-1]
    
    for i in range(2, n-2):
        r3[i] = (coords[i+2] - 2*coords[i+1] + 2*coords[i-1] - coords[i-2]) / 2
    
    r1[0] = coords[1] - coords[0]
    r1[-1] = coords[-1] - coords[-2]
    r2[0] = r2[1]
    r2[-1] = r2[-2]
    r3[0] = r3[2]
    r3[1] = r3[2]
    r3[-1] = r3[-3]
    r3[-2] = r3[-3]
    
    return r1, r2, r3

def compute_curvature(coords: np.ndarray) -> np.ndarray:
    """Compute discrete curvature κ = |r' × r''| / |r'|³"""
    r1, r2, _ = compute_derivatives(coords)
    cross = np.cross(r1, r2)
    numerator = np.linalg.norm(cross, axis=1)
    denominator = np.linalg.norm(r1, axis=1)**3 + CONFIG['gauss_epsilon']
    return numerator / denominator

def compute_torsion(coords: np.ndarray) -> np.ndarray:
    """Compute discrete torsion τ = (r' × r'') · r''' / |r' × r''|²"""
    r1, r2, r3 = compute_derivatives(coords)
    cross = np.cross(r1, r2)
    numerator = np.einsum('ij,ij->i', cross, r3)
    denominator = np.linalg.norm(cross, axis=1)**2 + CONFIG['gauss_epsilon']
    return numerator / denominator

def compute_gyration_radius(coords: np.ndarray) -> float:
    """Compute radius of gyration."""
    center = np.mean(coords, axis=0)
    deviations = coords - center
    return np.sqrt(np.mean(np.sum(deviations**2, axis=1)))

# =============================================================================
# TOPOLOGICAL INVARIANTS
# =============================================================================

def gauss_linking_integral(curve: np.ndarray, subsample: int = 50) -> float:
    """Compute Gauss self-linking integral (optimized)."""
    if len(curve) > subsample:
        indices = np.linspace(0, len(curve)-1, subsample, dtype=int)
        curve = curve[indices]
    
    N = len(curve)
    eps = CONFIG['gauss_epsilon']
    dr = np.diff(curve, axis=0)
    
    link = 0.0
    skip = 3
    
    for i in range(N - 1):
        j_range = np.arange(i + skip, N - 1)
        if len(j_range) == 0:
            continue
        
        R = curve[i] - curve[j_range]
        R_norm = np.linalg.norm(R, axis=1)
        cross = np.cross(dr[i], dr[j_range])
        dots = np.einsum('ij,ij->i', cross, R)
        
        valid = R_norm > eps
        link += np.sum(dots[valid] / (R_norm[valid]**3))
    
    return link / (4 * np.pi)

def compute_writhe(curve: np.ndarray, subsample: int = 50) -> float:
    """Compute writhe using simplified estimation."""
    if len(curve) > subsample:
        indices = np.linspace(0, len(curve)-1, subsample, dtype=int)
        curve = curve[indices]
    
    N = len(curve)
    eps = CONFIG['gauss_epsilon']
    dr = np.diff(curve, axis=0)
    
    writhe = 0.0
    skip = 2
    
    for i in range(N - 1):
        for j in range(i + skip, N - 1):
            r12 = dr[i]
            r34 = dr[j]
            R = curve[i] - curve[j]
            R_norm = np.linalg.norm(R)
            
            if R_norm < eps:
                continue
            
            cross = np.cross(r12, r34)
            omega = np.dot(cross, R) / (R_norm**3 + eps)
            writhe += omega
    
    return writhe / (4 * np.pi)

# =============================================================================
# ANALYSIS WITH SANITY CHECKS
# =============================================================================

def analyze_chain(coords: np.ndarray, pdb_id: str, chain_id: str) -> Optional[TopologyMetrics]:
    """
    Perform complete topological analysis with sanity validation.
    
    KEY FIX: Arc length computed on ORIGINAL coordinates, not smoothed.
    """
    n_residues = len(coords)
    
    # Minimum residue check
    if n_residues < CONFIG['min_residues']:
        return None
    
    # Compute arc length on ORIGINAL coordinates
    arc_length = compute_arc_length_raw(coords)
    arc_per_residue = arc_length / n_residues
    
    # SANITY CHECK 1: Arc length per residue
    if arc_per_residue > CONFIG['max_arc_per_residue']:
        return TopologyMetrics(
            pdb_id=pdb_id, chain_id=chain_id, num_residues=n_residues,
            arc_length=arc_length, arc_per_residue=arc_per_residue,
            mean_curvature=0, total_curvature=0, curvature_variance=0, max_curvature=0,
            gauss_linking=0, writhe=0, mean_torsion=0, total_torsion=0,
            gyration_radius=0, is_valid=False,
            rejection_reason=f"arc_per_residue={arc_per_residue:.2f} > {CONFIG['max_arc_per_residue']}"
        )
    
    if arc_per_residue < CONFIG['min_arc_per_residue']:
        return TopologyMetrics(
            pdb_id=pdb_id, chain_id=chain_id, num_residues=n_residues,
            arc_length=arc_length, arc_per_residue=arc_per_residue,
            mean_curvature=0, total_curvature=0, curvature_variance=0, max_curvature=0,
            gauss_linking=0, writhe=0, mean_torsion=0, total_torsion=0,
            gyration_radius=0, is_valid=False,
            rejection_reason=f"arc_per_residue={arc_per_residue:.2f} < {CONFIG['min_arc_per_residue']}"
        )
    
    try:
        # Smooth for curvature computation (differential geometry needs smooth curve)
        smooth = smooth_curve(coords)
        
        # Compute differential geometry on smoothed curve
        kappa = compute_curvature(smooth)
        tau = compute_torsion(smooth)
        
        # SANITY CHECK 2: Max curvature
        max_kappa = np.max(kappa)
        if max_kappa > CONFIG['max_curvature']:
            return TopologyMetrics(
                pdb_id=pdb_id, chain_id=chain_id, num_residues=n_residues,
                arc_length=arc_length, arc_per_residue=arc_per_residue,
                mean_curvature=np.mean(kappa), total_curvature=np.trapz(kappa),
                curvature_variance=np.var(kappa), max_curvature=max_kappa,
                gauss_linking=0, writhe=0, mean_torsion=0, total_torsion=0,
                gyration_radius=compute_gyration_radius(coords), is_valid=False,
                rejection_reason=f"max_curvature={max_kappa:.2f} > {CONFIG['max_curvature']}"
            )
        
        # Close curve and compute topology
        closed = close_curve_at_infinity(smooth)
        gauss = gauss_linking_integral(closed)
        writhe = compute_writhe(closed)
        
        # Gyration radius from original coordinates
        rg = compute_gyration_radius(coords)
        
        return TopologyMetrics(
            pdb_id=pdb_id,
            chain_id=chain_id,
            num_residues=n_residues,
            arc_length=arc_length,
            arc_per_residue=arc_per_residue,
            mean_curvature=np.mean(kappa),
            total_curvature=np.trapz(kappa),
            curvature_variance=np.var(kappa),
            max_curvature=max_kappa,
            gauss_linking=gauss,
            writhe=writhe,
            mean_torsion=np.mean(tau),
            total_torsion=np.trapz(tau),
            gyration_radius=rg,
            is_valid=True
        )
        
    except Exception as e:
        return TopologyMetrics(
            pdb_id=pdb_id, chain_id=chain_id, num_residues=n_residues,
            arc_length=arc_length, arc_per_residue=arc_per_residue,
            mean_curvature=0, total_curvature=0, curvature_variance=0, max_curvature=0,
            gauss_linking=0, writhe=0, mean_torsion=0, total_torsion=0,
            gyration_radius=0, is_valid=False,
            rejection_reason=f"exception: {str(e)}"
        )

# =============================================================================
# SYNTHETIC STRUCTURE GENERATION (FIXED)
# =============================================================================

def generate_alpha_helix(n_residues: int = 100, radius: float = 2.3) -> np.ndarray:
    """Generate idealized alpha helix with proper step size."""
    coords = np.zeros((n_residues, 3))
    rise_per_residue = 1.5  # Å
    angle_per_residue = 2 * np.pi / 3.6
    
    for i in range(n_residues):
        theta = i * angle_per_residue
        coords[i, 0] = radius * np.cos(theta)
        coords[i, 1] = radius * np.sin(theta)
        coords[i, 2] = i * rise_per_residue
    
    return coords

def generate_beta_barrel(n_strands: int = 8, strand_length: int = 12) -> np.ndarray:
    """Generate beta barrel structure."""
    coords = []
    radius = 10.0
    
    for s in range(n_strands):
        theta = 2 * np.pi * s / n_strands
        for i in range(strand_length):
            x = radius * np.cos(theta + 0.05 * i)
            y = radius * np.sin(theta + 0.05 * i)
            z = i * 3.5 + (s % 2) * 1.5
            coords.append([x, y, z])
    
    return np.array(coords)

def generate_trefoil_knot(n_points: int = 150, scale: float = 15.0) -> np.ndarray:
    """Generate trefoil knot."""
    t = np.linspace(0, 2 * np.pi, n_points)
    x = scale * (np.sin(t) + 2 * np.sin(2 * t))
    y = scale * (np.cos(t) - 2 * np.cos(2 * t))
    z = scale * (-np.sin(3 * t))
    return np.column_stack([x, y, z])

def generate_figure_eight_knot(n_points: int = 150, scale: float = 12.0) -> np.ndarray:
    """Generate figure-8 knot."""
    t = np.linspace(0, 2 * np.pi, n_points)
    x = scale * (2 + np.cos(2*t)) * np.cos(3*t)
    y = scale * (2 + np.cos(2*t)) * np.sin(3*t)
    z = scale * np.sin(4*t)
    return np.column_stack([x, y, z])

def generate_supercoiled_helix(n_residues: int = 120,
                                minor_radius: float = 2.3,
                                major_radius: float = 12.0) -> np.ndarray:
    """Generate supercoiled helix (coiled-coil)."""
    coords = np.zeros((n_residues, 3))
    
    minor_pitch = 5.4
    major_pitch = 35.0
    minor_angle_per_res = 2 * np.pi / 3.6
    major_angle_per_res = 2 * np.pi * minor_pitch / major_pitch / 3.6
    
    for i in range(n_residues):
        minor_theta = i * minor_angle_per_res
        major_theta = i * major_angle_per_res
        
        local_x = minor_radius * np.cos(minor_theta)
        local_y = minor_radius * np.sin(minor_theta)
        
        coords[i, 0] = (major_radius + local_x) * np.cos(major_theta)
        coords[i, 1] = (major_radius + local_x) * np.sin(major_theta)
        coords[i, 2] = i * 1.5 + local_y
    
    return coords

def generate_random_coil(n_residues: int = 80, step_size: float = 3.8) -> np.ndarray:
    """Generate random coil with proper Cα-Cα distance."""
    coords = np.zeros((n_residues, 3))
    
    for i in range(1, n_residues):
        theta = np.random.uniform(0, 2 * np.pi)
        phi = np.random.uniform(0, np.pi)
        
        dx = step_size * np.sin(phi) * np.cos(theta)
        dy = step_size * np.sin(phi) * np.sin(theta)
        dz = step_size * np.cos(phi)
        
        coords[i] = coords[i-1] + [dx, dy, dz]
    
    return coords

def generate_synthetic_dataset(n_each: int = 12, include_knots: bool = True) -> List[TopologyMetrics]:
    """
    Generate synthetic structures with sanity validation.
    
    FIXED: Uses moderate noise, validates all structures.
    """
    all_metrics = []
    valid_count = 0
    invalid_count = 0
    
    print("Generating synthetic protein-like structures...")
    
    # Class 1: Alpha helices
    print("  Alpha helices...", end=" ")
    for i in range(n_each):
        n_res = np.random.randint(60, 120)
        coords = generate_alpha_helix(n_res)
        coords += np.random.normal(0, 0.2, coords.shape)  # REDUCED noise
        m = analyze_chain(coords, f"ALPHA_{i:02d}", "A")
        if m:
            all_metrics.append(m)
            if m.is_valid:
                valid_count += 1
            else:
                invalid_count += 1
    print(f"{n_each} generated")
    
    # Class 2: Beta barrels
    print("  Beta barrels...", end=" ")
    for i in range(n_each):
        n_strands = np.random.randint(6, 10)
        strand_len = np.random.randint(10, 14)
        coords = generate_beta_barrel(n_strands, strand_len)
        coords += np.random.normal(0, 0.3, coords.shape)
        m = analyze_chain(coords, f"BETA_{i:02d}", "A")
        if m:
            all_metrics.append(m)
            if m.is_valid:
                valid_count += 1
            else:
                invalid_count += 1
    print(f"{n_each} generated")
    
    # Class 3: Supercoiled
    print("  Supercoiled helices...", end=" ")
    for i in range(n_each):
        n_res = np.random.randint(80, 150)
        coords = generate_supercoiled_helix(n_res)
        coords += np.random.normal(0, 0.3, coords.shape)
        m = analyze_chain(coords, f"COILED_{i:02d}", "A")
        if m:
            all_metrics.append(m)
            if m.is_valid:
                valid_count += 1
            else:
                invalid_count += 1
    print(f"{n_each} generated")
    
    if include_knots:
        # Class 4: Trefoil knots
        print("  Trefoil knots...", end=" ")
        for i in range(n_each // 2):
            n_pts = np.random.randint(120, 180)
            scale = np.random.uniform(12, 20)
            coords = generate_trefoil_knot(n_pts, scale)
            coords += np.random.normal(0, 0.3, coords.shape)
            m = analyze_chain(coords, f"TREFOIL_{i:02d}", "A")
            if m:
                all_metrics.append(m)
                if m.is_valid:
                    valid_count += 1
                else:
                    invalid_count += 1
        print(f"{n_each // 2} generated")
        
        # Class 5: Figure-8 knots
        print("  Figure-8 knots...", end=" ")
        for i in range(n_each // 2):
            n_pts = np.random.randint(120, 180)
            scale = np.random.uniform(10, 16)
            coords = generate_figure_eight_knot(n_pts, scale)
            coords += np.random.normal(0, 0.3, coords.shape)
            m = analyze_chain(coords, f"FIG8_{i:02d}", "A")
            if m:
                all_metrics.append(m)
                if m.is_valid:
                    valid_count += 1
                else:
                    invalid_count += 1
        print(f"{n_each // 2} generated")
    
    # Class 6: Random coils
    print("  Random coils...", end=" ")
    for i in range(n_each):
        n_res = np.random.randint(50, 100)
        coords = generate_random_coil(n_res)
        m = analyze_chain(coords, f"RANDOM_{i:02d}", "A")
        if m:
            all_metrics.append(m)
            if m.is_valid:
                valid_count += 1
            else:
                invalid_count += 1
    print(f"{n_each} generated")
    
    print(f"\n  Total: {len(all_metrics)} structures")
    print(f"  Valid: {valid_count}, Invalid: {invalid_count}")
    
    return all_metrics

# =============================================================================
# MODEL SELECTION (GMM + BIC)
# =============================================================================

def fit_gmm_with_bic(data: np.ndarray, max_components: int = None) -> Dict:
    """
    Fit Gaussian Mixture Models and select best K by BIC.
    
    This is the CORRECT way to claim "discrete eigenstates" -
    we let the data tell us how many components exist.
    """
    from sklearn.mixture import GaussianMixture
    
    max_components = max_components or CONFIG['max_gmm_components']
    max_components = min(max_components, len(data) // 3)  # Need enough data
    
    if max_components < 2:
        return {'optimal_k': 1, 'bic_values': [], 'aic_values': [], 'models': {}}
    
    bic_values = []
    aic_values = []
    models = {}
    
    data_reshaped = data.reshape(-1, 1) if data.ndim == 1 else data
    
    for k in range(1, max_components + 1):
        gmm = GaussianMixture(n_components=k, random_state=42, n_init=5)
        gmm.fit(data_reshaped)
        bic_values.append(gmm.bic(data_reshaped))
        aic_values.append(gmm.aic(data_reshaped))
        models[k] = gmm
    
    # Optimal K by BIC (lower is better)
    optimal_k = np.argmin(bic_values) + 1
    
    return {
        'optimal_k': optimal_k,
        'bic_values': bic_values,
        'aic_values': aic_values,
        'models': models,
        'k_range': list(range(1, max_components + 1)),
    }

def analyze_discrete_spectrum(values: np.ndarray, name: str = "values") -> Dict:
    """
    Rigorous analysis for discrete spectrum claims.
    
    Returns evidence for/against discrete eigenstate interpretation.
    """
    # 1. GMM model selection
    gmm_result = fit_gmm_with_bic(values)
    optimal_k = gmm_result['optimal_k']
    
    # 2. KDE peak detection (independent check)
    kde = gaussian_kde(values)
    x_range = np.linspace(values.min(), values.max(), 500)
    density = kde(x_range)
    peaks, properties = find_peaks(density, prominence=0.05 * np.max(density))
    n_kde_peaks = len(peaks)
    peak_positions = x_range[peaks] if len(peaks) > 0 else []
    
    # 3. Get cluster statistics if K > 1
    cluster_info = {}
    if optimal_k > 1 and optimal_k in gmm_result['models']:
        best_gmm = gmm_result['models'][optimal_k]
        labels = best_gmm.predict(values.reshape(-1, 1))
        means = best_gmm.means_.flatten()
        
        for k in range(optimal_k):
            mask = labels == k
            cluster_info[k] = {
                'mean': float(means[k]),
                'count': int(np.sum(mask)),
                'std': float(np.std(values[mask])) if np.sum(mask) > 1 else 0,
            }
    
    # 4. Evidence assessment
    evidence_for_discrete = []
    evidence_against_discrete = []
    
    if optimal_k >= 3:
        evidence_for_discrete.append(f"BIC selects K={optimal_k} components")
    else:
        evidence_against_discrete.append(f"BIC selects only K={optimal_k} (prefer continuous/unimodal)")
    
    if n_kde_peaks >= 3:
        evidence_for_discrete.append(f"KDE shows {n_kde_peaks} distinct peaks")
    else:
        evidence_against_discrete.append(f"KDE shows only {n_kde_peaks} peak(s)")
    
    if optimal_k == n_kde_peaks:
        evidence_for_discrete.append("GMM K matches KDE peak count (consistent)")
    elif abs(optimal_k - n_kde_peaks) <= 1:
        evidence_for_discrete.append("GMM K ≈ KDE peaks (approximately consistent)")
    else:
        evidence_against_discrete.append(f"GMM K={optimal_k} ≠ KDE peaks={n_kde_peaks} (inconsistent)")
    
    return {
        'name': name,
        'n_samples': len(values),
        'gmm_optimal_k': optimal_k,
        'kde_n_peaks': n_kde_peaks,
        'kde_peak_positions': peak_positions.tolist() if isinstance(peak_positions, np.ndarray) else list(peak_positions),
        'bic_values': gmm_result['bic_values'],
        'cluster_info': cluster_info,
        'evidence_for': evidence_for_discrete,
        'evidence_against': evidence_against_discrete,
        'conclusion': 'SUPPORTS discrete spectrum' if len(evidence_for_discrete) > len(evidence_against_discrete) else 'DOES NOT support discrete spectrum',
    }

# =============================================================================
# KOIDE ANALYSIS (FIXED - ON MASS PROXY)
# =============================================================================

def koide_analysis_on_mass(metrics_list: List[TopologyMetrics], 
                           mass_type: str = 'quadratic') -> Dict:
    """
    Apply Koide formula to MASS PROXY, not raw curvature.
    
    Koide relation: Q = (m₁ + m₂ + m₃) / (√m₁ + √m₂ + √m₃)² = 2/3
    
    Args:
        mass_type: 'linear' (κL) or 'quadratic' (κ²L)
    """
    # Get valid metrics only
    valid_metrics = [m for m in metrics_list if m.is_valid]
    
    if len(valid_metrics) < 9:  # Need enough for 3 clusters
        return {'valid': False, 'reason': 'Insufficient valid data'}
    
    # Compute mass proxy
    if mass_type == 'quadratic':
        masses = np.array([m.mass_proxy_quadratic for m in valid_metrics])
    else:
        masses = np.array([m.mass_proxy_linear for m in valid_metrics])
    
    # Use GMM to find natural clusters (not forced K=3)
    gmm_result = fit_gmm_with_bic(masses, max_components=6)
    optimal_k = gmm_result['optimal_k']
    
    result = {
        'mass_type': mass_type,
        'n_samples': len(masses),
        'optimal_k': optimal_k,
        'masses': masses.tolist(),
    }
    
    # Only compute Koide if data naturally suggests K=3
    if optimal_k == 3:
        best_gmm = gmm_result['models'][3]
        centroids = np.sort(best_gmm.means_.flatten())
        
        m1, m2, m3 = centroids
        sum_m = m1 + m2 + m3
        sum_sqrt = np.sqrt(m1) + np.sqrt(m2) + np.sqrt(m3)
        Q = sum_m / (sum_sqrt**2) if sum_sqrt > 0 else np.nan
        
        result.update({
            'valid': True,
            'centroids': centroids.tolist(),
            'Q': float(Q),
            'target_Q': 2/3,
            'deviation': abs(Q - 2/3) if not np.isnan(Q) else np.nan,
            'interpretation': 'Koide test VALID (data naturally clusters into 3 groups)',
        })
        
        # Compare to lepton ratios
        if m1 > 0:
            result['ratio_21'] = m2 / m1
            result['ratio_31'] = m3 / m1
            result['lepton_ratio_21'] = 105.66 / 0.511  # μ/e
            result['lepton_ratio_31'] = 1776.86 / 0.511  # τ/e
    else:
        result.update({
            'valid': False,
            'reason': f'Data does not naturally cluster into 3 groups (optimal K={optimal_k})',
            'interpretation': f'Koide test INVALID - BIC prefers K={optimal_k}, not K=3',
        })
    
    return result

# =============================================================================
# VISUALIZATION (FIXED)
# =============================================================================

def plot_model_selection(values: np.ndarray, analysis: Dict, 
                         title: str = "Model Selection",
                         save_path: str = None) -> None:
    """Plot BIC curve and KDE with detected peaks."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    
    # BIC curve
    if analysis['bic_values']:
        k_range = list(range(1, len(analysis['bic_values']) + 1))
        axes[0].plot(k_range, analysis['bic_values'], 'bo-', lw=2, markersize=8)
        axes[0].axvline(analysis['gmm_optimal_k'], color='red', linestyle='--', 
                       label=f'Optimal K={analysis["gmm_optimal_k"]}')
        axes[0].set_xlabel('Number of Components (K)')
        axes[0].set_ylabel('BIC (lower = better)')
        axes[0].set_title('Model Selection by BIC')
        axes[0].legend()
        axes[0].grid(True, alpha=0.3)
    
    # Histogram with KDE
    axes[1].hist(values, bins=30, density=True, alpha=0.7, color='steelblue', 
                edgecolor='white', label='Data')
    
    kde = gaussian_kde(values)
    x_range = np.linspace(values.min(), values.max(), 500)
    axes[1].plot(x_range, kde(x_range), 'r-', lw=2, label='KDE')
    
    for peak in analysis['kde_peak_positions']:
        axes[1].axvline(peak, color='green', linestyle='--', alpha=0.7)
    
    axes[1].set_xlabel(analysis['name'])
    axes[1].set_ylabel('Density')
    axes[1].set_title(f'Distribution ({analysis["kde_n_peaks"]} KDE peaks)')
    axes[1].legend()
    
    # Evidence summary
    axes[2].axis('off')
    text = f"DISCRETE SPECTRUM ANALYSIS\n\n"
    text += f"Samples: {analysis['n_samples']}\n"
    text += f"GMM optimal K: {analysis['gmm_optimal_k']}\n"
    text += f"KDE peaks: {analysis['kde_n_peaks']}\n\n"
    text += "Evidence FOR:\n"
    for e in analysis['evidence_for']:
        text += f"  ✓ {e}\n"
    text += "\nEvidence AGAINST:\n"
    for e in analysis['evidence_against']:
        text += f"  ✗ {e}\n"
    text += f"\n{analysis['conclusion']}"
    
    axes[2].text(0.1, 0.9, text, transform=axes[2].transAxes, fontsize=10,
                verticalalignment='top', fontfamily='monospace',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.suptitle(title, fontsize=14, fontweight='bold')
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()

def plot_koide_analysis_v2(koide_result: Dict, save_path: str = None) -> None:
    """Visualize Koide analysis on mass proxy."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    if 'masses' in koide_result:
        masses = np.array(koide_result['masses'])
        
        # Histogram
        axes[0].hist(masses, bins=30, density=True, alpha=0.7, color='steelblue')
        
        if koide_result['valid'] and 'centroids' in koide_result:
            colors = ['red', 'orange', 'green']
            labels = ['m₁ (e-like)', 'm₂ (μ-like)', 'm₃ (τ-like)']
            for i, c in enumerate(koide_result['centroids']):
                axes[0].axvline(c, color=colors[i], linestyle='--', lw=2, label=f'{labels[i]} = {c:.2f}')
            axes[0].legend()
        
        axes[0].set_xlabel(f'Mass Proxy ({koide_result["mass_type"]})', fontsize=12)
        axes[0].set_ylabel('Density', fontsize=12)
        axes[0].set_title('Mass Distribution with Cluster Centroids', fontsize=14)
    
    # Q comparison
    axes[1].axis('off')
    
    if koide_result['valid']:
        text = f"KOIDE RELATION TEST\n\n"
        text += f"Mass proxy: m ∝ κ² × L\n"
        text += f"Natural clusters: K = {koide_result['optimal_k']}\n\n"
        text += f"Centroids:\n"
        for i, c in enumerate(koide_result['centroids']):
            text += f"  m{i+1} = {c:.4f}\n"
        text += f"\nKoide Q = Σm / (Σ√m)²\n"
        text += f"Computed Q = {koide_result['Q']:.6f}\n"
        text += f"Target Q   = {koide_result['target_Q']:.6f}\n"
        text += f"Deviation  = {koide_result['deviation']:.6f}\n\n"
        
        if 'ratio_21' in koide_result:
            text += f"Mass ratios:\n"
            text += f"  m₂/m₁ = {koide_result['ratio_21']:.2f} (μ/e = {koide_result['lepton_ratio_21']:.2f})\n"
            text += f"  m₃/m₁ = {koide_result['ratio_31']:.2f} (τ/e = {koide_result['lepton_ratio_31']:.2f})\n"
        
        color = 'lightgreen' if koide_result['deviation'] < 0.1 else 'lightyellow'
    else:
        text = f"KOIDE RELATION TEST\n\n"
        text += f"Status: INVALID\n\n"
        text += f"Reason: {koide_result.get('reason', 'Unknown')}\n\n"
        text += koide_result.get('interpretation', '')
        color = 'lightcoral'
    
    axes[1].text(0.1, 0.9, text, transform=axes[1].transAxes, fontsize=11,
                verticalalignment='top', fontfamily='monospace',
                bbox=dict(boxstyle='round', facecolor=color, alpha=0.7))
    
    plt.suptitle('Koide Analysis on Mass Proxy (FIXED)', fontsize=14, fontweight='bold')
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()

def plot_sanity_check(metrics_list: List[TopologyMetrics], save_path: str = None) -> None:
    """Plot sanity check metrics."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    
    all_metrics = metrics_list
    valid = [m for m in all_metrics if m.is_valid]
    invalid = [m for m in all_metrics if not m.is_valid]
    
    # Arc length per residue
    arc_per_res_valid = [m.arc_per_residue for m in valid]
    arc_per_res_invalid = [m.arc_per_residue for m in invalid]
    
    if arc_per_res_valid:
        axes[0].hist(arc_per_res_valid, bins=20, alpha=0.7, color='green', label='Valid')
    if arc_per_res_invalid:
        axes[0].hist(arc_per_res_invalid, bins=20, alpha=0.7, color='red', label='Invalid')
    axes[0].axvline(CONFIG['max_arc_per_residue'], color='red', linestyle='--', 
                   label=f'Max threshold ({CONFIG["max_arc_per_residue"]} Å)')
    axes[0].axvline(3.8, color='blue', linestyle='--', label='Expected Cα-Cα (~3.8 Å)')
    axes[0].set_xlabel('Arc length per residue (Å)')
    axes[0].set_ylabel('Count')
    axes[0].set_title('Arc Length Sanity Check')
    axes[0].legend()
    
    # Max curvature
    max_kappa_valid = [m.max_curvature for m in valid]
    max_kappa_invalid = [m.max_curvature for m in invalid if m.max_curvature > 0]
    
    if max_kappa_valid:
        axes[1].hist(max_kappa_valid, bins=20, alpha=0.7, color='green', label='Valid')
    if max_kappa_invalid:
        axes[1].hist(max_kappa_invalid, bins=20, alpha=0.7, color='red', label='Invalid')
    axes[1].axvline(CONFIG['max_curvature'], color='red', linestyle='--',
                   label=f'Max threshold ({CONFIG["max_curvature"]} Å⁻¹)')
    axes[1].set_xlabel('Max curvature (Å⁻¹)')
    axes[1].set_ylabel('Count')
    axes[1].set_title('Max Curvature Sanity Check')
    axes[1].legend()
    
    # Summary pie
    axes[2].pie([len(valid), len(invalid)], labels=['Valid', 'Invalid'],
               colors=['green', 'red'], autopct='%1.1f%%', startangle=90)
    axes[2].set_title(f'Data Quality\n({len(valid)}/{len(all_metrics)} structures pass)')
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.close()

def plot_topology_scatter_v2(metrics_list: List[TopologyMetrics], 
                             save_path: str = None) -> None:
    """Scatter plots in topology space."""
    valid = [m for m in metrics_list if m.is_valid]
    
    if not valid:
        return
    
    kappas = [m.mean_curvature for m in valid]
    masses = [m.mass_proxy_quadratic for m in valid]
    gauss = [m.gauss_linking for m in valid]
    writhes = [m.writhe for m in valid]
    
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    
    # κ vs mass proxy
    axes[0].scatter(kappas, masses, alpha=0.7, s=50, c='steelblue')
    axes[0].set_xlabel('Mean Curvature κ (Å⁻¹)')
    axes[0].set_ylabel('Mass Proxy (κ²L)')
    axes[0].set_title('Curvature vs Mass Proxy')
    
    # κ vs Gauss linking
    axes[1].scatter(kappas, gauss, alpha=0.7, s=50, c='steelblue')
    axes[1].set_xlabel('Mean Curvature κ (Å⁻¹)')
    axes[1].set_ylabel('Gauss Self-Linking')
    axes[1].set_title('Curvature vs Topological Charge')
    axes[1].axhline(0, color='gray', linestyle='--', alpha=0.5)
    
    # Mass vs Writhe
    axes[2].scatter(masses, writhes, alpha=0.7, s=50, c='steelblue')
    axes[2].set_xlabel('Mass Proxy (κ²L)')
    axes[2].set_ylabel('Writhe')
    axes[2].set_title('Mass vs Geometric Writhe')
    axes[2].axhline(0, color='gray', linestyle='--', alpha=0.5)
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.close()

# =============================================================================
# MAIN ANALYSIS
# =============================================================================

def generate_report_v2(metrics_list: List[TopologyMetrics],
                       spectrum_analysis: Dict,
                       koide_result: Dict,
                       output_dir: str) -> str:
    """Generate comprehensive analysis report."""
    
    valid = [m for m in metrics_list if m.is_valid]
    invalid = [m for m in metrics_list if not m.is_valid]
    
    report = []
    report.append("=" * 70)
    report.append("PROTEIN TOPOLOGY ANALYSIS - WCT FRAMEWORK (v2 - FIXED)")
    report.append("=" * 70)
    report.append("")
    
    # Data quality
    report.append("DATA QUALITY")
    report.append("-" * 40)
    report.append(f"Total structures: {len(metrics_list)}")
    report.append(f"Valid: {len(valid)} ({100*len(valid)/len(metrics_list):.1f}%)")
    report.append(f"Invalid: {len(invalid)}")
    if invalid:
        reasons = {}
        for m in invalid:
            r = m.rejection_reason.split('=')[0] if '=' in m.rejection_reason else m.rejection_reason
            reasons[r] = reasons.get(r, 0) + 1
        for r, c in reasons.items():
            report.append(f"  - {r}: {c}")
    report.append("")
    
    # Summary statistics (valid only)
    if valid:
        kappas = [m.mean_curvature for m in valid]
        masses = [m.mass_proxy_quadratic for m in valid]
        arc_per_res = [m.arc_per_residue for m in valid]
        
        report.append("SUMMARY STATISTICS (valid structures)")
        report.append("-" * 40)
        report.append(f"Mean curvature κ: {np.mean(kappas):.6f} ± {np.std(kappas):.6f} Å⁻¹")
        report.append(f"Mass proxy (κ²L): {np.mean(masses):.2f} ± {np.std(masses):.2f}")
        report.append(f"Arc/residue: {np.mean(arc_per_res):.2f} ± {np.std(arc_per_res):.2f} Å")
        report.append("")
    
    # Discrete spectrum analysis
    report.append("DISCRETE SPECTRUM ANALYSIS")
    report.append("-" * 40)
    report.append(f"GMM optimal K (by BIC): {spectrum_analysis['gmm_optimal_k']}")
    report.append(f"KDE detected peaks: {spectrum_analysis['kde_n_peaks']}")
    report.append("")
    report.append("Evidence FOR discrete spectrum:")
    for e in spectrum_analysis['evidence_for']:
        report.append(f"  ✓ {e}")
    report.append("Evidence AGAINST:")
    for e in spectrum_analysis['evidence_against']:
        report.append(f"  ✗ {e}")
    report.append("")
    report.append(f">>> {spectrum_analysis['conclusion']}")
    report.append("")
    
    # Koide analysis
    report.append("KOIDE RELATION ANALYSIS")
    report.append("-" * 40)
    if koide_result['valid']:
        report.append(f"Mass proxy: m ∝ κ² × L")
        report.append(f"Natural clusters: K = {koide_result['optimal_k']}")
        report.append(f"Centroids: {[f'{c:.4f}' for c in koide_result['centroids']]}")
        report.append(f"")
        report.append(f"Q = Σm / (Σ√m)² = {koide_result['Q']:.6f}")
        report.append(f"Target Q (Koide) = {koide_result['target_Q']:.6f}")
        report.append(f"Deviation = {koide_result['deviation']:.6f}")
        
        if koide_result['deviation'] < 0.05:
            report.append(">>> EXCELLENT match to Koide relation!")
        elif koide_result['deviation'] < 0.15:
            report.append(">>> Moderate match to Koide relation")
        else:
            report.append(">>> Poor match to Koide relation")
    else:
        report.append(f"Status: INVALID")
        report.append(f"Reason: {koide_result.get('reason', 'Unknown')}")
        report.append(f"")
        report.append(">>> Cannot test Koide - data does not naturally form 3 clusters")
    report.append("")
    
    # WCT interpretation
    report.append("WCT INTERPRETATION")
    report.append("-" * 40)
    
    if spectrum_analysis['gmm_optimal_k'] >= 3 and spectrum_analysis['kde_n_peaks'] >= 2:
        report.append("The data shows evidence for discrete topological classes,")
        report.append("consistent with WCT prediction of curvature-locked eigenstates.")
    else:
        report.append("Current data does NOT strongly support discrete eigenstates.")
        report.append("This may indicate:")
        report.append("  - Sample size too small")
        report.append("  - Synthetic data lacks realistic topology distribution")
        report.append("  - Real proteins needed for meaningful test")
    
    report.append("")
    report.append("=" * 70)
    
    report_text = "\n".join(report)
    
    # Save report
    Path(output_dir).mkdir(exist_ok=True)
    (Path(output_dir) / "analysis_report_v2.txt").write_text(
        report_text, encoding="utf-8"
    )    
    # Save metrics
    with open(Path(output_dir) / "metrics_data_v2.json", 'w') as f:
        json.dump([m.to_dict() for m in metrics_list], f, indent=2)
    
    return report_text

def main():
    """Main analysis with all fixes applied."""
    
    print("=" * 70)
    print("PROTEIN TOPOLOGY ANALYSIS FOR WCT (v2 - FIXED)")
    print("=" * 70)
    print()
    print("Fixes applied:")
    print("  1. Arc-length sanity filter")
    print("  2. Arc-length from ORIGINAL coords")
    print("  3. GMM + BIC model selection (not forced K=3)")
    print("  4. Koide applied to mass proxy (κ²L), not raw κ")
    print()
    
    output_dir = CONFIG['output_dir']
    Path(output_dir).mkdir(exist_ok=True)
    
    # Generate data
    print("Generating synthetic structures...")
    metrics = generate_synthetic_dataset(n_each=15, include_knots=True)
    
    valid = [m for m in metrics if m.is_valid]
    print(f"\nValid structures: {len(valid)}/{len(metrics)}")
    
    if not valid:
        print("No valid structures! Check generators.")
        return
    
    # Display samples
    print("\nSample Results (valid only):")
    print("-" * 70)
    for m in valid[:5]:
        print(f"{m.pdb_id}: κ={m.mean_curvature:.4f}, L={m.arc_length:.1f}, "
              f"L/N={m.arc_per_residue:.2f}, mass={m.mass_proxy_quadratic:.2f}")
    print("...")
    
    # Discrete spectrum analysis on MASS PROXY
    print("\n" + "=" * 70)
    print("DISCRETE SPECTRUM ANALYSIS (on mass proxy κ²L)")
    print("=" * 70)
    
    masses = np.array([m.mass_proxy_quadratic for m in valid])
    spectrum_analysis = analyze_discrete_spectrum(masses, name="Mass Proxy (κ²L)")
    
    print(f"GMM optimal K (by BIC): {spectrum_analysis['gmm_optimal_k']}")
    print(f"KDE detected peaks: {spectrum_analysis['kde_n_peaks']}")
    print(f"Conclusion: {spectrum_analysis['conclusion']}")
    
    # Koide analysis
    print("\n" + "=" * 70)
    print("KOIDE RELATION TEST")
    print("=" * 70)
    
    koide_result = koide_analysis_on_mass(metrics, mass_type='quadratic')
    
    if koide_result['valid']:
        print(f"Natural clusters: K = {koide_result['optimal_k']}")
        print(f"Mass centroids: {[f'{c:.2f}' for c in koide_result['centroids']]}")
        print(f"Q = {koide_result['Q']:.6f} (target: {koide_result['target_Q']:.6f})")
        print(f"Deviation: {koide_result['deviation']:.6f}")
    else:
        print(f"INVALID: {koide_result.get('reason', 'Unknown')}")
    
    # Generate report
    report = generate_report_v2(metrics, spectrum_analysis, koide_result, output_dir)
    print("\n" + report)
    
    # Generate visualizations
    print("\nGenerating visualizations...")
    
    plot_sanity_check(metrics, save_path=f"{output_dir}/sanity_check.png")
    plot_model_selection(masses, spectrum_analysis, 
                        title="Mass Proxy Discrete Spectrum Analysis",
                        save_path=f"{output_dir}/model_selection.png")
    plot_koide_analysis_v2(koide_result, save_path=f"{output_dir}/koide_v2.png")
    plot_topology_scatter_v2(metrics, save_path=f"{output_dir}/topology_scatter_v2.png")
    
    print(f"\nAll results saved to {output_dir}/")
    
    return metrics, spectrum_analysis, koide_result

if __name__ == "__main__":
    results = main()