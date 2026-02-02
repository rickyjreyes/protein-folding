#!/usr/bin/env python3
"""
Protein Topology Analysis for Wave Confinement Theory (WCT)
============================================================

Investigates whether protein folding follows the same curvature-locking
mechanism proposed for lepton mass emergence. Tests the hypothesis that
stable protein conformations correspond to discrete topological states.

Key metrics computed:
- Mean curvature (σ) → analogous to mass density
- Gauss self-linking number → topological charge
- Writhe → geometric writhing of backbone
- Total curvature integral → total "mass" equivalent
- Torsion → helical twist contribution

Author: Ricky Reyes
Framework: Wave Confinement Theory (WCT)
"""

import numpy as np
import requests
import gzip
import io
import os
import warnings
from pathlib import Path
from dataclasses import dataclass
from typing import List, Tuple, Optional, Dict
from concurrent.futures import ThreadPoolExecutor, as_completed
import json

# Numerical / Scientific
from scipy.interpolate import splprep, splev
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
from scipy.stats import gaussian_kde
from scipy.signal import find_peaks

# Visualization
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import matplotlib.cm as cm

warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

CONFIG = {
    'smoothing_points': 500,
    'smoothing_factor': 2.0,
    'closure_extension': 50.0,
    'closure_arc_points': 50,
    'gauss_epsilon': 1e-12,
    'output_dir': 'wct_protein_analysis',
    'cache_dir': 'pdb_cache',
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
    mean_curvature: float          # σ - analogous to mass density
    total_curvature: float         # ∫κ ds - total curvature integral
    gauss_linking: float           # Self-linking number
    writhe: float                  # Geometric writhe
    mean_torsion: float            # Average torsion
    total_torsion: float           # ∫τ ds
    arc_length: float              # Total backbone length
    curvature_variance: float      # Fluctuation measure
    max_curvature: float           # Peak curvature
    gyration_radius: float         # Compactness measure
    
    def to_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items()}
    
    @property
    def curvature_density(self) -> float:
        """Curvature per unit length - WCT mass density analog."""
        return self.total_curvature / (self.arc_length + 1e-12)
    
    @property
    def topological_charge(self) -> float:
        """Combined topological invariant."""
        return self.gauss_linking + self.writhe / (2 * np.pi)

# =============================================================================
# PDB FETCHING
# =============================================================================

def fetch_pdb(pdb_id: str, cache_dir: str = None) -> Optional[str]:
    """
    Fetch PDB file from RCSB with caching.
    
    Args:
        pdb_id: 4-character PDB identifier
        cache_dir: Directory for caching downloaded files
        
    Returns:
        PDB file content as string, or None if fetch fails
    """
    cache_dir = cache_dir or CONFIG['cache_dir']
    Path(cache_dir).mkdir(exist_ok=True)
    
    cache_file = Path(cache_dir) / f"{pdb_id.lower()}.pdb"
    
    if cache_file.exists():
        return cache_file.read_text()
    
    # Try compressed first
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb.gz"
    try:
        response = requests.get(url, timeout=30)
        if response.status_code == 200:
            content = gzip.decompress(response.content).decode('utf-8')
            cache_file.write_text(content)
            return content
    except Exception:
        pass
    
    # Try uncompressed
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    try:
        response = requests.get(url, timeout=30)
        if response.status_code == 200:
            content = response.text
            cache_file.write_text(content)
            return content
    except Exception as e:
        print(f"Failed to fetch {pdb_id}: {e}")
    
    return None

def parse_pdb_content(pdb_content: str) -> Dict[str, np.ndarray]:
    """
    Parse PDB content and extract Cα coordinates by chain.
    
    Returns:
        Dictionary mapping chain_id -> Cα coordinates array
    """
    chains = {}
    
    for line in pdb_content.split('\n'):
        if line.startswith('ATOM') or line.startswith('HETATM'):
            atom_name = line[12:16].strip()
            if atom_name == 'CA':
                chain_id = line[21]
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                
                if chain_id not in chains:
                    chains[chain_id] = []
                chains[chain_id].append([x, y, z])
    
    return {k: np.array(v) for k, v in chains.items() if len(v) >= 10}

def load_pdb(pdb_source: str) -> Dict[str, np.ndarray]:
    """
    Load PDB from file path or fetch by ID.
    
    Args:
        pdb_source: Either a file path or 4-character PDB ID
        
    Returns:
        Dictionary mapping chain_id -> Cα coordinates
    """
    if os.path.isfile(pdb_source):
        with open(pdb_source, 'r') as f:
            content = f.read()
    else:
        content = fetch_pdb(pdb_source)
        if content is None:
            return {}
    
    return parse_pdb_content(content)

# =============================================================================
# CURVE PROCESSING
# =============================================================================

def smooth_curve(coords: np.ndarray, 
                 num_points: int = None, 
                 smoothing: float = None) -> np.ndarray:
    """
    Smooth backbone curve using B-spline interpolation.
    
    Args:
        coords: Nx3 array of backbone coordinates
        num_points: Number of output points
        smoothing: Smoothing factor (higher = smoother)
        
    Returns:
        Smoothed Nx3 coordinate array
    """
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
    """
    Close an open curve by extending tangent rays and connecting at infinity.
    
    This creates a well-defined topology for computing linking numbers.
    The closure preserves the intrinsic topology while regularizing boundary.
    
    Args:
        coords: Open curve coordinates
        extension: How far to extend tangent rays
        arc_points: Points in connecting arc
        
    Returns:
        Closed curve coordinates
    """
    extension = extension or CONFIG['closure_extension']
    arc_points = arc_points or CONFIG['closure_arc_points']
    
    # Get tangent directions at endpoints
    t_start = coords[1] - coords[0]
    t_end = coords[-1] - coords[-2]
    t_start /= np.linalg.norm(t_start) + 1e-12
    t_end /= np.linalg.norm(t_end) + 1e-12
    
    # Extend to "infinity" points
    p1 = coords[0] - extension * t_start
    p2 = coords[-1] + extension * t_end
    
    # Create smooth connecting arc
    arc = np.zeros((arc_points, 3))
    for i in range(arc_points):
        t = i / (arc_points - 1)
        # Smooth interpolation with curvature control
        arc[i] = (1 - t)**2 * p2 + 2*t*(1-t) * (p1 + p2)/2 + t**2 * p1
    
    # Assemble closed curve
    closed = np.vstack([coords, arc, coords[0:1]])
    return closed

# =============================================================================
# DIFFERENTIAL GEOMETRY
# =============================================================================

def compute_derivatives(coords: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute first, second, and third derivatives of curve.
    
    Uses central differences for interior points, one-sided at boundaries.
    
    Returns:
        (r', r'', r''') - first, second, third derivatives
    """
    n = len(coords)
    r1 = np.zeros_like(coords)
    r2 = np.zeros_like(coords)
    r3 = np.zeros_like(coords)
    
    # Central differences for interior
    for i in range(1, n-1):
        r1[i] = (coords[i+1] - coords[i-1]) / 2
        r2[i] = coords[i+1] - 2*coords[i] + coords[i-1]
    
    for i in range(2, n-2):
        r3[i] = (coords[i+2] - 2*coords[i+1] + 2*coords[i-1] - coords[i-2]) / 2
    
    # Boundary handling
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
    """
    Compute discrete curvature κ at each point.
    
    Uses the formula: κ = |r' × r''| / |r'|³
    
    Returns:
        Array of curvature values
    """
    r1, r2, _ = compute_derivatives(coords)
    
    cross = np.cross(r1, r2)
    numerator = np.linalg.norm(cross, axis=1)
    denominator = np.linalg.norm(r1, axis=1)**3 + CONFIG['gauss_epsilon']
    
    return numerator / denominator

def compute_torsion(coords: np.ndarray) -> np.ndarray:
    """
    Compute discrete torsion τ at each point.
    
    Uses the formula: τ = (r' × r'') · r''' / |r' × r''|²
    
    Returns:
        Array of torsion values
    """
    r1, r2, r3 = compute_derivatives(coords)
    
    cross = np.cross(r1, r2)
    numerator = np.einsum('ij,ij->i', cross, r3)
    denominator = np.linalg.norm(cross, axis=1)**2 + CONFIG['gauss_epsilon']
    
    return numerator / denominator

def compute_arc_length(coords: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Compute total arc length and cumulative arc length array.
    
    Returns:
        (total_length, cumulative_lengths)
    """
    diffs = np.diff(coords, axis=0)
    segment_lengths = np.linalg.norm(diffs, axis=1)
    cumulative = np.concatenate([[0], np.cumsum(segment_lengths)])
    return cumulative[-1], cumulative

def compute_frenet_frame(coords: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute Frenet-Serret frame (T, N, B) at each point.
    
    Returns:
        (tangent, normal, binormal) arrays
    """
    r1, r2, _ = compute_derivatives(coords)
    
    # Tangent: T = r'/|r'|
    T = r1 / (np.linalg.norm(r1, axis=1, keepdims=True) + 1e-12)
    
    # Binormal: B = (r' × r'')/|r' × r''|
    cross = np.cross(r1, r2)
    B = cross / (np.linalg.norm(cross, axis=1, keepdims=True) + 1e-12)
    
    # Normal: N = B × T
    N = np.cross(B, T)
    
    return T, N, B

# =============================================================================
# TOPOLOGICAL INVARIANTS
# =============================================================================

def gauss_linking_integral(curve: np.ndarray, subsample: int = 50) -> float:
    """
    Compute Gauss self-linking integral (optimized with subsampling).
    
    Lk = (1/4π) ∮∮ (r_i - r_j) · (dr_i × dr_j) / |r_i - r_j|³
    
    This is the key topological invariant connecting to WCT mass quantization.
    Integer or half-integer values indicate topological sectors.
    
    Args:
        curve: Closed curve coordinates
        subsample: Max points to use (for speed)
    """
    # Subsample for speed if needed
    if len(curve) > subsample:
        indices = np.linspace(0, len(curve)-1, subsample, dtype=int)
        curve = curve[indices]
    
    N = len(curve)
    eps = CONFIG['gauss_epsilon']
    
    # Vectorized computation
    dr = np.diff(curve, axis=0)  # Tangent vectors
    
    link = 0.0
    skip = 3  # Skip nearby points
    
    for i in range(N - 1):
        # Batch compute for all j > i + skip
        j_range = np.arange(i + skip, N - 1)
        if len(j_range) == 0:
            continue
        
        R = curve[i] - curve[j_range]  # (M, 3)
        R_norm = np.linalg.norm(R, axis=1)  # (M,)
        
        # Cross product dr[i] × dr[j]
        cross = np.cross(dr[i], dr[j_range])  # (M, 3)
        
        # Dot product with R
        dots = np.einsum('ij,ij->i', cross, R)  # (M,)
        
        # Sum contributions (avoiding near-singularities)
        valid = R_norm > eps
        link += np.sum(dots[valid] / (R_norm[valid]**3))
    
    return link / (4 * np.pi)

def compute_writhe(curve: np.ndarray, subsample: int = 50) -> float:
    """
    Compute writhe using simplified estimation.
    
    Writhe measures non-planar coiling independent of local twisting.
    For proteins, high writhe indicates complex 3D topology.
    
    Uses a faster approximation based on signed crossing number.
    """
    # Subsample for speed
    if len(curve) > subsample:
        indices = np.linspace(0, len(curve)-1, subsample, dtype=int)
        curve = curve[indices]
    
    N = len(curve)
    eps = CONFIG['gauss_epsilon']
    
    # Use directional writhe approximation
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
            
            # Simplified solid angle contribution
            cross = np.cross(r12, r34)
            omega = np.dot(cross, R) / (R_norm**3 + eps)
            writhe += omega
    
    return writhe / (4 * np.pi)

def compute_gyration_radius(coords: np.ndarray) -> float:
    """
    Compute radius of gyration - measure of compactness.
    
    R_g² = (1/N) Σ |r_i - r_cm|²
    """
    center = np.mean(coords, axis=0)
    deviations = coords - center
    return np.sqrt(np.mean(np.sum(deviations**2, axis=1)))

# =============================================================================
# FULL ANALYSIS PIPELINE
# =============================================================================

def analyze_chain(coords: np.ndarray, pdb_id: str, chain_id: str) -> Optional[TopologyMetrics]:
    """
    Perform complete topological analysis on a single chain.
    
    Args:
        coords: Raw Cα coordinates
        pdb_id: PDB identifier
        chain_id: Chain identifier
        
    Returns:
        TopologyMetrics object with all computed values
    """
    if len(coords) < 10:
        return None
    
    try:
        # Smooth the curve
        smooth = smooth_curve(coords)
        
        # Compute differential geometry
        kappa = compute_curvature(smooth)
        tau = compute_torsion(smooth)
        arc_length, _ = compute_arc_length(smooth)
        
        # Close curve and compute topology
        closed = close_curve_at_infinity(smooth)
        gauss = gauss_linking_integral(closed)
        writhe = compute_writhe(closed)
        
        # Gyration radius from original coordinates
        rg = compute_gyration_radius(coords)
        
        return TopologyMetrics(
            pdb_id=pdb_id,
            chain_id=chain_id,
            num_residues=len(coords),
            mean_curvature=np.mean(kappa),
            total_curvature=np.trapz(kappa),
            gauss_linking=gauss,
            writhe=writhe,
            mean_torsion=np.mean(tau),
            total_torsion=np.trapz(tau),
            arc_length=arc_length,
            curvature_variance=np.var(kappa),
            max_curvature=np.max(kappa),
            gyration_radius=rg
        )
    except Exception as e:
        print(f"Error analyzing {pdb_id}:{chain_id}: {e}")
        return None

def analyze_pdb(pdb_source: str) -> List[TopologyMetrics]:
    """
    Analyze all chains in a PDB structure.
    
    Args:
        pdb_source: File path or PDB ID
        
    Returns:
        List of TopologyMetrics for each chain
    """
    pdb_id = Path(pdb_source).stem if os.path.isfile(pdb_source) else pdb_source
    chains = load_pdb(pdb_source)
    
    results = []
    for chain_id, coords in chains.items():
        metrics = analyze_chain(coords, pdb_id, chain_id)
        if metrics:
            results.append(metrics)
    
    return results

def batch_analyze(pdb_list: List[str], max_workers: int = 4) -> List[TopologyMetrics]:
    """
    Analyze multiple PDB structures in parallel.
    
    Args:
        pdb_list: List of PDB IDs or file paths
        max_workers: Number of parallel workers
        
    Returns:
        Combined list of all TopologyMetrics
    """
    all_results = []
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(analyze_pdb, pdb): pdb for pdb in pdb_list}
        
        for future in as_completed(futures):
            pdb = futures[future]
            try:
                results = future.result()
                all_results.extend(results)
                print(f"✓ Analyzed {pdb}: {len(results)} chains")
            except Exception as e:
                print(f"✗ Failed {pdb}: {e}")
    
    return all_results

# =============================================================================
# CLUSTERING & STATISTICAL ANALYSIS
# =============================================================================

def extract_feature_matrix(metrics_list: List[TopologyMetrics]) -> Tuple[np.ndarray, List[str]]:
    """
    Extract feature matrix for clustering analysis.
    
    Returns:
        (feature_matrix, feature_names)
    """
    features = []
    for m in metrics_list:
        features.append([
            m.mean_curvature,
            m.curvature_density,
            m.gauss_linking,
            m.writhe,
            m.mean_torsion,
            np.log(m.num_residues + 1),  # Log-scale for size
        ])
    
    feature_names = [
        'mean_κ', 'κ_density', 'gauss_link', 
        'writhe', 'mean_τ', 'log_N'
    ]
    
    return np.array(features), feature_names

def find_topological_clusters(metrics_list: List[TopologyMetrics], 
                              n_clusters: int = None) -> Tuple[np.ndarray, Dict]:
    """
    Identify discrete topological clusters.
    
    Uses hierarchical clustering on curvature and linking metrics.
    Tests WCT hypothesis that stable states form discrete clusters.
    
    Returns:
        (cluster_labels, cluster_stats)
    """
    X, names = extract_feature_matrix(metrics_list)
    
    # Standardize features
    X_std = (X - np.mean(X, axis=0)) / (np.std(X, axis=0) + 1e-12)
    
    # Hierarchical clustering
    Z = linkage(X_std, method='ward')
    
    # Determine optimal clusters if not specified
    if n_clusters is None:
        # Use gap statistic or silhouette - here using fixed for simplicity
        n_clusters = min(5, len(metrics_list) // 10 + 2)
    
    labels = fcluster(Z, n_clusters, criterion='maxclust')
    
    # Compute cluster statistics
    cluster_stats = {}
    for c in range(1, n_clusters + 1):
        mask = labels == c
        if np.sum(mask) > 0:
            cluster_data = X[mask]
            cluster_stats[c] = {
                'count': int(np.sum(mask)),
                'mean_curvature': float(np.mean(cluster_data[:, 0])),
                'mean_gauss': float(np.mean(cluster_data[:, 2])),
                'mean_writhe': float(np.mean(cluster_data[:, 3])),
                'std_curvature': float(np.std(cluster_data[:, 0])),
            }
    
    return labels, cluster_stats

def analyze_curvature_distribution(metrics_list: List[TopologyMetrics]) -> Dict:
    """
    Analyze distribution of curvature values for discrete peaks.
    
    WCT predicts that mean curvature should cluster around discrete values
    corresponding to mass eigenstates.
    
    Returns:
        Dictionary with distribution analysis
    """
    kappas = np.array([m.mean_curvature for m in metrics_list])
    
    # KDE for smooth density estimation
    kde = gaussian_kde(kappas)
    x_range = np.linspace(kappas.min(), kappas.max(), 500)
    density = kde(x_range)
    
    # Find peaks in density
    peaks, properties = find_peaks(density, prominence=0.1*np.max(density))
    peak_positions = x_range[peaks]
    
    return {
        'kappa_values': kappas,
        'kde_x': x_range,
        'kde_density': density,
        'peak_positions': peak_positions,
        'n_peaks': len(peaks),
        'mean': float(np.mean(kappas)),
        'std': float(np.std(kappas)),
    }

def compute_mass_ratios(metrics_list: List[TopologyMetrics]) -> Dict:
    """
    Compute ratios analogous to lepton mass ratios.
    
    Tests if curvature ratios match electron:muon:tau ≈ 1:207:3477
    
    Returns:
        Dictionary with ratio analysis
    """
    kappas = np.array([m.mean_curvature for m in metrics_list])
    kappas_sorted = np.sort(kappas)
    
    # Find clusters by percentile (approximating discrete states)
    p25 = np.percentile(kappas, 25)
    p50 = np.percentile(kappas, 50)
    p75 = np.percentile(kappas, 75)
    
    # Compute ratios
    if p25 > 0:
        ratio_50_25 = p50 / p25
        ratio_75_25 = p75 / p25
    else:
        ratio_50_25 = ratio_75_25 = np.nan
    
    # Lepton mass ratios for comparison
    m_e = 0.511  # MeV
    m_mu = 105.66
    m_tau = 1776.86
    
    lepton_ratios = {
        'mu/e': m_mu / m_e,
        'tau/e': m_tau / m_e,
        'tau/mu': m_tau / m_mu,
    }
    
    return {
        'curvature_ratios': {
            'p50/p25': ratio_50_25,
            'p75/p25': ratio_75_25,
        },
        'lepton_ratios': lepton_ratios,
        'percentiles': {'p25': p25, 'p50': p50, 'p75': p75}
    }

def koide_analysis(metrics_list: List[TopologyMetrics]) -> Dict:
    """
    Apply Koide formula analysis to curvature values.
    
    Koide relation: Q = (m_e + m_μ + m_τ) / (√m_e + √m_μ + √m_τ)² = 2/3
    
    Tests if protein curvature clusters satisfy similar relations.
    """
    kappas = np.array([m.mean_curvature for m in metrics_list])
    
    # Find three main clusters
    from scipy.cluster.vq import kmeans, vq
    
    if len(kappas) < 3:
        return {'Q': np.nan, 'valid': False}
    
    # K-means with 3 clusters
    try:
        centroids, _ = kmeans(kappas, 3)
        centroids = np.sort(centroids)
        
        k1, k2, k3 = centroids
        
        # Compute Koide-like Q
        sum_k = k1 + k2 + k3
        sum_sqrt = np.sqrt(k1) + np.sqrt(k2) + np.sqrt(k3)
        Q = sum_k / (sum_sqrt**2) if sum_sqrt > 0 else np.nan
        
        return {
            'Q': float(Q),
            'centroids': centroids.tolist(),
            'target_Q': 2/3,
            'deviation': abs(Q - 2/3) if not np.isnan(Q) else np.nan,
            'valid': True
        }
    except Exception:
        return {'Q': np.nan, 'valid': False}

# =============================================================================
# VISUALIZATION
# =============================================================================

def plot_curvature_histogram(metrics_list: List[TopologyMetrics], 
                             save_path: str = None) -> None:
    """Plot histogram of mean curvature values with KDE."""
    dist = analyze_curvature_distribution(metrics_list)
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    # Histogram
    ax.hist(dist['kappa_values'], bins=50, density=True, alpha=0.7, 
            color='steelblue', edgecolor='white', label='Data')
    
    # KDE
    ax.plot(dist['kde_x'], dist['kde_density'], 'r-', lw=2, label='KDE')
    
    # Mark peaks
    for peak in dist['peak_positions']:
        ax.axvline(peak, color='green', linestyle='--', alpha=0.7)
    
    ax.set_xlabel('Mean Curvature κ (Å⁻¹)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.set_title(f'Curvature Distribution (N={len(metrics_list)}, {dist["n_peaks"]} peaks detected)', 
                 fontsize=14)
    ax.legend()
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.show()

def plot_topology_scatter(metrics_list: List[TopologyMetrics],
                          labels: np.ndarray = None,
                          save_path: str = None) -> None:
    """2D scatter plot of curvature vs Gauss linking."""
    
    kappas = [m.mean_curvature for m in metrics_list]
    gauss = [m.gauss_linking for m in metrics_list]
    writhes = [m.writhe for m in metrics_list]
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    
    # Curvature vs Gauss linking
    if labels is not None:
        scatter = axes[0].scatter(kappas, gauss, c=labels, cmap='viridis', 
                                   alpha=0.7, s=50)
        plt.colorbar(scatter, ax=axes[0], label='Cluster')
    else:
        axes[0].scatter(kappas, gauss, alpha=0.7, s=50, c='steelblue')
    
    axes[0].set_xlabel('Mean Curvature κ', fontsize=12)
    axes[0].set_ylabel('Gauss Self-Linking', fontsize=12)
    axes[0].set_title('Curvature vs Topological Charge', fontsize=14)
    axes[0].axhline(0, color='gray', linestyle='--', alpha=0.5)
    
    # Curvature vs Writhe
    if labels is not None:
        scatter = axes[1].scatter(kappas, writhes, c=labels, cmap='viridis',
                                   alpha=0.7, s=50)
        plt.colorbar(scatter, ax=axes[1], label='Cluster')
    else:
        axes[1].scatter(kappas, writhes, alpha=0.7, s=50, c='steelblue')
    
    axes[1].set_xlabel('Mean Curvature κ', fontsize=12)
    axes[1].set_ylabel('Writhe', fontsize=12)
    axes[1].set_title('Curvature vs Geometric Writhe', fontsize=14)
    axes[1].axhline(0, color='gray', linestyle='--', alpha=0.5)
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.show()

def plot_3d_topology_space(metrics_list: List[TopologyMetrics],
                           labels: np.ndarray = None,
                           save_path: str = None) -> None:
    """3D scatter in (curvature, gauss, writhe) space."""
    
    fig = plt.figure(figsize=(12, 10))
    ax = fig.add_subplot(111, projection='3d')
    
    kappas = [m.mean_curvature for m in metrics_list]
    gauss = [m.gauss_linking for m in metrics_list]
    writhes = [m.writhe for m in metrics_list]
    
    if labels is not None:
        scatter = ax.scatter(kappas, gauss, writhes, c=labels, cmap='viridis',
                             s=50, alpha=0.7)
        plt.colorbar(scatter, ax=ax, label='Cluster', shrink=0.5)
    else:
        ax.scatter(kappas, gauss, writhes, c='steelblue', s=50, alpha=0.7)
    
    ax.set_xlabel('Mean Curvature κ', fontsize=11)
    ax.set_ylabel('Gauss Self-Linking', fontsize=11)
    ax.set_zlabel('Writhe', fontsize=11)
    ax.set_title('Topological Phase Space\n(WCT: Discrete clusters = mass eigenstates)', 
                 fontsize=14)
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.show()

def plot_koide_analysis(metrics_list: List[TopologyMetrics],
                        save_path: str = None) -> None:
    """Visualize Koide relation analysis."""
    koide = koide_analysis(metrics_list)
    kappas = np.array([m.mean_curvature for m in metrics_list])
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Histogram with cluster centroids
    axes[0].hist(kappas, bins=50, density=True, alpha=0.7, color='steelblue')
    
    if koide['valid']:
        for i, c in enumerate(koide['centroids']):
            axes[0].axvline(c, color=['red', 'orange', 'green'][i], 
                           linestyle='--', lw=2,
                           label=f'κ_{i+1} = {c:.4f}')
    
    axes[0].set_xlabel('Mean Curvature κ', fontsize=12)
    axes[0].set_ylabel('Density', fontsize=12)
    axes[0].set_title('Curvature Distribution with K-means Centroids', fontsize=14)
    axes[0].legend()
    
    # Q value comparison
    if koide['valid']:
        Q_vals = [koide['Q'], 2/3]
        labels = ['Protein Q', 'Koide Q = 2/3']
        colors = ['steelblue', 'red']
        
        bars = axes[1].bar(labels, Q_vals, color=colors, alpha=0.8)
        axes[1].set_ylabel('Q Value', fontsize=12)
        axes[1].set_title(f'Koide-like Relation Test\nQ = {koide["Q"]:.4f} (target: 0.6667)', 
                         fontsize=14)
        axes[1].axhline(2/3, color='red', linestyle='--', alpha=0.5)
        
        # Annotate deviation
        if not np.isnan(koide['deviation']):
            axes[1].text(0.5, 0.9, f'Deviation: {koide["deviation"]:.4f}',
                        transform=axes[1].transAxes, fontsize=12,
                        ha='center', va='top')
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.show()

def plot_backbone_3d(coords: np.ndarray, title: str = "Protein Backbone",
                     color_by_curvature: bool = True,
                     save_path: str = None) -> None:
    """3D visualization of protein backbone colored by curvature."""
    
    smooth = smooth_curve(coords)
    kappa = compute_curvature(smooth)
    
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    if color_by_curvature:
        # Color by local curvature
        kappa_plot = np.concatenate([kappa, [kappa[-1]]])  # Pad to match coords
        points = smooth.reshape(-1, 1, 3)
        segments = np.concatenate([points[:-1], points[1:]], axis=1)
        
        # Plot line segments with color
        for i in range(len(smooth) - 1):
            ax.plot(smooth[i:i+2, 0], smooth[i:i+2, 1], smooth[i:i+2, 2],
                   color=cm.viridis(kappa_plot[i] / (np.max(kappa) + 1e-12)),
                   linewidth=2)
        
        # Colorbar
        sm = plt.cm.ScalarMappable(cmap='viridis', 
                                    norm=plt.Normalize(vmin=0, vmax=np.max(kappa)))
        sm.set_array([])
        plt.colorbar(sm, ax=ax, label='Curvature κ', shrink=0.5)
    else:
        ax.plot(smooth[:, 0], smooth[:, 1], smooth[:, 2], 'b-', linewidth=2)
    
    ax.set_xlabel('X (Å)')
    ax.set_ylabel('Y (Å)')
    ax.set_zlabel('Z (Å)')
    ax.set_title(title)
    
    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=150)
    plt.show()

# =============================================================================
# REPORT GENERATION
# =============================================================================

def generate_report(metrics_list: List[TopologyMetrics], 
                    output_dir: str = None) -> str:
    """
    Generate comprehensive analysis report.
    
    Returns:
        Report as string
    """
    output_dir = output_dir or CONFIG['output_dir']
    Path(output_dir).mkdir(exist_ok=True)
    
    # Run analyses
    labels, cluster_stats = find_topological_clusters(metrics_list)
    dist = analyze_curvature_distribution(metrics_list)
    ratios = compute_mass_ratios(metrics_list)
    koide = koide_analysis(metrics_list)
    
    report = []
    report.append("=" * 70)
    report.append("PROTEIN TOPOLOGY ANALYSIS - WAVE CONFINEMENT THEORY FRAMEWORK")
    report.append("=" * 70)
    report.append("")
    
    # Summary statistics
    report.append("SUMMARY STATISTICS")
    report.append("-" * 40)
    report.append(f"Total structures analyzed: {len(metrics_list)}")
    report.append(f"Mean curvature (κ): {dist['mean']:.6f} ± {dist['std']:.6f} Å⁻¹")
    report.append(f"Peaks detected in κ distribution: {dist['n_peaks']}")
    report.append("")
    
    # Cluster analysis
    report.append("TOPOLOGICAL CLUSTER ANALYSIS")
    report.append("-" * 40)
    for c, stats in cluster_stats.items():
        report.append(f"Cluster {c}: {stats['count']} structures")
        report.append(f"  Mean κ: {stats['mean_curvature']:.6f}")
        report.append(f"  Mean Gauss: {stats['mean_gauss']:.4f}")
        report.append(f"  Mean Writhe: {stats['mean_writhe']:.4f}")
    report.append("")
    
    # Koide analysis
    report.append("KOIDE RELATION ANALYSIS")
    report.append("-" * 40)
    if koide['valid']:
        report.append(f"Q = (κ₁ + κ₂ + κ₃) / (√κ₁ + √κ₂ + √κ₃)²")
        report.append(f"Computed Q: {koide['Q']:.6f}")
        report.append(f"Target Q (Koide): {koide['target_Q']:.6f}")
        report.append(f"Deviation: {koide['deviation']:.6f}")
        report.append(f"Cluster centroids: {koide['centroids']}")
    else:
        report.append("Insufficient data for Koide analysis")
    report.append("")
    
    # WCT interpretation
    report.append("WCT INTERPRETATION")
    report.append("-" * 40)
    report.append("If discrete curvature clusters exist, this supports the WCT")
    report.append("hypothesis that stable configurations correspond to")
    report.append("curvature-locked eigenstates, analogous to lepton masses.")
    report.append("")
    
    if dist['n_peaks'] >= 3:
        report.append("✓ Multiple discrete peaks detected - consistent with WCT")
    else:
        report.append("△ Fewer than 3 peaks - larger dataset may be needed")
    
    if koide['valid'] and koide['deviation'] < 0.1:
        report.append("✓ Koide-like relation approximately satisfied")
    elif koide['valid']:
        report.append(f"△ Koide deviation = {koide['deviation']:.4f} (moderate)")
    
    report.append("")
    report.append("=" * 70)
    
    report_text = "\n".join(report)
    
    # Save report
    report_path = Path(output_dir) / "analysis_report.txt"
    report_path.write_text(report_text, encoding="utf-8")
    
    # Save raw data
    data_path = Path(output_dir) / "metrics_data.json"
    with open(data_path, 'w') as f:
        json.dump([m.to_dict() for m in metrics_list], f, indent=2)
    
    return report_text

# =============================================================================
# CURATED PDB LISTS
# =============================================================================

# Representative structures across fold classes
FOLD_CLASS_PDBS = {
    'alpha': ['1MBN', '1HHO', '2HHB', '1LFD', '1UTG'],  # All-alpha (myoglobin, hemoglobin)
    'beta': ['1TIM', '1ADS', '1PKY', '2PCY', '1AQB'],   # All-beta (TIM barrel, immunoglobulin)
    'alpha_beta': ['4ENL', '1LYZ', '1RNB', '2RN2'],     # Mixed alpha/beta
    'small': ['1ZNF', '1IGD', '1L2Y', '1VII'],          # Small proteins/peptides
    'membrane': ['1BRD', '3EML', '4HYO'],               # Membrane proteins
}

# Diverse test set
DIVERSE_TEST_SET = [
    '1MBN',  # Myoglobin - simple alpha helix bundle
    '1TIM',  # TIM barrel - classic alpha/beta
    '1LYZ',  # Lysozyme - mixed structure
    '1AQB',  # Immunoglobulin fold
    '1IGD',  # Small protein
    '2HHB',  # Hemoglobin - quaternary structure
    '4ENL',  # Enolase - larger enzyme
    '1PKY',  # Pyruvate kinase
    '1L2Y',  # Trp-cage - minimal folder
    '3EML',  # Membrane protein
]

# Expanded set for statistical power
EXTENDED_SET = [
    # Alpha helical
    '1MBN', '2HHB', '1HHO', '1COL', '1FMR', '1R69', '1UTG', '2CCY', '1LFD', '1MBA',
    # Beta sheet
    '1TIM', '1PKY', '1ADS', '2PCY', '1AQB', '1REI', '1FNF', '1TEN', '7RSA', '1BTH',
    # Mixed
    '1LYZ', '4ENL', '2RN2', '1RNB', '1AK4', '2CBA', '1GPB', '3ADK', '1PFK', '2YHX',
    # Small
    '1IGD', '1L2Y', '1VII', '1ZNF', '1WM3', '2JOF', '1CLB', '1K40', '1E0G', '1PSV',
]

# =============================================================================
# SYNTHETIC STRUCTURE GENERATION
# =============================================================================

def generate_alpha_helix(n_residues: int = 100, radius: float = 2.3, 
                         pitch: float = 5.4) -> np.ndarray:
    """
    Generate idealized alpha helix coordinates.
    
    Standard alpha helix: 3.6 residues/turn, 1.5Å rise/residue
    """
    coords = np.zeros((n_residues, 3))
    rise_per_residue = 1.5
    angle_per_residue = 2 * np.pi / 3.6
    
    for i in range(n_residues):
        theta = i * angle_per_residue
        coords[i, 0] = radius * np.cos(theta)
        coords[i, 1] = radius * np.sin(theta)
        coords[i, 2] = i * rise_per_residue
    
    return coords

def generate_beta_strand(n_residues: int = 50) -> np.ndarray:
    """Generate idealized extended beta strand."""
    coords = np.zeros((n_residues, 3))
    
    for i in range(n_residues):
        coords[i, 0] = i * 3.5  # ~3.5Å between Cα in strand
        coords[i, 1] = 0.5 * np.sin(i * np.pi)  # Slight pleating
        coords[i, 2] = 0
    
    return coords

def generate_beta_barrel(n_strands: int = 8, strand_length: int = 12) -> np.ndarray:
    """Generate beta barrel structure."""
    coords = []
    radius = 10.0
    
    for s in range(n_strands):
        theta = 2 * np.pi * s / n_strands
        for i in range(strand_length):
            x = radius * np.cos(theta + 0.1 * i)
            y = radius * np.sin(theta + 0.1 * i)
            z = i * 3.5 + (s % 2) * 1.5  # Alternating offset
            coords.append([x, y, z])
    
    return np.array(coords)

def generate_trefoil_knot(n_points: int = 200, scale: float = 20.0) -> np.ndarray:
    """
    Generate trefoil knot - simplest non-trivial knot topology.
    
    This represents a higher topological charge state.
    """
    t = np.linspace(0, 2 * np.pi, n_points)
    
    x = scale * (np.sin(t) + 2 * np.sin(2 * t))
    y = scale * (np.cos(t) - 2 * np.cos(2 * t))
    z = scale * (-np.sin(3 * t))
    
    return np.column_stack([x, y, z])

def generate_figure_eight_knot(n_points: int = 200, scale: float = 15.0) -> np.ndarray:
    """
    Generate figure-8 knot - next simplest knot.
    
    Higher topological complexity than trefoil.
    """
    t = np.linspace(0, 2 * np.pi, n_points)
    
    x = scale * (2 + np.cos(2*t)) * np.cos(3*t)
    y = scale * (2 + np.cos(2*t)) * np.sin(3*t)
    z = scale * np.sin(4*t)
    
    return np.column_stack([x, y, z])

def generate_supercoiled_helix(n_residues: int = 150, 
                                minor_radius: float = 2.3,
                                major_radius: float = 15.0,
                                major_pitch: float = 40.0) -> np.ndarray:
    """
    Generate supercoiled helix (helix of helix).
    
    Models coiled-coil proteins and DNA-like supercoiling.
    """
    coords = np.zeros((n_residues, 3))
    
    minor_pitch = 5.4
    minor_angle_per_res = 2 * np.pi / 3.6
    major_angle_per_res = 2 * np.pi * minor_pitch / major_pitch / 3.6
    
    for i in range(n_residues):
        minor_theta = i * minor_angle_per_res
        major_theta = i * major_angle_per_res
        
        # Position on minor helix
        local_x = minor_radius * np.cos(minor_theta)
        local_y = minor_radius * np.sin(minor_theta)
        
        # Transform to major helix frame
        coords[i, 0] = (major_radius + local_x) * np.cos(major_theta)
        coords[i, 1] = (major_radius + local_x) * np.sin(major_theta)
        coords[i, 2] = i * 1.5 + local_y
    
    return coords

def generate_random_coil(n_residues: int = 100, step_size: float = 3.8) -> np.ndarray:
    """
    Generate random coil structure using self-avoiding random walk.
    
    Models unfolded or intrinsically disordered proteins.
    """
    coords = np.zeros((n_residues, 3))
    
    for i in range(1, n_residues):
        # Random direction
        theta = np.random.uniform(0, 2 * np.pi)
        phi = np.random.uniform(0, np.pi)
        
        dx = step_size * np.sin(phi) * np.cos(theta)
        dy = step_size * np.sin(phi) * np.sin(theta)
        dz = step_size * np.cos(phi)
        
        coords[i] = coords[i-1] + [dx, dy, dz]
    
    return coords

def generate_synthetic_dataset(n_each: int = 10, 
                               include_knots: bool = True) -> List[TopologyMetrics]:
    """
    Generate synthetic structures spanning topological classes.
    
    This creates a controlled dataset for testing WCT predictions:
    - Simple structures (low κ, low linking)
    - Helical structures (moderate κ)
    - Knotted structures (high linking numbers)
    
    Args:
        n_each: Number of structures per class
        include_knots: Whether to include knotted structures
        
    Returns:
        List of TopologyMetrics for synthetic structures
    """
    metrics = []
    
    print("Generating synthetic protein-like structures...")
    
    # Class 1: Alpha helices (electron-like - simplest stable config)
    print("  Generating alpha helices...")
    for i in range(n_each):
        n_res = np.random.randint(50, 150)
        coords = generate_alpha_helix(n_res)
        # Add slight noise
        coords += np.random.normal(0, 0.3, coords.shape)
        m = analyze_chain(coords, f"SYNTH_ALPHA_{i}", "A")
        if m:
            metrics.append(m)
    
    # Class 2: Beta structures (muon-like - more complex)
    print("  Generating beta barrels...")
    for i in range(n_each):
        n_strands = np.random.randint(6, 12)
        strand_len = np.random.randint(8, 15)
        coords = generate_beta_barrel(n_strands, strand_len)
        coords += np.random.normal(0, 0.5, coords.shape)
        m = analyze_chain(coords, f"SYNTH_BETA_{i}", "A")
        if m:
            metrics.append(m)
    
    # Class 3: Supercoiled (tau-like - highest complexity)
    print("  Generating supercoiled structures...")
    for i in range(n_each):
        n_res = np.random.randint(100, 200)
        coords = generate_supercoiled_helix(n_res)
        coords += np.random.normal(0, 0.5, coords.shape)
        m = analyze_chain(coords, f"SYNTH_COIL_{i}", "A")
        if m:
            metrics.append(m)
    
    if include_knots:
        # Class 4: Trefoil knots
        print("  Generating trefoil knots...")
        for i in range(n_each // 2):
            n_pts = np.random.randint(150, 250)
            scale = np.random.uniform(15, 25)
            coords = generate_trefoil_knot(n_pts, scale)
            coords += np.random.normal(0, 0.5, coords.shape)
            m = analyze_chain(coords, f"SYNTH_TREFOIL_{i}", "A")
            if m:
                metrics.append(m)
        
        # Class 5: Figure-8 knots
        print("  Generating figure-8 knots...")
        for i in range(n_each // 2):
            n_pts = np.random.randint(150, 250)
            scale = np.random.uniform(12, 20)
            coords = generate_figure_eight_knot(n_pts, scale)
            coords += np.random.normal(0, 0.5, coords.shape)
            m = analyze_chain(coords, f"SYNTH_FIG8_{i}", "A")
            if m:
                metrics.append(m)
    
    # Class 6: Random coils (baseline)
    print("  Generating random coils...")
    for i in range(n_each):
        n_res = np.random.randint(50, 150)
        coords = generate_random_coil(n_res)
        m = analyze_chain(coords, f"SYNTH_RANDOM_{i}", "A")
        if m:
            metrics.append(m)
    
    print(f"  Generated {len(metrics)} structures total")
    return metrics

# =============================================================================
# WCT MASS CORRESPONDENCE ANALYSIS
# =============================================================================

def wct_mass_correspondence(metrics_list: List[TopologyMetrics]) -> Dict:
    """
    Analyze correspondence between topological metrics and WCT mass predictions.
    
    WCT proposes: m ∝ ∫κ² dV (curvature integral gives mass)
    
    Tests:
    1. Do structures cluster into discrete curvature families?
    2. Do cluster ratios match lepton mass ratios?
    3. Is there a Koide-like relation?
    """
    
    # Compute "WCT mass" analog: σ² × V ~ κ² × length
    wct_masses = []
    for m in metrics_list:
        # Curvature-locked mass ∝ κ² × arc_length
        wct_m = m.mean_curvature**2 * m.arc_length
        wct_masses.append(wct_m)
    
    wct_masses = np.array(wct_masses)
    
    # Find natural clusters using GMM
    from scipy.cluster.vq import kmeans, vq
    
    # Try clustering into 3 groups (electron, muon, tau analogs)
    if len(wct_masses) >= 3:
        centroids, _ = kmeans(wct_masses, 3)
        centroids = np.sort(centroids)
        labels, _ = vq(wct_masses, centroids)
        
        # Compute ratios
        if centroids[0] > 0:
            ratio_21 = centroids[1] / centroids[0]
            ratio_31 = centroids[2] / centroids[0]
        else:
            ratio_21 = ratio_31 = np.nan
        
        # Lepton mass ratios
        m_e, m_mu, m_tau = 0.511, 105.66, 1776.86
        lepton_21 = m_mu / m_e
        lepton_31 = m_tau / m_e
        
        return {
            'wct_masses': wct_masses,
            'centroids': centroids,
            'labels': labels,
            'ratio_21': ratio_21,
            'ratio_31': ratio_31,
            'lepton_ratio_21': lepton_21,
            'lepton_ratio_31': lepton_31,
            'match_quality': {
                'ratio_21_error': abs(ratio_21 - lepton_21) / lepton_21 if not np.isnan(ratio_21) else np.nan,
                'ratio_31_error': abs(ratio_31 - lepton_31) / lepton_31 if not np.isnan(ratio_31) else np.nan,
            }
        }
    
    return {'error': 'Insufficient data'}

def analyze_hardening_dynamics(coords: np.ndarray, 
                                n_steps: int = 100,
                                temperature: float = 1.0) -> Dict:
    """
    Simulate "hardening" process - curvature stabilization over time.
    
    Models how random initial configurations settle into curvature-locked states.
    Uses gradient descent on curvature variance to simulate energy minimization.
    """
    smooth = smooth_curve(coords, num_points=200)
    history = []
    
    current = smooth.copy()
    
    for step in range(n_steps):
        kappa = compute_curvature(current)
        variance = np.var(kappa)
        mean_k = np.mean(kappa)
        
        history.append({
            'step': step,
            'mean_curvature': mean_k,
            'curvature_variance': variance,
            'total_curvature': np.sum(kappa),
        })
        
        # Gradient step: smooth toward lower variance
        # Simple local averaging
        new_coords = np.zeros_like(current)
        new_coords[0] = current[0]
        new_coords[-1] = current[-1]
        
        smoothing = 0.1 * np.exp(-step / 50)  # Decreasing smoothing
        for i in range(1, len(current) - 1):
            new_coords[i] = (1 - smoothing) * current[i] + smoothing * (
                current[i-1] + current[i+1]
            ) / 2
        
        current = new_coords
    
    return {
        'history': history,
        'initial_variance': history[0]['curvature_variance'],
        'final_variance': history[-1]['curvature_variance'],
        'initial_mean_k': history[0]['mean_curvature'],
        'final_mean_k': history[-1]['mean_curvature'],
        'variance_reduction': 1 - history[-1]['curvature_variance'] / (history[0]['curvature_variance'] + 1e-12),
    }

# =============================================================================
# MAIN EXECUTION
# =============================================================================

def main():
    """Main analysis pipeline."""
    
    print("=" * 70)
    print("PROTEIN TOPOLOGY ANALYSIS FOR WAVE CONFINEMENT THEORY")
    print("=" * 70)
    print()
    
    # Create output directory
    output_dir = CONFIG['output_dir']
    Path(output_dir).mkdir(exist_ok=True)
    
    # Generate synthetic dataset
    print("Generating synthetic protein structures...")
    print("(This simulates different topological classes: helix, barrel, coil, knots)")
    print()
    
    metrics = generate_synthetic_dataset(n_each=15, include_knots=True)
    
    if not metrics:
        print("No structures generated!")
        return
    
    print(f"\nAnalyzed {len(metrics)} structures")
    print()
    
    # Display sample results
    print("Sample Results:")
    print("-" * 70)
    for m in metrics[:5]:
        print(f"{m.pdb_id}:{m.chain_id}")
        print(f"  N={m.num_residues}, κ={m.mean_curvature:.6f}, Gauss={m.gauss_linking:.4f}, Wr={m.writhe:.4f}")
    print("...")
    print()
    
    # Run analyses
    print("Running topological cluster analysis...")
    labels, cluster_stats = find_topological_clusters(metrics)
    
    print("Computing Koide relation...")
    koide = koide_analysis(metrics)
    
    print("Computing WCT mass correspondence...")
    wct_results = wct_mass_correspondence(metrics)
    
    # Generate report
    report = generate_report(metrics, output_dir)
    print()
    print(report)
    
    # Additional WCT analysis
    print("\n" + "=" * 70)
    print("WCT MASS CORRESPONDENCE ANALYSIS")
    print("=" * 70)
    if 'centroids' in wct_results:
        print(f"\nWCT 'mass' centroids: {wct_results['centroids']}")
        print(f"Cluster ratio (2/1): {wct_results['ratio_21']:.2f} (lepton μ/e: {wct_results['lepton_ratio_21']:.2f})")
        print(f"Cluster ratio (3/1): {wct_results['ratio_31']:.2f} (lepton τ/e: {wct_results['lepton_ratio_31']:.2f})")
    
    # Generate visualizations
    print("\nGenerating visualizations...")
    
    try:
        plot_curvature_histogram(metrics, save_path=f"{output_dir}/curvature_dist.png")
        plot_topology_scatter(metrics, labels, save_path=f"{output_dir}/topology_scatter.png")
        plot_3d_topology_space(metrics, labels, save_path=f"{output_dir}/topology_3d.png")
        plot_koide_analysis(metrics, save_path=f"{output_dir}/koide_analysis.png")
        
        # Sample backbone visualization
        sample_coords = generate_supercoiled_helix(150)
        plot_backbone_3d(sample_coords, 
                        title="Supercoiled Helix (tau-like topology)",
                        save_path=f"{output_dir}/sample_backbone.png")
        
        # Hardening dynamics
        print("Simulating hardening dynamics...")
        random_coil = generate_random_coil(100)
        dynamics = analyze_hardening_dynamics(random_coil)
        
        fig, ax = plt.subplots(figsize=(10, 6))
        steps = [h['step'] for h in dynamics['history']]
        variances = [h['curvature_variance'] for h in dynamics['history']]
        means = [h['mean_curvature'] for h in dynamics['history']]
        
        ax.plot(steps, variances, 'b-', lw=2, label='Curvature variance')
        ax.set_xlabel('Time step')
        ax.set_ylabel('Curvature variance', color='b')
        ax.tick_params(axis='y', labelcolor='b')
        
        ax2 = ax.twinx()
        ax2.plot(steps, means, 'r-', lw=2, label='Mean curvature')
        ax2.set_ylabel('Mean curvature', color='r')
        ax2.tick_params(axis='y', labelcolor='r')
        
        ax.set_title('Curvature "Hardening" Dynamics\n(Stabilization into locked state)')
        fig.tight_layout()
        plt.savefig(f"{output_dir}/hardening_dynamics.png", dpi=150)
        plt.close()
        
        print(f"Variance reduction: {dynamics['variance_reduction']*100:.1f}%")
        
    except Exception as e:
        print(f"Visualization error: {e}")
    
    print(f"\nAll results saved to {output_dir}/")
    print("\n" + "=" * 70)
    print("KEY WCT PREDICTIONS TO TEST:")
    print("=" * 70)
    print("1. Curvature distribution should show DISCRETE PEAKS (not continuous)")
    print("2. Peak positions should follow GEOMETRIC RATIOS")  
    print("3. Koide-like Q ≈ 2/3 relation may emerge from 3-cluster analysis")
    print("4. Higher writhe/linking → higher 'mass' (more complex topology)")
    print("5. Hardening dynamics should converge to discrete stable states")
    print()
    print("Analysis complete!")
    
    return metrics, labels, wct_results

def run_analysis_on_files(pdb_files: List[str]) -> List[TopologyMetrics]:
    """
    Run analysis on user-provided PDB files.
    
    Args:
        pdb_files: List of paths to PDB files
        
    Returns:
        List of TopologyMetrics
    """
    metrics = []
    for pdb_file in pdb_files:
        results = analyze_pdb(pdb_file)
        metrics.extend(results)
        print(f"Analyzed {pdb_file}: {len(results)} chains")
    
    return metrics

if __name__ == "__main__":
    results = main()
