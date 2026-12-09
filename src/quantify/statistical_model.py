from __future__ import annotations

from typing import Dict

import gemmi
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.stats import t
from pathlib import Path


def sample_null_distribution(
    snr_map: Path | str,
    model_path: Path | str,
    n_samples: int = 100000,
    seed: int | None = None,
    max_distance: float = 8.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Samples SNR values at points drawn uniformly over the unit cell and kept in
    the solvent region of the full model, to establish a background null
    distribution for statistical testing

    The solvent mask is built from the full model: waters, ions, ligands and
    alternative conformers are kept, so modelled features do not enter the
    reference. Samples are drawn in raw SNR space (no normalization applied).

    Args:
        snr_map: Path to a CCP4 SNR map file.
        model_path: Path to the PDB/mmCIF model used to define the solvent mask.
        n_samples: Number of uniform draws over the cell (before masking).
        seed: Optional RNG seed for reproducible draws.
        max_distance: Distances to the protein are capped at this value (A).

    Returns:
        Tuple (snr, distance, xyz) for the kept points: raw SNR values, distance
        to the nearest protein atom (with symmetry) and orthogonal coordinates (N, 3).
    """

    masker = gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx)

    st = gemmi.read_structure(str(model_path))  # full model: waters and ligands kept
    grid = gemmi.read_ccp4_map(str(snr_map), setup=True).grid

    solvent_mask = gemmi.FloatGrid()
    solvent_mask.setup_from(st, spacing=0.5)
    masker.put_mask_on_float_grid(solvent_mask, st[0])

    protein = st.clone()
    protein.setup_entities()
    protein.remove_ligands_and_waters()  # distances to the protein only
    ns = gemmi.NeighborSearch(protein[0], protein.cell, max_distance).populate()

    rng = np.random.default_rng(seed)
    null_snrs, distances, points = [], [], []
    for frac in rng.random((n_samples, 3)):  # uniform fractional coordinates
        pos = grid.unit_cell.orthogonalize(gemmi.Fractional(*frac))
        if solvent_mask.interpolate_value(pos) != 1:
            continue
        mark = ns.find_nearest_atom(pos, max_distance)
        dist = st.cell.find_nearest_image(mark.pos, pos).dist() if mark else max_distance
        null_snrs.append(grid.interpolate_value(pos))
        distances.append(min(dist, max_distance))
        points.append([pos.x, pos.y, pos.z])

    return np.array(null_snrs), np.array(distances), np.array(points).reshape(-1, 3)


def null_thresholds(
    values: np.ndarray,
    distances: np.ndarray,
    alpha: float = 0.05,
    shell_min: float = 2.0,
    shell_max: float = 4.0,
) -> Dict[str, float]:
    """
    Empirical (1 - alpha) quantiles of a null statistic, pooled over the solvent
    region and within a distance shell to the protein

    Args:
        values: Null statistic at the sampled points.
        distances: Distance of each point to the nearest protein atom (A).
        alpha: Significance level.
        shell_min: Inner radius of the shell (A), inclusive.
        shell_max: Outer radius of the shell (A), exclusive.

    Returns:
        Dict with keys 'pooled' and 'shell_{shell_min}_{shell_max}'; NaN where no points.
    """

    shell = (distances >= shell_min) & (distances < shell_max)
    thresholds = {}
    for key, v in (("pooled", values), (f"shell_{shell_min:g}_{shell_max:g}", values[shell])):
        thresholds[key] = float(np.quantile(v, 1.0 - alpha)) if len(v) else float("nan")
    return thresholds


def map_null_thresholds(
    map_array: np.ndarray,
    unit_cell: gemmi.UnitCell,
    xyz: np.ndarray,
    distances: np.ndarray,
    alpha: float = 0.05,
    shell_min: float = 2.0,
    shell_max: float = 4.0,
) -> Dict[str, float]:
    """
    Upper alpha quantiles of a map at the solvent null points, pooled and in the
    distance shell, as for the Z map (NaN map values are left out)

    Args:
        map_array: Map over the unit cell.
        unit_cell: Unit cell of the map.
        xyz: Null points (N, 3), orthogonal.
        distances: Distance of each null point to the nearest protein atom (A).

    Returns:
        Dict with keys 'pooled' and 'shell_{shell_min}_{shell_max}'.
    """

    grid = gemmi.FloatGrid(np.ascontiguousarray(map_array, dtype=np.float32))
    grid.unit_cell = unit_cell
    values = radial_profile(grid, xyz, np.zeros(1))[:, 0]
    finite = np.isfinite(values)
    return null_thresholds(values[finite], distances[finite], alpha, shell_min, shell_max)


# radial contrast: mean over r <= 0.4 A minus mean over 1.2 <= r <= 1.6 A
CONTRAST_INNER = 0.4
CONTRAST_OUTER = (1.2, 1.6)


def profile_radii(step: float = 0.2, r_max: float = 1.6) -> np.ndarray:
    """
    Radii (A) of the radial profile shells: 0, step, ..., r_max
    """

    return np.round(np.arange(0.0, r_max + 1e-6, step), 6)


def radial_profile(
    grid: gemmi.FloatGrid,
    xyz: np.ndarray,
    radii: np.ndarray,
    n_directions: int = 64,
    chunk: int = 2000,
) -> np.ndarray:
    """
    Shell means of the map about each centre: the mean over n_directions
    near-uniform (Fibonacci) directions at every radius, trilinear and periodic

    Args:
        grid: Map over the whole unit cell.
        xyz: Orthogonal centres, shape (N, 3).
        radii: Shell radii (A).
        n_directions: Directions per shell.
        chunk: Centres interpolated at once (bounds memory).

    Returns:
        Array (N, len(radii)) of shell means.
    """

    k = np.arange(n_directions) + 0.5
    phi = np.arccos(1 - 2 * k / n_directions)
    theta = np.pi * (1 + 5**0.5) * k
    directions = np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]
    offsets = radii[:, None, None] * directions[None, :, :]  # (R, D, 3)

    to_index = np.array(grid.unit_cell.frac.mat).T * np.array(grid.shape)  # orthogonal -> grid index
    xyz = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    profile = np.empty((len(xyz), len(radii)))
    for start in range(0, len(xyz), chunk):
        points = xyz[start:start + chunk, None, None, :] + offsets[None]
        index = points.reshape(-1, 3) @ to_index
        values = map_coordinates(grid.array, index.T, order=1, mode="grid-wrap")
        profile[start:start + chunk] = values.reshape(points.shape[:3]).mean(axis=2)
    return profile


def atom_descriptors(
    profile: np.ndarray, radii: np.ndarray, atom_radius: np.ndarray | float
) -> tuple[np.ndarray, np.ndarray]:
    """
    Ball mean and radial contrast from radial profiles

    Ball mean: r^2-weighted mean of the shell means with r <= atom radius
    (the centre gets weight 0.01). Radial contrast: mean of the shells with
    r <= 0.4 A minus the mean of the shells with 1.2 <= r <= 1.6 A.

    Args:
        profile: Shell means, shape (N, len(radii)), from radial_profile.
        radii: Shell radii (A); must reach 1.6 A.
        atom_radius: EDIA radius per centre, scalar or shape (N,).

    Returns:
        Tuple (ball_mean, contrast), each shape (N,).
    """

    weights = radii**2
    weights[0] = 0.01
    inside = radii[None, :] <= np.reshape(atom_radius, (-1, 1)) + 1e-6
    ball = np.sum(profile * weights * inside, axis=1) / np.sum(weights * inside, axis=1)
    inner = radii <= CONTRAST_INNER + 1e-6
    outer = (radii >= CONTRAST_OUTER[0] - 1e-6) & (radii <= CONTRAST_OUTER[1] + 1e-6)
    contrast = profile[:, inner].mean(axis=1) - profile[:, outer].mean(axis=1)
    return ball, contrast


def fit_t_test(null_params: Dict[str, float], full_snr_map: np.ndarray) -> np.ndarray:
    """
    Calculates the survival function (1 - CDF) of a pre-fitted t-distribution
    for every voxel in the map, representing the p-value against the null

    Args:
        null_params: Fitted t-distribution parameters as returned by
            fit_null_distribution — keys 'df', 'loc', 'scale'.
        full_snr_map: The full 3D raw SNR map array.

    Returns:
        3D array of p-values in [0.0, 1.0]. Low values indicate statistically
        significant SNR — i.e., density unlikely to arise from background noise.
    """

    p_values = t.sf(
        full_snr_map,
        df=null_params["df"],
        loc=null_params["loc"],
        scale=null_params["scale"],
    )
    return p_values.astype(np.float32)


def fit_null_distribution(null_snr: np.ndarray) -> Dict[str, float]:
    """
    Fit a t-distribution to null SNR samples and return the
    parameters as a serialisable dict

    Args:
        null_snr: 1D array of null-distribution SNR samples

    Returns:
        Dict with keys 'df', 'loc', 'scale' — parameters of the fitted
        t-distribution in raw SNR space.
    """

    if len(null_snr) == 0:
        return {"df": 1.0, "loc": 0.0, "scale": 1.0}
    df_fit, loc_fit, scale_fit = t.fit(null_snr)
    return {"df": float(df_fit), "loc": float(loc_fit), "scale": float(scale_fit)}


def compute_significance_threshold(
    null_params: Dict[str, float],
    alpha: float = 0.05,
) -> float:
    """
    Return the raw SNR value at which the one-sided p-value equals alpha

    An atom whose MUSE score (weighted-average raw SNR over its sphere) equals
    or exceeds this threshold has density support that is statistically
    significant at the given alpha level relative to the solvent-region null
    distribution

    Args:
        null_params: Dict with keys 'df', 'loc', 'scale' as returned by fit_null_distribution.
        alpha: Significance level. Default 0.05

    Returns:
        SNR threshold value T such that P(SNR > T | null) = alpha
    """

    return float(
        t.ppf(1.0 - alpha, df=null_params["df"], loc=null_params["loc"], scale=null_params["scale"])
    )
