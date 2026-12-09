import numpy as np
import gemmi
from quantify.ownership_logic import query_voxel_ownership


def solve_voxel(values: np.ndarray, status: np.ndarray):
    """
    Extracts true background intensity and residual phase bias
    """

    if status is None:
        # return [np.mean(values), np.std(values, ddof=1), values.tolist()]
        return [np.mean(values), np.std(values, ddof=1)]

    n_owners = status.shape[1]
    biases = np.zeros(n_owners)
    n_fit = 0

    for j in range(n_owners):
        col = status[:, j]

        has_present = np.any(col == 1.0)
        has_omitted = np.any(col == 0.0)

        if has_present and has_omitted:
            biases[j] = np.mean(values[col == 1.0]) - np.mean(values[col == 0.0])
            n_fit += 1
        else:
            biases[j] = 0.0

    total_bias_vector = np.dot(status, biases)
    cleaned = values - total_bias_vector
    # result = np.mean(cleaned), np.std(cleaned, ddof=1), cleaned.tolist()

    # each fitted imprint costs one degree of freedom (M - 1 - n_fit)
    dof = len(values) - 1 - n_fit
    noise = np.sqrt(np.sum((cleaned - cleaned.mean()) ** 2) / dof) if dof > 0 else np.nan
    return np.mean(cleaned), noise


def aggregate_ensemble(
    ensemble_data: np.ndarray,
    ref_grid: gemmi.FloatGrid,
    spatial_index: dict | None,
    with_owners: bool = False,
):
    """
    Mean, noise and SNR maps of the ensemble. With with_owners, also returns
    the number of owners |N(x)| of every voxel
    """

    nx, ny, nz = ensemble_data.shape[1:]
    n_maps = ensemble_data.shape[0]
    own_map = np.zeros((nx, ny, nz), dtype=np.int16)

    if spatial_index is None:
        sig_map = np.mean(ensemble_data, axis=0).astype(np.float32)
        nos_map = np.std(ensemble_data, axis=0, ddof=1).astype(np.float32)
        snr_map = np.where(nos_map > 1e-12, sig_map / nos_map, 0.0).astype(np.float32)
        if with_owners:
            return sig_map, nos_map, snr_map, own_map
        return sig_map, nos_map, snr_map

    sig_map = np.zeros((nx, ny, nz), dtype=np.float32)
    nos_map = np.zeros((nx, ny, nz), dtype=np.float32)
    snr_map = np.zeros((nx, ny, nz), dtype=np.float32)

    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                pos = ref_grid.get_position(i, j, k)
                coords = [pos.x, pos.y, pos.z]

                vals = ensemble_data[:, i, j, k]
                status = query_voxel_ownership(spatial_index, coords, n_maps)

                s, n = solve_voxel(vals, status)

                sig_map[i, j, k] = s
                nos_map[i, j, k] = n
                snr_map[i, j, k] = s / n if n > 1e-12 else 0.0
                own_map[i, j, k] = 0 if status is None else status.shape[1]

    if with_owners:
        return sig_map, nos_map, snr_map, own_map
    return sig_map, nos_map, snr_map


def _by_slab(func, data: np.ndarray, *args, slab: int = 8):
    """
    Apply func(data[:, slab of x], *args) -> tuple of maps, slab by slab along x,
    so temporaries stay a fraction of the ensemble size
    """

    parts = [func(data[:, i:i + slab], *args) for i in range(0, data.shape[1], slab)]
    return tuple(np.concatenate(maps, axis=0).astype(np.float32) for maps in zip(*parts))


def robust_maps(data: np.ndarray):
    """
    Median, MAD (scaled to the SD of a normal) and robust Z = median / MAD over the map axis
    """

    def _robust(block):
        med = np.median(block, axis=0)
        mad = 1.4826 * np.median(np.abs(block - med), axis=0)
        return med, mad, np.divide(med, mad, out=np.full_like(med, np.nan), where=mad > 0)

    return _by_slab(_robust, data)


def persistence_map(data: np.ndarray, tau: float = 1.0):
    """
    Fraction of maps with density above tau * sigma_k, sigma_k the rms deviation of
    map k over the whole cell (tau is a sigma contour level), with its 95% Wilson interval

    Returns:
        Tuple (fraction, lower, upper)
    """

    sigma = data.reshape(len(data), -1).std(axis=1)  # whole map, not per slab

    def _persistence(block, levels):
        m = block.shape[0]
        z = 1.96
        ph = (block > levels[:, None, None, None]).mean(axis=0)
        centre = (ph + z * z / (2 * m)) / (1 + z * z / m)
        half = z * np.sqrt(ph * (1 - ph) / m + z * z / (4 * m * m)) / (1 + z * z / m)
        return ph, centre - half, centre + half

    return _by_slab(_persistence, data, tau * sigma)


def bimodality_map(data: np.ndarray) -> np.ndarray:
    """
    Sarle's bimodality coefficient over the map axis: above 5/9 suggests a
    mixture (e.g. density carried by one unit), about 1/3 for Gaussian noise
    """

    def _bimodality(block):
        m = block.shape[0]
        x = block - block.mean(axis=0)
        s2 = (x**2).mean(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = (x**3).mean(axis=0) / s2**1.5
            k = (x**4).mean(axis=0) / s2**2 - 3
            return ((g**2 + 1) / (k + 3 * (m - 1) ** 2 / ((m - 2) * (m - 3))),)

    return _by_slab(_bimodality, data)[0]


def cycle_bootstrap_snr(data: np.ndarray, n_cycles: int, n_boot: int = 200, seed: int | None = 0):
    """
    95% interval of the plain SNR (mean / SD) by resampling whole omission cycles,
    since the maps of one cycle form a partition and are not independent.
    Maps must be ordered cycle by cycle

    Returns:
        Tuple (lower, upper)
    """

    picks = np.random.default_rng(seed).integers(n_cycles, size=(n_boot, n_cycles))

    def _bootstrap(block):
        cycles = block.reshape(n_cycles, -1, *block.shape[1:])
        out = []
        with np.errstate(divide="ignore", invalid="ignore"):
            for pick in picks:
                d = cycles[pick].reshape(block.shape)
                out.append(d.mean(axis=0) / d.std(axis=0, ddof=1))
        return tuple(np.percentile(out, [2.5, 97.5], axis=0))

    # n_boot copies of a slab are held at once, so go one x-plane at a time
    return _by_slab(_bootstrap, data, slab=1)


def analytic_se_map(snr: np.ndarray, n_owners: np.ndarray, n_maps: int, n_cycles: int) -> np.ndarray:
    """
    Approximate standard error of Z for the multi-owner estimator:
    SE^2 = |N| (1 - p)^2 [1/n_c + 1/(M - n_c)] + 1/M + Z^2 / (2 (M - 1 - |N|)), p = n_c / M
    """

    p = n_cycles / n_maps
    dof = np.maximum(n_maps - 1 - n_owners, 1)
    se2 = (
        n_owners * (1 - p) ** 2 * (1 / n_cycles + 1 / (n_maps - n_cycles))
        + 1 / n_maps
        + snr.astype(np.float64) ** 2 / (2 * dof)
    )
    return np.sqrt(se2).astype(np.float32)


def support_table(values: np.ndarray, omission_map: dict, noise: float, distances: dict) -> list:
    """
    Imprint b_j = mean(present) - mean(omitted) of every unit near one site, with
    t_j = b_j / (S sqrt(1/n_omitted + 1/n_present)), sorted by |b_j|.
    Only units in distances are ranked: units omitted in the same maps cannot be
    told apart, and model bias acts through nearby atoms

    Args:
        values: Density at the site in each map, shape (M,).
        omission_map: Unit key -> map ids in which it is omitted.
        noise: Estimator noise S at the site.
        distances: Unit key -> distance (A) from the site to the unit's nearest atom.

    Returns:
        List of (unit, b_j, t_j, n_omitted, distance).
    """

    n_maps = len(values)
    units = [unit for unit in omission_map if unit in distances]
    omitted = omission_matrix(omission_map, units, n_maps)
    imprint, t_values, _, n_omitted = imprint_table(values[None], omitted, np.array([noise]))
    rows = [
        (unit, float(imprint[0, j]), float(t_values[0, j]), int(n_omitted[j]), float(distances[unit]))
        for j, unit in enumerate(units)
        if 0 < n_omitted[j] < n_maps
    ]
    return sorted(rows, key=lambda r: -abs(r[1]))


def omission_matrix(omission_map: dict, units: list, n_maps: int) -> np.ndarray:
    """
    Boolean matrix (units x maps), True where the unit is omitted in maps 0 to n_maps-1
    """

    omitted = np.zeros((len(units), n_maps), dtype=bool)
    for row, unit in enumerate(units):
        omitted[row, [i for i in omission_map[unit] if i < n_maps]] = True
    return omitted


def imprint_table(values: np.ndarray, omitted: np.ndarray, noise: np.ndarray):
    """
    Imprint, t and Z_without of every site-unit pair at once.
    b = mean(present) - mean(omitted), t = b / (S sqrt(1/n_omitted + 1/n_present)),
    Z_without = (mean(values) - (1 - n_omitted/M) b) / S = mean(omitted) / S.
    Units omitted in no map or in every map give nan or inf: callers drop them

    Args:
        values: Density at each site in each map, shape (N, M).
        omitted: Omission matrix, shape (U, M), from omission_matrix.
        noise: Estimator noise S at each site, shape (N,).

    Returns:
        Tuple (imprint, t, z_without, n_omitted): three (N, U) arrays and n_omitted, shape (U,).
    """

    n_maps = values.shape[1]
    n_omitted = omitted.sum(axis=1)
    n_present = n_maps - n_omitted
    sum_omitted = values @ omitted.T.astype(values.dtype)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_omitted = sum_omitted / n_omitted
        mean_present = (values.sum(axis=1, keepdims=True) - sum_omitted) / n_present
        imprint = mean_present - mean_omitted
        se = noise[:, None] * np.sqrt(1 / n_omitted + 1 / n_present)
        t_values = np.where(se > 0, imprint / se, np.nan)
        z_without = mean_omitted / noise[:, None]
    return imprint, t_values, z_without, n_omitted
