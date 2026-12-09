import gemmi
import numpy as np

from quantify.aggregator import (
    analytic_se_map,
    bimodality_map,
    cycle_bootstrap_snr,
    imprint_table,
    omission_matrix,
    persistence_map,
    robust_maps,
    solve_voxel,
    support_table,
)
from quantify.statistical_model import map_null_thresholds

CELL = gemmi.UnitCell(10, 10, 10, 90, 90, 90)


def test_solve_voxel_noise_uses_owner_dof():
    rng = np.random.default_rng(0)
    values = rng.normal(size=50)
    status = np.ones((50, 3))
    status[:5, 0] = 0.0
    status[5:10, 1] = 0.0  # owner 2 is never omitted, so it is not fitted

    mean, noise = solve_voxel(values, status)

    biases = [values[status[:, j] == 1].mean() - values[status[:, j] == 0].mean() for j in (0, 1)]
    cleaned = values - status[:, :2] @ np.array(biases)
    assert np.isclose(noise, np.std(cleaned, ddof=3))
    assert np.isclose(mean, cleaned.mean())


def test_solve_voxel_noise_nan_without_dof():
    status = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
    _, noise = solve_voxel(np.array([1.0, 2.0, 3.0]), status)
    assert np.isnan(noise)


def test_bimodality_two_point_mixture_above_5_9():
    m = 100
    mixture = np.where(np.arange(m) % 10 == 0, 0.0, 10.0)  # unit omitted in 1 of 10 maps
    rng = np.random.default_rng(0)
    data = np.stack([mixture, rng.normal(size=m)], axis=1).reshape(m, 2, 1, 1)
    bc = bimodality_map(data)
    assert np.isclose(bc[0, 0, 0], 0.99, atol=0.01)
    assert bc[1, 0, 0] < 5 / 9
    assert map_null_thresholds(bc, CELL, np.array([[0.0, 0, 0], [5.0, 0, 0]]), np.array([3.0, 3.0]))["shell_2_4"] == np.quantile(bc[:, 0, 0], 0.95)


def test_robust_maps_ignore_one_outlier():
    values = np.array([1.0, 1.1, 0.9, 1.0, 50.0]).reshape(5, 1, 1, 1)
    med, mad, robust_z = robust_maps(values)
    assert med[0, 0, 0] == 1.0
    assert np.isclose(mad[0, 0, 0], 1.4826 * 0.1)
    assert np.isclose(robust_z[0, 0, 0], 1.0 / (1.4826 * 0.1))
    assert np.isclose(map_null_thresholds(robust_z, CELL, np.zeros((1, 3)), np.array([1.0]))["pooled"], robust_z[0, 0, 0])


def test_persistence_wilson_bounds_contain_fraction():
    # voxel 0 rises over the maps; voxels 1 and 2 set each map's rms
    data = np.stack([np.linspace(0, 2, 20), np.ones(20), -np.ones(20)], axis=1).reshape(20, 3, 1, 1)
    fraction, lower, upper = persistence_map(data, tau=1.0)
    expected = np.mean([d[0, 0, 0] > d.std() for d in data])
    assert np.isclose(fraction[0, 0, 0], expected) and 0 < expected < 1
    assert lower[0, 0, 0] < expected < upper[0, 0, 0]
    assert 0 <= lower[0, 0, 0] and upper[0, 0, 0] <= 1
    assert map_null_thresholds(fraction, CELL, np.zeros((1, 3)), np.array([3.0]))["shell_2_4"] == fraction[0, 0, 0]


def test_support_table_ranks_imprinting_unit_first():
    rng = np.random.default_rng(1)
    omission = {"a": [0, 4, 8], "b": [1, 5, 9], "c": [2, 6, 10], "d": [3, 7, 11], "far": [1, 5, 9]}
    values = rng.normal(scale=0.1, size=12)
    values[[i for i in range(12) if i not in omission["b"]]] += 2.0  # density held up by b
    rows = support_table(values, omission, noise=0.1, distances={"a": 3.0, "b": 0.5, "c": 4.0, "d": 5.0})
    assert "far" not in [r[0] for r in rows]  # same omission pattern as b, but not near the site
    assert rows[0][0] == "b"
    assert rows[0][1] > 1.5 and rows[0][2] > 10
    # the others only see b's omissions among their present maps: about -b / (L - 1)
    assert all(-rows[0][1] / 2 < r[1] < 0 for r in rows[1:])


def test_analytic_se_matches_spec_example():
    se = [analytic_se_map(np.array([3.0]), np.array([4]), 10 * nc, nc)[0] for nc in (5, 10, 20)]
    assert np.allclose(se, [0.92, 0.65, 0.46], atol=0.01)


def test_cycle_bootstrap_resamples_whole_cycles():
    # every cycle has the same maps, so resampling cycles cannot change the SNR
    cycle = np.array([1.0, 2.0, 3.0, 4.0])
    data = np.tile(cycle, 5).reshape(20, 1, 1, 1)
    lower, upper = cycle_bootstrap_snr(data, n_cycles=5, n_boot=50, seed=0)
    expected = data.mean() / data.std(ddof=1)
    assert np.isclose(lower[0, 0, 0], expected) and np.isclose(upper[0, 0, 0], expected)


def _support_table_loop(values, omission_map, noise, distances):
    # support_table as it was before imprint_table, kept as the reference
    n_maps = len(values)
    rows = []
    for unit, ids in omission_map.items():
        if unit not in distances:
            continue
        omitted = np.zeros(n_maps, dtype=bool)
        omitted[[i for i in ids if i < n_maps]] = True
        if not omitted.any() or omitted.all():
            continue
        b = values[~omitted].mean() - values[omitted].mean()
        se = noise * np.sqrt(1 / omitted.sum() + 1 / (~omitted).sum())
        t_value = float(b / se) if se > 0 else float("nan")
        rows.append((unit, float(b), t_value, int(omitted.sum()), float(distances[unit])))
    return sorted(rows, key=lambda r: -abs(r[1]))


def test_support_table_matches_the_loop_it_replaced():
    rng = np.random.default_rng(2)
    omission = {"a": [0, 4, 8], "b": [1, 5, 9], "c": [2, 6, 10], "d": [3, 7, 11, 40], "never": [], "far": [1]}
    values = rng.normal(size=12)
    distances = {"a": 3.0, "b": 0.5, "c": 4.0, "d": 5.0, "never": 1.0}
    new = support_table(values, omission, 0.3, distances)
    old = _support_table_loop(values, omission, 0.3, distances)
    assert [r[0] for r in new] == [r[0] for r in old]
    assert np.allclose([r[1:] for r in new], [r[1:] for r in old])


def test_site_dependence_flags_the_unit_that_raises_the_site():
    rng = np.random.default_rng(3)
    omission = {"u0": [0, 3, 6, 9], "u1": [1, 4, 7], "u2": [2, 5, 8]}
    units = list(omission)
    values = rng.normal(scale=0.2, size=(2, 10)) + 1.0
    omitted = omission_matrix(omission, units, 10)
    values[0, ~omitted[1]] += 1.0  # site 0 is held up in every map where u1 is present
    noise = np.array([0.3, 0.3])

    imprint, t_values, z_without, _ = imprint_table(values, omitted, noise)

    z_site = values[0].mean() / noise[0]
    assert imprint[0, 1] > 0
    assert np.argmax(t_values[0]) == 1
    assert z_without[0, 1] < z_site
