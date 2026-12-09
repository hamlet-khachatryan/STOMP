import gemmi
import numpy as np
from scipy.stats import t as scipy_t

from quantify.statistical_model import (
    compute_significance_threshold,
    fit_null_distribution,
    fit_t_test,
    null_thresholds,
    sample_null_distribution,
)

def test_fit_null_distribution_returns_dict_keys():
    samples = np.random.normal(loc=0.5, scale=1.2, size=500)
    params = fit_null_distribution(samples)
    assert set(params.keys()) == {"df", "loc", "scale"}


def test_fit_null_distribution_values_are_finite():
    samples = np.random.normal(size=300)
    params = fit_null_distribution(samples)
    assert all(np.isfinite(v) for v in params.values())


def test_fit_null_distribution_empty_input():
    params = fit_null_distribution(np.array([]))
    assert params == {"df": 1.0, "loc": 0.0, "scale": 1.0}


def test_fit_null_distribution_scale_positive():
    samples = np.random.normal(size=200)
    params = fit_null_distribution(samples)
    assert params["scale"] > 0


def test_compute_significance_threshold_returns_float():
    params = {"df": 10.0, "loc": 0.0, "scale": 1.0}
    result = compute_significance_threshold(params, alpha=0.05)
    assert isinstance(result, float)


def test_compute_significance_threshold_decreases_with_alpha():
    params = {"df": 10.0, "loc": 0.0, "scale": 1.0}
    t_strict = compute_significance_threshold(params, alpha=0.01)
    t_lenient = compute_significance_threshold(params, alpha=0.10)
    assert t_strict > t_lenient


def test_compute_significance_threshold_matches_scipy():
    params = {"df": 5.0, "loc": 1.0, "scale": 2.0}
    result = compute_significance_threshold(params, alpha=0.05)
    expected = scipy_t.ppf(0.95, df=5.0, loc=1.0, scale=2.0)
    assert abs(result - expected) < 1e-9

def test_fit_t_test_shape_preserved():
    params = {"df": 10.0, "loc": 0.0, "scale": 1.0}
    snr_map = np.random.normal(size=(4, 5, 6)).astype(np.float32)
    p_values = fit_t_test(params, snr_map)
    assert p_values.shape == snr_map.shape


def test_fit_t_test_values_in_unit_interval():
    params = {"df": 10.0, "loc": 0.0, "scale": 1.0}
    snr_map = np.random.normal(size=(3, 3, 3)).astype(np.float32)
    p_values = fit_t_test(params, snr_map)
    assert np.all(p_values >= 0.0)
    assert np.all(p_values <= 1.0)


def test_fit_t_test_high_snr_gives_low_pvalue():
    params = {"df": 10.0, "loc": 0.0, "scale": 1.0}
    high_snr = np.array([[[20.0]]], dtype=np.float32)
    low_snr = np.array([[[-20.0]]], dtype=np.float32)
    p_high = fit_t_test(params, high_snr)[0, 0, 0]
    p_low = fit_t_test(params, low_snr)[0, 0, 0]
    assert p_high < p_low


def _write_cell_with_water(tmp_path):
    pdb = (
        "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1\n"
        "ATOM      1  N   ALA A   1       4.000   5.000   5.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1       5.400   5.000   5.000  1.00 20.00           C\n"
        "ATOM      3  C   ALA A   1       6.000   6.300   5.000  1.00 20.00           C\n"
        "ATOM      4  O   ALA A   1       5.400   7.300   5.000  1.00 20.00           O\n"
        "HETATM    5  O   HOH A 101      15.000  15.000  15.000  1.00 20.00           O\n"
        "END\n"
    )
    model_path = tmp_path / "model.pdb"
    model_path.write_text(pdb)
    grid = gemmi.FloatGrid(np.zeros((40, 40, 40), dtype=np.float32))
    grid.unit_cell = gemmi.UnitCell(20, 20, 20, 90, 90, 90)
    grid.spacegroup = gemmi.find_spacegroup_by_name("P 1")
    ccp4 = gemmi.Ccp4Map()
    ccp4.grid = grid
    ccp4.update_ccp4_header()
    map_path = tmp_path / "snr.ccp4"
    ccp4.write_ccp4_map(str(map_path))
    return map_path, model_path


def test_null_sampling_is_uniform(tmp_path):
    map_path, model_path = _write_cell_with_water(tmp_path)
    _, _, xyz = sample_null_distribution(map_path, model_path, n_samples=5000, seed=0)
    assert np.all((xyz >= 0) & (xyz < 20))
    assert np.allclose(xyz.mean(axis=0), 10.0, atol=0.6)


def test_null_mask_excludes_waters(tmp_path):
    map_path, model_path = _write_cell_with_water(tmp_path)
    _, distance, xyz = sample_null_distribution(map_path, model_path, n_samples=20000, seed=0)
    assert np.linalg.norm(xyz - 15.0, axis=1).min() > 1.4
    # distances are to the protein only, so points next to the water are far from it
    assert distance.max() > 8.0 - 1e-9


def test_shell_threshold_is_quantile_of_shell():
    distances = np.array([1.0] * 100 + [3.0] * 100)
    values = np.concatenate([np.full(100, 9.0), np.arange(100.0)])
    thresholds = null_thresholds(values, distances, alpha=0.05)
    assert thresholds["shell_2_4"] == np.quantile(np.arange(100.0), 0.95)
    assert thresholds["pooled"] == np.quantile(values, 0.95)

