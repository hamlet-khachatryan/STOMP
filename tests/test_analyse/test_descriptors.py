import gemmi
import numpy as np

from quantify.statistical_model import atom_descriptors, profile_radii, radial_profile


def _grid(array, cell=(20.0, 24.0, 28.0)):
    grid = gemmi.FloatGrid(array.astype(np.float32))
    grid.unit_cell = gemmi.UnitCell(*cell, 90, 90, 90)
    return grid


def _blob_grid(centre, sigma=0.5, height=5.0, shape=(80, 96, 112), cell=(20.0, 24.0, 28.0)):
    axes = [np.arange(n) * c / n for n, c in zip(shape, cell)]
    x, y, z = np.meshgrid(*axes, indexing="ij")
    r2 = (x - centre[0]) ** 2 + (y - centre[1]) ** 2 + (z - centre[2]) ** 2
    return _grid(height * np.exp(-r2 / (2 * sigma**2)), cell)


def test_gaussian_blob_has_high_ball_and_contrast():
    centre = np.array([5.0, 7.0, 11.0])
    grid = _blob_grid(centre)
    radii = profile_radii()
    profile = radial_profile(grid, centre[None], radii)
    ball, contrast = atom_descriptors(profile, radii, 0.8)

    assert np.isclose(profile[0, 0], grid.interpolate_value(gemmi.Position(*centre)), rtol=1e-3)
    shells = 5.0 * np.exp(-radii**2 / (2 * 0.5**2))  # exact shell means of the blob
    weights = np.where(radii == 0, 0.01, radii**2) * (radii <= 0.8 + 1e-6)
    assert np.isclose(ball[0], np.sum(weights * shells) / np.sum(weights), rtol=0.05)
    assert np.isclose(contrast[0], shells[radii <= 0.4].mean() - shells[radii >= 1.2].mean(), rtol=0.05)


def test_flat_noise_has_near_zero_contrast():
    rng = np.random.default_rng(0)
    grid = _grid(rng.normal(size=(40, 48, 56)))
    radii = profile_radii()
    centres = rng.random((500, 3)) * [20.0, 24.0, 28.0]
    ball, contrast = atom_descriptors(radial_profile(grid, centres, radii), radii, 0.8)

    assert abs(contrast.mean()) < 0.1
    assert abs(ball.mean()) < 0.1
    # a blob far above the noise percentile
    assert np.quantile(contrast, 0.95) < 3.5
