import pytest

from quantify.api import (
    MapCapError,
    _model_atoms,
    _write_site_dependence,
    load_ensemble,
    never_omitted,
    resolve_map_cap,
    schedule_length,
    whole_cycle_caps,
)


def test_load_ensemble_missing_first_map_raises(tmp_path):
    with pytest.raises(FileNotFoundError, match="First map not found"):
        load_ensemble(tmp_path / "results", "target", map_cap=5)


def test_load_ensemble_missing_map_raises_instead_of_zero_filling(tmp_path):
    results = tmp_path / "results"
    for i in (0, 1, 3):
        mtz = results / f"target_{i}" / f"target_{i}.mtz"
        mtz.parent.mkdir(parents=True)
        mtz.touch()

    with pytest.raises(FileNotFoundError, match=r"1 of 4 maps missing.*\[2\].*--map_cap 2"):
        load_ensemble(results, "target", map_cap=4)


def _touch_maps(results, indices, stem="target"):
    for i in indices:
        mtz = results / f"{stem}_{i}" / f"{stem}_{i}.mtz"
        mtz.parent.mkdir(parents=True, exist_ok=True)
        mtz.touch()


def test_schedule_length_is_highest_map_id_plus_one():
    assert schedule_length({"A|1|ALA": [0, 12, 54], "A|2|GLY": [3, 20]}) == 55
    assert schedule_length({}) is None
    assert schedule_length(None) is None


def test_resolve_map_cap_auto_uses_each_structures_schedule(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, range(55))
    assert resolve_map_cap(results, "target", None, n_scheduled=55) == 55


def test_resolve_map_cap_auto_without_schedule_counts_consecutive_maps(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, [0, 1, 2, 4])
    assert resolve_map_cap(results, "target", None, n_scheduled=None) == 3


def test_resolve_map_cap_auto_with_missing_scheduled_map_raises(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, range(50))
    with pytest.raises(FileNotFoundError, match=r"5 of 55 maps missing.*--map_cap 50"):
        resolve_map_cap(results, "target", None, n_scheduled=55)


def test_resolve_map_cap_above_schedule_raises(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, range(50))
    with pytest.raises(MapCapError, match=r"--map_cap 55 exceeds the 50 maps"):
        resolve_map_cap(results, "target", 55, n_scheduled=50)


def test_resolve_map_cap_below_schedule_notes_ignored_maps(tmp_path, capsys):
    results = tmp_path / "results"
    _touch_maps(results, range(55))
    assert resolve_map_cap(results, "target", 50, n_scheduled=55) == 50
    assert "using 50 of 55 maps" in capsys.readouterr().out


def test_resolve_map_cap_needs_two_maps(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, [0])
    with pytest.raises(MapCapError, match="at least 2 maps"):
        resolve_map_cap(results, "target", None, n_scheduled=None)


def test_never_omitted_lists_owners_cut_off_by_the_cap():
    schedule = {"A|1|ALA": [3, 14], "A|2|GLY": [12, 23], "A|3|SER": []}
    assert never_omitted(schedule, 11) == ["A|2|GLY"]
    assert never_omitted(schedule, 20) == []
    assert never_omitted(None, 5) == []


def test_map_cap_must_hold_whole_cycles(tmp_path):
    results = tmp_path / "results"
    _touch_maps(results, range(6))
    # three units, two cycles of three maps, one unit always omitted
    schedule = {"a": [0, 3], "b": [1, 4], "c": [2, 5], "lig": list(range(6))}
    assert whole_cycle_caps(schedule) == [3, 6]
    assert resolve_map_cap(results, "target", 3, n_scheduled=6, omission_map=schedule) == 3
    with pytest.raises(MapCapError, match=r"cuts an omission cycle.*\(3, 6\)"):
        resolve_map_cap(results, "target", 4, n_scheduled=6, omission_map=schedule)


def test_altlocs_at_one_position_are_one_site(tmp_path):
    pdb = tmp_path / "w.pdb"
    pdb.write_text(
        "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1\n"
        "HETATM    1  O  AHOH W   9      10.000  10.000  10.000  0.50 20.00           O\n"
        "HETATM    2  O  BHOH W   9      10.000  10.000  10.005  0.50 20.00           O\n"
        "HETATM    3  O  CHOH W   9      13.000  10.000  10.000  0.50 20.00           O\n"
        "END\n"
    )
    model = _model_atoms(pdb, {}, "atoms", [])
    assert len(model["atoms"]) == 3
    assert model["altlocs"] == ["AB", "C"]
    assert model["sites"] == [0, 2]


def test_site_dependence_csv_has_no_blank_altloc_nul(tmp_path):
    import gemmi
    import numpy as np

    pdb = tmp_path / "m.pdb"
    pdb.write_text(
        "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\n"
        "HETATM    2  O   HOH W   9      13.000  10.000  10.000  1.00 20.00           O\n"
        "END\n"
    )
    unit = "A|1|ALA|CA|\x00"  # gemmi's blank altloc, as in the omission map
    grid = gemmi.FloatGrid(30, 30, 30)
    grid.set_unit_cell(gemmi.UnitCell(30, 30, 30, 90, 90, 90))
    rng = np.random.default_rng(0)
    data = rng.normal(1.0, 0.1, (6, 30, 30, 30)).astype(np.float32)
    paths = {"stem": "m", "original_pdb": pdb, "processed_pdb": pdb}
    params = {"additives": [], "support_radius": 0.0, "support_max_dist": 6.0}
    meta = {"omission_mode": "atoms"}
    _write_site_dependence(params, data, grid, np.ones((30, 30, 30), np.float32), np.full((30, 30, 30), 0.1, np.float32),
                           {unit: [0, 1, 2]}, paths, tmp_path, meta)
    text = (tmp_path / "m_site_dependence.csv").read_text()
    assert "\x00" not in text
    assert "W|9|HOH|O|," in text and "A|1|ALA|CA|," in text
