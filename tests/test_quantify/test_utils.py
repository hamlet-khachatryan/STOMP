import pytest
from pathlib import Path

from quantify.utils import (
    find_experiments,
    infer_omission_mode,
    validate_experiment,
)

def _make_omission_map(mode: str):
    if mode == "amino_acids":
        return {
            "A|10|ALA|CA": [0, 2, 4],
            "A|10|ALA|CB": [0, 2, 4],
            "A|11|GLY|CA": [1, 3],
        }
    else:
        return {
            "A|10|ALA|CA": [0, 2, 4],
            "A|10|ALA|CB": [1, 3, 5],
        }


def test_infer_omission_mode_amino_acids():
    assert infer_omission_mode(_make_omission_map("amino_acids")) == "amino_acids"


def test_infer_omission_mode_atoms():
    assert infer_omission_mode(_make_omission_map("atoms")) == "atoms"


def test_infer_omission_mode_empty():
    assert infer_omission_mode({}) == "amino_acids"

def test_validate_experiment_valid(tmp_path):
    processed = tmp_path / "processed"
    processed.mkdir()
    (processed / "stem_updated.pdb").touch()
    meta = tmp_path / "metadata"
    meta.mkdir()
    (meta / "stem_omission_map.json").touch()

    from quantify.utils import get_experiment_paths
    paths = get_experiment_paths(tmp_path, "stem")
    assert validate_experiment(paths) is True


def test_validate_experiment_missing_pdb(tmp_path):
    meta = tmp_path / "metadata"
    meta.mkdir()
    (meta / "stem_omission_map.json").touch()
    (tmp_path / "processed").mkdir()

    from quantify.utils import get_experiment_paths
    paths = get_experiment_paths(tmp_path, "stem")
    assert validate_experiment(paths) is False

def _make_experiment(root: Path, stem: str):
    processed = root / "processed"
    processed.mkdir(parents=True)
    (processed / f"{stem}_updated.pdb").touch()
    meta = root / "metadata"
    meta.mkdir()
    (meta / f"{stem}_omission_map.json").write_text("{}")


def test_find_experiments_single(tmp_path):
    stem = tmp_path.name
    _make_experiment(tmp_path, stem)
    results = list(find_experiments(str(tmp_path)))
    assert len(results) == 1
    assert results[0]["stem"] == stem


def test_find_experiments_screening(tmp_path):
    for name in ["xtal_a", "xtal_b", "xtal_c"]:
        _make_experiment(tmp_path / name, name)
    results = list(find_experiments(str(tmp_path)))
    assert len(results) == 3
    stems = {r["stem"] for r in results}
    assert stems == {"xtal_a", "xtal_b", "xtal_c"}


def test_find_experiments_missing_path():
    with pytest.raises(FileNotFoundError):
        list(find_experiments("/nonexistent/path"))


def _mtz_with(tmp_path, name="m", **amps):
    import gemmi
    import numpy as np

    mtz = gemmi.Mtz(with_base=True)
    mtz.spacegroup = gemmi.find_spacegroup_by_name("P 1")
    mtz.set_cell_for_all(gemmi.UnitCell(20, 20, 20, 90, 90, 90))
    ds = mtz.add_dataset("d")
    for label in amps:
        phase = "PH" + label if label.startswith("2FOFC") else None
        if label.startswith("FWT"):
            phase = label.replace("FWT", "PHWT")
        mtz.add_column(label, "F", dataset_id=ds.id)
        mtz.add_column(phase, "P", dataset_id=ds.id)
    hkl = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]]
    rows = []
    for h in hkl:
        row = list(h)
        for label, amp in amps.items():
            row += [amp, 0.0]
        rows.append(row)
    mtz.set_data(np.array(rows, dtype=np.float32))
    path = tmp_path / f"{name}_{len(list(tmp_path.glob('*.mtz')))}.mtz"
    mtz.write_to_file(str(path))
    return path


def _map_max(ccp4_map):
    return float(ccp4_map.grid.array.max())


def test_read_mtz_prefers_nofill_over_fwt(tmp_path):
    from quantify.utils import read_mtz

    path = _mtz_with(tmp_path, FWT=1.0, FWT_nofill=5.0)
    ref = _mtz_with(tmp_path, FWT=5.0)
    assert _map_max(read_mtz(path)) == pytest.approx(_map_max(read_mtz(ref)))


def test_read_mtz_phenix_labels_win(tmp_path):
    from quantify.utils import read_mtz

    path = _mtz_with(tmp_path, **{"2FOFCWT": 5.0, "FWT_nofill": 1.0})
    ref = _mtz_with(tmp_path, **{"2FOFCWT": 5.0})
    assert _map_max(read_mtz(path)) == pytest.approx(_map_max(read_mtz(ref)))


def test_read_mtz_falls_back_to_fwt(tmp_path):
    from quantify.utils import read_mtz

    path = _mtz_with(tmp_path, FWT=3.0)
    assert _map_max(read_mtz(path)) > 0
