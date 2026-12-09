import json

from analyse.screen_report import _resolve_original_mtz


def _paths(root, stem="s"):
    return {"root": root, "stem": stem}


def test_resolve_mtz_from_json_job(tmp_path):
    mtz = tmp_path / "data.mtz"
    mtz.touch()
    (tmp_path / "params").mkdir()
    (tmp_path / "params" / "s_0.json").write_text(json.dumps({"hklin": str(mtz)}))
    assert _resolve_original_mtz(tmp_path, _paths(tmp_path)) == mtz


def test_resolve_mtz_ignores_corrupt_json(tmp_path):
    (tmp_path / "params").mkdir()
    (tmp_path / "params" / "s_0.json").write_text("{not json")
    assert _resolve_original_mtz(tmp_path, _paths(tmp_path)) is None


def test_resolve_mtz_from_params_still_works(tmp_path):
    mtz = tmp_path / "data.mtz"
    mtz.touch()
    (tmp_path / "params").mkdir()
    (tmp_path / "params" / "s_0.params").write_text(f'file_name = "{mtz}"\n')
    assert _resolve_original_mtz(tmp_path, _paths(tmp_path)) == mtz
