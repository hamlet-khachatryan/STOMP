from pathlib import Path

import pytest
from click.testing import CliRunner

from debias.api import load_debias_config
from debias.cli import debias_cli
from debias.config import resolve_monlib, resolve_omission_type

DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"


@pytest.fixture
def cfg_factory(tmp_path):
    def make(*extra):
        return load_debias_config(
            overrides=[
                f"debias.structure_path={DATA_DIR / 'test_model.pdb'}",
                f"debias.reflections_path={DATA_DIR / 'test_reflections.mtz'}",
                f"paths.work_dir={tmp_path}",
                *extra,
            ]
        )

    return make


@pytest.fixture
def monlib(tmp_path):
    path = tmp_path / "monomers"
    path.mkdir()
    return path


def test_default_backend_is_phenix_and_anneal(cfg_factory):
    cfg = cfg_factory()
    assert cfg.debias.refinement_backend == "phenix"
    assert resolve_omission_type(cfg.debias) == "anneal"


def test_servalcat_default_is_refine(cfg_factory, monlib):
    cfg = cfg_factory(
        "debias.refinement_backend=servalcat", f"servalcat.monlib_path={monlib}"
    )
    assert resolve_omission_type(cfg.debias) == "refine"


def test_explicit_phenix_type_respected(cfg_factory):
    assert resolve_omission_type(cfg_factory("debias.omission_type=simple").debias) == "simple"


@pytest.mark.parametrize("kind", ["anneal", "simple"])
def test_servalcat_rejects_other_types(cfg_factory, monlib, kind):
    with pytest.raises(ValueError, match="only available with Phenix"):
        cfg_factory(
            "debias.refinement_backend=servalcat",
            f"servalcat.monlib_path={monlib}",
            f"debias.omission_type={kind}",
        )


def test_unknown_backend_rejected(cfg_factory):
    with pytest.raises(ValueError, match="refinement_backend"):
        cfg_factory("debias.refinement_backend=refmac")


def test_monlib_error_names_both_sources(cfg_factory, monkeypatch):
    monkeypatch.delenv("CLIBD_MON", raising=False)
    with pytest.raises(ValueError, match=r"(?s)monlib_path.*CLIBD_MON"):
        cfg_factory("debias.refinement_backend=servalcat")


def test_missing_monlib_dir_rejected(cfg_factory, tmp_path):
    with pytest.raises(FileNotFoundError, match="Monomer library"):
        cfg_factory(
            "debias.refinement_backend=servalcat",
            f"servalcat.monlib_path={tmp_path / 'nope'}",
        )


def test_config_path_beats_env(cfg_factory, monlib, monkeypatch):
    monkeypatch.setenv("CLIBD_MON", "/elsewhere")
    cfg = cfg_factory(
        "debias.refinement_backend=servalcat", f"servalcat.monlib_path={monlib}"
    )
    assert resolve_monlib(cfg.servalcat) == str(monlib)


def test_env_used_when_no_config_path(cfg_factory, monlib, monkeypatch):
    monkeypatch.setenv("CLIBD_MON", str(monlib))
    cfg = cfg_factory("debias.refinement_backend=servalcat")
    assert resolve_monlib(cfg.servalcat) == str(monlib)


def test_servalcat_defaults(cfg_factory):
    s = cfg_factory().servalcat
    assert (s.ncycle, s.harmonic_sigma, s.no_solvent) == (10, 0.1, True)
    assert (s.hydrogen, s.adp, s.monlib_path) == ("no", "iso", None)


def test_old_yaml_without_new_keys_loads(tmp_path):
    yaml_path = tmp_path / "old.yaml"
    yaml_path.write_text(
        f"debias:\n"
        f"  structure_path: {DATA_DIR / 'test_model.pdb'}\n"
        f"  reflections_path: {DATA_DIR / 'test_reflections.mtz'}\n"
        f"  run_name: old\n"
    )
    cfg = load_debias_config(config_path=yaml_path)
    assert cfg.debias.refinement_backend == "phenix"
    assert resolve_omission_type(cfg.debias) == "anneal"


def _servalcat(cfg_factory, monlib, *extra):
    return cfg_factory(
        "debias.refinement_backend=servalcat", f"servalcat.monlib_path={monlib}", *extra
    )


@pytest.mark.parametrize(
    "override, name",
    [
        ("servalcat.hydrogen=maybe", "hydrogen"),
        ("servalcat.hydrogen=null", "hydrogen"),
        ("servalcat.adp=isotropic", "adp"),
        ("servalcat.ncycle=0", "ncycle"),
        ("servalcat.ncycle=-1", "ncycle"),
        ("servalcat.ncycle=1.5", "ncycle"),
        ("servalcat.ncycle=ten", "ncycle"),
        ("servalcat.ncycle=true", "ncycle"),
        ("servalcat.harmonic_sigma=0", "harmonic_sigma"),
        ("servalcat.harmonic_sigma=-0.1", "harmonic_sigma"),
        ("servalcat.harmonic_sigma=tight", "harmonic_sigma"),
        ("servalcat.harmonic_sigma=true", "harmonic_sigma"),
    ],
)
def test_invalid_servalcat_settings_rejected(cfg_factory, monlib, override, name):
    with pytest.raises(ValueError, match=f"servalcat.{name}"):
        _servalcat(cfg_factory, monlib, override)


@pytest.mark.parametrize(
    "override",
    [
        "servalcat.hydrogen=all",
        "servalcat.hydrogen=yes",
        "servalcat.hydrogen=no",
        "servalcat.adp=fix",
        "servalcat.adp=aniso",
        "servalcat.ncycle=1",
        "servalcat.harmonic_sigma=null",
        "servalcat.harmonic_sigma=2",
    ],
)
def test_valid_servalcat_settings_accepted(cfg_factory, monlib, override):
    _servalcat(cfg_factory, monlib, override)


def test_servalcat_settings_not_checked_for_phenix(cfg_factory):
    assert cfg_factory("servalcat.adp=isotropic").servalcat.adp == "isotropic"


def _yaml_without_work_dir(tmp_path, backend, monlib):
    path = tmp_path / "no_work_dir.yaml"
    path.write_text(
        "debias:\n"
        f"  structure_path: {DATA_DIR / 'test_model.pdb'}\n"
        f"  reflections_path: {DATA_DIR / 'test_reflections.mtz'}\n"
        "  run_name: nw\n"
        f"  refinement_backend: {backend}\n"
        f"servalcat:\n  monlib_path: {monlib}\n"
    )
    return path


def test_servalcat_requires_work_dir(tmp_path, monlib):
    path = _yaml_without_work_dir(tmp_path, "servalcat", monlib)
    with pytest.raises(ValueError, match="paths.work_dir"):
        load_debias_config(config_path=path)


def test_phenix_load_does_not_check_work_dir(tmp_path, monlib):
    path = _yaml_without_work_dir(tmp_path, "phenix", monlib)
    assert load_debias_config(config_path=path).paths.work_dir is None


@pytest.mark.parametrize("command", ["generate-params", "run-local"])
def test_cli_names_missing_work_dir(tmp_path, monlib, command):
    path = _yaml_without_work_dir(tmp_path, "servalcat", monlib)
    result = CliRunner().invoke(debias_cli, [command, "--config", str(path)])
    assert "paths.work_dir" in result.output
    assert not isinstance(result.exception, TypeError)
