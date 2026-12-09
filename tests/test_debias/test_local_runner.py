"""Tests for the resumable Servalcat local runner."""

import json
import threading
import time
from pathlib import Path

import pytest
from click.testing import CliRunner

import debias.local_runner as local_runner
from debias.api import generate_slurm_job, load_debias_config
from debias.cli import debias_cli
from debias.local_runner import run_local

DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"
TEST_PDB = DATA_DIR / "test_model.pdb"
TEST_MTZ = DATA_DIR / "test_reflections.mtz"
STEM = "test_model"


class SimulatedJob:
    """Simulated run_omit_job: writes a placeholder MTZ, optionally failing."""

    def __init__(self, fail_on=(), delay=0.0):
        self.fail_on = set(fail_on)
        self.delay = delay
        self.calls = []
        self.active = 0
        self.peak = 0
        self._lock = threading.Lock()

    def reset(self):
        self.calls = []

    def __call__(self, job_path):
        job = json.loads(Path(job_path).read_text())
        run_id = job["run_id"]
        with self._lock:
            self.calls.append(run_id)
            self.active += 1
            self.peak = max(self.peak, self.active)
        try:
            if self.delay:
                time.sleep(self.delay)
            if run_id in self.fail_on:
                raise local_runner.ServalcatJobError(f"boom {run_id}")
            out = Path(job["result_dir"]) / f"{run_id}.mtz"
            out.write_bytes(b"mtz")
            return out
        finally:
            with self._lock:
                self.active -= 1


@pytest.fixture
def simulated_job(monkeypatch):
    simulated = SimulatedJob()
    monkeypatch.setattr(local_runner, "run_omit_job", simulated)
    return simulated


@pytest.fixture
def monlib(tmp_path):
    path = tmp_path / "monomers"
    path.mkdir()
    return path


@pytest.fixture
def make_cfg(tmp_path, monlib):
    def factory(backend="servalcat", seed="42", extra=(), screening=None):
        if screening is None:
            inputs = [
                f"debias.structure_path={TEST_PDB}",
                f"debias.reflections_path={TEST_MTZ}",
            ]
        else:
            inputs = [f"debias.screening_path={screening}"]
        overrides = [
            *inputs,
            f"paths.work_dir={tmp_path / 'work'}",
            "debias.run_name=lr",
            f"debias.seed={seed}",
            "debias.omit_fraction=0.1",
            "debias.iterations=4",
            f"debias.refinement_backend={backend}",
            f"servalcat.monlib_path={monlib}",
            *extra,
        ]
        return load_debias_config(overrides=overrides)

    return factory


@pytest.fixture
def cfg(make_cfg):
    return make_cfg()


@pytest.fixture
def cfg_null_seed(make_cfg):
    return make_cfg(seed="null")


def _crystal_dir(cfg, stem=STEM):
    return Path(cfg.paths.work_dir) / cfg.debias.run_name / stem


def _map(cfg, i, stem=STEM):
    return _crystal_dir(cfg, stem) / "results" / f"{stem}_{i}" / f"{stem}_{i}.mtz"


def _all_ids(cfg, stem=STEM):
    return sorted(
        p.stem for p in (_crystal_dir(cfg, stem) / "params").glob("*.json")
    )


def _omission_map_bytes(cfg):
    return (_crystal_dir(cfg) / "metadata" / f"{STEM}_omission_map.json").read_bytes()


def _job_file_bytes(cfg):
    return [p.read_bytes() for p in sorted((_crystal_dir(cfg) / "params").glob("*.json"))]


def _screening(tmp_path, names, mtz=TEST_MTZ):
    rows = ["pdb,mtz"]
    for name in names:
        pdb = tmp_path / f"{name}.pdb"
        pdb.write_bytes(TEST_PDB.read_bytes())
        rows.append(f"{pdb},{mtz}")
    csv = tmp_path / "screen.csv"
    csv.write_text("\n".join(rows) + "\n")
    return csv


def test_cli_refuses_phenix(tmp_path, make_cfg):
    cfg_file = tmp_path / "phenix.yaml"
    cfg_file.write_text(
        "debias:\n"
        f"  structure_path: {TEST_PDB}\n"
        f"  reflections_path: {TEST_MTZ}\n"
        "  refinement_backend: phenix\n"
        f"paths:\n  work_dir: {tmp_path / 'work'}\n"
    )
    result = CliRunner().invoke(debias_cli, ["run-local", "--config", str(cfg_file)])
    assert result.exit_code != 0 and "SLURM" in result.output


def test_runs_every_job(cfg, simulated_job):
    assert run_local(cfg) == []
    ids = _all_ids(cfg)
    assert len(ids) > 3
    assert sorted(simulated_job.calls) == ids
    assert all(_map(cfg, i).exists() for i in range(len(ids)))
    assert (_crystal_dir(cfg) / "processed" / f"{STEM}_updated.pdb").exists()


def test_failed_job_does_not_stop_others_and_exit_nonzero(tmp_path, make_cfg, monkeypatch):
    cfg_file = tmp_path / "run.yaml"
    cfg_file.write_text(
        "debias:\n"
        f"  structure_path: {TEST_PDB}\n"
        f"  reflections_path: {TEST_MTZ}\n"
        "  refinement_backend: servalcat\n"
        "  run_name: lr\n  seed: 42\n  omit_fraction: 0.1\n  iterations: 4\n"
        f"servalcat:\n  monlib_path: {tmp_path / 'monomers'}\n"
        f"paths:\n  work_dir: {tmp_path / 'work'}\n"
    )
    monkeypatch.setattr(
        local_runner, "run_omit_job", SimulatedJob(fail_on={f"{STEM}_1"})
    )
    result = CliRunner().invoke(debias_cli, ["run-local", "--config", str(cfg_file)])
    assert result.exit_code == 1 and f"{STEM}_1" in result.output
    base = tmp_path / "work" / "lr" / STEM / "results"
    for i in (0, 2, 3):
        assert (base / f"{STEM}_{i}" / f"{STEM}_{i}.mtz").exists()
    n_jobs = len(list((base.parent / "params").glob("*.json")))
    assert len(list(base.rglob("*.mtz"))) == n_jobs - 1
    assert not (base / f"{STEM}_1" / f"{STEM}_1.mtz").exists()


def test_rerun_only_missing_maps(cfg, simulated_job):
    run_local(cfg)
    _map(cfg, 3).unlink()
    simulated_job.reset()
    assert run_local(cfg) == []
    assert simulated_job.calls == [f"{STEM}_3"]


def test_rerun_does_not_resample_with_null_seed(cfg_null_seed, simulated_job):
    run_local(cfg_null_seed)
    before = (_omission_map_bytes(cfg_null_seed), _job_file_bytes(cfg_null_seed))
    _map(cfg_null_seed, 3).unlink()
    run_local(cfg_null_seed)
    assert (
        _omission_map_bytes(cfg_null_seed),
        _job_file_bytes(cfg_null_seed),
    ) == before


def test_finished_crystal_runs_nothing(cfg, simulated_job):
    run_local(cfg)
    simulated_job.reset()
    assert run_local(cfg) == []
    assert simulated_job.calls == []


def test_force_starts_over_and_resamples(cfg_null_seed, simulated_job):
    run_local(cfg_null_seed)
    before = _omission_map_bytes(cfg_null_seed)
    simulated_job.reset()
    run_local(cfg_null_seed, force=True)
    assert sorted(simulated_job.calls) == _all_ids(cfg_null_seed)
    assert _omission_map_bytes(cfg_null_seed) != before


def test_force_does_not_touch_other_crystals(tmp_path, make_cfg, simulated_job):
    csv = _screening(tmp_path, ["aaa", "bbb"])
    cfg = make_cfg(screening=csv)
    run_local(cfg)
    sibling = _map(cfg, 0, "bbb")
    assert sibling.exists()
    # --force with only crystal aaa selected must leave bbb alone.
    csv_a = _screening(tmp_path, ["aaa"])
    run_local(make_cfg(screening=csv_a), force=True)
    assert sibling.exists()
    assert _map(cfg, 0, "aaa").exists()


def test_force_deletes_only_named_subfolders(cfg, simulated_job):
    run_local(cfg)
    keep = _crystal_dir(cfg) / "notes.txt"
    keep.write_text("keep me")
    keep_dir = _crystal_dir(cfg) / "other"
    keep_dir.mkdir()
    crystal = _crystal_dir(cfg)
    for name in ("quantify_results", "analyse_results"):
        (crystal / name / "sub").mkdir(parents=True)
        (crystal / name / "sub" / "old.csv").write_text("old")
    run_local(cfg, force=True)
    assert keep.exists() and keep_dir.exists()
    assert not (crystal / "quantify_results").exists()
    assert not (crystal / "analyse_results").exists()


def test_refuses_existing_results_without_job_files(cfg, simulated_job):
    existing = _map(cfg, 0)
    existing.parent.mkdir(parents=True)
    existing.write_bytes(b"phenix")
    failures = run_local(cfg)
    assert failures and "--force" in failures[0].reason
    assert existing.read_bytes() == b"phenix" and simulated_job.calls == []


def test_refuses_phenix_generated_crystal(cfg, simulated_job):
    meta = _crystal_dir(cfg) / "metadata"
    meta.mkdir(parents=True)
    (meta / f"{STEM}_omission_map.json").write_text("{}")
    failures = run_local(cfg)
    assert failures and "--force" in failures[0].reason
    assert simulated_job.calls == []
    assert (meta / f"{STEM}_omission_map.json").read_text() == "{}"


def test_unfinished_generation_regenerates(cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    (crystal / "metadata" / f"{STEM}_omission_map.json").unlink()
    for i in range(len(_all_ids(cfg))):
        _map(cfg, i).unlink()
    (crystal / "params" / f"{STEM}_999.json").write_text("{}")  # stale partial file
    simulated_job.reset()
    assert run_local(cfg) == []
    assert (crystal / "metadata" / f"{STEM}_omission_map.json").exists()
    assert not (crystal / "params" / f"{STEM}_999.json").exists()
    assert sorted(simulated_job.calls) == _all_ids(cfg)


def test_preprocess_failure_reported_and_jobs_skipped(cfg, simulated_job, monkeypatch):
    def broken(*args, **kwargs):
        raise RuntimeError("bad model")

    monkeypatch.setattr(local_runner, "preprocess_model", broken)
    failures = run_local(cfg)
    assert [(f.crystal_id, f.job) for f in failures] == [(STEM, "preprocess")]
    assert "bad model" in failures[0].reason and simulated_job.calls == []


def test_label_failure_reported(tmp_path, make_cfg, simulated_job):
    bad = tmp_path / "bad.mtz"
    bad.write_bytes(b"not an mtz")
    csv = _screening(tmp_path, ["aaa"], mtz=bad)
    failures = run_local(make_cfg(screening=csv))
    assert [f.crystal_id for f in failures] == ["aaa"]
    assert simulated_job.calls == []


def test_writes_preprocessing_manifest(cfg, simulated_job):
    run_local(cfg)
    manifest = Path(cfg.paths.work_dir) / "lr" / "sbatch" / "preprocessing_manifest.txt"
    assert manifest.read_text() == f"{STEM}|{TEST_PDB}|{TEST_MTZ}\n"


def test_workers_limits_concurrency(cfg, monkeypatch):
    simulated = SimulatedJob(delay=0.1)
    monkeypatch.setattr(local_runner, "run_omit_job", simulated)
    run_local(cfg, workers=2)
    assert 1 < simulated.peak <= 2


def test_force_refuses_symlinked_results(tmp_path, cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    real = tmp_path / "elsewhere"
    (crystal / "results").rename(real)
    (crystal / "results").symlink_to(real)
    before = len(list(real.rglob("*.mtz")))
    simulated_job.reset()
    failures = run_local(cfg, force=True)
    assert [(f.crystal_id, f.job) for f in failures] == [(STEM, "force")]
    assert simulated_job.calls == [] and len(list(real.rglob("*.mtz"))) == before


def test_force_failed_deletion_does_not_regenerate(tmp_path, cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    locked = crystal / "results" / f"{STEM}_0"
    locked.chmod(0o555)
    try:
        simulated_job.reset()
        failures = run_local(cfg, force=True)
        assert [(f.crystal_id, f.job) for f in failures] == [(STEM, "force")]
        assert simulated_job.calls == []
        assert not (crystal / "metadata" / f"{STEM}_omission_map.json").exists()
    finally:
        locked.chmod(0o755)
    # the interrupted force is now refused, not treated as finished
    failures = run_local(cfg)
    assert failures and "--force" in failures[0].reason


def test_partial_job_set_is_not_finished(cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    ids = _all_ids(cfg)
    for run_id in ids[1:]:
        (crystal / "params" / f"{run_id}.json").unlink()
    simulated_job.reset()
    failures = run_local(cfg)
    assert failures and "--force" in failures[0].reason and simulated_job.calls == []


def test_bad_row_does_not_stop_others_under_force(tmp_path, make_cfg, simulated_job):
    csv = _screening(tmp_path, ["aaa", "bbb"])
    cfg = make_cfg(screening=csv)
    run_local(cfg)
    n_maps = len(list((_crystal_dir(cfg, "aaa") / "results").rglob("*.mtz")))
    (tmp_path / "bbb.pdb").unlink()
    simulated_job.reset()
    failures = run_local(cfg, force=True)
    assert [f.crystal_id for f in failures] == ["bbb"]
    assert "bbb.pdb" in failures[0].reason
    assert len(list((_crystal_dir(cfg, "aaa") / "results").rglob("*.mtz"))) == n_maps


def test_bad_row_does_not_stop_others_without_force(tmp_path, make_cfg, simulated_job):
    csv = _screening(tmp_path, ["aaa", "bbb"])
    (tmp_path / "bbb.pdb").unlink()
    failures = run_local(make_cfg(screening=csv))
    assert [f.crystal_id for f in failures] == ["bbb"]
    assert _map(make_cfg(screening=csv), 0, "aaa").exists()


def test_truncated_omission_map_is_refused(cfg, simulated_job):
    run_local(cfg)
    omission_map = _crystal_dir(cfg) / "metadata" / f"{STEM}_omission_map.json"
    omission_map.write_bytes(omission_map.read_bytes()[:40])
    for i in range(len(_all_ids(cfg))):
        _map(cfg, i).unlink()
    simulated_job.reset()
    failures = run_local(cfg)
    assert failures and "--force" in failures[0].reason and simulated_job.calls == []


def test_omission_map_write_is_atomic(tmp_path, monkeypatch):
    import os

    from debias.omission_table import save_omission_json

    target = tmp_path / "map.json"
    save_omission_json(target, {"a": [1]})
    monkeypatch.setattr(os, "replace", lambda *a: (_ for _ in ()).throw(OSError("x")))
    with pytest.raises(OSError):
        save_omission_json(target, {"a": [1, 2, 3]})
    assert json.loads(target.read_text()) == {"a": [1]}


def _results_mtz(cfg, stem=STEM):
    return sorted((_crystal_dir(cfg, stem) / "results").glob("*/*.mtz"))


def _duplicate_screening(tmp_path):
    rows = ["pdb,mtz"]
    for folder in ("x", "y"):
        (tmp_path / folder).mkdir()
        pdb = tmp_path / folder / "m.pdb"
        pdb.write_bytes(TEST_PDB.read_bytes())
        rows.append(f"{pdb},{TEST_MTZ}")
    csv = tmp_path / "dup.csv"
    csv.write_text("\n".join(rows) + "\n")
    return csv


def _run_yaml(tmp_path, *debias_lines, servalcat_lines=()):
    cfg_file = tmp_path / "run.yaml"
    body = "".join(f"  {line}\n" for line in debias_lines)
    extra = "".join(f"  {line}\n" for line in servalcat_lines)
    cfg_file.write_text(
        "debias:\n"
        "  refinement_backend: servalcat\n"
        "  run_name: lr\n  seed: 42\n  omit_fraction: 0.1\n  iterations: 4\n"
        f"{body}"
        f"servalcat:\n  monlib_path: {tmp_path / 'monomers'}\n{extra}"
        f"paths:\n  work_dir: {tmp_path / 'work'}\n"
    )
    return cfg_file


# C1: generate-params over an existing Servalcat crystal


def test_generate_force_discards_old_maps_and_all_jobs_rerun(cfg_null_seed, simulated_job):
    cfg = cfg_null_seed
    run_local(cfg)
    before = _omission_map_bytes(cfg)
    generate_slurm_job(cfg, force=True)
    assert _results_mtz(cfg) == []
    assert _omission_map_bytes(cfg) != before
    simulated_job.reset()
    assert run_local(cfg) == []
    assert sorted(simulated_job.calls) == _all_ids(cfg)


def test_generate_without_force_skips_crystal_with_any_map(cfg_null_seed, simulated_job, capsys):
    cfg = cfg_null_seed
    run_local(cfg)
    _map(cfg, 0).unlink()
    before = (_omission_map_bytes(cfg), _job_file_bytes(cfg))
    capsys.readouterr()
    generate_slurm_job(cfg)
    out = capsys.readouterr()
    assert "use run-local to resume or --force to discard" in out.out + out.err
    assert (_omission_map_bytes(cfg), _job_file_bytes(cfg)) == before
    sbatch = Path(cfg.paths.work_dir) / cfg.debias.run_name / "sbatch"
    assert not (sbatch / "omit_manifest.txt").exists()
    simulated_job.reset()
    assert run_local(cfg) == []
    assert simulated_job.calls == [f"{STEM}_0"]


def test_generate_force_then_failing_jobs_leaves_no_old_maps(cfg_null_seed, simulated_job):
    cfg = cfg_null_seed
    run_local(cfg)
    (_crystal_dir(cfg) / "quantify_results" / "k_1_cap_4").mkdir(parents=True)
    generate_slurm_job(cfg, force=True)
    simulated_job.fail_on = set(_all_ids(cfg))
    failures = run_local(cfg)
    assert len(failures) == len(_all_ids(cfg))
    assert _results_mtz(cfg) == []
    assert not (_crystal_dir(cfg) / "quantify_results").exists()


def test_generate_force_failed_deletion_skips_only_that_crystal(
    tmp_path, make_cfg, simulated_job, capsys
):
    cfg = make_cfg(screening=_screening(tmp_path, ["aaa", "bbb"]))
    run_local(cfg)
    locked = _crystal_dir(cfg, "aaa") / "results" / "aaa_0"
    locked.chmod(0o555)
    capsys.readouterr()
    try:
        generate_slurm_job(cfg, force=True)
    finally:
        locked.chmod(0o755)
    out = capsys.readouterr()
    assert "aaa" in out.out + out.err and "delete" in out.out + out.err
    assert not (_crystal_dir(cfg, "aaa") / "metadata" / "aaa_omission_map.json").exists()
    assert not list((_crystal_dir(cfg, "aaa") / "params").glob("*.json"))
    assert (_crystal_dir(cfg, "bbb") / "metadata" / "bbb_omission_map.json").exists()
    assert _results_mtz(cfg, "bbb") == []
    manifest = Path(cfg.paths.work_dir) / "lr" / "sbatch" / "preprocessing_manifest.txt"
    assert [line.split("|")[0] for line in manifest.read_text().split()] == ["bbb"]


def test_generate_force_refuses_symlinked_results(tmp_path, cfg, simulated_job, capsys):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    real = tmp_path / "elsewhere"
    (crystal / "results").rename(real)
    (crystal / "results").symlink_to(real)
    before = len(list(real.rglob("*.mtz")))
    capsys.readouterr()
    generate_slurm_job(cfg, force=True)
    out = capsys.readouterr()
    assert "symlink" in out.out + out.err
    assert len(list(real.rglob("*.mtz"))) == before
    assert not (crystal / "metadata" / f"{STEM}_omission_map.json").exists()


def test_generate_force_keeps_unnamed_files(cfg, simulated_job):
    run_local(cfg)
    keep = _crystal_dir(cfg) / "notes.txt"
    keep.write_text("keep me")
    generate_slurm_job(cfg, force=True)
    assert keep.read_text() == "keep me"


def test_generate_force_with_phenix_keeps_old_maps(make_cfg):
    cfg = make_cfg(backend="phenix")
    existing = _map(cfg, 1)
    existing.parent.mkdir(parents=True)
    existing.write_bytes(b"phenix")
    generate_slurm_job(cfg, force=True)
    assert existing.read_bytes() == b"phenix"


def test_generate_without_force_with_phenix_checks_only_first_map(make_cfg):
    cfg = make_cfg(backend="phenix")
    existing = _map(cfg, 1)
    existing.parent.mkdir(parents=True)
    existing.write_bytes(b"phenix")
    generate_slurm_job(cfg)
    assert (_crystal_dir(cfg) / "metadata" / f"{STEM}_omission_map.json").exists()


# C2: duplicate crystal ids


def test_generate_refuses_duplicate_stems(tmp_path, make_cfg):
    cfg = make_cfg(screening=_duplicate_screening(tmp_path))
    with pytest.raises(ValueError) as exc:
        generate_slurm_job(cfg)
    assert str(tmp_path / "x" / "m.pdb") in str(exc.value)
    assert str(tmp_path / "y" / "m.pdb") in str(exc.value)
    run_dir = Path(cfg.paths.work_dir) / cfg.debias.run_name
    assert not (run_dir / "m").exists() and not (run_dir / "sbatch").exists()


def test_run_local_refuses_duplicate_stems(tmp_path, make_cfg, simulated_job):
    cfg = make_cfg(screening=_duplicate_screening(tmp_path))
    with pytest.raises(ValueError) as exc:
        run_local(cfg)
    assert str(tmp_path / "x" / "m.pdb") in str(exc.value)
    assert str(tmp_path / "y" / "m.pdb") in str(exc.value)
    run_dir = Path(cfg.paths.work_dir) / cfg.debias.run_name
    assert not (run_dir / "m").exists() and not (run_dir / "sbatch").exists()
    assert simulated_job.calls == []


@pytest.mark.parametrize("command", ["generate-params", "run-local"])
def test_cli_reports_duplicate_stems(tmp_path, monlib, simulated_job, command):
    csv = _duplicate_screening(tmp_path)
    cfg_file = _run_yaml(tmp_path, f"screening_path: {csv}")
    result = CliRunner().invoke(debias_cli, [command, "--config", str(cfg_file)])
    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    assert str(tmp_path / "x" / "m.pdb") in result.output
    assert str(tmp_path / "y" / "m.pdb") in result.output


def test_duplicate_stems_with_phenix_are_unchanged(tmp_path, make_cfg):
    cfg = make_cfg(backend="phenix", screening=_duplicate_screening(tmp_path))
    generate_slurm_job(cfg)
    assert (_crystal_dir(cfg, "m") / "metadata" / "m_omission_map.json").exists()


# I1: run-local --force and downstream results


def test_force_failing_on_downstream_results_leaves_crystal_intact(cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    locked = crystal / "quantify_results" / "k_1_cap_4"
    locked.mkdir(parents=True)
    (locked / "old.csv").write_text("old")
    locked.chmod(0o555)
    n_maps = len(_results_mtz(cfg))
    simulated_job.reset()
    try:
        failures = run_local(cfg, force=True)
    finally:
        locked.chmod(0o755)
    assert [(f.crystal_id, f.job) for f in failures] == [(STEM, "force")]
    assert simulated_job.calls == [] and len(_results_mtz(cfg)) == n_maps
    assert (crystal / "metadata" / f"{STEM}_omission_map.json").exists()


def test_force_refuses_symlinked_quantify_results(tmp_path, cfg, simulated_job):
    run_local(cfg)
    crystal = _crystal_dir(cfg)
    real = tmp_path / "elsewhere_q"
    (real / "k_1_cap_4").mkdir(parents=True)
    (crystal / "quantify_results").symlink_to(real)
    failures = run_local(cfg, force=True)
    assert [(f.crystal_id, f.job) for f in failures] == [(STEM, "force")]
    assert (real / "k_1_cap_4").exists()


# I2: notice for reused crystals


def test_first_run_prints_no_reuse_notice(cfg, simulated_job, capsys):
    run_local(cfg)
    out = capsys.readouterr()
    assert "reus" not in (out.out + out.err).lower()
    assert "Warning" not in out.out + out.err


def test_finished_crystal_is_reported(cfg, simulated_job, capsys):
    run_local(cfg)
    capsys.readouterr()
    run_local(cfg)
    out = capsys.readouterr()
    assert f"[{STEM}]" in out.out and "finished" in out.out
    assert "differ" not in out.out + out.err


def test_finished_crystal_warns_about_changed_settings(make_cfg, simulated_job, capsys):
    run_local(make_cfg())
    capsys.readouterr()
    simulated_job.reset()
    assert run_local(make_cfg(extra=["servalcat.ncycle=3", "servalcat.adp=aniso"])) == []
    out = capsys.readouterr()
    assert simulated_job.calls == []
    assert "ncycle" in out.err and "adp" in out.err and "--force" in out.err
    assert "hydrogen" not in out.err


@pytest.mark.parametrize(
    "override, name",
    [
        ("servalcat.harmonic_sigma=null", "harmonic_sigma"),
        ("servalcat.no_solvent=false", "no_solvent"),
        ("servalcat.hydrogen=all", "hydrogen"),
    ],
)
def test_each_setting_is_compared(make_cfg, simulated_job, capsys, override, name):
    run_local(make_cfg())
    capsys.readouterr()
    run_local(make_cfg(extra=[override]))
    assert name in capsys.readouterr().err


def test_resumed_crystal_warns_about_changed_settings(make_cfg, simulated_job, capsys):
    cfg = make_cfg()
    run_local(cfg)
    _map(cfg, 1).unlink()
    capsys.readouterr()
    run_local(make_cfg(extra=["servalcat.ncycle=3"]))
    out = capsys.readouterr()
    assert "Resuming 1 job" in out.out and "ncycle" in out.err


# M2 with the job file and the changed-settings comparison


def test_unquoted_hydrogen_no_reaches_job_as_no(tmp_path, monlib, simulated_job, capsys):
    cfg_file = _run_yaml(
        tmp_path,
        f"structure_path: {TEST_PDB}",
        f"reflections_path: {TEST_MTZ}",
        servalcat_lines=["hydrogen: no"],
    )
    cfg = load_debias_config(config_path=cfg_file)
    assert run_local(cfg) == []
    job = json.loads((_crystal_dir(cfg) / "params" / f"{STEM}_0.json").read_text())
    assert job["hydrogen"] == "no"
    capsys.readouterr()
    assert run_local(cfg) == []
    assert "hydrogen" not in capsys.readouterr().err


# M4: run-local takes only the flag


def test_run_local_ignores_force_in_yaml(tmp_path, monlib, simulated_job):
    cfg_file = _run_yaml(
        tmp_path,
        f"structure_path: {TEST_PDB}",
        f"reflections_path: {TEST_MTZ}",
        "force: true",
    )
    runner = CliRunner()
    assert runner.invoke(debias_cli, ["run-local", "--config", str(cfg_file)]).exit_code == 0
    n_jobs = len(simulated_job.calls)
    simulated_job.reset()
    assert runner.invoke(debias_cli, ["run-local", "--config", str(cfg_file)]).exit_code == 0
    assert simulated_job.calls == [] and n_jobs > 0
