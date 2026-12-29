"""Tests for Servalcat job file and SLURM script generation."""

import json
import sys
from importlib.metadata import version
from pathlib import Path

import gemmi
import pytest
from click.testing import CliRunner

from debias.api import generate_slurm_job, load_debias_config
from debias.cli import debias_cli
from debias.omission_sampler import extract_ids

DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"
TEST_PDB = DATA_DIR / "test_model.pdb"
TEST_MTZ = DATA_DIR / "test_reflections.mtz"
STEM = "test_model"


@pytest.fixture
def monlib(tmp_path):
    path = tmp_path / "monomers"
    path.mkdir()
    return path


@pytest.fixture
def make_cfg(tmp_path, monlib):
    def factory(backend="servalcat", work_dir=None, extra=()):
        work_dir = work_dir or tmp_path / "work"
        overrides = [
            f"debias.structure_path={TEST_PDB}",
            f"debias.reflections_path={TEST_MTZ}",
            f"paths.work_dir={work_dir}",
            "debias.run_name=sv",
            "debias.seed=42",
            "debias.omit_fraction=0.1",
            "debias.iterations=2",
            f"debias.refinement_backend={backend}",
            f"servalcat.monlib_path={monlib}",
            *extra,
        ]
        return load_debias_config(overrides=overrides)

    return factory


def _crystal_dir(cfg):
    return Path(cfg.paths.work_dir) / cfg.debias.run_name / STEM


def _sbatch_dir(cfg):
    return Path(cfg.paths.work_dir) / cfg.debias.run_name / "sbatch"


def test_generate_writes_json_jobs_not_params(make_cfg):
    cfg = make_cfg()
    generate_slurm_job(cfg)
    crystal_dir = _crystal_dir(cfg)
    params = crystal_dir / "params"
    assert not list(params.glob("*.params")) and sorted(params.glob("*.json"))
    assert not (crystal_dir / "processed" / "pdbtools.params").exists()
    assert not (crystal_dir / "processed" / "ready_set.params").exists()


def test_job_file_contents(make_cfg, monlib):
    cfg = make_cfg()
    generate_slurm_job(cfg)
    job = json.loads((_crystal_dir(cfg) / "params" / f"{STEM}_0.json").read_text())
    assert job["run_id"] == f"{STEM}_0"
    assert job["labin"] == "F-obs-filtered,SIGF-obs-filtered,R-free-flags"
    assert job["hklin"] == str(TEST_MTZ) and job["monlib"] == str(monlib)
    assert (job["ncycle"], job["harmonic_sigma"], job["no_solvent"]) == (10, 0.1, True)
    assert (job["hydrogen"], job["adp"]) == ("no", "iso")
    assert job["omit_type"] == cfg.debias.omit_type
    assert job["model"].endswith(f"{STEM}_updated.pdb") and job["selection"]
    assert job["result_dir"] == str(_crystal_dir(cfg) / "results" / f"{STEM}_0")


def test_config_values_reach_job(make_cfg):
    cfg = make_cfg(
        extra=[
            "servalcat.ncycle=3",
            "servalcat.no_solvent=false",
            "servalcat.harmonic_sigma=null",
        ]
    )
    generate_slurm_job(cfg)
    job = json.loads((_crystal_dir(cfg) / "params" / f"{STEM}_0.json").read_text())
    assert job["ncycle"] == 3
    assert job["no_solvent"] is False
    assert job["harmonic_sigma"] is None


def test_omission_schedule_matches_phenix(tmp_path, make_cfg):
    cfg_p = make_cfg("phenix", work_dir=tmp_path / "p")
    cfg_s = make_cfg("servalcat", work_dir=tmp_path / "s")
    generate_slurm_job(cfg_p)
    generate_slurm_job(cfg_s)
    name = f"{STEM}_omission_map.json"
    phenix_map = (_crystal_dir(cfg_p) / "metadata" / name).read_text()
    servalcat_map = (_crystal_dir(cfg_s) / "metadata" / name).read_text()
    assert phenix_map == servalcat_map


def test_servalcat_sbatch_has_no_phenix(make_cfg):
    cfg = make_cfg()
    generate_slurm_job(cfg)
    sbatch = _sbatch_dir(cfg)
    scripts = list(sbatch.glob("*.slurm"))
    assert scripts
    for script in scripts:
        text = script.read_text()
        assert "phenix" not in text.lower() and sys.executable in text
    assert "debias.servalcat_job preprocess" in (
        sbatch / "submit_preprocessing.slurm"
    ).read_text()
    assert "debias.servalcat_job omit" in (sbatch / "submit_omission.slurm").read_text()


def test_chunking_still_applies(make_cfg):
    cfg = make_cfg(extra=["debias.screening_chunk_size=2"])
    generate_slurm_job(cfg)
    sbatch = _sbatch_dir(cfg)
    n_jobs = len(list((_crystal_dir(cfg) / "params").glob("*.json")))
    assert n_jobs > 2
    assert (sbatch / "submit_omission_0.slurm").exists()
    assert (sbatch / "submit_omission_1.slurm").exists()
    chunks = sorted(sbatch.glob("omit_manifest_*.txt"))
    lines = [line for c in chunks for line in c.read_text().split()]
    assert all(len(c.read_text().split()) <= 2 for c in chunks)
    assert len(lines) == n_jobs and all(line.endswith(".json") for line in lines)


def test_path_with_space_is_quoted(tmp_path, make_cfg):
    cfg = make_cfg(work_dir=tmp_path / "my work")
    generate_slurm_job(cfg)
    sbatch = _sbatch_dir(cfg)
    pre = (sbatch / "submit_preprocessing.slurm").read_text()
    omit = (sbatch / "submit_omission.slurm").read_text()
    assert '--model "$MODEL_PATH"' in pre
    assert '--processed-dir "$PROCESSED_PATH"' in pre
    assert '--stem "$CRYSTAL_ID"' in pre
    assert '--job "$JOB_FILE"' in omit
    assert "my work" in pre and f'"{sbatch / "preprocessing_manifest.txt"}"' in pre


def test_omission_map_written_after_job_files(make_cfg, monkeypatch):
    cfg = make_cfg()
    import debias.parameter_generator as pg

    seen = {}
    original = pg.save_omission_json

    def spy(path, data):
        seen["jobs"] = sorted(Path(path).parent.parent.joinpath("params").glob("*.json"))
        original(path, data)

    monkeypatch.setattr(pg, "save_omission_json", spy)
    generate_slurm_job(cfg)
    n_jobs = len(list((_crystal_dir(cfg) / "params").glob("*.json")))
    assert len(seen["jobs"]) == n_jobs > 0


def test_phenix_preprocessing_keeps_hetatm_residue_of_polymer(tmp_path, make_cfg):
    st = gemmi.read_structure(str(TEST_PDB))
    chain = st[0]["A"]
    residue = chain[len(chain) // 2]
    residue.name = "MSE"
    residue.het_flag = "H"
    model = tmp_path / f"{STEM}.pdb"
    st.write_pdb(str(model))

    cfg = make_cfg("phenix", extra=[f"debias.structure_path={model}"])
    generate_slurm_job(cfg)
    text = (_crystal_dir(cfg) / "processed" / "pdbtools.params").read_text()
    assert "hetero and not" in text
    assert f"(chain A and resid {residue.seqid.num})" in text


def test_cli_accepts_comma_separated_always_omit(tmp_path):
    first, second = extract_ids(TEST_PDB, "amino_acids")[:2]
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    result = CliRunner().invoke(
        debias_cli,
        [
            "generate-params",
            "--run_name", "sv",
            "--structure_path", str(TEST_PDB),
            "--reflections_path", str(TEST_MTZ),
            "--work_dir", str(work_dir),
            "--omit_type", "amino_acids",
            "--iterations", "1",
            "--always_omit", f"A {first[1]}, A {second[1]}",
        ],
    )
    assert result.exit_code == 0, result.output
    params = sorted((work_dir / "sv" / STEM / "params").glob("*.params"))
    assert params
    for path in params:
        text = path.read_text()
        assert f"(chain A and resid {first[1]})" in text
        assert f"(chain A and resid {second[1]})" in text


def _run_info(cfg):
    path = _crystal_dir(cfg) / "metadata" / f"{STEM}_run_info.json"
    return json.loads(path.read_text())


def test_run_info_records_servalcat(make_cfg):
    cfg = make_cfg(extra=["servalcat.ncycle=3"])
    generate_slurm_job(cfg)
    info = _run_info(cfg)
    assert info["refinement_backend"] == "servalcat"
    assert info["refinement_backend_version"] == version("servalcat")
    assert info["refinement_settings"]["ncycle"] == 3


def test_run_info_records_phenix(make_cfg):
    cfg = make_cfg("phenix")
    generate_slurm_job(cfg)
    info = _run_info(cfg)
    assert info["refinement_backend"] == "phenix"
    assert info["refinement_backend_version"] == str(cfg.slurm.phenix_version)
    assert info["refinement_settings"]["harmonic_restraints_sigma"] == 0.1
