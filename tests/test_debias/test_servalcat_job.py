import json
import os
import sys
from pathlib import Path

import gemmi
import numpy as np
import pytest

from debias import servalcat_job
from debias.api import generate_slurm_job, load_debias_config
from debias.servalcat_job import (
    ServalcatJobError,
    build_command,
    delete_selection,
    harmonic_keywords,
    main,
    preprocess_model,
    run_omit_job,
)

TEST_PDB = Path(__file__).parent.parent / "test_data" / "test_model.pdb"


def _add_atom(res, name, altloc="\x00", element="C"):
    atom = gemmi.Atom()
    atom.name = name
    atom.altloc = altloc
    atom.element = gemmi.Element(element)
    res.add_atom(atom)


def _add_residue(chain, num, name, atoms, altlocs=("\x00",)):
    res = gemmi.Residue()
    res.name = name
    res.seqid = gemmi.SeqId(num, " ")
    for atom_name in atoms:
        for alt in altlocs:
            _add_atom(res, atom_name, alt)
    chain.add_residue(res)


def _structure(chains):
    st = gemmi.Structure()
    model = gemmi.Model("1")
    for name, nums in chains:
        chain = gemmi.Chain(name)
        for num in nums:
            _add_residue(chain, num, "SER", ["N", "CA", "CB"])
        model.add_chain(chain)
    st.add_model(model)
    return st


def _residue_numbers(st, chain="A"):
    return {r.seqid.num for r in st[0][chain]}


def _atom_count(st):
    return sum(len(r) for ch in st[0] for r in ch)


@pytest.fixture
def structure():
    return _structure([("A", [4, 5, 6])])


@pytest.fixture
def ab_structure():
    st = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    _add_residue(chain, 5, "SER", ["CA"], altlocs=("A", "B"))
    model.add_chain(chain)
    st.add_model(model)
    return st


@pytest.fixture
def two_chain_structure():
    return _structure([("A", [10, 11, 20, 30, 40]), ("B", [-2, 3, 7])])


def test_preprocess_removes_water_hydrogen_hetero(tmp_path):
    updated = preprocess_model(TEST_PDB, tmp_path, "x")
    st = gemmi.read_structure(str(updated))
    names = {r.name for c in st[0] for r in c}
    assert not names & {"HOH", "EDO", "LIG"}
    assert not st[0].has_hydrogen()
    assert (tmp_path / "x_original.pdb").exists() and updated.name == "x_updated.pdb"


def test_preprocess_removes_water_in_atom_records(tmp_path):
    st = _structure([("A", [1])])
    _add_residue(st[0]["A"], 2, "HOH", ["O"])
    st[0]["A"][1].het_flag = "A"
    src = tmp_path / "in.pdb"
    st.write_pdb(str(src))
    updated = preprocess_model(src, tmp_path / "out", "x")
    out = gemmi.read_structure(str(updated))
    assert {r.name for r in out[0]["A"]} == {"SER"}


def test_preprocess_keeps_hetatm_residue_inside_polymer(tmp_path):
    st = _structure([("A", [1, 2, 3])])
    for res in st[0]["A"]:
        res.het_flag = "A"
    st[0]["A"][1].name = "MSE"
    st[0]["A"][1].het_flag = "H"
    src = tmp_path / "in.pdb"
    st.write_pdb(str(src))
    updated = preprocess_model(src, tmp_path / "out", "x")
    out = gemmi.read_structure(str(updated))
    assert _residue_numbers(out) == {1, 2, 3}
    assert out[0]["A"][1].name == "MSE"
    assert out[0]["A"][1].het_flag == "A"


def test_preprocess_original_is_byte_copy(tmp_path):
    preprocess_model(TEST_PDB, tmp_path, "x")
    assert (tmp_path / "x_original.pdb").read_bytes() == TEST_PDB.read_bytes()


def test_preprocess_keeps_cif_extension(tmp_path):
    st = gemmi.read_structure(str(TEST_PDB))
    cif = tmp_path / "in.cif"
    st.make_mmcif_document().write_file(str(cif))
    updated = preprocess_model(cif, tmp_path / "out", "x")
    assert updated.name == "x_updated.cif"
    pdb_updated = preprocess_model(TEST_PDB, tmp_path / "out_pdb", "x")
    assert _atom_count(gemmi.read_structure(str(updated))) == _atom_count(
        gemmi.read_structure(str(pdb_updated))
    )


def test_delete_atom_respects_altloc(ab_structure):
    assert delete_selection(ab_structure, [["A", 5, "SER", "CA", "A"]], "atoms") == 1
    assert {a.altloc for a in ab_structure[0]["A"][0]} == {"B"}


def test_delete_atom_without_altloc(structure):
    assert delete_selection(structure, [["A", 5, "SER", "CB", "\x00"]], "atoms") == 1


def test_delete_amino_acid_removes_whole_residue(structure):
    n = len(structure[0]["A"][1])
    assert delete_selection(structure, [["A", 5, "SER"]], "amino_acids") == n
    assert 5 not in _residue_numbers(structure)


def test_delete_ignores_atoms_not_in_model(structure):
    assert delete_selection(structure, [["A", 5, "SER", "HB2", "\x00"]], "atoms") == 0


def test_delete_removes_empty_residue_and_chain():
    st = _structure([("A", [5])])
    delete_selection(st, [["A", 5, "SER"]], "amino_acids")
    assert len(st[0]) == 0


def test_harmonic_one_keyword_per_chain(two_chain_structure):
    assert harmonic_keywords(two_chain_structure, 0.1) == [
        "external harmonic residues from 10 A to 40 A sigma 0.1",
        "external harmonic residues from -2 B to 7 B sigma 0.1",
    ]


def test_harmonic_skips_empty_chain_and_none_sigma(two_chain_structure):
    delete_selection(
        two_chain_structure,
        [["B", n, "SER"] for n in (-2, 3, 7)],
        "amino_acids",
    )
    assert len(harmonic_keywords(two_chain_structure, 0.1)) == 1
    assert harmonic_keywords(two_chain_structure, None) == []


@pytest.fixture
def job(tmp_path):
    model = tmp_path / "model.pdb"
    _structure([("A", [4, 5, 6])]).write_pdb(str(model))
    return {
        "run_id": "x_0",
        "model": str(model),
        "hklin": str(tmp_path / "data.mtz"),
        "labin": "F,SIGF,FREE",
        "selection": [["A", 5, "SER"]],
        "omit_type": "amino_acids",
        "result_dir": str(tmp_path / "results" / "x_0"),
        "monlib": str(tmp_path / "monomers"),
        "ncycle": 10,
        "harmonic_sigma": 0.1,
        "no_solvent": True,
        "hydrogen": "no",
        "adp": "iso",
    }


@pytest.fixture
def job_file(job, tmp_path):
    path = tmp_path / "job.json"
    path.write_text(json.dumps(job))
    return path


def _has_sequence(cmd, seq):
    n = len(seq)
    return any(cmd[i : i + n] == seq for i in range(len(cmd) - n + 1))


def test_build_command_defaults(job):
    cmd = build_command(job, Path("m.pdb"), ["kw1", "kw2"])
    assert cmd[:3] == [sys.executable, "-m", "servalcat"]
    assert cmd[3] == "refine_xtal_norefmac"
    for pair in (
        ["--labin", "F,SIGF,FREE"],
        ["-s", "xray"],
        ["--hydrogen", "no"],
        ["--adp", "iso"],
        ["--ncycle", "10"],
        ["--monlib", job["monlib"]],
        ["-o", job["run_id"]],
    ):
        assert _has_sequence(cmd, pair)
    assert "--no_solvent" in cmd
    assert _has_sequence(cmd, ["--keywords", "kw1", "kw2"])


def test_build_command_solvent_on_and_no_keywords(job):
    cmd = build_command({**job, "no_solvent": False}, Path("m.pdb"), [])
    assert "--no_solvent" not in cmd and "--keywords" not in cmd


def _write_mtz(path, labels=("FWT_nofill", "PHWT_nofill")):
    mtz = gemmi.Mtz(with_base=True)
    mtz.spacegroup = gemmi.SpaceGroup("P 1")
    mtz.set_cell_for_all(gemmi.UnitCell(10, 10, 10, 90, 90, 90))
    mtz.add_dataset("d")
    for label in labels:
        mtz.add_column(label, "P" if label.startswith("PH") else "F")
    mtz.set_data(np.array([[1, 0, 0] + [1.0] * len(labels)], dtype=float))
    mtz.write_to_file(str(path))


def _simulated_run(returncode, write_mtz, labels=("FWT_nofill", "PHWT_nofill")):
    def run(cmd, cwd=None, **kwargs):
        if write_mtz:
            _write_mtz(Path(cwd) / (cmd[cmd.index("-o") + 1] + ".mtz"), labels)
        return servalcat_job.subprocess.CompletedProcess(cmd, returncode, "out", "err")

    return run


def test_run_moves_mtz_only_on_success(job, job_file, monkeypatch):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, True))
    out = run_omit_job(job_file)
    result_dir = Path(job["result_dir"])
    assert out == result_dir / "x_0.mtz" and out.exists()
    assert (result_dir / "servalcat" / "x_0_omit.pdb").exists()


def test_run_keeps_refined_model_next_to_mtz(job, job_file, monkeypatch):
    simulated = _simulated_run(0, True)

    def run(cmd, cwd=None, **kwargs):
        (Path(cwd) / "x_0.mmcif").write_text("data_x")
        return simulated(cmd, cwd=cwd, **kwargs)

    monkeypatch.setattr(servalcat_job.subprocess, "run", run)
    out = run_omit_job(job_file)
    assert (out.parent / "x_0.mmcif").read_text() == "data_x"


def test_run_resolves_relative_input_paths(job, tmp_path, monkeypatch):
    (tmp_path / "data.mtz").write_text("x")
    (tmp_path / "monomers").mkdir()
    job_path = tmp_path / "job.json"
    job_path.write_text(json.dumps({**job, "hklin": "data.mtz", "monlib": "monomers"}))
    monkeypatch.chdir(tmp_path)
    seen = {}
    simulated = _simulated_run(0, True)

    def run(cmd, cwd=None, **kwargs):
        seen["cmd"] = cmd
        return simulated(cmd, cwd=cwd, **kwargs)

    monkeypatch.setattr(servalcat_job.subprocess, "run", run)
    run_omit_job(job_path)
    cmd = seen["cmd"]
    assert _has_sequence(cmd, ["--hklin", str((tmp_path / "data.mtz").resolve())])
    assert _has_sequence(cmd, ["--monlib", str((tmp_path / "monomers").resolve())])


def test_run_failure_leaves_no_final_mtz(job, job_file, monkeypatch):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(1, True))
    with pytest.raises(ServalcatJobError):
        run_omit_job(job_file)
    assert not (Path(job["result_dir"]) / "x_0.mtz").exists()


def test_run_zero_exit_without_mtz_fails(job_file, monkeypatch):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, False))
    with pytest.raises(ServalcatJobError):
        run_omit_job(job_file)


def test_no_mtz_visible_to_analyse_glob_on_failure(job, job_file, monkeypatch):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(1, True))
    with pytest.raises(ServalcatJobError):
        run_omit_job(job_file)
    assert list(Path(job["result_dir"]).parent.glob("*/*.mtz")) == []


def test_main_returns_nonzero_on_failure(job_file, monkeypatch):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(1, False))
    assert main(["omit", "--job", str(job_file)]) == 1


# M1: the unfilled map columns must be present


@pytest.mark.parametrize(
    "labels, missing",
    [
        (("FWT", "PHWT"), "FWT_nofill"),
        (("FWT", "PHWT", "FWT_nofill"), "PHWT_nofill"),
        (("FWT", "PHWT", "PHWT_nofill"), "FWT_nofill"),
    ],
)
def test_run_fails_without_nofill_columns(job, job_file, monkeypatch, labels, missing):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, True, labels))
    with pytest.raises(ServalcatJobError, match=missing):
        run_omit_job(job_file)
    assert not (Path(job["result_dir"]) / "x_0.mtz").exists()


def test_run_fails_on_unreadable_mtz(job, job_file, monkeypatch):
    def run(cmd, cwd=None, **kwargs):
        (Path(cwd) / "x_0.mtz").write_text("not an mtz")
        return servalcat_job.subprocess.CompletedProcess(cmd, 0, "out", "err")

    monkeypatch.setattr(servalcat_job.subprocess, "run", run)
    with pytest.raises(ServalcatJobError, match="x_0"):
        run_omit_job(job_file)
    assert not (Path(job["result_dir"]) / "x_0.mtz").exists()


# M7: an upper-case model extension


def test_preprocess_lowercases_extension(tmp_path):
    src = tmp_path / "X.PDB"
    src.write_bytes(TEST_PDB.read_bytes())
    updated = preprocess_model(src, tmp_path / "out", "x")
    assert updated.name == "x_updated.pdb"
    # listdir, because a case-insensitive filesystem hides a wrong suffix from exists()
    assert sorted(os.listdir(tmp_path / "out")) == ["x_original.pdb", "x_updated.pdb"]


def test_generated_model_path_matches_preprocessing(tmp_path):
    src = tmp_path / "X.PDB"
    src.write_bytes(TEST_PDB.read_bytes())
    (tmp_path / "monomers").mkdir()
    cfg = load_debias_config(
        overrides=[
            f"debias.structure_path={src}",
            f"debias.reflections_path={TEST_PDB.parent / 'test_reflections.mtz'}",
            f"paths.work_dir={tmp_path / 'work'}",
            "debias.run_name=up",
            "debias.iterations=1",
            "debias.refinement_backend=servalcat",
            f"servalcat.monlib_path={tmp_path / 'monomers'}",
        ]
    )
    generate_slurm_job(cfg)
    crystal = tmp_path / "work" / "up" / "X"
    model = Path(json.loads((crystal / "params" / "X_0.json").read_text())["model"])
    preprocess_model(src, crystal / "processed", "X")
    assert model.name in os.listdir(model.parent)


def test_run_lowercases_omit_model_extension(job, tmp_path, monkeypatch):
    upper = tmp_path / "model_upper.PDB"
    upper.write_bytes(Path(job["model"]).read_bytes())
    job_path = tmp_path / "upper.json"
    job_path.write_text(json.dumps({**job, "model": str(upper)}))
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, True))
    run_omit_job(job_path)
    assert "x_0_omit.pdb" in os.listdir(Path(job["result_dir"]) / "servalcat")


# M8: a selection that matches nothing


def test_selection_matching_nothing_warns_and_runs(job, tmp_path, monkeypatch, capsys):
    job_path = tmp_path / "none.json"
    job_path.write_text(json.dumps({**job, "selection": [["Z", 99, "SER"]]}))
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, True))
    assert run_omit_job(job_path).exists()
    captured = capsys.readouterr()
    assert "x_0" in captured.err and "no atoms" in captured.err
    assert "no atoms" not in captured.out


def test_selection_that_matches_does_not_warn(job_file, monkeypatch, capsys):
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(0, True))
    run_omit_job(job_file)
    assert "no atoms" not in capsys.readouterr().err


# M9: a failed rerun must not leave an old map


def test_failed_rerun_removes_old_final_mtz(job, job_file, monkeypatch):
    final = Path(job["result_dir"]) / "x_0.mtz"
    final.parent.mkdir(parents=True)
    final.write_bytes(b"old map")
    monkeypatch.setattr(servalcat_job.subprocess, "run", _simulated_run(1, False))
    with pytest.raises(ServalcatJobError):
        run_omit_job(job_file)
    assert not final.exists()
