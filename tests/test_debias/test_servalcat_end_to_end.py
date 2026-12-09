"""End-to-end tests that run real Servalcat jobs.

They need a CCP4 monomer library and skip when ``$CLIBD_MON`` is unset.
"""

import os
import re
from pathlib import Path

import gemmi
import numpy as np
import pytest

from debias.api import load_debias_config
from debias.local_runner import run_local
from quantify.utils import read_mtz

DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"
TEST_PDB = DATA_DIR / "test_model.pdb"
TEST_MTZ = DATA_DIR / "test_reflections.mtz"

needs_monlib = pytest.mark.skipif(
    not os.environ.get("CLIBD_MON"),
    reason="CLIBD_MON is not set; no monomer library for a real Servalcat run",
)


def _make_cfg(tmp_path, structure, stem):
    cfg = load_debias_config(
        overrides=[
            f"debias.structure_path={structure}",
            f"debias.reflections_path={TEST_MTZ}",
            f"paths.work_dir={tmp_path / 'work'}",
            "debias.run_name=e2e",
            "debias.refinement_backend=servalcat",
            "debias.omit_fraction=0.5",
            "debias.iterations=1",
            "debias.seed=42",
        ]
    )
    return cfg, Path(cfg.paths.work_dir) / "e2e" / stem / "results"


@pytest.fixture
def cfg(tmp_path):
    return _make_cfg(tmp_path, TEST_PDB, "test_model")


@pytest.fixture
def two_chain_cfg(tmp_path):
    """The test model with the second half of chain A's residues moved to chain D."""
    structure = gemmi.read_structure(str(TEST_PDB))
    half = len(structure[0]["A"]) // 2
    structure[0].add_chain("D")
    # add_chain can invalidate earlier chain references, so look both up again.
    chain_a, chain_d = structure[0]["A"], structure[0]["D"]
    for i, res in enumerate(list(chain_a)[half:]):
        chain_d.add_residue(res, i)
    for i in reversed(range(half, len(chain_a))):
        del chain_a[i]
    path = tmp_path / "two_chain.pdb"
    structure.write_pdb(str(path))
    return _make_cfg(tmp_path, path, "two_chain")


@needs_monlib
def test_two_real_maps_through_read_mtz(cfg):
    cfg, results = cfg
    assert run_local(cfg, workers=2) == []
    mtz0, mtz1 = (results / f"test_model_{i}" / f"test_model_{i}.mtz" for i in (0, 1))
    maps = [read_mtz(path) for path in (mtz0, mtz1)]
    assert maps[0].grid.shape == maps[1].grid.shape  # load_ensemble stacks these
    cols = [c.label for c in gemmi.read_mtz_file(str(mtz0)).columns]
    assert "FWT_nofill" in cols and "PHWT_nofill" in cols
    assert np.array(maps[0].grid).std() > 0


@needs_monlib
def test_two_chain_model_gets_two_harmonic_restraint_sets(two_chain_cfg):
    cfg, results = two_chain_cfg
    omit_model = results / "two_chain_0" / "servalcat" / "two_chain_0_omit.pdb"
    assert run_local(cfg) == []

    model = gemmi.read_structure(str(omit_model))[0]
    assert {c.name for c in model} == {"A", "D"}
    n_atoms = sum(len(res) for chain in model for res in chain)

    log = (results / "two_chain_0" / "servalcat" / "two_chain_0.log").read_text()
    section = log.split("External restraints from Refmac instructions", 1)[1]
    harmonics = int(re.search(r"Number of harmonics\s*:\s*(\d+)", section).group(1))
    assert harmonics == n_atoms
    # one keyword per chain reached Servalcat, and it restrained both chains
    assert len(re.findall(r"external harmonic residues from \d+ [AD] to", log)) == 2
