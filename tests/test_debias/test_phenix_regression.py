"""Guards that generated Phenix output never changes.

The reference files in tests/test_data/phenix_reference were generated from the
Phenix-only code path before the Servalcat backend was added. Do not
regenerate them in later tasks: a failure here means Phenix output changed.
Regenerated once for C1 (near-equal omission blocks): only the selections of
the last two blocks changed.
"""

import re
from pathlib import Path

from debias.api import generate_slurm_job, load_debias_config

DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"
REFERENCE_DIR = DATA_DIR / "phenix_reference"
PATTERNS = ("*.slurm", "*.params", "*manifest*.txt")


def generate_normalised(tmp_path) -> dict[str, str]:
    """Generate Phenix output under tmp_path; return {relative path: text}
    with tmp_path and test-data prefixes replaced by <WORK> and <DATA>."""
    tmp_path = Path(tmp_path)
    cfg = load_debias_config(
        overrides=[
            f"debias.structure_path={DATA_DIR / 'test_model.pdb'}",
            f"debias.reflections_path={DATA_DIR / 'test_reflections.mtz'}",
            f"paths.work_dir={tmp_path}",
            "debias.run_name=reference",
            "debias.seed=42",
            "debias.omit_fraction=0.1",
            "debias.iterations=1",
        ]
    )
    generate_slurm_job(cfg)

    run_dir = tmp_path / "reference"
    files = {p for pattern in PATTERNS for p in run_dir.rglob(pattern)}
    out = {}
    for path in sorted(files):
        text = path.read_text()
        text = text.replace(str(tmp_path.resolve()), "<WORK>")
        text = text.replace(str(tmp_path), "<WORK>")
        text = text.replace(str(DATA_DIR), "<DATA>")
        # Windows writes native separators; the reference files use "/".
        text = re.sub(r"<(?:WORK|DATA)>[^\s\"'|]*", lambda m: m.group(0).replace("\\", "/"), text)
        out[path.relative_to(run_dir).as_posix()] = text
    return out


def load_reference() -> dict[str, str]:
    return {
        p.relative_to(REFERENCE_DIR).as_posix(): p.read_text()
        for p in sorted(REFERENCE_DIR.rglob("*"))
        if p.is_file()
    }


def test_phenix_output_matches_reference(tmp_path):
    actual = generate_normalised(tmp_path)
    reference = load_reference()
    assert reference, "reference files missing"
    assert actual.keys() == reference.keys()
    for name in reference:
        assert actual[name] == reference[name], name


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        files = generate_normalised(tmp)
    for name, text in files.items():
        dest = REFERENCE_DIR / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text)
    print(f"Wrote {len(files)} reference files to {REFERENCE_DIR}")
