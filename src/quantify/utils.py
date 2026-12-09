from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Dict, Generator, Any, List

import gemmi


def read_mtz(mtz_path: Path | str) -> gemmi.Ccp4Map:
    """
    Read a MTZ file and return a gemmi.Ccp4Map object
    """
    reflections = gemmi.read_mtz_file(str(mtz_path))

    amplitudes = ["2FOFCWT", "2FOFC", "2FOFCWT_no_fill", "2FOFCWT_fill", "FWT_nofill", "FWT", "FDM"]
    phases = [
        "PH2FOFCWT",
        "PH2FOFC",
        "PH2FOFCWT_no_fill",
        "PH2FOFCWT_fill",
        "PHWT_nofill",
        "PHWT",
        "PHFDM",
    ]

    column_labels = [column.label for column in reflections.columns]
    label_index = None
    for label_i, label in enumerate(amplitudes):
        if label in column_labels:
            label_index = label_i
            break

    if label_index is None:
        raise ValueError(
            f"No recognised amplitude column found in {mtz_path}. "
            f"Looked for: {amplitudes}. "
            f"Available columns: {column_labels}"
        )

    ref_map = gemmi.Ccp4Map()
    ref_map.grid = reflections.transform_f_phi_to_map(
        amplitudes[label_index], phases[label_index], sample_rate=3
    )
    ref_map.update_ccp4_header()
    ref_map.setup(float("nan"))

    return ref_map


def _detect_model_ext(processed_dir: Path, stem: str) -> str:
    """
    Return the extension (.pdb or .cif) of the updated model, defaulting to .pdb
    """

    for ext in (".pdb", ".cif"):
        if (processed_dir / f"{stem}_updated{ext}").exists():
            return ext
    return ".pdb"


def _detect_original_model(processed_dir: Path, stem: str) -> Path:
    """
    Return the path to the original model, searching by suffix if the canonical name is absent
    """

    for ext in (".pdb", ".cif"):
        candidate = processed_dir / f"{stem}_original{ext}"
        if candidate.exists():
            return candidate
    for ext in (".pdb", ".cif"):
        matches = list(processed_dir.glob(f"*_original{ext}"))
        if matches:
            return matches[0]
    return processed_dir / f"{stem}_original.pdb"


def get_experiment_paths(root_dir: Path, stem: str) -> Dict[str, Path]:
    root_dir = Path(root_dir)
    ext = _detect_model_ext(root_dir / "processed", stem)
    return {
        "root": root_dir,
        "processed_pdb": root_dir / "processed" / f"{stem}_updated{ext}",
        "original_pdb": _detect_original_model(root_dir / "processed", stem),
        "omission_json": root_dir / "metadata" / f"{stem}_omission_map.json",
        "metadata_dir": root_dir / "metadata",
        "results_dir": root_dir / "results",
        "quantify_dir": root_dir / "quantify_results",
    }


def validate_experiment(paths: Dict[str, Path]) -> bool:
    return paths["processed_pdb"].exists() and paths["omission_json"].exists()



def find_experiments(input_path: str) -> Generator[Dict[str, Any], None, None]:
    root = Path(input_path).resolve()
    if not root.exists():
        raise FileNotFoundError(f"Path not found: {root}")

    if (root / "processed").exists():
        stem = root.name
        paths = get_experiment_paths(root, stem)
        if validate_experiment(paths):
            paths["stem"] = stem
            yield paths
            return

    for subdir in sorted(root.iterdir()):
        if subdir.is_dir() and (subdir / "processed").exists():
            stem = subdir.name
            paths = get_experiment_paths(subdir, stem)
            if validate_experiment(paths):
                paths["stem"] = stem
                yield paths
            else:
                print(f"Warning: skipping {subdir.name} — missing processed model or omission map.")


def infer_omission_mode(json_data: Dict[str, List[int]]) -> str:
    """
    Infers mode based on whether atoms in the same residue have different omission maps
    """

    schedules_per_residue = defaultdict(set)

    for key, maps in json_data.items():
        parts = key.split("|")

        if len(parts) < 4:
            continue

        res_id = f"{parts[0]}|{parts[1]}"
        schedules_per_residue[res_id].add(tuple(sorted(maps)))

        if len(schedules_per_residue[res_id]) > 1:
            return "atoms"

    return "amino_acids"
