"""
Run a single Servalcat omit job.

Preprocesses a model, deletes the omitted atoms, builds the
``servalcat refine_xtal_norefmac`` command and runs it. Used by the SLURM
scripts and the local runner.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

import gemmi

from debias.omission_sampler import polymer_hetatm_ids

NO_ALTLOC = ("\x00", " ", "")
REQUIRED_MAP_COLUMNS = ("FWT_nofill", "PHWT_nofill")


class ServalcatJobError(RuntimeError):
    """Raised when a Servalcat omit job fails."""


def _write_structure(structure: gemmi.Structure, path: Path) -> None:
    """Write a structure atomically, as mmCIF for .cif and PDB otherwise."""
    tmp = path.with_name(path.name + ".tmp")
    if path.suffix.lower() == ".cif":
        structure.make_mmcif_document().write_file(str(tmp))
    else:
        structure.write_pdb(str(tmp))
    os.replace(tmp, path)


def preprocess_model(model_path: Path, processed_dir: Path, stem: str) -> Path:
    """
    Write ``{stem}_original{ext}`` and ``{stem}_updated{ext}`` to processed_dir.

    The updated model has hydrogens, waters and hetero residues removed, except
    modified residues of a polymer chain, which are kept as ATOM records.
    Returns the updated model path.
    """
    model_path = Path(model_path)
    processed_dir = Path(processed_dir)
    processed_dir.mkdir(parents=True, exist_ok=True)
    ext = model_path.suffix.lower()

    shutil.copyfile(model_path, processed_dir / f"{stem}_original{ext}")

    structure = gemmi.read_structure(str(model_path))
    kept = set(polymer_hetatm_ids(structure))
    structure.remove_hydrogens()
    structure.remove_waters()
    for model in structure:
        for chain in model:
            for i in reversed(range(len(chain))):
                if (chain.name, chain[i].seqid.num, chain[i].name) in kept:
                    chain[i].het_flag = "A"  # written as ATOM, so it stays in the chain when read again
                elif chain[i].het_flag != "A":
                    del chain[i]
    structure.remove_empty_chains()
    updated = processed_dir / f"{stem}_updated{ext}"
    _write_structure(structure, updated)
    return updated


def delete_selection(structure: gemmi.Structure, selection: list, omit_type: str) -> int:
    """
    Delete the selected atoms or residues from every model in the structure.

    Returns the number of atoms removed from the first model.
    """
    if omit_type == "amino_acids":
        residues = {(sel[0], sel[1]) for sel in selection}
        atoms = set()
    else:
        residues = set()
        atoms = set()
        for sel in selection:
            altloc = sel[4] if len(sel) > 4 else "\x00"
            atoms.add((sel[0], sel[1], sel[3], None if altloc in NO_ALTLOC else altloc))

    removed = 0
    for index, model in enumerate(structure):
        count = 0
        for chain in model:
            for res in chain:
                num = res.seqid.num
                if (chain.name, num) in residues:
                    count += len(res)
                    del res[:]
                    continue
                if not atoms:
                    continue
                keep = []
                for atom in res:
                    key = (chain.name, num, atom.name)
                    if (*key, None) not in atoms and (*key, atom.altloc) not in atoms:
                        keep.append(atom)
                if len(keep) != len(res):
                    count += len(res) - len(keep)
                    del res[:]
                    for atom in keep:
                        res.add_atom(atom)
            for i in reversed(range(len(chain))):
                if len(chain[i]) == 0:
                    del chain[i]
        for i in reversed(range(len(model))):
            if len(model[i]) == 0:
                del model[i]
        if index == 0:
            removed = count
    return removed


def harmonic_keywords(structure: gemmi.Structure, sigma: Optional[float]) -> List[str]:
    """Return one external harmonic restraint keyword per non-empty chain."""
    if sigma is None or len(structure) == 0:
        return []
    keywords = []
    for chain in structure[0]:
        nums = [res.seqid.num for res in chain]
        if not nums:
            continue
        keywords.append(
            f"external harmonic residues from {min(nums)} {chain.name} "
            f"to {max(nums)} {chain.name} sigma {sigma}"
        )
    return keywords


def build_command(job: dict, omit_model: Path, keywords: List[str]) -> List[str]:
    """Build the Servalcat refinement command for a job."""
    cmd = [
        sys.executable, "-m", "servalcat", "refine_xtal_norefmac",
        "--hklin", str(job["hklin"]),
        "--model", str(omit_model),
        "--labin", job["labin"],
        "-s", "xray",
        "--hydrogen", job["hydrogen"],
        "--adp", job["adp"],
        "--ncycle", str(job["ncycle"]),
        "--monlib", str(job["monlib"]),
        "-o", job["run_id"],
    ]  # fmt: skip
    if job["no_solvent"]:
        cmd.append("--no_solvent")
    if keywords:
        cmd += ["--keywords", *keywords]
    return cmd


def _tail(text: str, lines: int = 20) -> str:
    return "\n".join((text or "").strip().splitlines()[-lines:])


def _check_map_columns(mtz: Path, run_id: str) -> None:
    """Raise unless the MTZ has the unfilled map columns read_mtz must use."""
    try:
        labels = {column.label for column in gemmi.read_mtz_file(str(mtz)).columns}
    except (RuntimeError, ValueError, OSError) as exc:
        raise ServalcatJobError(f"Cannot read Servalcat MTZ for {run_id}: {exc}") from exc
    missing = [label for label in REQUIRED_MAP_COLUMNS if label not in labels]
    if missing:
        raise ServalcatJobError(
            f"Servalcat MTZ for {run_id} has no {', '.join(missing)} column(s), "
            f"so its map would include model-filled reflections: {mtz}"
        )


def run_omit_job(job_path: Path) -> Path:
    """
    Run one omit job described by a JSON job file.

    Returns the final MTZ path, ``{result_dir}/{run_id}.mtz``. The MTZ is kept
    with every column Servalcat wrote, and the refined model
    (``{run_id}.mmcif``/``.pdb``) is kept next to it. Servalcat runs in
    ``{result_dir}/servalcat/`` so partial output is never matched by
    ``results/*/*.mtz``.
    """
    job = json.loads(Path(job_path).read_text())
    run_id = job["run_id"]
    model = Path(job["model"])
    result_dir = Path(job["result_dir"]).resolve()
    workdir = result_dir / "servalcat"
    workdir.mkdir(parents=True, exist_ok=True)
    # A failed rerun must not leave an old map looking finished.
    for name in (f"{run_id}.mtz", f"{run_id}.mmcif", f"{run_id}.pdb"):
        (result_dir / name).unlink(missing_ok=True)
        (workdir / name).unlink(missing_ok=True)

    structure = gemmi.read_structure(str(model))
    removed = delete_selection(structure, job["selection"], job["omit_type"])
    if removed == 0 and job["selection"]:
        print(
            f"Warning: {run_id}: the omission selection matched no atoms in {model}. "
            "This is expected only if preprocessing already removed them, such as "
            "hydrogens.",
            file=sys.stderr,
        )
    omit_model = workdir / f"{run_id}_omit{model.suffix.lower()}"
    _write_structure(structure, omit_model)

    keywords = harmonic_keywords(structure, job.get("harmonic_sigma"))
    # Servalcat runs in workdir, so input paths must not depend on the caller's cwd.
    job = {
        **job,
        "hklin": str(Path(job["hklin"]).resolve()),
        "monlib": str(Path(job["monlib"]).resolve()),
    }
    cmd = build_command(job, omit_model, keywords)
    proc = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)

    mtz = workdir / f"{run_id}.mtz"
    if proc.returncode != 0 or not mtz.exists():
        raise ServalcatJobError(
            f"Servalcat failed for {run_id} (exit {proc.returncode}, "
            f"workdir {workdir}):\n{_tail(proc.stderr) or _tail(proc.stdout)}"
        )
    _check_map_columns(mtz, run_id)
    final = result_dir / f"{run_id}.mtz"
    os.replace(mtz, final)
    for ext in (".mmcif", ".pdb"):  # refined model of this realisation
        model_out = workdir / f"{run_id}{ext}"
        if model_out.exists():
            os.replace(model_out, result_dir / model_out.name)
    return final


def main(argv=None) -> int:
    """Command line entry point."""
    parser = argparse.ArgumentParser(prog="debias.servalcat_job")
    sub = parser.add_subparsers(dest="command", required=True)
    pre = sub.add_parser("preprocess")
    pre.add_argument("--model", required=True)
    pre.add_argument("--processed-dir", required=True)
    pre.add_argument("--stem", required=True)
    omit = sub.add_parser("omit")
    omit.add_argument("--job", required=True)
    args = parser.parse_args(argv)

    try:
        if args.command == "preprocess":
            updated = preprocess_model(Path(args.model), Path(args.processed_dir), args.stem)
            print(updated)
        else:
            print(run_omit_job(Path(args.job)))
    except ServalcatJobError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
