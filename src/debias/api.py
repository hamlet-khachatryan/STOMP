import os
import shutil
from pathlib import Path
from typing import Optional, List, Union, Any

import click
import sqlite3
import pandas as pd

import eliot

from common.config import load_config
from common.logging import setup_eliot_logging
from debias.config import (
    DebiasConfig,
    get_backend,
    resolve_hydrogen,
    resolve_monlib,
    resolve_omission_type,
)
from debias.parameter_generator import generate_parameter_files
from common.slurm import (
    generate_preprocessing_sbatch_content,
    generate_omission_sbatch_content,
)

CONF_PATH = Path(__file__).parent.parent / "conf"


class DuplicateCrystalError(ValueError):
    """Raised when several input rows would share one crystal directory."""


def load_debias_config(
    config_path: Optional[Union[str, Path]] = None,
    overrides: Optional[List[str]] = None,
) -> DebiasConfig:
    """
    Function to load, merge, and validate configurations.
    Overrides -> External File -> Internal Defaults.

    Args:
        config_path: Path to an external YAML file.
        overrides: List of dot-notation overrides (e.g. ["debias.run_name=test"]).

    Returns:
        A validated DebiasConfig object.
    """
    cfg = load_config(config_path, overrides)

    final_cfg = DebiasConfig(
        paths=cfg.paths, slurm=cfg.slurm, debias=cfg.debias, servalcat=cfg.servalcat
    )
    _config_validator(final_cfg)

    return final_cfg


def run_debias_generation(
    config_path: Optional[Union[str, Path]] = None,
    run_name: Optional[str] = None,
    structure_path: Optional[Union[str, Path]] = None,
    reflections_path: Optional[Union[str, Path]] = None,
    screening_path: Optional[Union[str, Path]] = None,
    work_dir: Optional[Union[str, Path]] = None,
    omit_type: Optional[str] = None,
    omit_fraction: Optional[float] = None,
    always_omit: Optional[str] = None,
    iterations: Optional[int] = None,
    seed: Optional[int] = None,
    mtz_f_labels: Optional[str] = None,
    mtz_rfree_label: Optional[str] = None,
    omission_type: Optional[str] = None,
    refinement_backend: Optional[str] = None,
    slurm_partition: Optional[str] = None,
    slurm_cpus_per_task: Optional[int] = None,
    slurm_mem_per_cpu: Optional[str] = None,
    slurm_num_nodes: Optional[int] = None,
    slurm_phenix_version: Optional[str] = None,
    force: bool = False,
):
    """
    API to generate debias SLURM jobs with explicit parameters.
    """
    overrides = []

    if run_name:
        overrides.append(f"debias.run_name={run_name}")
        overrides.append(f"slurm.job_name={run_name}")
    if structure_path:
        overrides.append(f"debias.structure_path={structure_path}")
    if reflections_path:
        overrides.append(f"debias.reflections_path={reflections_path}")
    if screening_path:
        overrides.append(f"debias.screening_path={screening_path}")
    if work_dir:
        overrides.append(f"paths.work_dir={work_dir}")

    if omit_type:
        overrides.append(f"debias.omit_type={omit_type}")
    if omit_fraction is not None:
        overrides.append(f"debias.omit_fraction={omit_fraction}")
    if iterations is not None:
        overrides.append(f"debias.iterations={iterations}")
    if always_omit:
        overrides.append(f"debias.always_omit='{always_omit}'")
    if seed is not None:
        overrides.append(f"debias.seed={seed}")
    if mtz_f_labels is not None:
        overrides.append(f"debias.mtz_f_labels={mtz_f_labels}")
    if mtz_rfree_label is not None:
        overrides.append(f"debias.mtz_rfree_label={mtz_rfree_label}")
    if omission_type is not None:
        overrides.append(f"debias.omission_type={omission_type}")
    if refinement_backend is not None:
        overrides.append(f"debias.refinement_backend={refinement_backend}")

    if slurm_partition:
        overrides.append(f"slurm.partition={slurm_partition}")

    if slurm_cpus_per_task:
        overrides.append(f"slurm.cpus_per_task={slurm_cpus_per_task}")
    if slurm_mem_per_cpu:
        overrides.append(f"slurm.mem_per_cpu={slurm_mem_per_cpu}")
    if slurm_num_nodes:
        overrides.append(f"slurm.num_nodes={slurm_num_nodes}")
    if slurm_phenix_version:
        overrides.append(f"slurm.phenix_version={slurm_phenix_version}")

    cfg = load_debias_config(config_path=config_path, overrides=overrides)
    generate_slurm_job(cfg, force=force)


def _discover_crystals(cfg: DebiasConfig) -> list:
    """Discover (ID, pdb, mtz) tuples from structure_path or screening_path."""
    if cfg.debias.structure_path and cfg.debias.reflections_path:
        return [(
            Path(cfg.debias.structure_path).stem,
            cfg.debias.structure_path,
            cfg.debias.reflections_path,
        )]
    return list(_screening_exploration(
        cfg.debias.screening_path,
            cfg.debias.sqlite_outcomes,
        cfg.debias.max_structures,
    ))


def _check_unique_crystal_ids(crystals: list) -> None:
    """Raise DuplicateCrystalError, listing the rows, if crystals share an ID."""
    rows: dict = {}
    for crystal in crystals:
        rows.setdefault(crystal[0], []).append(crystal)
    collisions = {name: found for name, found in rows.items() if len(found) > 1}
    if not collisions:
        return
    lines = [
        f"  {name}: structure={crystal[1]} reflections={crystal[2]}"
        for name, found in collisions.items()
        for crystal in found
    ]
    raise DuplicateCrystalError(
        "Several input rows have the same crystal ID, so they would share one "
        "output folder. Rename the files so each ID is unique:\n" + "\n".join(lines)
    )


def _delete_crystal_dirs(base: Path, stem: str) -> None:
    """
    Delete only the generated subfolders of one crystal.

    Downstream results go first, so a failure there leaves maps and omission map
    consistent. ``metadata`` goes next, so an interrupted deletion leaves maps
    without an omission map, which later runs refuse. Raises OSError on any
    failure, including a symlinked subfolder.
    """
    if stem in ("", ".", "..") or Path(stem).name != stem:
        raise ValueError(f"Refusing to delete for unsafe crystal id {stem!r}")
    for name in (
        "analyse_results",
        "quantify_results",
        "metadata",
        "params",
        "results",
        "processed",
    ):
        path = base / stem / name
        if path.is_symlink():
            raise OSError(f"{path} is a symlink; remove it by hand")
        if path.exists():
            shutil.rmtree(path)


def _select_servalcat_crystals(base: Path, crystals: list, force: bool) -> list:
    """
    Return the crystals generate-params may generate under the Servalcat backend.

    Generating resamples the omission map, so maps from an earlier sampling must
    not survive it. ``force`` deletes the crystal's generated folders; otherwise
    a crystal with any map is skipped. A failed deletion also skips the crystal.
    """
    selected = []
    for crystal in crystals:
        stem = crystal[0]
        if force:
            try:
                _delete_crystal_dirs(base, stem)
            except (OSError, ValueError) as exc:
                reason = f"could not delete its existing results: {exc}"
                click.echo(f"Warning: skipping {stem} — {reason}")
                eliot.log_message(
                    message_type="debias:crystal_skipped",
                    crystal_id=stem,
                    reason=reason,
                )
                continue
        elif any((base / stem / "results").glob("*/*.mtz")):
            click.echo(
                f"Skipping {stem}: it already has maps; "
                "use run-local to resume or --force to discard."
            )
            eliot.log_message(
                message_type="debias:crystal_skipped",
                crystal_id=stem,
                reason="existing maps",
            )
            continue
        selected.append(crystal)
    return selected


def _setup_debias_directories(
    cfg: DebiasConfig,
    crystals: list,
) -> tuple[dict[str, Path], list[Any], list]:
    """
    Create a directory structure for the run.

    Returns (dirs, all_omit_params, valid_crystals).  Crystals whose MTZ
    label detection fails are skipped and excluded from valid_crystals.
    """

    base = Path(cfg.paths.work_dir) / cfg.debias.run_name

    dirs = {
        "root": base,
        "sbatch": base / "sbatch",
        "logs": base / "logs",
    }
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)

    all_omit_params = []
    valid_crystals = []
    for crystal in crystals:
        crystal_name = crystal[0]
        nested = {
            "processed": base / crystal_name / "processed",
            "params": base / crystal_name / "params",
            "results": base / crystal_name / "results",
            "metadata": base / crystal_name / "metadata",
        }
        for nd in nested.values():
            nd.mkdir(parents=True, exist_ok=True)

        try:
            params_c = generate_parameter_files(cfg, nested, crystal)
        except ValueError as exc:
            click.echo(f"Warning: skipping {crystal_name} — {exc}")
            eliot.log_message(
                message_type="debias:crystal_skipped",
                crystal_id=crystal_name,
                reason=str(exc),
            )
            continue

        all_omit_params.extend(params_c)
        valid_crystals.append(crystal)

    return dirs, all_omit_params, valid_crystals


def _write_preprocessing_manifest(path: Path, crystals: list) -> None:
    """Write one ``ID|structure|reflections`` line per crystal."""
    with open(path, "w") as f:
        for crystal in crystals:
            f.write(f"{crystal[0]}|{crystal[1]}|{crystal[2]}\n")


def generate_slurm_job(cfg: DebiasConfig, force: bool = False):
    """
    Generate SLURM scripts and manifests for cluster submission
    """
    log_dir = Path(cfg.paths.work_dir) / cfg.debias.run_name / "logs" / "eliot"
    setup_eliot_logging(log_dir, cfg.debias.run_name)

    with eliot.start_action(
        action_type="debias:generate_slurm_job",
        run_name=cfg.debias.run_name,
        work_dir=str(cfg.paths.work_dir),
        omit_type=cfg.debias.omit_type,
        omit_fraction=cfg.debias.omit_fraction,
        iterations=cfg.debias.iterations,
    ):
        crystals = _discover_crystals(cfg)

        if get_backend(cfg.debias) == "servalcat":
            _check_unique_crystal_ids(crystals)
            base = Path(cfg.paths.work_dir) / cfg.debias.run_name
            crystals = _select_servalcat_crystals(base, crystals, force)
            if not crystals:
                click.echo("No crystals to generate.")
                return
        elif not force:
            base = Path(cfg.paths.work_dir) / cfg.debias.run_name
            remaining, skipped = [], []
            for crystal in crystals:
                stem = crystal[0]
                first_map = base / stem / "results" / f"{stem}_0" / f"{stem}_0.mtz"
                if first_map.exists():
                    skipped.append(stem)
                else:
                    remaining.append(crystal)
            if skipped:
                click.echo(
                    f"Skipping {len(skipped)} crystal(s) with existing results. "
                    "Use --force to regenerate."
                )
                eliot.log_message(
                    message_type="debias:crystals_skipped",
                    n_skipped=len(skipped),
                    skipped=skipped,
                )
            crystals = remaining

        if not crystals:
            click.echo("All crystals already have results. Use --force to regenerate.")
            return

        click.echo(f"Found {len(crystals)} structure(s) to process.")
        eliot.log_message(
            message_type="debias:structures_found",
            n_structures=len(crystals),
        )

        dirs, omit_params, valid_crystals = _setup_debias_directories(cfg, crystals)

        n_skipped = len(crystals) - len(valid_crystals)
        if n_skipped:
            click.echo(
                f"Skipped {n_skipped} crystal(s) due to MTZ label detection errors."
            )

        if not valid_crystals:
            click.echo("No valid crystals remaining after MTZ label checks. Exiting.")
            return

        chunk_size = cfg.debias.screening_chunk_size
        n_chunks = max(1, (len(omit_params) + chunk_size - 1) // chunk_size)

        eliot.log_message(
            message_type="debias:setup_complete",
            n_crystals=len(valid_crystals),
            n_omit_params=len(omit_params),
            screening_chunk_size=chunk_size,
            n_omission_chunks=n_chunks,
            sbatch_dir=str(dirs["sbatch"]),
        )

        pre_manifest = dirs["sbatch"] / "preprocessing_manifest.txt"
        _write_preprocessing_manifest(pre_manifest, valid_crystals)

        omit_manifest_full = dirs["sbatch"] / "omit_manifest.txt"
        with open(omit_manifest_full, "w") as f:
            for param_file in omit_params:
                f.write(f"{param_file}\n")

        content_preprocessing = generate_preprocessing_sbatch_content(
            cfg=cfg,
            manifest_path=pre_manifest,
            num_tasks=len(crystals),
            dirs=dirs,
        )
        out_script_preprocessing = dirs["sbatch"] / "submit_preprocessing.slurm"
        with open(out_script_preprocessing, "w") as f:
            f.write(content_preprocessing)
        out_script_preprocessing.chmod(0o755)

        omission_scripts = []
        chunks = [omit_params[i:i + chunk_size] for i in range(0, len(omit_params), chunk_size)]
        for i, chunk in enumerate(chunks):
            suffix = f"_{i}" if n_chunks > 1 else ""
            chunk_manifest = dirs["sbatch"] / f"omit_manifest{suffix}.txt"
            with open(chunk_manifest, "w") as f:
                for param_file in chunk:
                    f.write(f"{param_file}\n")

            content_omission = generate_omission_sbatch_content(
                cfg=cfg,
                manifest_path=chunk_manifest,
                num_tasks=len(chunk),
                dirs=dirs,
            )
            out_script_omission = dirs["sbatch"] / f"submit_omission{suffix}.slurm"
            with open(out_script_omission, "w") as f:
                f.write(content_omission)
            out_script_omission.chmod(0o755)
            omission_scripts.append(out_script_omission)

        eliot.log_message(
            message_type="debias:scripts_written",
            preprocessing_script=str(out_script_preprocessing),
            omission_scripts=[str(s) for s in omission_scripts],
        )

        submission_lines = [f"jid=$(sbatch --parsable {out_script_preprocessing})"]
        for script in omission_scripts:
            submission_lines.append(
                f"jid=$(sbatch --parsable --dependency=afterok:$jid {script})"
            )
        submission_cmd = "\n".join(submission_lines)

        eliot.log_message(
            message_type="debias:submission_command",
            submission_command=submission_cmd,
        )

    click.echo(f"SLURM submission files generated at: {dirs['sbatch']}")
    click.echo(f"Run:\n{submission_cmd}")


def _screening_exploration(
    screening_path: str,
    outcomes: Optional[str] = None,
    max_structures: Optional[int] = None,
):
    """
    Extract PDB/MTZ pairs from a CSV or Diamond SoakDB SQLite file

    CSV input always processes all rows. SQLite input supports optional
    outcome filtering and structure count capping.

    outcomes: comma-separated string matched against RefinementOutcome
    Accepted values:
        "CompChem ready", "Deposition ready", "Deposited"
    """
    # TODO Implement screening exploration logic based on XCA output file structure
    screening_items = []

    if screening_path.endswith(".csv"):
        df = pd.read_csv(screening_path)
        # Normalise column names: strip whitespace and lowercase for matching,
        # then remap to the original names so values are still accessible.
        col_map = {c.strip().lower(): c for c in df.columns}

        struct_aliases = ["pdb", "cif", "structure", "model", "structure_file"]
        mtz_aliases = ["mtz", "sf", "sf_cif", "reflections", "hkl", "cif_sf"]

        struct_col_norm = next((a for a in struct_aliases if a in col_map), None)
        mtz_col_norm = next((a for a in mtz_aliases if a in col_map), None)

        if struct_col_norm is None:
            raise ValueError(
                f"CSV must contain a structure column. "
                f"Accepted names (case-insensitive): {struct_aliases}. "
                f"Found columns: {list(df.columns)}"
            )
        if mtz_col_norm is None:
            raise ValueError(
                f"CSV must contain a reflections column. "
                f"Accepted names (case-insensitive): {mtz_aliases}. "
                f"Found columns: {list(df.columns)}"
            )

        struct_col = col_map[struct_col_norm]
        mtz_col = col_map[mtz_col_norm]

        def _stem(path: str) -> str:
            s = Path(path).stem
            for suffix in ("-sf", "_sf", "-SF", "_SF"):
                if s.endswith(suffix):
                    s = s[: -len(suffix)]
            return s

        df["ID"] = df[struct_col].map(_stem)
        screening_items = list(zip(df["ID"], df[struct_col], df[mtz_col]))

    if screening_path.endswith(".sqlite"):
        df = _sqlite_as_dataframe(screening_path)

        if outcomes:
            outcome_list = [o.strip() for o in outcomes.split(",")]
            mask = df["RefinementOutcome"].str.contains("|".join(outcome_list), na=False)
            df = df[mask]
            print(f"Outcome filter {outcome_list}: {len(df)} structure(s) retained.")

        ref_pairs = df[
            ["CrystalName", "RefinementPDB_latest", "RefinementMTZ_latest"]
        ].dropna()
        ref_pairs.columns = ["ID", "PDB", "MTZ"]

        dimple_pairs = df[
            ["CrystalName", "DimplePathToPDB", "DimplePathToMTZ"]
        ].dropna()
        dimple_pairs.columns = ["ID", "PDB", "MTZ"]

        final_pairs = ref_pairs.combine_first(dimple_pairs)

        if len(final_pairs) < len(df):
            print(
                f"Skipped {len(df) - len(final_pairs)} datasets: No complete PDB/MTZ pair found."
            )

        if max_structures is not None and len(final_pairs) > max_structures:
            print(
                f"Capping SQLite results from {len(final_pairs)} to {max_structures} structures."
            )
            final_pairs = final_pairs.iloc[:max_structures]

        screening_items.extend(
            zip(final_pairs["ID"], final_pairs["PDB"], final_pairs["MTZ"])
        )

    return screening_items


def _sqlite_as_dataframe(file_path, table="mainTable"):
    conn = sqlite3.connect(file_path)
    df = pd.read_sql_query(f"SELECT * FROM {table}", conn)
    conn.close()
    return df


def _config_validator(cfg: DebiasConfig) -> None:
    """
    Validates the DebiasConfig
    """

    debias = cfg.debias

    s_path = str(debias.structure_path) if debias.structure_path else None
    r_path = str(debias.reflections_path) if debias.reflections_path else None
    scr_path = str(debias.screening_path) if debias.screening_path else None

    has_screening = scr_path is not None
    has_manual = (s_path is not None) and (r_path is not None)

    if not (has_screening or has_manual):
        raise ValueError(
            "Invalid Configuration: Missing input data sources. \n"
            "You must provide either:\n"
            "  1. 'debias.screening_path' (for batch processing)\n"
            "  2. BOTH 'debias.structure_path' and 'debias.reflections_path' (for single entry processing)"
        )

    if has_manual:
        if not os.path.exists(s_path):
            raise FileNotFoundError(f"Structure file not found at: {s_path}")
        if not os.path.exists(r_path):
            raise FileNotFoundError(f"Reflections file not found at: {r_path}")

    if has_screening:
        if not os.path.exists(scr_path):
            raise FileNotFoundError(f"Screening path not found at: {scr_path}")

    _validate_backend(cfg)


def _validate_backend(cfg: DebiasConfig) -> None:
    """
    Validates the refinement backend, omission type and Servalcat monomer library.
    """
    backend = get_backend(cfg.debias)
    if backend not in ("phenix", "servalcat"):
        raise ValueError(
            f"Invalid debias.refinement_backend '{backend}': "
            "expected 'phenix' or 'servalcat'."
        )
    if backend != "servalcat":
        return

    if not cfg.paths.work_dir:
        raise ValueError(
            "Missing 'paths.work_dir': set it in the config file or pass --work_dir."
        )

    if resolve_omission_type(cfg.debias) != "refine":
        raise ValueError(
            f"debias.omission_type '{cfg.debias.omission_type}' is not supported "
            "with Servalcat: annealing is only available with Phenix. "
            "Use 'refine' or leave omission_type unset."
        )

    _validate_servalcat_settings(cfg.servalcat)

    monlib = resolve_monlib(cfg.servalcat)
    if monlib is None:
        raise ValueError(
            "Servalcat needs a monomer library. Set 'servalcat.monlib_path' "
            "or the CLIBD_MON environment variable."
        )
    if not os.path.isdir(monlib):
        raise FileNotFoundError(f"Monomer library not found at: {monlib}")


def _validate_servalcat_settings(servalcat) -> None:
    """
    Validates the Servalcat refinement settings.
    """
    if resolve_hydrogen(servalcat) not in ("all", "yes", "no"):
        raise ValueError(
            f"Invalid servalcat.hydrogen '{servalcat.hydrogen}': "
            "expected 'all', 'yes' or 'no'."
        )
    if servalcat.adp not in ("fix", "iso", "aniso"):
        raise ValueError(
            f"Invalid servalcat.adp '{servalcat.adp}': "
            "expected 'fix', 'iso' or 'aniso'."
        )
    ncycle = servalcat.ncycle
    if isinstance(ncycle, bool) or not isinstance(ncycle, int) or ncycle <= 0:
        raise ValueError(
            f"Invalid servalcat.ncycle '{ncycle}': expected a positive integer."
        )
    sigma = servalcat.harmonic_sigma
    if sigma is not None and (
        isinstance(sigma, bool) or not isinstance(sigma, (int, float)) or sigma <= 0
    ):
        raise ValueError(
            f"Invalid servalcat.harmonic_sigma '{sigma}': "
            "expected null or a positive number."
        )
