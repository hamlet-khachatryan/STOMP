"""Resumable local execution of Servalcat omission jobs."""

from __future__ import annotations

import json
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import List

import click
import eliot

from common.logging import setup_eliot_logging
from debias.api import (
    _check_unique_crystal_ids,
    _delete_crystal_dirs,
    _discover_crystals,
    _setup_debias_directories,
    _write_preprocessing_manifest,
)
from debias.config import DebiasConfig, get_backend, resolve_hydrogen
from debias.parameter_generator import generate_parameter_files
from quantify.api import schedule_length
from debias.servalcat_job import ServalcatJobError, preprocess_model, run_omit_job

__all__ = ["JobFailure", "ServalcatJobError", "run_local"]

CRYSTAL_SUBDIRS = ("processed", "params", "results", "metadata")
COMPARED_SETTINGS = ("ncycle", "harmonic_sigma", "no_solvent", "hydrogen", "adp")


@dataclass
class JobFailure:
    """A crystal-level or job-level failure of a local run."""

    crystal_id: str
    job: str
    reason: str


def _generation_state(crystal_dir: Path, stem: str) -> str:
    """
    Classify a crystal folder: "finished", "absent" (no omission map) or
    "foreign" (a map that run-local cannot resume from).

    A map is resumable when it parses and a JSON job file exists for every map
    id up to the highest one in the map.
    """
    omission_map = crystal_dir / "metadata" / f"{stem}_omission_map.json"
    if not omission_map.exists():
        return "absent"
    try:
        n_jobs = schedule_length(json.loads(omission_map.read_text()))
    except (OSError, ValueError, AttributeError, TypeError):
        return "foreign"
    if n_jobs is None:
        return "foreign"
    params = crystal_dir / "params"
    if all((params / f"{stem}_{i}.json").exists() for i in range(n_jobs)):
        return "finished"
    return "foreign"


def _has_maps(crystal_dir: Path) -> bool:
    return any((crystal_dir / "results").rglob("*.mtz"))


def _clear_partial_jobs(crystal_dir: Path) -> None:
    params = crystal_dir / "params"
    if params.is_dir():
        for path in params.glob("*.json*"):
            path.unlink()


def _pending_jobs(crystal_dir: Path) -> List[Path]:
    """Job files whose final MTZ is missing."""
    pending = []
    for job_path in sorted((crystal_dir / "params").glob("*.json")):
        job = json.loads(job_path.read_text())
        if not (Path(job["result_dir"]) / f"{job['run_id']}.mtz").exists():
            pending.append(job_path)
    return pending


def _changed_settings(cfg: DebiasConfig, crystal_dir: Path, stem: str) -> List[str]:
    """Describe Servalcat settings that differ from the crystal's first job file."""
    job = json.loads((crystal_dir / "params" / f"{stem}_0.json").read_text())
    current = {name: getattr(cfg.servalcat, name) for name in COMPARED_SETTINGS}
    current["hydrogen"] = resolve_hydrogen(cfg.servalcat)
    return [
        f"{name}: {job.get(name)} in job files, {value} in config"
        for name, value in current.items()
        if job.get(name) != value
    ]


def run_local(cfg: DebiasConfig, workers: int = 1, force: bool = False) -> List[JobFailure]:
    """
    Run Servalcat omission jobs for every crystal, resuming earlier runs.

    A crystal with a finished generation reuses its job files and omission map
    and only runs jobs whose MTZ is missing. ``force`` deletes the crystal's
    generated folders first and resamples. Returns every failure; a failed job
    does not stop the others.
    """
    if get_backend(cfg.debias) != "servalcat":
        raise ValueError(
            "run-local only supports the Servalcat backend. "
            "Submit Phenix runs with SLURM instead (see generate-params)."
        )

    base = Path(cfg.paths.work_dir) / cfg.debias.run_name
    setup_eliot_logging(base / "logs" / "eliot", cfg.debias.run_name)
    os.environ["OMP_NUM_THREADS"] = "1"

    failures: List[JobFailure] = []
    with eliot.start_action(
        action_type="debias:run_local",
        run_name=cfg.debias.run_name,
        workers=workers,
        force=force,
    ):
        crystals = _discover_crystals(cfg)
        _check_unique_crystal_ids(crystals)
        dirs, _, _ = _setup_debias_directories(cfg, [])
        generated, reused = [], []
        for crystal in crystals:
            stem = crystal[0]
            crystal_dir = base / stem
            try:
                if force:
                    _delete_crystal_dirs(base, stem)
                    state = "absent"
                else:
                    state = _generation_state(crystal_dir, stem)
            except (OSError, ValueError) as exc:
                failures.append(JobFailure(stem, "force", str(exc)))
                continue
            if state == "finished":
                reused.append(crystal)
            elif state == "foreign" or _has_maps(crystal_dir):
                failures.append(
                    JobFailure(
                        stem,
                        "generate",
                        "existing results were not created by run-local or are "
                        "incomplete; use --force or a new run_name",
                    )
                )
            else:
                try:
                    _clear_partial_jobs(crystal_dir)
                    nested = {name: crystal_dir / name for name in CRYSTAL_SUBDIRS}
                    for path in nested.values():
                        path.mkdir(parents=True, exist_ok=True)
                    generate_parameter_files(cfg, nested, crystal)
                except Exception as exc:
                    failures.append(JobFailure(stem, "generate", str(exc)))
                    eliot.log_message(
                        message_type="debias:crystal_skipped",
                        crystal_id=stem,
                        reason=str(exc),
                    )
                    continue
                generated.append(crystal)

        runnable = reused + generated
        _write_preprocessing_manifest(
            dirs["sbatch"] / "preprocessing_manifest.txt", runnable
        )

        queue = []
        for crystal in runnable:
            stem = crystal[0]
            crystal_dir = base / stem
            pending = _pending_jobs(crystal_dir)
            if crystal in reused:
                if pending:
                    click.echo(
                        f"[{stem}] Resuming {len(pending)} job(s) using existing job "
                        "files; use --force to apply config changes."
                    )
                else:
                    click.echo(f"[{stem}] Already finished; reusing its existing maps.")
                changed = _changed_settings(cfg, crystal_dir, stem)
                if changed:
                    click.echo(
                        f"[{stem}] Warning: Servalcat settings differ from the existing "
                        f"job files ({'; '.join(changed)}). They were not applied; "
                        "use --force to apply them.",
                        err=True,
                    )
            if not pending:
                continue
            first = json.loads(pending[0].read_text())
            if not Path(first["model"]).exists():
                try:
                    preprocess_model(Path(crystal[1]), crystal_dir / "processed", stem)
                except Exception as exc:
                    failures.append(JobFailure(stem, "preprocess", str(exc)))
                    continue
            queue.extend((stem, path) for path in pending)

        failures.extend(_run_jobs(queue, workers))

    return failures


def _run_jobs(queue: list, workers: int) -> List[JobFailure]:
    """Run job files in a thread pool; each thread blocks on a subprocess."""
    failures: List[JobFailure] = []
    executor = ThreadPoolExecutor(max_workers=max(1, workers))
    try:
        futures = {executor.submit(run_omit_job, path): (stem, path) for stem, path in queue}
        for future in as_completed(futures):
            stem, path = futures[future]
            try:
                future.result()
            except Exception as exc:
                failures.append(JobFailure(stem, path.stem, str(exc)))
                eliot.log_message(
                    message_type="debias:job_failed",
                    crystal_id=stem,
                    job=path.stem,
                    reason=str(exc),
                )
    except KeyboardInterrupt:
        executor.shutdown(wait=False, cancel_futures=True)
        raise
    executor.shutdown()
    return failures
