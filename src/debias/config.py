import os
from dataclasses import dataclass, field
from typing import Literal, Optional

from pathlib import Path

from omegaconf import OmegaConf


@dataclass
class SlurmResources:
    job_name: str = "debias_job"
    partition: str = "cs05r"
    time: str = "3-00:00:00"
    mem_per_cpu: str = "5G"
    cpus_per_task: int = 1
    num_nodes: int = 3
    phenix_version: str = "1.21.2"


@dataclass
class PathConfig:
    work_dir: str = field(default_factory=lambda: str(Path.cwd()))


@dataclass
class DebiasParams:
    """Parameters specific to the Debias module."""

    run_name: str
    omit_type: Literal["amino_acids", "atoms"] = "atoms"
    omit_fraction: float = 0.1
    iterations: int = 10
    always_omit: Optional[str] = None
    seed: Optional[int] = 42
    structure_path: Optional[str] = None
    reflections_path: Optional[str] = None
    screening_path: Optional[str] = None
    sqlite_outcomes: Optional[str] = None  # specific for DLS XChem screening data
    max_structures: Optional[int] = None   # specific for DLS XChem screening data
    screening_chunk_size: int = 1000       # max omission jobs per sbatch array submission
    mtz_f_labels: Optional[str] = None     # comma-separated amplitude+sigma labels, e.g. "FP,SIGFP"
    mtz_rfree_label: Optional[str] = None  # R-free flag column name, e.g. "FreeR_flag"
    refinement_backend: Literal["phenix", "servalcat"] = "phenix"
    omission_type: Optional[Literal["simple", "refine", "anneal"]] = None  # None resolves per backend
    force: bool = False                    # regenerate params even if results already exist

@dataclass
class ServalcatParams:
    """Settings for the Servalcat refinement backend."""

    monlib_path: Optional[str] = None      # falls back to $CLIBD_MON
    ncycle: int = 10
    harmonic_sigma: Optional[float] = 0.1  # None turns harmonic restraints off
    no_solvent: bool = True
    hydrogen: Literal["all", "yes", "no"] = "no"
    adp: Literal["fix", "iso", "aniso"] = "iso"


@dataclass
class DebiasConfig:
    """
    Aggregated config for the Debias execution context
    """

    slurm: SlurmResources = field(default_factory=SlurmResources)
    paths: PathConfig = field(default_factory=PathConfig)
    debias: DebiasParams = field(default_factory=DebiasParams)
    servalcat: ServalcatParams = field(default_factory=ServalcatParams)

    def __str__(self):
        return OmegaConf.to_yaml(self)


def get_backend(debias) -> str:
    """Return the refinement backend, treating a missing setting as Phenix."""
    return getattr(debias, "refinement_backend", "phenix")


def resolve_omission_type(debias) -> str:
    """Resolve the omission type: an explicit value, else the backend default."""
    explicit = getattr(debias, "omission_type", None)
    if explicit:
        return explicit
    return "refine" if get_backend(debias) == "servalcat" else "anneal"


def resolve_hydrogen(servalcat):
    """Return servalcat.hydrogen, undoing YAML reading unquoted no/yes as booleans."""
    value = servalcat.hydrogen
    if value is True:
        return "yes"
    if value is False:
        return "no"
    return value


def resolve_monlib(servalcat) -> Optional[str]:
    """Return the monomer library path from config, then $CLIBD_MON, else None."""
    return servalcat.monlib_path or os.environ.get("CLIBD_MON") or None
