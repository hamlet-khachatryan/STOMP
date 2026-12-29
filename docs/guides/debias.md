---
title: Debias
parent: Guides
nav_order: 1
---

# Debias Guide

The **Debias** module generates stochastic omit perturbation (STOMP) map ensembles. It produces SLURM sbatch scripts for HPC submission, or, with the Servalcat backend, can run the jobs directly on the current machine.

---

## Configuration precedence

Values are resolved in this order:

1. CLI flags / Python API overrides
2. External YAML config file
3. Internal defaults

---

## Quick start

**Single structure (CLI flags only):**

```bash
stomp-debias generate-params \
  --run_name my_experiment \
  --structure_path /data/target.pdb \
  --reflections_path /data/target.mtz \
  --work_dir /scratch/results
```

**YAML config file:**

```yaml
# run.yaml
debias:
  run_name: "my_experiment"
  structure_path: "/data/target.pdb"
  reflections_path: "/data/target.mtz"
  omit_type: "atoms"
  omit_fraction: 0.1
  iterations: 10
  seed: 42

paths:
  work_dir: "/scratch/results"

slurm:
  partition: "cs05r"
  mem_per_cpu: "5G"
```

```bash
stomp-debias generate-params --config run.yaml
```

**Submit the generated SLURM jobs:**

The submission command is printed at the end of `generate-params` and also recorded in the eliot log. For a small run (omission jobs ≤ `screening_chunk_size`) it is a single pair:

```bash
jid=$(sbatch --parsable sbatch/submit_preprocessing.slurm)
jid=$(sbatch --parsable --dependency=afterok:$jid sbatch/submit_omission.slurm)
```

For large screening runs the omission array is split into sequential chunks (see [Scheduler-friendly chunking](#scheduler-friendly-chunking)):

```bash
jid=$(sbatch --parsable sbatch/submit_preprocessing.slurm)
jid=$(sbatch --parsable --dependency=afterok:$jid sbatch/submit_omission_0.slurm)
jid=$(sbatch --parsable --dependency=afterok:$jid sbatch/submit_omission_1.slurm)
# … one line per chunk
```

---

## Choosing a refinement backend

Omission jobs are refined with **Phenix** (the default) or **Servalcat**. Select one with `debias.refinement_backend`:

```yaml
# run.yaml
debias:
  run_name: "my_experiment"
  structure_path: "/data/target.pdb"
  reflections_path: "/data/target.mtz"
  refinement_backend: "servalcat"   # phenix | servalcat

paths:
  work_dir: "/scratch/results"      # required with Servalcat

servalcat:
  monlib_path: "/opt/monomers"      # or set $CLIBD_MON
  ncycle: 10
  harmonic_sigma: 0.1               # null turns harmonic restraints off
  no_solvent: true
  hydrogen: "no"                    # all | yes | no
  adp: "iso"                        # fix | iso | aniso
```

The `servalcat` section is optional; the values above are the defaults except `monlib_path`. With Servalcat, configuration fails before anything is written if `paths.work_dir` is missing, or if a setting is out of range: `hydrogen` must be `all`, `yes` or `no` (YAML reads unquoted `no` and `yes` as booleans, and these are accepted as the same values), `adp` must be `fix`, `iso` or `aniso`, `ncycle` must be a positive integer, and `harmonic_sigma` must be `null` or positive. The same choice is available as `--refinement_backend servalcat` on `generate-params`. Existing configs without these keys keep using Phenix and produce the same parameter files and SLURM scripts as before.

With Servalcat, nothing in the run needs Phenix. Servalcat is installed with STOMP, and its jobs are run through the Python interpreter that generated them.

### Monomer library

Servalcat needs the CCP4 monomer library, which `pip` cannot install. Either install CCP4 (which provides it and sets `$CLIBD_MON`) or clone the library:

```bash
git clone https://github.com/MonomerLibrary/monomers /opt/monomers
export CLIBD_MON=/opt/monomers
```

STOMP uses `servalcat.monlib_path` first, then `$CLIBD_MON`. If neither is set, configuration fails before anything is written, with an error naming both options. If the chosen directory does not exist, it fails the same way, with an error naming that path.

### Omission type

`omission_type` is `anneal` for Phenix and `refine` for Servalcat when unset. Servalcat cannot do simulated annealing, so `anneal` or `simple` with Servalcat is an error. An explicit value is always respected for Phenix.

### Running Servalcat jobs

There are two ways to run the jobs.

**On this machine** with `run-local`, which takes the same config as `generate-params`:

```bash
stomp-debias run-local --config run.yaml --workers 4
```

`--workers` sets how many Servalcat jobs run in parallel (default `1`); each job is limited to one thread. `run-local` supports only the Servalcat backend and refuses Phenix configs with a pointer to SLURM submission.

A failed job does not stop the others. All failures are listed at the end and the command exits with status 1. Interrupting with Ctrl-C exits with status 130.

**On a cluster** with SLURM: run `generate-params` and submit the scripts as described above. The scripts have no `module load phenix` and call the interpreter recorded when they were generated.

### Resuming and `--force`

Run the same `run-local` command again after a failure or interruption. For each crystal, `run-local` reuses its existing job files and omission map, and runs only the jobs whose final MTZ is missing. It does not resample, so the maps already on disk stay consistent with the omission map. A crystal with a missing map is therefore not regenerated or resampled; it is done only once every one of its maps exists. Config changes are not applied to a resumed crystal.

Every reused crystal is reported, including one that is already finished. If `ncycle`, `harmonic_sigma`, `no_solvent`, `hydrogen` or `adp` differ from the crystal's first job file, a warning on stderr names them and says that `--force` applies them.

Pass `--force` / `-f` to delete a crystal's generated folders (`processed`, `params`, `results`, `metadata`) and its downstream results (`quantify_results`, `analyse_results`), then start over, including resampling. Nothing else in the crystal's folder is deleted. If a deletion fails, that crystal is reported as a failure and not regenerated.

```bash
stomp-debias run-local --config run.yaml --force
```

`run-local` takes only the `--force` flag. It ignores `debias.force` in YAML, so a config setting cannot delete results.

`run-local` refuses a crystal whose existing results it cannot resume from, for example maps made by Phenix or left by an interrupted `--force`, and reports it as a failure. Use `--force` or a new `run_name`. A crystal with no maps and no omission map, such as one left by an interrupted `generate-params`, is generated again from the start.

### Differences from Phenix

Servalcat is a substitute for the same task, not an identical one:

- **No simulated annealing** and no `simple` omission. Only `refine` is available.
- **Bulk solvent is removed from the whole crystal** by default (`no_solvent: true`, Servalcat `--no_solvent`), not only from the omitted regions. This is not equivalent to Phenix's `exclude_bulk_solvent=True`. Set `no_solvent: false` to use standard bulk-solvent modelling.
- **No NQH flips** (Asn/Gln/His side-chain flips are not corrected).
- **No automatic twin detection.** Servalcat's `--twin` is not switched on automatically for twinned data.
- **IT92 scattering factors** are used, not `n_gaussian`.
- **Intensities are used directly** when they are selected, either because no recognised amplitude pair exists or through `mtz_f_labels`, rather than being converted with French-Wilson as Phenix does. Amplitudes are used whenever a recognised pair exists (same detection order as Phenix).
- Preprocessing is done with gemmi instead of `phenix.pdbtools` and `phenix.ready_set`, and the omitted atoms are deleted from the model rather than selected in a Phenix parameter file. A job whose selection matches no atoms still runs and prints a warning on stderr, because atoms that preprocessing removed, such as hydrogens, are legitimately absent. With both backends, waters, ligands, ions and hydrogens are removed, and modified residues of a polymer chain stored as HETATM (such as MSE) are kept and omitted like any other residue.
- Refinement settings mirror the Phenix template: harmonic restraints at sigma 0.1 on every protein chain, no hydrogens, isotropic ADPs and 10 cycles. These are adjustable under `servalcat`.
- Maps are read from the `FWT_nofill` / `PHWT_nofill` columns, which corresponds to the Phenix template's `fill_missing_f_obs = False`. A job fails if its MTZ lacks either column. `stomp-quantify` and `stomp-analyse` run unchanged on the result.
- `phenix_version` is ignored.

**Servalcat's maps have not been benchmarked against Phenix's.** Do not assume the two backends give equivalent maps or equivalent downstream scores. Testing so far was done on one crystal at one resolution, without a Phenix comparison.

---

## Python API

```python
from debias.api import load_debias_config, generate_slurm_job

cfg = load_debias_config(
    config_path="run.yaml",
    overrides=[
        "debias.structure_path=/data/target.pdb",
        "debias.reflections_path=/data/target.mtz",
    ],
)
generate_slurm_job(cfg)
```

---

## Batch screening

Pass a CSV or Diamond SoakDB SQLite file to process many crystals at once:

```bash
stomp-debias generate-params \
  --config run.yaml \
  --screening_path /data/fragment_screen.csv
```

The CSV must contain `PDB` (or `CIF`/`structure`) and `MTZ` columns. For SQLite files (Diamond XChem SoakDB), the module queries `mainTable` and filters for outcomes `4 - CompChem ready`, `5 - Deposition ready`, and `6 - Deposited`.

> **Warning:** a CSV crystal's ID comes from the structure filename only, so `x/m.pdb` and `y/m.pdb` both become `m` and share one output folder. With Servalcat, `generate-params` and `run-local` stop with an error listing the colliding rows before generating anything. With Phenix this is not checked and the rows overwrite each other, so give every structure file a unique name.

---

## Scheduler-friendly chunking

Each crystal produces ~50 omission parameter files, so a large screening run can generate tens of thousands of omission jobs. Submitting these as a single array risks overwhelming the scheduler.

`screening_chunk_size` (default `1000`) caps the number of omission jobs per sbatch array. The full omission manifest is split into chunks of that size, each chunk gets its own `submit_omission_N.slurm` script and they are chained with `--dependency=afterok` so only one chunk runs at a time.

```bash
stomp-debias generate-params \
  --config run.yaml \
  --screening_path /data/fragment_screen.csv \
  --screening_chunk_size 500   # at most 500 omission jobs per array
```

Or via YAML:

```yaml
debias:
  screening_chunk_size: 500
```

The complete submission command (with all chunk dependencies) is both printed to stdout and recorded in the eliot log under `debias:submission_command`.

---

## MTZ label resolution

Before generating omission `.params` files, STOMP reads each MTZ file with gemmi and auto-selects the observed-data and R-free flag columns. This prevents the Phenix error *"Multiple equally suitable arrays of observed xray data found"* and the equivalent error when multiple R-free / Status columns are present.

### Auto-detection priority

**Observed data**:

| Priority | F column | SIGF column |
|---|---|---|
| 1 | `F-obs-filtered` | `SIGF-obs-filtered` |
| 2 | `F-obs` | `SIGF-obs` |
| 3 | `FP` | `SIGFP` |
| 4 | `FOBS` | `SIGFOBS` |
| 5 | `Fobs` | `SIGFobs` |
| 6 | `F` | `SIGF` |
| 7 | `FTOT` | `SIGTOT` |
| 8 | `IMEAN` | `SIGIMEAN` |
| 9 | `I` | `SIGI` |
| 10 | `IOBS` | `SIGIOBS` |

**R-free flag** (first matching column wins):
`FreeR_flag` → `FREE` → `FREER` → `R-free-flags` → `Status`

The resolved labels are printed to stdout and recorded in the eliot log under `debias:mtz_labels_resolved`. The full column inventory of each MTZ is logged under `debias:mtz_columns_found`.

### When auto-detection fails

If a column pair cannot be matched, `generate-params` raises a `ValueError` listing the F/I and integer columns actually present in the MTZ:

```
[Ax0123] MTZ label detection failed for '.../refine.mtz':
  No recognised amplitude/intensity pair found.
  F/I columns present: ['FTOT', 'F_anomalous']
  Set 'debias.mtz_f_labels' to e.g. "FP,SIGFP" to override.
```

Set the override and rerun:

```bash
stomp-debias generate-params \
  --config run.yaml \
  --mtz_f_labels "FTOT,SIGTOT"
```

Or in YAML:

```yaml
debias:
  mtz_f_labels: "FTOT,SIGTOT"
  mtz_rfree_label: "FreeR_flag"
```

Config overrides take precedence over auto-detection. Setting both columns explicitly skips MTZ reading entirely for that crystal.

---

## `always_omit`

Force specific residues/atoms to be omitted in every iteration — for example the residues around a site you want to check:

```yaml
debias:
  always_omit: "A 567, A 568"   # chain resnum [resname] [atom_name] [altloc]
```

`A 567` selects the whole residue in both omission modes. In `atoms` mode, `A 567 CA` selects one atom. A selector that matches nothing prints a warning. Waters, ligands and ions are removed before refinement, so they are absent from every map and need no selector.

---

## Output directory layout

```
<work_dir>/<run_name>/
├── sbatch/
│   ├── submit_preprocessing.slurm
│   ├── submit_omission.slurm        # single chunk (small runs)
│   ├── submit_omission_0.slurm      # 
│   ├── submit_omission_1.slurm      #  chunked (large screening runs)
│   ├── ...                          # 
│   ├── preprocessing_manifest.txt
│   ├── omit_manifest.txt            # full reference manifest (always written)
│   ├── omit_manifest_0.txt          # 
│   ├── omit_manifest_1.txt          #  per-chunk manifests
│   └── ...                          # 
│
├── logs/                          # SLURM .out and .err files
│
└── <crystal_id>/
    ├── processed/
    │   ├── {stem}_original.pdb
    │   └── {stem}_updated.pdb
    ├── metadata/
    │   ├── {stem}_omission_map.json
    │   └── {stem}_run_info.json
    ├── params/
    │   ├── {stem}_0.params          # Phenix
    │   ├── {stem}_0.json            # Servalcat job file (replaces .params)
    │   └── ...
    └── results/
        ├── {stem}_0/{stem}_0.mtz
        ├── {stem}_0/servalcat/      # Servalcat only: omit model, log, scratch output
        └── ...
```

`{stem}` is derived from the input structure filename. With Servalcat, each `{stem}_{i}.json` job file records the model, reflections, labels, omitted selection, output paths and Servalcat settings of one omission job, and `results/{stem}_{i}/servalcat/{stem}_{i}.log` is that job's Servalcat log.

---

## Re-run behaviour

For Servalcat runs with `run-local`, see [Resuming and `--force`](#resuming-and---force). The rest of this section describes `generate-params`.

With Phenix, crystals whose first perturbation map (`results/<stem>_0/<stem>_0.mtz`) already exists are skipped by default. Pass `--force` / `-f` or set `debias.force: true` in YAML to regenerate everything; existing maps are not deleted:

```bash
stomp-debias generate-params --config run.yaml --force
```

```yaml
debias:
  force: true
```

With Servalcat, generating resamples the omission map, so maps from an earlier sampling must not survive it:

- Without force, a crystal with any map (`results/*/*.mtz`) is skipped with the message `use run-local to resume or --force to discard`. A crystal with no maps is generated again.
- With `--force` / `-f` or `debias.force: true`, the crystal's `processed`, `params`, `results`, `metadata`, `quantify_results` and `analyse_results` folders are deleted before generating. Nothing else in the crystal's folder is deleted. If a deletion fails, that crystal is skipped with a message and not generated.

`debias.force: true` in YAML therefore deletes these folders on every `generate-params` run with that config. Prefer the flag.

---

## Parameter reference

See [Configuration Reference — Debias](../reference#debias-stomp-debias).