---
title: Configuration Reference
nav_order: 4
---

# Configuration Reference

All parameters for the three STOMP stages. CLI flags and YAML keys share the same names.

---

## Debias (`stomp-debias`)

### `debias` — core omission parameters

| Parameter | Type | Default | Description |
|---|---|---|---|
| `run_name` | `str` | *required* | Unique identifier for the run. Used as the top-level output directory name. |
| `omit_type` | `str` | `"atoms"` | Structural unit to omit per iteration. Options: `amino_acids`, `atoms`. |
| `omit_fraction` | `float` | `0.1` | Fraction of the structure omitted per iteration. Range: `(0, 1)`. |
| `iterations` | `int` | `10` | Number of stochastic omission iterations. |
| `always_omit` | `str` | `null` | Comma-separated selection string for atoms/residues omitted in every iteration, e.g. `"A 567, A 234"`. `A 567` selects a whole residue; `A 567 CA` selects one atom in `atoms` mode. |
| `seed` | `int` | `42` | Random seed for reproducibility of the omission mask. |
| `structure_path` | `str` | `null` | Absolute path to the input PDB or CIF file. Required if `screening_path` is not set. |
| `reflections_path` | `str` | `null` | Absolute path to the input MTZ reflections file. Required if `screening_path` is not set. |
| `screening_path` | `str` | `null` | Path to a CSV or SQLite (Diamond SoakDB) screening file for batch processing. |
| `sqlite_outcomes` | `str` | `null` | Comma-separated substrings matched against `RefinementOutcome` in SoakDB files. No effect on CSV input. |
| `max_structures` | `int` | `null` | Cap on structures taken from a SQLite file. No effect on CSV or single-structure input. |
| `screening_chunk_size` | `int` | `1000` | Maximum number of omission jobs per sbatch array submission. Omission manifests are split into chunks of this size and submitted sequentially to avoid flooding the scheduler. |
| `mtz_f_labels` | `str` | `null` | Override auto-detected observed-data labels. Comma-separated amplitude+sigma pair, e.g. `"FP,SIGFP"` or `"IMEAN,SIGIMEAN"`. Set when auto-detection fails or picks the wrong array. |
| `mtz_rfree_label` | `str` | `null` | Override auto-detected R-free flag column, e.g. `"FreeR_flag"`. Set when the MTZ contains multiple flag columns or detection fails. |
| `refinement_backend` | `str` | `"phenix"` | Program used for the omission jobs. Options: `phenix`, `servalcat`. With `servalcat`, a monomer library is required (see the `servalcat` section). |
| `omission_type` | `str` | `null` | Omission method. `null` resolves per backend: `anneal` for Phenix, `refine` for Servalcat. Options for Phenix (passed to `phenix.composite_omit_map` as `omit_map.omit_type`): `simple` (no refinement), `refine` (restrained refinement only), `anneal` (simulated-annealing refinement). Servalcat accepts only `refine`; `anneal` or `simple` is an error. |
| `force` | `bool` | `false` | Used by `generate-params`, same as `--force`. With Phenix, regenerates crystals that have results, without deleting maps. With Servalcat, deletes each crystal's `processed`, `params`, `results`, `metadata`, `quantify_results` and `analyse_results` folders first, on every run with this setting. Ignored by `run-local`. |

Either `structure_path` + `reflections_path` **or** `screening_path` must be provided.

### `servalcat` — Servalcat backend

Used only when `debias.refinement_backend` is `servalcat`; ignored otherwise. See [Choosing a refinement backend](guides/debias#choosing-a-refinement-backend).

| Parameter | Type | Default | Description |
|---|---|---|---|
| `monlib_path` | `str` | `null` | Directory of the CCP4 monomer library. Falls back to `$CLIBD_MON`. An error is raised if neither is set or the directory does not exist. |
| `ncycle` | `int` | `10` | Refinement cycles per omission job. Must be a positive integer. |
| `harmonic_sigma` | `float` | `0.1` | Sigma of the external harmonic restraints to the input coordinates, one per protein chain. Must be positive; `null` turns them off. |
| `no_solvent` | `bool` | `true` | Pass `--no_solvent`: no bulk solvent anywhere in the crystal, not only in the omitted regions. Set `false` for standard bulk-solvent modelling. |
| `hydrogen` | `str` | `"no"` | Hydrogen handling. Options: `all`, `yes`, `no`. Unquoted YAML `no` and `yes`, read as booleans, are accepted as the same values. |
| `adp` | `str` | `"iso"` | ADP model. Options: `fix`, `iso`, `aniso`. |

### `slurm` — cluster resources

| Parameter | Type | Default | Description |
|---|---|---|---|
| `job_name` | `str` | `"debias_job"` | SLURM job name shown in the queue. |
| `partition` | `str` | `"cs05r"` | Cluster partition to submit to. |
| `time` | `str` | `"3-00:00:00"` | Maximum wall time (`D-HH:MM:SS`). |
| `mem_per_cpu` | `str` | `"5G"` | Memory per CPU core. |
| `cpus_per_task` | `int` | `1` | CPU cores per task. |
| `num_nodes` | `int` | `1` | Number of compute nodes. |
| `phenix_version` | `str` | `"1.21.2"` | Phenix module version loaded in the SLURM environment (`module load phenix/<version>`). Ignored with the Servalcat backend. |

### `stomp-debias run-local`

Runs Servalcat omission jobs on the current machine. Accepts `--config` and the `--run_name`, `--structure_path`, `--reflections_path`, `--screening_path` and `--work_dir` overrides of `generate-params`.

| Flag | Short | Type | Default | Description |
|---|---|---|---|---|
| `--workers` | | int | `1` | Number of Servalcat jobs run in parallel, each limited to one thread. |
| `--force` | `-f` | flag | `False` | Delete each crystal's `processed`, `params`, `results`, `metadata`, `quantify_results` and `analyse_results` folders and start over, including resampling. Without it, only jobs whose MTZ is missing are run. `debias.force` in YAML is ignored by this command. |

Exit status: `0` on success, `1` if any job failed or was refused, `130` if interrupted. Phenix configs are refused.

### `paths` — filesystem

| Parameter | Type | Default | Description |
|---|---|---|---|
| `work_dir` | `str` | `null` | Root directory for all output. Must be set, in the config file or with `--work_dir`. With Servalcat, a missing value is a configuration error. |

---

## Quantify (`stomp-quantify`)

Configured via CLI flags; the new options also have keys in `src/conf/config.yaml`:

| Flag | Short | Type | Default | Description                                                                                                             |
|---|---|---|---|-------------------------------------------------------------------------------------------------------------------------|
| `--input_path` | `-p` | path | *required* | Workspace directory produced by `stomp-debias`.                                                                        |
| `--stem` | `-s` | str | auto | Explicit experiment stem. Inferred automatically if omitted.                                                            |
| `--k_factor` | `-k` | float | `1.0` | Radius multiplier K for atom ownership spheres. Pass `0` to skip marginal bias removal and produce an ensemble average. |
| `--map_cap` | `-c` | int or `auto` | `auto` | Use maps 0 to N-1 for every structure, or `auto` for each structure's full omission schedule. The cap must hold whole omission cycles. A cap above a structure's schedule, or a missing map, skips that structure. |
| `--force` | `-f` | flag | `False` | Overwrite existing results.                                                                                             |
| `--config` | | path | — | YAML file whose `quantify:` section overrides the defaults in `src/conf/config.yaml`; flags override both. |
| `--alpha` | | float | `0.05` | Level of the null (reference) Z thresholds stored in `metadata/{stem}_null_params_*.json`. |
| `--null_draws` | | int | `100000` | Uniform draws over the cell; those in the solvent mask of the full model form the null region. |
| `--shell_min` / `--shell_max` | | float | `2.0` / `4.0` | Distance shell (Å) to the nearest protein atom for the shell threshold. |
| `--seed` | | int | `42` | Seed of the null sampling and the cycle bootstrap. |
| `--support_site` | | 3 floats | off | `x y z` (Å): write `{stem}_support.csv` (imprint and t of every unit at that site). |
| `--support_radius` | | float | `0.0` | Average the site over a sphere of this radius (Å). |
| `--support_max_dist` | | float | `6.0` | Rank only units with an atom within this distance (Å) of the site; the table gets a `distance` column. |
| `--support_pdb` | | flag | off | Also write `{stem}_support.pdb` with t in the B column. |
| `--persistence_tau` | | float | off | Write `{stem}_persistence[_lo,_hi].ccp4`: fraction of maps with ρ_k > τ·σ_k (σ_k the rms of map k over the cell; τ = 1.0 is the 1σ contour) with a Wilson interval. Robust Z, persistence and bimodality get [pooled, shell] thresholds at the null points (`threshold_<map>` in the null-points `.npz`). |
| `--bimodality_map` | | flag | off | Write `{stem}_bimodality.ccp4` (Sarle's coefficient; > 5/9 suggests model-held density). |
| `--robust_maps` | | flag | off | Write `{stem}_median.ccp4`, `{stem}_mad.ccp4`, `{stem}_robust_z.ccp4`. |
| `--z_interval` | | `analytic`\|`bootstrap` | off | `analytic`: `{stem}_z_se.ccp4` (recommended); `bootstrap`: `{stem}_z_lo/_z_hi.ccp4`, plain mean/SD resampled by whole cycles. |
| `--n_boot` | | int | `200` | Cycle-bootstrap resamples. |
| `--site_dependence/--no_site_dependence` | | flag | on | Write `{stem}_site_dependence.csv` and `.json` for every non-polymer site (key `site_dependence`). Uses `support_radius` and `support_max_dist`. |
| `--additives` | | comma-separated str | `PEG,PGE,EDO,GOL,DMS,MES,PO4,SO4,ACT,CL,NA` | Residue names classed as `additive` sites (key `additives`, a list). One-atom residues are `ion` first. |

---

## Analyse (`stomp-analyse`)

Configured via CLI flags; the new options also have keys in `src/conf/config.yaml`:

| Flag | Short | Type | Default | Description |
|---|---|---|---|---|
| `--input_path` | `-p` | path | *required* | Workspace directory (single experiment or screening root). |
| `--stem` | `-s` | str | auto | Explicit experiment stem. |
| `--map_path` | `-m` | path | auto | Override the auto-discovered SNR map with a custom CCP4 file. |
| `--model_path` | | path | auto | Override the processed model with a custom PDB/CIF file. |
| `--k_factor` | `-k` | float | `1.0` | K factor used to locate the SNR map in `quantify_results/`. |
| `--map_cap` | `-c` | int or `auto` | `auto` | Map cap used to locate the SNR map. `auto` (or `0`) uses the highest cap for each structure. |
| `--num_processes` | `-n` | int | `1` | Parallel worker processes for screening mode. |
| `--significance_alpha` | `-a` | float | `0.05` | Significance level α of the atom thresholds (quantiles of the ball mean and radial contrast at the null points). |
| `--config` | | path | — | YAML file whose `analyse:` section overrides the defaults in `src/conf/config.yaml`; flags override both. |
| `--shell_min` / `--shell_max` | | float | `2.0` / `4.0` | Distance shell (Å) of the thresholds for waters, ions and ligand atoms. |
| `--profile_step` / `--profile_max` | | float | `0.2` / `1.6` | Radial profile shells (Å); `profile_max` must reach 1.6. |
| `--profile_directions` | | int | `64` | Directions per radial profile shell. |
| `--site_viewer/--no_site_viewer` | | flag | on | Write the site-dependence pages and the "Site dependence" column of the screen report (key `site_viewer`). |

The `analyse:` section also holds `site_viewer_open: true`, whether `stomp-site-viewer` opens the page.

---

## Screen Report (`stomp-screen-report`)

Regenerates the HTML screen report from existing `analyse_results/` data without re-running analysis:

| Flag | Short | Type | Default | Description |
|---|---|---|---|---|
| `--input_path` | `-p` | path | *required* | Root directory of the screening run. |
| `--open_browser` | | flag | `False` | Open `index.html` in the default browser after generation. |
| `--site_viewer/--no_site_viewer` | | flag | on | Write `site_viewer/` pages and the "Site dependence" column (key `analyse.site_viewer`). |
| `--config` | | path | — | YAML file whose `analyse:` section overrides the defaults. |

Outputs written to `<input_path>/`:

| File | Description                                                      |
|---|------------------------------------------------------------------|
| `index.html` | Interactive HTML report sorted by OPIA descending                |
| `metadata/{stem}_screen_result.json` | Full per-crystal result dictionary                               |
| `metadata/screen_summary_{timestamp}.json` | Run-level summary (experiment list, mean OPIA, counts)           |
| `coot/{stem}_coot_view.py` | Coot session script loading scored model + all colourcoded maps  |
| `site_viewer/{stem}_k{k}_cap{cap}.html` | Site-dependence page per quantify run, with the run's JSON embedded |

---

## Site Viewer (`stomp-site-viewer`)

Writes the site-dependence page of one quantify run, prints its path and opens it.

| Flag | Short | Type | Default | Description |
|---|---|---|---|---|
| `--input_path` | `-p` | path | *required* | A `{stem}_site_dependence.json`, a `k_*_cap_*` run folder, or one crystal folder. A folder with several crystals is an error that lists them. |
| `--k_factor` | `-k` | float | `1.0` | K of the run, for a crystal folder. |
| `--map_cap` | `-c` | int or `auto` | `auto` | Cap of the run, for a crystal folder; `auto` picks the highest at this k. |
| `--output` | `-o` | path | next to the JSON | Page to write. |
| `--open_browser/--no_open_browser` | | flag | `analyse.site_viewer_open` (`true`) | Open the page in the default browser. |
| `--config` | | path | — | YAML file whose `analyse:` section overrides the defaults. |

---

## MUSE scoring parameters (`MUSEConfig`)

These are Python-only parameters, passed to `run_muse()` via a `MUSEConfig` object. They control the internal MUSE scoring algorithm used by `stomp-analyse`.

### `DensityScoreConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `zeta` | float | `1.2` | Upper truncation cap for normalised density values. |
| `use_truncation` | bool | `True` | Apply the upper cap. Set `False` to pass raw values. |

### `MapNormalizationConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `normalize` | bool | `False` | Apply `(ρ − μ) / σ` normalisation. Set `True` for standard 2Fo-Fc maps. |
| `global_mean_override` | float\|None | `None` | Override the computed map mean. |
| `global_sigma_override` | float\|None | `None` | Override the computed map sigma. |

### `AggregationConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `ediam_shift` | float | `0.1` | Shift *s* in the MUSEm power mean. |
| `ediam_exponent` | float | `−2.0` | Exponent *p* in the MUSEm power mean (negative = soft-minimum). |
| `opia_threshold` | float | `0.8` | MUSE score threshold for OPIA counting. |
| `unaccounted_density_threshold` | float | `0.2` | `|MUSE−|` above which unaccounted density is flagged. |
| `missing_density_threshold` | float | `0.8` | `MUSE+` below which missing density is flagged. |

### `GridConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `max_spacing_angstrom` | float | `0.7` | Maximum grid spacing (Å); finer grids are oversampled. |
| `interpolation_order` | int | `3` | Map interpolation order: `1` = trilinear, `3` = tricubic. |

### `OwnershipConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `covalent_bond_tolerance` | float | `0.4` | Tolerance (Å) added to covalent radii sum for bond detection. |

### `WaterScoringConfig`

| Parameter | Type | Default | Description |
|---|---|---|---|
| `sigma_threshold` | float | `1.0` | Minimum density level (in σ above mean) for water scoring. |
| `classification_threshold` | float | `0.24` | MUSE score below which a water molecule is flagged. |

### `WeightingConfig`

Three-parabola weighting curve coefficients (paper-derived defaults, rarely changed):

| Parameter | Default | Description |
|---|---|---|
| `p1_m` | −1.0 | Curvature of inner parabola P1. |
| `p1_c_frac` | 0.0 | Centre of P1 as fraction of *r*. |
| `p1_b` | 1.0 | Peak value of P1. |
| `transition_1_frac` | 1.0822 | P1→P2 transition as fraction of *r*. |
| `p2_m` | 5.1177 | Curvature of donut parabola P2. |
| `p2_c_frac` | 1.29366 | Centre of P2. |
| `p2_b` | −0.4 | Minimum value of P2. |
| `transition_2_frac` | 1.4043 | P2→P3 transition. |
| `p3_m` | −0.9507 | Curvature of tail parabola P3. |
| `p3_c_frac` | 2.0 | Centre of P3. |
| `p3_b` | 0.0 | P3 value at 2*r*. |