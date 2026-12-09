---
title: Quantify
parent: Guides
nav_order: 2
---

# Quantify Guide

The **Quantify** module analyses the ensemble of STOMP maps produced by `stomp-debias`. It separates true crystallographic signal from bias and outputs debiased CCP4 maps.

---

## Quick start

```bash
stomp-quantify --input_path /scratch/results/my_experiment
```

The command auto-detects all experiments inside the workspace. For a single crystal, point it at the crystal subdirectory:

```bash
stomp-quantify --input_path /scratch/results/my_experiment/target_5e5z
```

---

## CLI options

| Flag | Short | Default | Description                                     |
|---|---|---|-------------------------------------------------|
| `--input_path` | `-p` | *required* | Workspace root produced by `stomp-debias`.     |
| `--stem` | `-s` | auto | Explicit experiment stem (inferred if omitted). |
| `--k_factor` | `-k` | `1.0` | Radius multiplier K for atom ownership spheres. Set to `0` to skip bias removal and produce a plain ensemble average. |
| `--map_cap` | `-c` | `auto` | Use maps 0 to N-1 for every structure; must hold whole omission cycles. `auto` uses each structure's full omission schedule (see [Map cap](#map-cap)). |
| `--force` | `-f` | `False` | Overwrite existing `quantify_results/`.         |

---

## Map cap

The cap N selects maps 0 to N-1 and names the output folder `k_{k}_cap_{N}`. Debias produces a different number of maps per structure (with the default omit fraction of 0.1 each iteration usually makes 10 or 11 omission batches, so 50 or 55 maps), so one number does not fit every structure in a screen:

| Cap vs. maps on disk | What happens |
|---|---|
| `auto` | Each structure uses every map in its omission schedule, e.g. `cap_55` for one structure and `cap_50` for another. |
| Below the schedule (50 of 55) | Allowed, with a note. The SNR estimate stays valid: the dropped maps come from the last omission round, so the owners omitted in them are left with one fewer omitted sample and their bias estimate is slightly noisier. Nothing is filled in. A cap so low that some owners are never omitted (below one full round) prints a WARNING, because their bias cannot be removed. |
| Above the schedule (55 of 50) | The structure is skipped. Maps beyond the schedule do not exist, and filling them with zeros would corrupt the mean, the noise and every bias estimate. |
| Gaps (scheduled map missing on disk) | The structure is skipped with the missing indices and the largest complete cap, because each map lines up with one omission pattern. |

`stomp-analyse` defaults to `--map_cap auto`, so it finds each structure's own `cap_N` folder.

---

## Python API

```python
from quantify.api import run_quantification

run_quantification(
    input_path="/scratch/results/my_experiment",
    k_factor=1.0,
    map_cap=None,  # auto: every scheduled map for each structure
    force=False,
)
```

---

## Required input layout

`stomp-quantify` expects the directory structure created by `stomp-debias`:

```
<crystal>/
├── processed/
│   └── {stem}_updated.pdb
├── metadata/
│   └── {stem}_omission_map.json
└── results/
    ├── {stem}_0/{stem}_0.mtz
    ├── {stem}_1/{stem}_1.mtz
    └── ...
```

---

## Outputs

Results are written to `<crystal>/quantify_results/k_{k}_cap_{cap}/`:

| File | Description |
|---|---|
| `{stem}_mean.ccp4` | Mean debiased density |
| `{stem}_std.ccp4` | Omission SD of the cleaned densities (`M − 1 − |N|` degrees of freedom) |
| `{stem}_snr.ccp4` | Omission Z (mean / omission SD) — input to `stomp-analyse` |
| `{stem}_p_value.ccp4` | Voxel-wise significance (t-test vs bulk solvent) |
| `{stem}_site_dependence.csv` | One row per site–unit pair: `site, site_class, site_Z, site_Z_snr, site_S, unit, distance, n_omitted, imprint, t, Z_without` (on by default; `--no_site_dependence` turns it off) |
| `{stem}_site_dependence.json` | The same table with the model and the per-map site values, read by `stomp-site-viewer` |

`metadata/` also gets `{stem}_null_params_k{k}_cap{cap}.json` (pooled and 2–4 Å shell Z thresholds) and `{stem}_null_points_k{k}_cap{cap}.npz` (points sampled uniformly in the solvent of the full model, used by `stomp-analyse` for its thresholds). Optional maps (`--robust_maps`, `--persistence_tau`, `--bimodality_map`, `--z_interval`, `--support_site`) are listed in the [reference](../reference.md).

A site is one distinct position of a non-polymer heavy atom of the original model that is not an omission unit. Altlocs of the same atom within 0.01 Å are one site, labelled with all of them (e.g. `HOH 9 (AB)`); altlocs at different positions are separate sites. Each site is a water, ion (one-atom residue), additive (a residue name in `quantify.additives`) or ligand. For each site and each unit within `support_max_dist` (6 Å, minimum image) the table gives the unit's imprint, its t, and `Z_without`, the site Z from the maps where that unit is omitted. Site Z is `mean(values)/S`, the same estimator as `Z_without`; `Z_snr` is the debiased SNR map at the site. Runs quantified before this table existed are skipped as complete: re-run them with `--force` to add it.

---

## Viewing site dependence

`stomp-site-viewer` writes a page with the run's table embedded and opens it in the browser.

```bash
# a single run: the JSON, or the crystal folder with its k (and cap; auto picks the highest)
stomp-site-viewer -p <crystal>/quantify_results/k_1.0_cap_50/<stem>_site_dependence.json
stomp-site-viewer -p <crystal> -k 1.0

# write the page without opening it
stomp-site-viewer -p <crystal> -k 1.0 --no_open_browser -o page.html

# screens: the "Site dependence" button in index.html, or one crystal at a time
stomp-site-viewer -p <screen>/<crystal>
```

- **Any** lists sites with Z at or above the threshold (`z_shell`) that fall below it when one unit is omitted; **p < 0.05** keeps those drops with t > 2.01; **Gains** lists sites below the threshold that rise to it when a unit is omitted (t < −2.01).
- Each nearby atom is coloured by the two-sided p of its t (normal approximation, saturating at p = 0.001): coral where the unit adds density at the site (+ density), blue where it removes it (− density). The site is teal, its ligand lavender, and the most influential unit is drawn larger and labelled.
- The strip plot shows the site's Z in every map, split by whether the selected unit was present or omitted; the table lists each unit's distance, Z without it, and p.
- The page works from `file://`, but needs internet for 3Dmol.js and the fonts.

---

## Algorithm overview

### Ownership

For each voxel v, atoms within distance `R(element, resolution) × k_factor` are identified as *owners*. This is determined via a KD-tree of atom positions and produces a binary status matrix **S** (shape N\_maps × N\_owners): 1 = atom present in that map, 0 = omitted.

### Bias estimation and removal

```text
For each owner j:
    if S[:,j] has both 0s and 1s:
        B_j = mean(D[S[:,j]=1]) − mean(D[S[:,j]=0])

CleanedVector = D − S · B
Signal = mean(CleanedVector)
Noise  = sqrt(SS(CleanedVector) / (M − 1 − n_fit))   # n_fit: owners with present and omitted maps
```

### Plain average mode (`k=0`)

When `--k_factor 0` is passed, ownership assignment and margianal bias removal are skipped. Each voxel is simply averaged across all maps in the ensemble:

```text
Signal = mean(D)
Noise  = std(D)
SNR    = Signal / Noise   # omission Z (mean / omission SD)
```

---

## HPC / SLURM submission

For large screening workspaces, wrap the command in `sbatch` and use `--num_processes` to parallelise across crystals within the job:

```bash
sbatch --partition cs05r \
       --cpus-per-task 8 \
       --mem-per-cpu 5G \
       --time 3-00:00:00 \
       --wrap "stomp-quantify --input_path /scratch/results/my_screen \
                               --num_processes 8"
```

`--num_processes` controls how many crystals are processed in parallel inside the job. Set it to match `--cpus-per-task`.

---

## Parameter reference

See [Configuration Reference — Quantify](../reference#quantify-stomp-quantify).