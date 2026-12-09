from __future__ import annotations

import csv
import json
import numpy as np
import gemmi
import eliot
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from typing import Optional

import time

from omegaconf import OmegaConf

from common.config import load_config
from common.logging import setup_eliot_logging
from quantify import ownership_logic
from quantify import aggregator

from quantify import statistical_model
from quantify.utils import (
    get_experiment_paths,
    infer_omission_mode,
    find_experiments,
    read_mtz,
)


# bump when the keys of metadata/{stem}_null_points_k{k}_cap{cap}.npz change
NULL_POINTS_VERSION = 1


class MapCapError(ValueError):
    """The requested map cap does not fit this structure's ensemble"""


def _map_path(results_dir: Path, stem: str, i: int) -> Path:
    return results_dir / f"{stem}_{i}" / f"{stem}_{i}.mtz"


def schedule_length(omission_map: Optional[dict]) -> Optional[int]:
    """
    Number of maps debias scheduled: highest omitted map id + 1
    """

    if not omission_map:
        return None
    ids = [i for map_ids in omission_map.values() for i in map_ids]
    return max(ids) + 1 if ids else None


def never_omitted(omission_map: Optional[dict], map_cap: int) -> list:
    """
    Owners whose omissions all fall at or beyond the cap, so their bias cannot be estimated
    """

    if not omission_map:
        return []
    return [owner for owner, ids in omission_map.items() if ids and min(ids) >= map_cap]


def whole_cycle_caps(omission_map: Optional[dict]) -> list:
    """
    Caps at which every unit that is not always omitted has been omitted equally often,
    i.e. caps that end on a whole omission cycle
    """

    n_scheduled = schedule_length(omission_map)
    if n_scheduled is None:
        return []
    regular = [ids for ids in omission_map.values() if len(ids) < n_scheduled]
    return [
        cap
        for cap in range(2, n_scheduled + 1)
        if len({sum(i < cap for i in ids) for ids in regular}) <= 1
    ]


def _check_maps_present(results_dir: Path, stem: str, map_cap: int):
    # every row lines up with an omission schedule, so a gap cannot be skipped or zero-filled
    missing = [i for i in range(map_cap) if not _map_path(results_dir, stem, i).exists()]
    if missing:
        shown = missing if len(missing) <= 10 else missing[:10] + ["..."]
        hint = (
            f"Re-run with --map_cap {missing[0]} to use only the complete maps 0-{missing[0] - 1}, "
            if missing[0] >= 2
            else ""
        )
        raise FileNotFoundError(
            f"{len(missing)} of {map_cap} maps missing for {stem} (indices {shown}). "
            f"{hint}or regenerate the missing maps with stomp-debias."
        )


def resolve_map_cap(
    results_dir: Path,
    stem: str,
    map_cap: Optional[int],
    n_scheduled: Optional[int],
    omission_map: Optional[dict] = None,
) -> int:
    """
    Number of maps to use for this structure. None means every scheduled map
    (or, without a schedule, every consecutive map on disk). Raises if the cap
    exceeds the schedule, does not end on a whole omission cycle, or any of
    maps 0 to cap-1 is missing.
    """

    if n_scheduled is not None and map_cap is not None and map_cap > n_scheduled:
        raise MapCapError(
            f"--map_cap {map_cap} exceeds the {n_scheduled} maps debias scheduled for {stem}. "
            f"Use --map_cap {n_scheduled} or --map_cap auto."
        )

    if map_cap is not None and omission_map:
        valid = whole_cycle_caps(omission_map)
        if map_cap not in valid:
            lower = [c for c in valid if c < map_cap][-1:]
            upper = [c for c in valid if c > map_cap][:1]
            raise MapCapError(
                f"--map_cap {map_cap} cuts an omission cycle of {stem}, so some units would be "
                f"omitted fewer times than others. Use a whole number of cycles "
                f"({', '.join(map(str, lower + upper))}) or --map_cap auto."
            )

    available = n_scheduled
    if available is None:
        available = 0
        while _map_path(results_dir, stem, available).exists():
            available += 1

    cap = available if map_cap is None else map_cap
    if cap < 2:
        raise MapCapError(f"Need at least 2 maps for {stem} to estimate noise, got {cap}.")

    _check_maps_present(results_dir, stem, cap)

    if cap < available:
        print(
            f"Note: using {cap} of {available} maps for {stem}; maps {cap}-{available - 1} are "
            "ignored, so owners omitted in them have fewer omitted samples. "
            "Use --map_cap auto to use them all."
        )
    return cap


def load_ensemble(results_dir: Path, stem: str, map_cap: Optional[int]):
    """
    Loads MTZ files into a 4D numpy array
    """

    first_path = _map_path(results_dir, stem, 0)
    if not first_path.exists():
        raise FileNotFoundError("First map not found")

    _check_maps_present(results_dir, stem, map_cap)
    map_paths = [_map_path(results_dir, stem, i) for i in range(map_cap)]

    ref_map = read_mtz(str(first_path))
    ref_grid = ref_map.grid
    shape = ref_grid.shape

    ensemble_array = np.zeros((map_cap, *shape), dtype=np.float32)
    for i, p in enumerate(map_paths):
        ensemble_array[i] = read_mtz(str(p)).grid.array

    return ensemble_array, ref_grid


def save_map(array: np.ndarray, ref_grid: gemmi.FloatGrid, output_path: Path | str):
    """
    Saves MTZ files as a ccp4 map
    """

    grid = gemmi.FloatGrid(array)
    grid.set_unit_cell(ref_grid.unit_cell)
    grid.spacegroup = ref_grid.spacegroup

    ccp4_map = gemmi.Ccp4Map()
    ccp4_map.grid = grid
    ccp4_map.update_ccp4_header()
    ccp4_map.write_ccp4_map(str(output_path))


def _n_cycles(omission_map: Optional[dict], map_cap: int) -> Optional[int]:
    """
    Number of omission cycles in maps 0 to map_cap-1: how often a unit that is
    not always omitted is omitted there
    """

    n_scheduled = schedule_length(omission_map)
    if n_scheduled is None:
        return None
    counts = [sum(i < map_cap for i in ids) for ids in omission_map.values() if len(ids) < n_scheduled]
    return min(counts) if counts else None


def _site_values(data: np.ndarray, grid: gemmi.FloatGrid, site: np.ndarray, radius: float) -> np.ndarray:
    """
    Density of every map at a site: trilinear value (radius 0) or the r^2-weighted
    mean over shells up to radius (A)
    """

    radii = statistical_model.profile_radii(0.2, radius)
    weights = radii**2
    weights[0] = 0.01
    values = []
    for density in data:
        map_grid = gemmi.FloatGrid(density)
        map_grid.unit_cell = grid.unit_cell
        values.append(np.sum(statistical_model.radial_profile(map_grid, site[None], radii)[0] * weights))
    return np.array(values) / np.sum(weights)


def _unit_distances(model_path: Path, site: np.ndarray, max_dist: float, mode: str) -> dict:
    """
    Distance (A, with symmetry) from the site to the nearest atom of every unit
    that has an atom within max_dist, keyed like the omission map
    """

    st = gemmi.read_structure(str(model_path))
    ns = gemmi.NeighborSearch(st[0], st.cell, max_dist).populate()
    centre = gemmi.Position(*site)
    nearest = {}
    for mark in ns.find_atoms(centre, "\0", radius=max_dist):
        cra = mark.to_cra(st[0])
        if mode == "amino_acids":
            key = (cra.chain.name, str(cra.residue.seqid.num))
        else:
            altloc = cra.atom.altloc if cra.atom.altloc != "\x00" else ""
            key = (cra.chain.name, str(cra.residue.seqid.num), cra.atom.name, altloc)
        dist = mark.pos.dist(centre)
        nearest[key] = min(dist, nearest.get(key, dist))
    return nearest


def _write_support_pdb(rows: list, model_path: Path, mode: str, output_path: Path):
    """
    Write the model with each unit's support t in the B-factor column (0 for units not in the table)
    """

    t_of = {}
    for unit, _, t_value, _, _ in rows:
        if mode == "amino_acids":
            chain, seq, _ = ownership_logic.parse_residue_key(unit)
            t_of[(chain, seq)] = t_value
        else:
            chain, seq, _, atom_name, altloc = ownership_logic.parse_atom_key(unit)
            t_of[(chain, seq, atom_name, altloc)] = t_value

    st = gemmi.read_structure(str(model_path))
    for chain in st[0]:
        for residue in chain:
            for atom in residue:
                altloc = atom.altloc if atom.altloc != "\x00" else ""
                key = (
                    (chain.name, str(residue.seqid.num))
                    if mode == "amino_acids"
                    else (chain.name, str(residue.seqid.num), atom.name, altloc)
                )
                t_value = t_of.get(key, 0.0)
                atom.b_iso = 0.0 if np.isnan(t_value) else t_value
    st.write_pdb(str(output_path))


def _write_optional_maps(
    params: dict,
    data: np.ndarray,
    grid: gemmi.FloatGrid,
    nos: np.ndarray,
    snr: np.ndarray,
    owners: np.ndarray,
    omission_map: Optional[dict],
    paths: dict,
    out_dir: Path,
):
    """
    Write the optional ensemble-statistic maps that params switches on (all off by default).
    Returns the written maps that get reference thresholds at the null points, by name
    """

    stem = paths["stem"]
    n_maps = data.shape[0]
    n_cycles = _n_cycles(omission_map, n_maps)
    thresholded = {}

    if params["robust_maps"]:
        with eliot.start_action(action_type="quantify:robust_maps"):
            med, mad, robust_z = aggregator.robust_maps(data)
            save_map(med, grid, out_dir / f"{stem}_median.ccp4")
            save_map(mad, grid, out_dir / f"{stem}_mad.ccp4")
            save_map(robust_z, grid, out_dir / f"{stem}_robust_z.ccp4")
            thresholded["robust_z"] = robust_z

    if params["persistence_tau"] is not None:
        tau = params["persistence_tau"]
        with eliot.start_action(action_type="quantify:persistence_map", tau=tau):
            fraction, lower, upper = aggregator.persistence_map(data, tau)
            save_map(fraction, grid, out_dir / f"{stem}_persistence.ccp4")
            save_map(lower, grid, out_dir / f"{stem}_persistence_lo.ccp4")
            save_map(upper, grid, out_dir / f"{stem}_persistence_hi.ccp4")
            thresholded["persistence"] = fraction

    if params["bimodality_map"]:
        with eliot.start_action(action_type="quantify:bimodality_map"):
            thresholded["bimodality"] = aggregator.bimodality_map(data)
            save_map(thresholded["bimodality"], grid, out_dir / f"{stem}_bimodality.ccp4")

    if params["z_interval"] is not None or params["support_site"] is not None:
        if n_cycles is None:
            print(f"Skipping z_interval/support_site for {stem}: they need the omission map.")
            eliot.log_message(message_type="quantify:skipped_optional", stem=stem, reason="no_omission_map")
            return thresholded

    if params["z_interval"] == "analytic":
        with eliot.start_action(action_type="quantify:z_se_map", n_cycles=n_cycles):
            se = aggregator.analytic_se_map(snr, owners, n_maps, n_cycles)
            save_map(se, grid, out_dir / f"{stem}_z_se.ccp4")
    elif params["z_interval"] == "bootstrap":
        with eliot.start_action(
            action_type="quantify:z_bootstrap", n_cycles=n_cycles, n_boot=params["n_boot"]
        ):
            lower, upper = aggregator.cycle_bootstrap_snr(data, n_cycles, params["n_boot"], params["seed"])
            save_map(lower, grid, out_dir / f"{stem}_z_lo.ccp4")
            save_map(upper, grid, out_dir / f"{stem}_z_hi.ccp4")

    if params["support_site"] is not None:
        site = np.array(params["support_site"], dtype=float)
        with eliot.start_action(action_type="quantify:support_table", site=site.tolist()):
            values = _site_values(data, grid, site, params["support_radius"])
            nos_grid = gemmi.FloatGrid(nos)
            nos_grid.unit_cell = grid.unit_cell
            noise = float(statistical_model.radial_profile(nos_grid, site[None], np.zeros(1))[0, 0])
            mode = infer_omission_mode(omission_map)
            near = _unit_distances(paths["processed_pdb"], site, params["support_max_dist"], mode)
            distances = {}
            for unit in omission_map:
                if mode == "amino_acids":
                    key = ownership_logic.parse_residue_key(unit)[:2]
                else:
                    chain, seq, _, atom_name, altloc = ownership_logic.parse_atom_key(unit)
                    key = (chain, seq, atom_name, altloc)
                if key in near:
                    distances[unit] = near[key]
            rows = aggregator.support_table(values, omission_map, noise, distances)
            with open(out_dir / f"{stem}_support.csv", "w", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(["unit", "imprint", "t", "n_omitted", "distance"])
                writer.writerows(rows)
            if params["support_pdb"]:
                _write_support_pdb(rows, paths["processed_pdb"], mode, out_dir / f"{stem}_support.pdb")

    return thresholded


def _quantify_single(
    paths: dict, force: bool, k_factor: float, map_cap: Optional[int], params: dict
):
    """
    Run quantification for a single experiment defined by a paths dict.
    params is the quantify: section of the config
    """

    stem = paths["stem"]
    log_dir = paths["root"] / "logs" / "eliot"
    setup_eliot_logging(log_dir, stem)

    with eliot.start_action(
        action_type="quantify:run",
        stem=stem,
        k_factor=k_factor,
        map_cap=map_cap,
    ):
        start_time = time.time()

        res_ref = _map_path(paths["results_dir"], stem, 0)
        if not res_ref.exists():
            print(f"Skipping {stem}: no perturbation maps found in results directory.")
            eliot.log_message(message_type="quantify:skipped", stem=stem, reason="no_maps")
            return

        omission_map = None
        if paths["omission_json"].exists():
            omission_map = ownership_logic.load_omission_map(paths["omission_json"])
        elif k_factor != 0:
            print(f"Skipping {stem}: omission map not found.")
            eliot.log_message(message_type="quantify:skipped", stem=stem, reason="omission_json_missing")
            return

        try:
            n_scheduled = schedule_length(omission_map)
            current_map_cap = resolve_map_cap(
                paths["results_dir"], stem, map_cap, n_scheduled, omission_map
            )
        except (FileNotFoundError, MapCapError) as exc:
            print(f"Skipping {stem}: {exc}")
            eliot.log_message(
                message_type="quantify:skipped",
                stem=stem,
                reason="missing_maps" if isinstance(exc, FileNotFoundError) else "map_cap_mismatch",
                detail=str(exc),
            )
            return

        unestimated = never_omitted(omission_map, current_map_cap) if k_factor != 0 else []
        if unestimated:
            print(
                f"WARNING: with --map_cap {current_map_cap}, {len(unestimated)} of {len(omission_map)} "
                f"owners of {stem} are never omitted, so their model bias is not removed "
                "and the SNR around them is biased. Raise --map_cap or use --map_cap auto."
            )
            eliot.log_message(
                message_type="quantify:warning",
                stem=stem,
                reason="owners_never_omitted",
                n_owners=len(unestimated),
                map_cap=current_map_cap,
            )

        out_dir = paths["quantify_dir"] / f"k_{k_factor}_cap_{current_map_cap}"

        if not force and (out_dir / f"{stem}_snr.ccp4").exists():
            print(f"Results exist for {stem}. Use --force to overwrite.")
            eliot.log_message(message_type="quantify:skipped", stem=stem, reason="results_exist")
            return

        print(f"--- Quantifying {stem} (K={k_factor}, maps={current_map_cap}) ---")

        mtz = gemmi.read_mtz_file(str(res_ref))
        resolution = mtz.resolution_high()
        print(f"Resolution: {resolution:.2f} Å")

        if k_factor == 0:
            spatial_index = None
            eliot.log_message(
                message_type="quantify:params",
                resolution_angstrom=round(resolution, 3),
                omission_mode="none (k=0, plain average)",
                map_cap=current_map_cap,
                n_scheduled=n_scheduled,
            )
        else:
            mode = infer_omission_mode(omission_map)

            eliot.log_message(
                message_type="quantify:params",
                resolution_angstrom=round(resolution, 3),
                omission_mode=mode,
                map_cap=current_map_cap,
                n_scheduled=n_scheduled,
            )

            with eliot.start_action(action_type="quantify:build_spatial_index"):
                spatial_index = ownership_logic.build_spatial_index(
                    paths["processed_pdb"], omission_map, resolution, k_factor, mode
                )
            if not spatial_index:
                print("Error: Spatial index failed.")
                return

        try:
            with eliot.start_action(action_type="quantify:load_ensemble", map_cap=current_map_cap):
                data, grid = load_ensemble(paths["results_dir"], stem, current_map_cap)
        except ValueError as exc:
            print(f"Skipping {stem}: {exc}")
            eliot.log_message(
                message_type="quantify:skipped",
                stem=stem,
                reason="mtz_column_error",
                detail=str(exc),
            )
            return
        except FileNotFoundError as exc:
            print(f"Skipping {stem}: {exc}")
            eliot.log_message(
                message_type="quantify:skipped",
                stem=stem,
                reason="missing_maps",
                detail=str(exc),
            )
            return

        nx, ny, nz = data.shape[1:]
        with eliot.start_action(
            action_type="quantify:aggregate_ensemble",
            grid_shape=[nx, ny, nz],
            n_voxels=nx * ny * nz,
        ):
            sig, nos, snr, owners = aggregator.aggregate_ensemble(
                data, grid, spatial_index, with_owners=True
            )

        out_dir.mkdir(exist_ok=True, parents=True)
        save_map(sig, grid, out_dir / f"{stem}_mean.ccp4")
        save_map(nos, grid, out_dir / f"{stem}_std.ccp4")
        save_map(snr, grid, out_dir / f"{stem}_snr.ccp4")

        optional_maps = _write_optional_maps(
            params, data, grid, nos, snr, owners, omission_map, paths, out_dir
        )

        print("Running statistical modeling")

        n_draws = params["null_draws"]
        with eliot.start_action(action_type="quantify:statistical_model", n_samples=n_draws):
            null_samples, null_distances, null_points = statistical_model.sample_null_distribution(
                snr_map=str(out_dir / f"{stem}_snr.ccp4"),
                model_path=paths["original_pdb"],
                n_samples=n_draws,
                seed=params["seed"],
            )
            null_params = statistical_model.fit_null_distribution(null_samples)
            null_params["alpha"] = params["alpha"]
            null_params["n_points"] = len(null_samples)
            null_params["thresholds"] = statistical_model.null_thresholds(
                null_samples, null_distances, params["alpha"], params["shell_min"], params["shell_max"]
            )
            run_tag = f"k{k_factor}_cap{current_map_cap}"
            null_params_path = paths["metadata_dir"] / f"{stem}_null_params_{run_tag}.json"
            with open(null_params_path, "w") as fh:
                json.dump(null_params, fh, indent=2)

            # reference thresholds of the optional maps: the same map at the null points
            optional_thresholds = {}
            for name, optional_map in optional_maps.items():
                thresholds = statistical_model.map_null_thresholds(
                    optional_map, grid.unit_cell, null_points, null_distances,
                    params["alpha"], params["shell_min"], params["shell_max"],
                )
                optional_thresholds[f"threshold_{name}"] = np.array(list(thresholds.values()))
                eliot.log_message(message_type="quantify:optional_map_threshold", map=name, **thresholds)
                print(f"{name} threshold (alpha={params['alpha']}): {thresholds}")

            cell = grid.unit_cell
            np.savez(
                paths["metadata_dir"] / f"{stem}_null_points_{run_tag}.npz",
                format_version=NULL_POINTS_VERSION,
                xyz=null_points,
                snr=null_samples,
                distance=null_distances,
                seed=-1 if params["seed"] is None else params["seed"],
                n_draws=n_draws,
                radii_set="Cctbx",
                model_path=str(paths["original_pdb"]),
                waters_kept=True,
                cell=[cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma],
                grid_shape=list(grid.shape),
                **optional_thresholds,  # [pooled, shell] per optional map
            )
            eliot.log_message(
                message_type="quantify:null_thresholds",
                n_points=len(null_samples),
                **null_params["thresholds"],
            )

            p_value_map = statistical_model.fit_t_test(null_params, snr)
            save_map(np.array(p_value_map), grid, out_dir / f"{stem}_p_value.ccp4")

        elapsed_time = time.time() - start_time
        eliot.log_message(
            message_type="quantify:complete",
            stem=stem,
            output_dir=str(out_dir),
            elapsed_seconds=round(elapsed_time, 2),
        )
        print(f"Quantification results of the {stem} perturbation saved to {out_dir}")
        print(f"Total execution time: {elapsed_time:.2f} seconds")


def run_quantification(
    input_path: Path | str,
    stem: Optional[str] = None,
    force: bool = False,
    k_factor: float = 1.0,
    map_cap: Optional[int] = None,
    num_processes: int = 1,
    params: Optional[dict] = None,
):
    input_path = Path(input_path)
    if params is None:
        params = OmegaConf.to_container(load_config().quantify)

    if stem:
        paths = get_experiment_paths(input_path, stem)
        paths["stem"] = stem
        _quantify_single(paths, force, k_factor, map_cap, params)
        return

    experiments = list(find_experiments(str(input_path)))
    if not experiments:
        raise ValueError(f"No valid experiments found at {input_path}")

    if len(experiments) == 1:
        _quantify_single(experiments[0], force, k_factor, map_cap, params)
    else:
        print(
            f"Screening mode: {len(experiments)} experiments found, "
            f"using {num_processes} process(es)."
        )
        worker = partial(
            _quantify_single, force=force, k_factor=k_factor, map_cap=map_cap, params=params
        )
        with Pool(max(1, num_processes)) as pool:
            pool.map(worker, experiments)
