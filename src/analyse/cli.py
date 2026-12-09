import webbrowser
from pathlib import Path

import click
from omegaconf import OmegaConf
from common.cli_types import MAP_CAP
from common.config import load_config
from analyse.api import run_analysis
from analyse.screen_report import generate_screen_report
from analyse.site_viewer import find_site_dependence, write_site_viewer
from quantify.utils import find_experiments


@click.command(name="analyse")
@click.option(
    "--input_path",
    "-p",
    required=True,
    type=click.Path(exists=True, file_okay=False, dir_okay=True),
    help="Path to the workspace directory containing debiased and quantified run(s).",
)
@click.option(
    "--stem",
    "-s",
    default=None,
    help="Explicitly specify the experiment stem. If omitted, the stem is inferred from the processed/ directory.",
)
@click.option(
    "--map_path",
    "-m",
    default=None,
    type=click.Path(exists=True),
    help="Path to a CCP4 map to use instead of the auto-discovered SNR map"
    "If omitted, the SNR map from quantify_results/ is used.",
)
@click.option(
    "--model_path",
    default=None,
    type=click.Path(exists=True),
    help="Path to a structure file (.pdb or .cif) to score instead of the "
    "processed model from debias.",
)
@click.option(
    "--k_factor",
    "-k",
    default=1.0,
    type=float,
    show_default=True,
    help="K factor used during quantification run. Used to locate the SNR map "
    "in specific quantify_results/k_{k}_cap_{cap}/.",
)
@click.option(
    "--map_cap",
    "-c",
    default="auto",
    type=MAP_CAP,
    show_default=True,
    help="Map cap used during quantification run. Used to locate the SNR map. "
    "'auto' (or 0) picks the highest cap quantified for each structure at this k.",
)
@click.option(
    "--num_processes",
    "-n",
    default=1,
    type=int,
    show_default=True,
    help="Number of parallel worker processes for screening mode ",
)
@click.option(
    "--significance_alpha",
    "-a",
    default=0.05,
    type=float,
    show_default=True,
    help="Significance level of the atom thresholds: (1 - alpha) quantiles of the ball mean "
    "and radial contrast at the solvent null points sampled by stomp-quantify.",
)
@click.option(
    "--config",
    type=click.Path(exists=True),
    help="Path to external YAML configuration file (analyse: section).",
)
@click.option("--shell_min", type=float, help="Inner radius (A) of the non-protein threshold shell.")
@click.option("--shell_max", type=float, help="Outer radius (A) of the non-protein threshold shell.")
@click.option("--profile_step", type=float, help="Spacing (A) of the radial profile shells.")
@click.option("--profile_max", type=float, help="Largest radial profile shell (A); at least 1.6.")
@click.option("--profile_directions", type=int, help="Directions per radial profile shell.")
@click.option(
    "--site_viewer/--no_site_viewer",
    default=None,
    help="Write the site-dependence pages and their column in the screen report (default: analyse.site_viewer).",
)
def analyse_cli(input_path, stem, map_path, model_path, k_factor, map_cap,
                num_processes, significance_alpha, config, **options):
    """
    Run density-support analysis on debiased, quantified structure(s).
    For each experiment, scores every heavy atom by its ball mean and radial
    contrast in the STOMP-SNR (omission Z) map,
    and writes to analyse_results/ in each experiment directory:

    \b
        {stem}_atoms.csv      per-atom ball mean, radial contrast, threshold, passes
        {stem}_residues.csv   per-residue MUSEm aggregated scores
        {stem}_summary.json   global statistics (OPIA, counts, etc.)
        {stem}_scored.pdb     structure with MUSE scores in the B-factor column
                              (load in PyMOL and colour by b-factor to visualise)

    In screening mode (multiple experiments), an HTML summary report and
    per-experiment JSON files are also written:

    \b
        index.html                                   interactive screen report
        metadata/<stem>_screen_result.json           per-experiment results
        metadata/screen_summary_<timestamp>.json     run-level summary
    """
    overrides = [f"analyse.{key}={value}" for key, value in options.items() if value is not None]
    try:
        params = OmegaConf.to_container(load_config(config, overrides).analyse)
    except Exception as e:
        click.echo(f"Configuration Error: {e}", err=True)
        raise SystemExit(1)

    try:
        run_analysis(
            input_path=input_path,
            stem=stem,
            map_path=map_path,
            model_path=model_path,
            k_factor=k_factor,
            map_cap=map_cap,
            num_processes=num_processes,
            significance_alpha=significance_alpha,
            params=params,
        )
    except FileNotFoundError as e:
        click.echo(f"Error: {e}", err=True)
        raise SystemExit(1)
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        raise e


@click.command(name="screen-report")
@click.option(
    "--input_path",
    "-p",
    required=True,
    type=click.Path(exists=True, file_okay=False, dir_okay=True),
    help="Root directory of the STOMP screening run (the run_name/ directory).",
)
@click.option(
    "--open_browser",
    is_flag=True,
    default=False,
    help="Open index.html in the default browser after generation.",
)
@click.option(
    "--site_viewer/--no_site_viewer",
    default=None,
    help="Write the site-dependence pages and their column in the screen report (default: analyse.site_viewer).",
)
@click.option(
    "--config",
    type=click.Path(exists=True),
    help="Path to external YAML configuration file (analyse: section).",
)
def screen_report_cli(input_path, open_browser, site_viewer, config):
    """
    (Re)generate the screen-run HTML/JSON report for a completed screening analysis.

    Reads analyse_results/ from every experiment sub-directory and writes:

    \b
        index.html                                    interactive screen report
        metadata/<stem>_screen_result.json            per-experiment results
        metadata/screen_summary_<timestamp>.json      run-level summary

    The original screening project directory is inferred automatically from
    the common ancestor of input structure paths in sbatch/preprocessing_manifest.txt.
    """
    overrides = [] if site_viewer is None else [f"analyse.site_viewer={site_viewer}"]
    try:
        params = OmegaConf.to_container(load_config(config, overrides).analyse)
    except Exception as e:
        click.echo(f"Configuration Error: {e}", err=True)
        raise SystemExit(1)

    try:
        generate_screen_report(
            screening_dir=input_path,
            open_browser=open_browser,
            site_viewer=params["site_viewer"],
        )
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        raise SystemExit(1)


@click.command(name="site-viewer")
@click.option(
    "--input_path",
    "-p",
    required=True,
    type=click.Path(exists=True),
    help="A {stem}_site_dependence.json, a quantify_results/k_*_cap_* run folder, or one crystal folder.",
)
@click.option(
    "--k_factor",
    "-k",
    default=1.0,
    type=float,
    show_default=True,
    help="K factor of the quantify run, used when --input_path is a crystal folder.",
)
@click.option(
    "--map_cap",
    "-c",
    default="auto",
    type=MAP_CAP,
    show_default=True,
    help="Map cap of the quantify run, used when --input_path is a crystal folder. "
    "'auto' picks the highest cap quantified at this k.",
)
@click.option("--output", "-o", type=click.Path(), default=None, help="Page to write (default: next to the JSON).")
@click.option(
    "--open_browser/--no_open_browser",
    default=None,
    help="Open the page in the default browser (default: analyse.site_viewer_open).",
)
@click.option(
    "--config",
    type=click.Path(exists=True),
    help="Path to external YAML configuration file (analyse: section).",
)
def site_viewer_cli(input_path, k_factor, map_cap, output, open_browser, config):
    """
    Write the site-dependence page of one stomp-quantify run and open it.
    The run's JSON is embedded, so the page works from file://
    (it needs internet only for 3Dmol.js and the fonts).
    """
    overrides = [] if open_browser is None else [f"analyse.site_viewer_open={open_browser}"]
    try:
        params = OmegaConf.to_container(load_config(config, overrides).analyse)
    except Exception as e:
        click.echo(f"Configuration Error: {e}", err=True)
        raise SystemExit(1)

    path = Path(input_path).resolve()
    if path.is_file():
        found = [path]
    elif path.parent.name == "quantify_results":
        found = sorted(path.glob("*_site_dependence.json"))
    else:
        experiments = list(find_experiments(str(path)))
        if len(experiments) > 1:
            names = ", ".join(e["stem"] for e in experiments)
            click.echo(f"Error: {path} holds {len(experiments)} crystals ({names}). Point -p at one of them.", err=True)
            raise SystemExit(1)
        found = find_site_dependence(experiments[0], k_factor, map_cap) if experiments else []

    if len(found) != 1:
        detail = f": {', '.join(map(str, found))}" if found else ""
        click.echo(
            f"Error: expected one site-dependence JSON under {path}, found {len(found)}{detail}. "
            "Run stomp-quantify (with --force for existing runs), or pass the JSON or -k/-c.",
            err=True,
        )
        raise SystemExit(1)

    page = write_site_viewer(found[0], output)
    click.echo(f"Site viewer: {page}")
    if params["site_viewer_open"]:
        webbrowser.open(page.resolve().as_uri())
