import click
from omegaconf import OmegaConf
from common.cli_types import MAP_CAP
from common.config import load_config
from quantify.api import run_quantification


@click.command(name="quantify")
@click.option(
    "--input_path",
    "-p",
    required=True,
    type=click.Path(exists=True, file_okay=False, dir_okay=True),
    help="Path to the workspace directory containing debiased run(s)",
)
@click.option(
    "--stem",
    "-s",
    default=None,
    help="Explicitly specify the experiment stem.",
)
@click.option(
    "--force",
    "-f",
    is_flag=True,
    help="Force re-computation of all steps, overwriting existing results.",
)
@click.option(
    "--k_factor",
    "-k",
    default=1.0,
    type=float,
    show_default=True,
    help="Radius multiplier coefficient (K) for atom ownership.",
)
@click.option(
    "--map_cap",
    "-c",
    default="auto",
    type=MAP_CAP,
    show_default=True,
    help="Number of maps to use from the ensemble (maps 0 to N-1), applied to every structure. "
    "Must hold whole omission cycles. 'auto' uses each structure's full omission schedule.",
)
@click.option(
    "--num_processes",
    "-n",
    default=1,
    type=int,
    show_default=True,
    help="Number of parallel processes for screening mode (multiple experiments).",
)
@click.option(
    "--config",
    type=click.Path(exists=True),
    help="Path to external YAML configuration file (quantify: section).",
)
@click.option("--alpha", type=float, help="Level of the null (reference) Z thresholds.")
@click.option("--null_draws", type=int, help="Uniform draws over the cell for the null region.")
@click.option("--shell_min", type=float, help="Inner radius (A) of the null distance shell.")
@click.option("--shell_max", type=float, help="Outer radius (A) of the null distance shell.")
@click.option("--seed", type=int, help="Random seed for null sampling and the cycle bootstrap.")
@click.option(
    "--support_site",
    type=float,
    nargs=3,
    default=None,
    help="x y z (A) of a site: write the per-unit support table for it.",
)
@click.option("--support_radius", type=float, help="Average the site over a sphere of this radius (A).")
@click.option(
    "--support_max_dist", type=float, help="Rank only units with an atom within this distance (A) of the site."
)
@click.option("--support_pdb", is_flag=True, default=None, help="Also write the model with support t in the B column.")
@click.option(
    "--persistence_tau",
    type=float,
    help="Write the persistence map at this sigma level (1.0 = the 1 sigma contour of each map).",
)
@click.option("--bimodality_map", is_flag=True, default=None, help="Write the Sarle bimodality map.")
@click.option("--robust_maps", is_flag=True, default=None, help="Write median / MAD / robust Z maps.")
@click.option(
    "--z_interval",
    type=click.Choice(["analytic", "bootstrap"]),
    help="Write an analytic SE map of Z, or Z interval maps by cycle bootstrap.",
)
@click.option("--n_boot", type=int, help="Number of cycle-bootstrap resamples.")
@click.option(
    "--site_dependence/--no_site_dependence",
    default=None,
    help="Write the site-dependence table (CSV and JSON) for every non-polymer site. On by default.",
)
@click.option("--additives", help="Comma-separated residue names classed as additives, e.g. PEG,EDO,GOL.")
def quantify_cli(input_path, stem, force, k_factor, map_cap, num_processes, config, **options):
    """
    Quantify Omission Ensembles
    """

    overrides = []
    for key, value in options.items():
        if value is None:
            continue
        if key == "support_site":
            value = f"[{','.join(map(str, value))}]"
        if key == "additives":
            value = f"[{value}]"
        overrides.append(f"quantify.{key}={value}")

    try:
        params = OmegaConf.to_container(load_config(config, overrides).quantify)
    except Exception as e:
        click.echo(f"Configuration Error: {e}", err=True)
        raise SystemExit(1)

    try:
        run_quantification(input_path, stem, force, k_factor, map_cap, num_processes, params)
    except Exception as e:
        click.echo(f"Error: {e}")
        raise e
