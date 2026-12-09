from pathlib import Path
from typing import List, Optional, Union

from hydra import compose, initialize_config_module
from hydra.core.global_hydra import GlobalHydra
from omegaconf import DictConfig, OmegaConf


def load_config(
    config_path: Optional[Union[str, Path]] = None,
    overrides: Optional[List[str]] = None,
) -> DictConfig:
    """
    Load the STOMP config: overrides -> external file -> internal defaults

    Args:
        config_path: Path to an external YAML file.
        overrides: List of dot-notation overrides (e.g. ["quantify.alpha=0.01"]).

    Returns:
        The merged config with every section of src/conf/config.yaml.
    """
    GlobalHydra.instance().clear()

    with initialize_config_module(
        version_base=None,
        config_module="conf",
    ):
        cfg = compose(config_name="config", overrides=overrides)

    if config_path:
        print(f"Loading Provided config: {config_path}")
        user_cfg = OmegaConf.load(config_path)
        cfg = OmegaConf.merge(cfg, user_cfg)

    if overrides:
        override_cfg = OmegaConf.from_dotlist(overrides)
        cfg = OmegaConf.merge(cfg, override_cfg)

    return cfg
