from __future__ import annotations

from importlib.resources import files
from pathlib import Path
from typing import List, Optional

_PLACEHOLDER = "/*SITE_DATA*/"


def find_site_dependence(
    paths: dict, k_factor: Optional[float] = None, map_cap: Optional[int] = None
) -> List[Path]:
    """
    The {stem}_site_dependence.json files under quantify_dir. With k_factor, only that k,
    and only the highest cap when map_cap is None (the rule of api._resolve_map_path)

    Args:
        paths: Experiment paths, with stem and quantify_dir.
        k_factor: Keep only runs with this k; None keeps every run.
        map_cap: Keep only this cap; None picks the highest (with k_factor given).

    Returns:
        Sorted JSON paths.
    """

    from analyse.api import _RUN_DIR_RE, _parse_k_cap, _same_k  # analyse.api imports the screen report

    qdir = Path(paths["quantify_dir"])
    if not qdir.exists():
        return []
    found = {}
    for json_path in sorted(qdir.glob(f"*/{paths['stem']}_site_dependence.json")):
        parsed = _parse_k_cap(json_path.parent.name, _RUN_DIR_RE)
        if parsed is None:
            continue
        if k_factor is not None and not _same_k(parsed[0], k_factor):
            continue
        if map_cap is not None and parsed[1] != map_cap:
            continue
        found[json_path] = parsed[1]
    if k_factor is not None and map_cap is None and found:
        best = max(found.values())
        found = {p: cap for p, cap in found.items() if cap == best}
    return sorted(found)


def write_site_viewer(json_path: Path | str, html_path: Optional[Path | str] = None) -> Path:
    """
    Write the site viewer page with the run's JSON embedded, so it opens from file://

    Args:
        json_path: A {stem}_site_dependence.json from stomp-quantify.
        html_path: Page to write; defaults to {json stem}.html next to the JSON.

    Returns:
        Path of the written page.
    """

    json_path = Path(json_path)
    html_path = Path(html_path) if html_path else json_path.with_suffix(".html")
    template = (files("analyse") / "site_viewer.html").read_text(encoding="utf-8")
    # "</" would end the <script> element early; "<\/" is the same JSON string
    data = json_path.read_text(encoding="utf-8").replace("</", "<\\/")
    html_path.parent.mkdir(parents=True, exist_ok=True)
    html_path.write_text(template.replace(_PLACEHOLDER, data, 1), encoding="utf-8")
    return html_path
