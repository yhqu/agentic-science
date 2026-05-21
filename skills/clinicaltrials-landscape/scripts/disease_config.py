"""Load and query disease-specific configuration YAMLs.

Configs live under disease_configs/<id>.yaml relative to the skill root.
Each config carries the mechanism taxonomy, default condition terms,
sponsor / drug normalizations, and any presentation hints used by the
plotting and reporting scripts.
"""

from __future__ import annotations

import os
import sys
from typing import Any, Dict, List, Optional

try:
    import yaml
except ImportError:
    sys.exit("Install pyyaml: pip install pyyaml")


_CONFIG_ROOT = os.path.normpath(
    os.path.join(os.path.dirname(__file__), "..", "disease_configs"))


def load_disease_config(disease_id: Optional[str]) -> Optional[Dict[str, Any]]:
    """Load a disease config YAML, or return None for generic classification.

    Args:
        disease_id: A short key like 'ibd', 'oncology'. None disables config.

    Returns:
        Parsed YAML as a dict, or None if disease_id is falsy.
    """
    if not disease_id:
        return None
    candidate = os.path.join(_CONFIG_ROOT, f"{disease_id}.yaml")
    if not os.path.exists(candidate):
        raise FileNotFoundError(
            f"Disease config not found: {candidate}. "
            f"Create disease_configs/{disease_id}.yaml or pass None for generic mode.")
    with open(candidate, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def get_default_conditions(config: Optional[Dict[str, Any]]) -> List[str]:
    """Return the default condition search terms from a config."""
    if not config:
        return []
    return list(config.get("default_conditions", []))


def get_mechanism_patterns(config: Optional[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Return the ordered mechanism rules from a config."""
    if not config:
        return []
    return list(config.get("mechanisms", []))


def get_drug_normalization(config: Optional[Dict[str, Any]]) -> Dict[str, str]:
    """Return the raw → canonical drug name lookup."""
    if not config:
        return {}
    return dict(config.get("drug_normalization", {}))


def get_mechanism_descriptions(config: Optional[Dict[str, Any]]) -> Dict[str, str]:
    """Return one-paragraph descriptions per mechanism (for the PDF report)."""
    if not config:
        return {}
    return {m["name"]: m.get("description", "")
            for m in config.get("mechanisms", []) if "name" in m}


def get_mechanism_briefs(config: Optional[Dict[str, Any]]) -> Dict[str, str]:
    """Return short one-liner briefs per mechanism."""
    if not config:
        return {}
    return {m["name"]: m.get("brief", "")
            for m in config.get("mechanisms", []) if "name" in m}


def get_mechanism_colors(config: Optional[Dict[str, Any]]) -> Dict[str, str]:
    """Return color hints per mechanism for the plotting code."""
    if not config:
        return {}
    return dict(config.get("mechanism_colors", {}))


def auto_assign_colors(mechanisms: List[str],
                       config: Optional[Dict[str, Any]] = None) -> Dict[str, str]:
    """Build a stable color mapping for a set of mechanisms.

    Uses configured colors where available and a deterministic fallback
    palette for the rest.
    """
    out: Dict[str, str] = {}
    pre = get_mechanism_colors(config) if config else {}
    palette = [
        "#E74C3C", "#3498DB", "#2ECC71", "#F39C12",
        "#9B59B6", "#1ABC9C", "#E67E22", "#34495E",
        "#16A085", "#D35400", "#7F8C8D", "#27AE60",
        "#2980B9", "#C0392B", "#8E44AD", "#F1C40F",
    ]
    next_color = 0
    for mech in sorted(set(mechanisms)):
        if mech in pre:
            out[mech] = pre[mech]
        else:
            out[mech] = palette[next_color % len(palette)]
            next_color += 1
    return out


def get_indication_categories(config: Optional[Dict[str, Any]]) -> Dict[str, List[str]]:
    """Return the indication grouping for the report (e.g. Solid / Hematologic)."""
    if not config:
        return {}
    return dict(config.get("indication_categories", {}))


def get_highlight_mechanisms(config: Optional[Dict[str, Any]]) -> List[str]:
    if not config:
        return []
    return list(config.get("highlight_mechanisms", []))


def get_highlight_sponsors(config: Optional[Dict[str, Any]]) -> List[str]:
    if not config:
        return []
    return list(config.get("highlight_sponsors", []))


def get_executive_highlights(config: Optional[Dict[str, Any]]) -> List[str]:
    if not config:
        return []
    return list(config.get("executive_highlights", []))


def get_disease_name(config: Optional[Dict[str, Any]],
                     default: str = "Clinical Trial") -> str:
    if not config:
        return default
    return str(config.get("disease_name", default))


def get_disease_short(config: Optional[Dict[str, Any]],
                      default: str = "") -> str:
    if not config:
        return default
    return str(config.get("disease_short", default))


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("disease_id", nargs="?", default="ibd")
    args = parser.parse_args()
    cfg = load_disease_config(args.disease_id)
    if cfg is None:
        print(f"No config for {args.disease_id} (generic mode)")
        return
    print(f"okay loaded config for {get_disease_name(cfg)}")
    print(f"  mechanisms:  {len(get_mechanism_patterns(cfg))}")
    print(f"  default conditions: {get_default_conditions(cfg)}")


if __name__ == "__main__":
    main()
