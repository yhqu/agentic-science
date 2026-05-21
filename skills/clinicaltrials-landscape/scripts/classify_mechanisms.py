"""Classify trial interventions into mechanism-of-action classes.

`classify_mechanism` walks an ordered list of mechanism rules (loaded from a
disease config) and returns the first match. `classify_all` runs the classifier
over a full batch of trials and adds three columns: `mechanism`,
`drug_names`, `phase_normalized`.
"""

from __future__ import annotations

import re
import sys
from typing import Any, Dict, List, Optional

try:
    from .disease_config import (get_drug_normalization,
                                  get_mechanism_patterns)
except ImportError:
    from disease_config import (get_drug_normalization,
                                 get_mechanism_patterns)


_RULES: List[Dict[str, Any]] = []
_DRUG_NORM: Dict[str, str] = {}


def configure(config: Optional[Dict[str, Any]]) -> None:
    """Reload mechanism rules and drug normalizations from a disease config."""
    global _RULES, _DRUG_NORM
    _RULES = list(get_mechanism_patterns(config) or [])
    _DRUG_NORM = {k.lower(): v for k, v in (get_drug_normalization(config) or {}).items()}


def classify_mechanism(interventions: List[Dict[str, Any]],
                       brief_title: str = "",
                       official_title: str = "") -> str:
    """Return the mechanism class for a single trial.

    Args:
        interventions: list of {type, name, description} dicts.
        brief_title: brief title (used by some keyword rules).
        official_title: official title (also searched by keyword rules).

    Returns:
        One of the mechanism names from the config, or one of the generic
        fallbacks (Other Biologic, Small Molecule (Other), Non-pharmacological,
        Unclassified).
    """
    if not interventions:
        return "Unclassified"

    hay_drugs = [(intv.get("name") or "").lower() for intv in interventions]
    hay_descs = [(intv.get("description") or "").lower() for intv in interventions]
    hay_titles = [(brief_title or "").lower(), (official_title or "").lower()]

    if _is_biosimilar(interventions, brief_title, official_title):
        # Biosimilars still inherit their parent mechanism (anti-TNF)
        pass

    for rule in _RULES:
        if _matches_rule(rule, hay_drugs, hay_descs, hay_titles):
            return rule.get("name", "Unclassified")

    types = {(intv.get("type") or "").upper() for intv in interventions}
    if "BIOLOGICAL" in types:
        return "Other Biologic"
    if "DRUG" in types:
        return "Small Molecule (Other)"
    if any(t in types for t in {"DEVICE", "BEHAVIORAL", "PROCEDURE",
                                "DIETARY_SUPPLEMENT", "RADIATION", "OTHER"}):
        return "Non-pharmacological"
    return "Unclassified"


def classify_all(raw_trials: List[Dict[str, Any]],
                 config: Optional[Dict[str, Any]] = None) -> List[Dict[str, Any]]:
    """Add `mechanism`, `drug_names`, and `phase_normalized` to every trial.

    Args:
        raw_trials: output of query_clinicaltrials.query_trials.
        config: disease config (optional). When None, generic fallbacks apply.

    Returns:
        New list (each trial dict is enriched in place).
    """
    configure(config)
    enriched: List[Dict[str, Any]] = []
    for trial in raw_trials:
        out = dict(trial)
        out["mechanism"] = classify_mechanism(
            trial.get("interventions", []),
            brief_title=trial.get("brief_title", ""),
            official_title=trial.get("official_title", ""),
        )
        drug_names = []
        for intv in trial.get("interventions", []):
            raw = intv.get("name") or ""
            if not raw:
                continue
            drug_names.append(_normalize_drug_name(raw))
        out["drug_names"] = drug_names
        out["drug_names_normalized"] = [_DRUG_NORM.get(d.lower(), d)
                                          for d in drug_names]
        out["phase_normalized"] = _normalize_phase(trial.get("phases", []))
        out["is_biosimilar"] = _is_biosimilar(
            trial.get("interventions", []),
            brief_title=trial.get("brief_title", ""),
            official_title=trial.get("official_title", ""),
        )
        enriched.append(out)

    n_classified = sum(1 for t in enriched if t["mechanism"] not in {"Unclassified"})
    print(f"okay classified {n_classified}/{len(enriched)} trials")
    return enriched


def _matches_rule(rule: Dict[str, Any],
                  drugs: List[str],
                  descs: List[str],
                  titles: List[str]) -> bool:
    drug_names = [d.lower() for d in rule.get("drug_names", [])]
    keywords   = [k.lower() for k in rule.get("keywords", [])]
    if drug_names:
        for needle in drug_names:
            for hay in drugs:
                if needle in hay:
                    return True
    if keywords:
        for needle in keywords:
            if any(needle in t for t in titles):
                return True
            if any(needle in d for d in descs):
                return True
    return False


def _normalize_drug_name(name: str) -> str:
    cleaned = re.sub(r"\s*\([^)]*\)", "", name).strip()
    return cleaned.title() if cleaned.islower() else cleaned


def _is_biosimilar(interventions: List[Dict[str, Any]],
                   brief_title: str = "",
                   official_title: str = "") -> bool:
    text = " ".join([
        brief_title, official_title,
        " ".join(i.get("name", "") for i in interventions),
        " ".join(i.get("description", "") for i in interventions),
    ]).lower()
    return ("biosimilar" in text) or bool(
        re.search(r"\b(ct-?p13|sb2|abp\s?\d+|gp\s?2017|pf\s?06410293)\b", text))


def _normalize_phase(phases_list: List[str]) -> str:
    if not phases_list:
        return "N/A"
    canon = {"EARLY_PHASE1": "Phase 1", "PHASE1": "Phase 1",
             "PHASE2": "Phase 2", "PHASE3": "Phase 3", "PHASE4": "Phase 4",
             "NA": "N/A"}
    mapped = sorted({canon.get(p, p) for p in phases_list})
    if mapped == ["Phase 1", "Phase 2"]:
        return "Phase 1/2"
    if mapped == ["Phase 2", "Phase 3"]:
        return "Phase 2/3"
    return mapped[0]


def main() -> None:
    print("classify_mechanisms is a library module — import it from Python.")


if __name__ == "__main__":
    main()
