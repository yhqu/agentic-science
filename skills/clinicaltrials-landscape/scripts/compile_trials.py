"""Compile classified trials into a flat DataFrame and write CSVs.

Adds the derived columns documented in references/output-schema.md:
sponsor normalization, geography, study design category, arm features,
enrollment quality, eligibility numerics, and biosimilar flag.
"""

from __future__ import annotations

import os
import re
import sys
from typing import Any, Dict, List, Optional

try:
    import pandas as pd
    import numpy as np
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")


SPONSOR_NORMALIZATION: Dict[str, str] = {
    # Pharma parents — extend as new variants appear in the registry
    "Millennium Pharmaceuticals": "Takeda",
    "Takeda Pharmaceuticals":      "Takeda",
    "Janssen Research & Development, LLC": "Johnson & Johnson",
    "Janssen Biotech, Inc.":      "Johnson & Johnson",
    "Janssen Pharmaceuticals":    "Johnson & Johnson",
    "Janssen-Cilag International NV": "Johnson & Johnson",
    "Bristol-Myers Squibb":       "Bristol-Myers Squibb",
    "Celgene":                    "Bristol-Myers Squibb",
    "Pfizer Inc.":                "Pfizer",
    "AbbVie Inc.":                "AbbVie",
    "Eli Lilly and Company":      "Eli Lilly",
    "Merck Sharp & Dohme Corp.":  "Merck",
    "Merck Sharp & Dohme LLC":    "Merck",
    "Sanofi-Aventis Recherche & Développement": "Sanofi",
    "Genentech, Inc.":            "Roche",
    "F. Hoffmann-La Roche Ltd.":  "Roche",
    "Hoffmann-La Roche":          "Roche",
}


REGION_MAP: Dict[str, str] = {
    # Coarse continent / region mapping for the geography panel
    "United States": "North America", "Canada": "North America", "Mexico": "North America",
    "United Kingdom": "Europe", "Germany": "Europe", "France": "Europe",
    "Italy": "Europe", "Spain": "Europe", "Netherlands": "Europe",
    "Belgium": "Europe", "Sweden": "Europe", "Switzerland": "Europe",
    "Denmark": "Europe", "Norway": "Europe", "Poland": "Europe",
    "Austria": "Europe", "Czechia": "Europe", "Hungary": "Europe",
    "Japan": "Asia", "China": "Asia", "Korea, Republic of": "Asia",
    "Republic of Korea": "Asia", "Taiwan": "Asia", "Australia": "Oceania",
    "New Zealand": "Oceania", "Brazil": "South America",
    "Argentina": "South America", "South Africa": "Africa",
    "Israel": "Middle East", "United Arab Emirates": "Middle East",
}


def compile_trials(classified_trials: List[Dict[str, Any]],
                   output_dir: str = "landscape_results") -> pd.DataFrame:
    """Flatten classified trial dicts into a DataFrame and write CSV summaries.

    Args:
        classified_trials: output of `classify_mechanisms.classify_all`.
        output_dir: where to write the CSVs.

    Returns:
        The compiled DataFrame.
    """
    os.makedirs(output_dir, exist_ok=True)

    rows: List[Dict[str, Any]] = []
    for trial in classified_trials:
        interventions = trial.get("interventions", [])
        arms = trial.get("arms", [])
        rows.append({
            "nct_id":              trial.get("nct_id", ""),
            "brief_title":         trial.get("brief_title", ""),
            "official_title":      trial.get("official_title", ""),
            "lead_sponsor":        trial.get("lead_sponsor", ""),
            "sponsor_normalized":  _normalize_sponsor(trial.get("lead_sponsor", "")),
            "sponsor_class":       trial.get("sponsor_class", ""),
            "is_industry":         trial.get("sponsor_class") == "INDUSTRY",
            "mechanism":           trial.get("mechanism", "Unclassified"),
            "drug_names_str":      "; ".join(trial.get("drug_names", [])),
            "drug_names_normalized_str": "; ".join(
                trial.get("drug_names_normalized", [])),
            "phase_normalized":    trial.get("phase_normalized", "N/A"),
            "phase_numeric":       _phase_to_numeric(trial.get("phase_normalized", "N/A")),
            "overall_status":      trial.get("overall_status", ""),
            "conditions_str":      "; ".join(trial.get("conditions", [])),
            "enrollment":          trial.get("enrollment"),
            "start_date":          trial.get("start_date", ""),
            "start_year":          _extract_year(trial.get("start_date", "")),
            "completion_date":     trial.get("completion_date", ""),
            "study_type":          trial.get("study_type", ""),
            "is_pharmacological":  trial.get("study_type") == "INTERVENTIONAL"
                                    and trial.get("mechanism", "Unclassified") != "Unclassified",
            "countries_str":       "; ".join(trial.get("countries", [])),
            "n_countries":         len(trial.get("countries", [])),
            "regions_str":         "; ".join(
                sorted({_get_region(c) for c in trial.get("countries", [])
                         if _get_region(c)})),
            "allocation":          trial.get("allocation", ""),
            "masking":             trial.get("masking", ""),
            "intervention_model":  trial.get("intervention_model", ""),
            "study_design_category": _classify_study_design(
                trial.get("allocation", ""), trial.get("masking", ""),
                trial.get("intervention_model", ""),
                trial.get("study_type", "")),
            **_detect_arm_features(arms, interventions),
            "primary_endpoint":    (trial.get("primary_outcomes", [{}])[0].get("measure", "")
                                     if trial.get("primary_outcomes") else ""),
            "endpoint_timeframe":  (trial.get("primary_outcomes", [{}])[0].get("timeFrame", "")
                                     if trial.get("primary_outcomes") else ""),
            "min_age":             trial.get("min_age", ""),
            "max_age":             trial.get("max_age", ""),
            "min_age_years":       _parse_age_years(trial.get("min_age", "")),
            "max_age_years":       _parse_age_years(trial.get("max_age", "")),
            "sex":                 trial.get("sex", ""),
            "is_pediatric":        _is_pediatric(trial.get("min_age", ""),
                                                  trial.get("max_age", "")),
            "is_fda_regulated_drug": trial.get("is_fda_regulated_drug"),
            "has_dmc":             trial.get("has_dmc"),
            "collaborators_str":   "; ".join(c.get("name", "")
                                              for c in trial.get("collaborators", [])),
            "is_biosimilar":       trial.get("is_biosimilar", False),
        })
    df = pd.DataFrame(rows)
    df = _clean_enrollment(df)

    out_main = os.path.join(output_dir, "trials_all.csv")
    df.to_csv(out_main, index=False)
    print(f"okay wrote {out_main}: {len(df)} trials, {df.shape[1]} columns")

    mech_phase = pd.crosstab(df["mechanism"], df["phase_normalized"]).copy()
    mech_phase["Total"] = mech_phase.sum(axis=1)
    mech_phase = mech_phase.sort_values("Total", ascending=False)
    mech_phase.to_csv(os.path.join(output_dir, "trials_by_mechanism.csv"))

    sponsor_summary = (df.groupby("sponsor_normalized")
                          .agg(trials=("nct_id", "count"),
                               mechanisms=("mechanism", "nunique"),
                               industry=("is_industry", "max"))
                          .sort_values("trials", ascending=False))
    sponsor_summary.to_csv(os.path.join(output_dir, "trials_by_sponsor.csv"))

    print("okay Trial data compiled successfully!")
    return df


# ---------- helpers ----------

def _normalize_sponsor(name: str) -> str:
    if not name:
        return ""
    for raw, canon in SPONSOR_NORMALIZATION.items():
        if raw.lower() in name.lower():
            return canon
    return name


def _get_region(country: str) -> str:
    return REGION_MAP.get(country, "Other" if country else "")


def _parse_age_years(age_str: str) -> Optional[float]:
    if not age_str:
        return None
    match = re.match(r"\s*(\d+(?:\.\d+)?)\s*(year|month|week|day)s?",
                     age_str.lower())
    if not match:
        return None
    value = float(match.group(1))
    unit = match.group(2)
    return {"year": value,
            "month": value / 12,
            "week": value / 52,
            "day": value / 365}.get(unit, value)


def _classify_study_design(allocation: str,
                           masking: str,
                           intervention_model: str,
                           study_type: str) -> str:
    if (study_type or "").upper() == "OBSERVATIONAL":
        return "Observational"
    if allocation == "RANDOMIZED" and masking in {"DOUBLE", "TRIPLE", "QUADRUPLE"}:
        return "RCT Double-Blind"
    if allocation == "RANDOMIZED":
        return "RCT Open-Label"
    if intervention_model == "SINGLE_GROUP":
        return "Single-Arm"
    if allocation == "NON_RANDOMIZED":
        return "Non-Randomized"
    return "Other"


def _detect_arm_features(arms: List[Dict[str, Any]],
                         interventions: List[Dict[str, Any]]) -> Dict[str, Any]:
    has_placebo = any("placebo" in (arm.get("label", "") + arm.get("type", "")).lower()
                       for arm in arms)
    has_active = any("ACTIVE_COMPARATOR" == (arm.get("type") or "").upper()
                      for arm in arms)
    has_experimental = any("EXPERIMENTAL" == (arm.get("type") or "").upper()
                            for arm in arms)
    return {
        "has_placebo_arm":     has_placebo,
        "has_active_comparator": has_active,
        "is_head_to_head":     has_active and has_experimental,
        "n_arms":              len(arms),
        "is_combination":      sum(1 for intv in interventions
                                    if intv.get("type", "").upper() == "DRUG") >= 2,
    }


def _clean_enrollment(df: pd.DataFrame) -> pd.DataFrame:
    df["enrollment"] = pd.to_numeric(df["enrollment"], errors="coerce")
    df["enrollment_outlier"] = df["enrollment"] > 50_000
    df["enrollment_clean"] = df["enrollment"].where(~df["enrollment_outlier"])
    return df


def _phase_to_numeric(phase: str) -> Optional[float]:
    return {"Phase 1": 1.0, "Phase 1/2": 1.5, "Phase 2": 2.0,
            "Phase 2/3": 2.5, "Phase 3": 3.0, "Phase 4": 4.0,
            "N/A": np.nan}.get(phase, np.nan)


def _extract_year(date_str: str) -> Optional[int]:
    if not date_str:
        return None
    match = re.match(r"(\d{4})", date_str)
    return int(match.group(1)) if match else None


def _is_pediatric(min_age: str, max_age: str) -> bool:
    min_y = _parse_age_years(min_age)
    max_y = _parse_age_years(max_age)
    if min_y is not None and min_y < 18:
        return True
    if max_y is not None and max_y < 18:
        return True
    return False


def main() -> None:
    print("compile_trials is a library module — import it from Python.")


if __name__ == "__main__":
    main()
