"""Build the markdown landscape report (24 sections).

This is the markdown counterpart of generate_pdf_report.py. Both consume the
same compiled DataFrame and the same disease config.
"""

from __future__ import annotations

import datetime as dt
import os
import sys
from typing import Any, Dict, Optional

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas: pip install pandas")

try:
    from .disease_config import (get_disease_name, get_disease_short,
                                  get_executive_highlights,
                                  get_highlight_mechanisms,
                                  get_highlight_sponsors,
                                  get_indication_categories,
                                  get_mechanism_briefs)
except ImportError:
    from disease_config import (get_disease_name, get_disease_short,
                                 get_executive_highlights,
                                 get_highlight_mechanisms,
                                 get_highlight_sponsors,
                                 get_indication_categories,
                                 get_mechanism_briefs)


def generate_markdown_report(trials_df: pd.DataFrame,
                             parameters: Dict[str, Any],
                             output_dir: str = "landscape_results",
                             config: Optional[Dict[str, Any]] = None) -> str:
    """Write landscape_report.md to output_dir and return the path."""
    os.makedirs(output_dir, exist_ok=True)
    disease_name = get_disease_name(config, "Clinical Trial")
    disease_short = get_disease_short(config, "")

    lines = []
    lines.extend(_section_title(disease_name, disease_short, trials_df))
    lines.extend(_section_executive_summary(trials_df, config))
    lines.extend(_section_overview_figure())
    lines.extend(_section_mech_phase_table(trials_df))
    lines.extend(_section_indication_breakdown(trials_df, config))
    lines.extend(_section_mechanism_deepdives(trials_df, config))
    lines.extend(_section_late_stage(trials_df))
    lines.extend(_section_upcoming_readouts(trials_df))
    lines.extend(_section_highlight_mechanisms(trials_df, config))
    lines.extend(_section_sponsor_landscape(trials_df))
    lines.extend(_section_company_portfolio(trials_df))
    lines.extend(_section_industry_vs_academic(trials_df))
    lines.extend(_section_highlight_sponsors(trials_df, config))
    lines.extend(_section_enrollment_signals(trials_df))
    lines.extend(_section_geography(trials_df))
    lines.extend(_section_design(trials_df))
    lines.extend(_section_phase_funnel(trials_df))
    lines.extend(_section_phase3_endpoints(trials_df))
    lines.extend(_section_combinations(trials_df))
    lines.extend(_section_patient_population(trials_df))
    lines.extend(_section_arms(trials_df))
    lines.extend(_section_biosimilars(trials_df))
    lines.extend(_section_whitespace(trials_df))
    lines.extend(_section_regulatory(trials_df))
    lines.extend(_section_data_notes(parameters))

    md_path = os.path.join(output_dir, "landscape_report.md")
    with open(md_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    return md_path


# ---------- section builders ----------

def _section_title(disease_name: str, disease_short: str,
                   df: pd.DataFrame) -> list:
    head = f"{disease_name} Clinical Trial Landscape"
    if disease_short:
        head += f" ({disease_short})"
    return [
        f"# {head}",
        "",
        f"*Generated {dt.date.today().isoformat()}* — "
        f"{len(df)} trials, {df['mechanism'].nunique()} mechanism classes, "
        f"{df['sponsor_normalized'].nunique()} sponsors.",
        "",
    ]


def _section_executive_summary(df: pd.DataFrame,
                                config: Optional[Dict[str, Any]]) -> list:
    out = ["## 1. Executive summary", ""]
    out.append(f"- Total trials: **{len(df)}**")
    out.append(f"- Distinct mechanisms: **{df['mechanism'].nunique()}**")
    out.append(f"- Distinct sponsors: **{df['sponsor_normalized'].nunique()}**")
    out.append(f"- Industry-sponsored: **{int(df['is_industry'].sum())}** "
                f"({100 * df['is_industry'].mean():.0f}%)")
    out.append(f"- Combination therapies: **{int(df['is_combination'].sum())}**")
    out.append(f"- Biosimilar trials: **{int(df['is_biosimilar'].sum())}**")
    out.append("")
    for note in get_executive_highlights(config):
        out.append(f"- {note}")
    out.append("")
    return out


def _section_overview_figure() -> list:
    return [
        "## 2. Landscape overview",
        "",
        "![Landscape overview](landscape_overview.png)",
        "",
    ]


def _section_mech_phase_table(df: pd.DataFrame) -> list:
    pivot = pd.crosstab(df["mechanism"], df["phase_normalized"])
    pivot["Total"] = pivot.sum(axis=1)
    pivot = pivot.sort_values("Total", ascending=False).head(20)
    out = ["## 3. Mechanism × phase distribution", "",
           "| Mechanism | " + " | ".join(pivot.columns.tolist()) + " |",
           "|" + "---|" * (len(pivot.columns) + 1)]
    for mech, row in pivot.iterrows():
        out.append(f"| {mech} | " + " | ".join(str(int(v)) for v in row) + " |")
    out.append("")
    return out


def _section_indication_breakdown(df: pd.DataFrame,
                                   config: Optional[Dict[str, Any]]) -> list:
    cats = get_indication_categories(config)
    if not cats:
        return ["## 4. Indication breakdown", "",
                 "_No indication categories defined in config._", ""]
    out = ["## 4. Indication breakdown", ""]
    for cat, keywords in cats.items():
        mask = df["conditions_str"].str.lower().apply(
            lambda txt: any(k.lower() in txt for k in keywords))
        out.append(f"- **{cat}**: {int(mask.sum())} trials")
    out.append("")
    return out


def _section_mechanism_deepdives(df: pd.DataFrame,
                                  config: Optional[Dict[str, Any]]) -> list:
    briefs = get_mechanism_briefs(config) if config else {}
    out = ["## 5. Mechanism deep-dives", ""]
    top = df["mechanism"].value_counts().head(8).index
    for mech in top:
        sub = df[df["mechanism"] == mech]
        out.append(f"### {mech} ({len(sub)} trials)")
        if briefs.get(mech):
            out.append("")
            out.append(briefs[mech])
        out.append("")
        out.append(f"- Sponsors: {', '.join(sub['sponsor_normalized'].value_counts().head(5).index)}")
        out.append(f"- Phase distribution: "
                    f"{dict(sub['phase_normalized'].value_counts())}")
        out.append("")
    return out


def _section_late_stage(df: pd.DataFrame) -> list:
    p3 = df[df["phase_normalized"].isin(["Phase 3", "Phase 2/3"])]
    return ["## 6. Late-stage pipeline (Phase 3)", "",
             f"- {len(p3)} late-stage trials",
             f"- Top mechanisms: "
             f"{', '.join(p3['mechanism'].value_counts().head(5).index.tolist())}",
             ""]


def _section_upcoming_readouts(df: pd.DataFrame) -> list:
    sub = df.dropna(subset=["completion_date"]).copy()
    sub["year"] = sub["completion_date"].str.extract(r"(\d{4})")
    sub = sub.dropna(subset=["year"])
    if sub.empty:
        return ["## 7. Upcoming readouts", "", "_No completion dates available._", ""]
    counts = sub["year"].value_counts().sort_index().head(10)
    out = ["## 7. Upcoming readouts", "", "| Year | Trials |", "|---|---|"]
    for year, count in counts.items():
        out.append(f"| {year} | {count} |")
    out.append("")
    return out


def _section_highlight_mechanisms(df: pd.DataFrame,
                                    config: Optional[Dict[str, Any]]) -> list:
    highlights = get_highlight_mechanisms(config)
    if not highlights:
        return []
    out = ["## 8. Highlighted mechanisms", ""]
    for mech in highlights:
        sub = df[df["mechanism"] == mech]
        out.append(f"### {mech} — {len(sub)} trials")
        out.append("")
        if sub.empty:
            out.append("_No active trials._")
            out.append("")
            continue
        for _, row in sub.head(8).iterrows():
            out.append(f"- {row['nct_id']}: {row['brief_title']} "
                        f"({row['phase_normalized']}, {row['sponsor_normalized']})")
        out.append("")
    return out


def _section_sponsor_landscape(df: pd.DataFrame) -> list:
    top = df["sponsor_normalized"].value_counts().head(20)
    out = ["## 9. Sponsor competitive landscape", "",
           "| Sponsor | Trials |", "|---|---|"]
    for sponsor, count in top.items():
        out.append(f"| {sponsor or '(unknown)'} | {count} |")
    out.append("")
    return out


def _section_company_portfolio(df: pd.DataFrame) -> list:
    industry = df[df["is_industry"]].copy()
    if industry.empty:
        return ["## 10. Company portfolio", "", "_No industry trials in the cohort._", ""]
    portfolio = (industry.groupby("sponsor_normalized")
                          .agg(trials=("nct_id", "count"),
                                mechanisms=("mechanism", "nunique"))
                          .sort_values("trials", ascending=False)
                          .head(10))
    out = ["## 10. Company portfolio", "",
           "| Sponsor | Trials | Mechanisms |", "|---|---|---|"]
    for sponsor, row in portfolio.iterrows():
        out.append(f"| {sponsor} | {row['trials']} | {row['mechanisms']} |")
    out.append("")
    return out


def _section_industry_vs_academic(df: pd.DataFrame) -> list:
    counts = df["sponsor_class"].value_counts()
    return ["## 11. Industry vs academic", "",
             "| Class | Trials |", "|---|---|"] + \
           [f"| {cls or '(none)'} | {count} |" for cls, count in counts.items()] + [""]


def _section_highlight_sponsors(df: pd.DataFrame,
                                  config: Optional[Dict[str, Any]]) -> list:
    highlights = get_highlight_sponsors(config)
    if not highlights:
        return []
    out = ["## 12. Highlighted sponsors", ""]
    for sponsor in highlights:
        sub = df[df["sponsor_normalized"].str.contains(sponsor, case=False, na=False)]
        out.append(f"### {sponsor} — {len(sub)} trials")
        if not sub.empty:
            out.append(f"  - Mechanisms: {', '.join(sub['mechanism'].value_counts().head(4).index)}")
        out.append("")
    return out


def _section_enrollment_signals(df: pd.DataFrame) -> list:
    clean = df.dropna(subset=["enrollment_clean"])
    if clean.empty:
        return ["## 13. Enrollment signals", "", "_No enrollment data._", ""]
    summary = clean["enrollment_clean"].describe(
        percentiles=[0.25, 0.5, 0.75, 0.95]).round(0)
    out = ["## 13. Enrollment signals", "",
           f"- Trials with enrollment data: {len(clean)}",
           f"- Median enrollment: {int(summary['50%'])}",
           f"- 95th percentile: {int(summary['95%'])}",
           f"- Outliers (>50K): {int(df['enrollment_outlier'].sum())}", ""]
    return out


def _section_geography(df: pd.DataFrame) -> list:
    explode = (df["countries_str"].str.split("; ").explode().dropna()
                  .replace("", None).dropna())
    if explode.empty:
        return ["## 14. Geographic landscape", "", "_No country data._", ""]
    top = explode.value_counts().head(10)
    out = ["## 14. Geographic landscape", "", "| Country | Trials |", "|---|---|"]
    for country, count in top.items():
        out.append(f"| {country} | {count} |")
    out.append("")
    return out


def _section_design(df: pd.DataFrame) -> list:
    counts = df["study_design_category"].value_counts()
    out = ["## 15. Study design", "", "| Design | Trials |", "|---|---|"]
    for design, count in counts.items():
        out.append(f"| {design or '(unknown)'} | {count} |")
    out.append("")
    return out


def _section_phase_funnel(df: pd.DataFrame) -> list:
    order = ["Phase 1", "Phase 1/2", "Phase 2", "Phase 2/3", "Phase 3", "Phase 4"]
    counts = df["phase_normalized"].value_counts().reindex(order, fill_value=0)
    out = ["## 16. Phase transition funnel", "", "| Phase | Trials |", "|---|---|"]
    for phase, count in counts.items():
        out.append(f"| {phase} | {count} |")
    out.append("")
    return out


def _section_phase3_endpoints(df: pd.DataFrame) -> list:
    p3 = df[df["phase_normalized"].isin(["Phase 3", "Phase 2/3"])]
    if p3.empty:
        return ["## 17. Phase 3 endpoint comparison", "", "_No Phase 3 trials._", ""]
    sample = p3.dropna(subset=["primary_endpoint"]).head(15)
    out = ["## 17. Phase 3 endpoint comparison", "",
           "| NCT | Endpoint | Timeframe |", "|---|---|---|"]
    for _, row in sample.iterrows():
        out.append(f"| {row['nct_id']} | {row['primary_endpoint'][:80]} | "
                    f"{row['endpoint_timeframe']} |")
    out.append("")
    return out


def _section_combinations(df: pd.DataFrame) -> list:
    sub = df[df["is_combination"]]
    return ["## 18. Combination therapies", "",
             f"- {len(sub)} combination-therapy trials",
             f"- Top mechanisms: "
             f"{', '.join(sub['mechanism'].value_counts().head(5).index.tolist())}",
             ""]


def _section_patient_population(df: pd.DataFrame) -> list:
    return ["## 19. Patient population", "",
             f"- Pediatric trials: {int(df['is_pediatric'].sum())}",
             f"- Adult-only: {int((~df['is_pediatric']).sum())}",
             f"- All-sex trials: {int((df['sex'] == 'ALL').sum())}", ""]


def _section_arms(df: pd.DataFrame) -> list:
    return ["## 20. Trial arms and comparators", "",
             f"- Placebo arm present: {int(df['has_placebo_arm'].sum())}",
             f"- Active comparator: {int(df['has_active_comparator'].sum())}",
             f"- Head-to-head: {int(df['is_head_to_head'].sum())}",
             f"- Mean arms per trial: {df['n_arms'].mean():.1f}", ""]


def _section_biosimilars(df: pd.DataFrame) -> list:
    sub = df[df["is_biosimilar"]]
    return ["## 21. Biosimilar landscape", "",
             f"- Biosimilar trials: {len(sub)}",
             f"- Sponsors: {', '.join(sub['sponsor_normalized'].value_counts().head(5).index.tolist())}",
             ""]


def _section_whitespace(df: pd.DataFrame) -> list:
    counts = df["mechanism"].value_counts()
    tail = counts[counts <= 3]
    out = ["## 22. Whitespace and unmet needs", "",
           "Mechanisms with ≤3 active trials (potential whitespace):", ""]
    for mech, count in tail.head(20).items():
        out.append(f"- {mech}: {count} trial(s)")
    out.append("")
    return out


def _section_regulatory(df: pd.DataFrame) -> list:
    fda = df["is_fda_regulated_drug"].dropna()
    dmc = df["has_dmc"].dropna()
    fda_rate = fda.mean() if not fda.empty else float("nan")
    dmc_rate = dmc.mean() if not dmc.empty else float("nan")
    return ["## 23. Regulatory signals", "",
             f"- FDA-regulated drug: {int(fda.sum())} of {len(fda)} "
             f"({fda_rate * 100:.0f}%)" if not fda.empty else "- FDA: n/a",
             f"- DMC declared: {int(dmc.sum())} of {len(dmc)} "
             f"({dmc_rate * 100:.0f}%)" if not dmc.empty else "- DMC: n/a",
             ""]


def _section_data_notes(parameters: Dict[str, Any]) -> list:
    out = ["## 24. Data notes", "",
           f"- Snapshot generated: {dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')}",
           "- Query parameters:"]
    for key, value in parameters.items():
        out.append(f"  - {key}: {value}")
    out.extend([
        "- Mechanism classification reflects current taxonomy; new molecules may "
        "be labelled Other Biologic or Unclassified until added to the config.",
        "- Sponsor normalization is best-effort; review SPONSOR_NORMALIZATION "
        "for missing variants.", "",
    ])
    return out


def main() -> None:
    print("generate_report is a library module — import it from Python.")


if __name__ == "__main__":
    main()
