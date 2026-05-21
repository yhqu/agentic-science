"""Query the ClinicalTrials.gov v2 REST API and return flat trial records.

The single entry point is `query_trials`, which paginates with `nextPageToken`
and yields per-trial dicts containing every field the downstream classifier
and compiler depend on.

Example:
    python query_clinicaltrials.py --condition "Crohn's Disease"
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from typing import Any, Dict, List, Optional

try:
    import requests
except ImportError:
    sys.exit("Install requests: pip install requests")


BASE_URL = "https://clinicaltrials.gov/api/v2/studies"
PAGE_SIZE = 1000
RATE_LIMIT_DELAY = 1.5  # seconds between paginated requests


def query_trials(conditions: List[str],
                 intervention_filter: Optional[str] = None,
                 statuses: Optional[List[str]] = None,
                 phases: Optional[List[str]] = None,
                 sponsor_filter: Optional[str] = None,
                 max_pages: int = 20) -> List[Dict[str, Any]]:
    """Hit the ClinicalTrials.gov v2 API with the supplied filters.

    Args:
        conditions: list of condition / disease search terms (joined with OR).
        intervention_filter: optional intervention search (e.g. "risankizumab").
        statuses: trial statuses to include. Default: the four active states.
        phases: optional phase filter (e.g. ["PHASE2", "PHASE3"]).
        sponsor_filter: optional sponsor name search.
        max_pages: safety limit on pagination.

    Returns:
        List of trial dicts with the schema documented in
        references/api-parameters.md.
    """
    if not conditions:
        raise ValueError("Provide at least one condition search term.")

    if statuses is None:
        statuses = ["RECRUITING", "ACTIVE_NOT_RECRUITING",
                    "ENROLLING_BY_INVITATION", "NOT_YET_RECRUITING"]

    print("\n" + "=" * 70)
    print("QUERYING CLINICALTRIALS.GOV API v2")
    print("=" * 70)
    print(f"Conditions: {', '.join(conditions)}")
    print(f"Statuses:   {', '.join(statuses)}")
    if intervention_filter:
        print(f"Intervention filter: {intervention_filter}")
    if sponsor_filter:
        print(f"Sponsor filter:      {sponsor_filter}")
    if phases:
        print(f"Phase filter:        {', '.join(phases)}")

    params = _build_params(conditions, statuses,
                            intervention_filter, phases, sponsor_filter)
    all_trials: List[Dict[str, Any]] = []
    page_token: Optional[str] = None

    for page_num in range(max_pages):
        page_params = dict(params)
        if page_token:
            page_params["pageToken"] = page_token
        print(f"  fetching page {page_num + 1}...", end=" ")
        try:
            resp = requests.get(BASE_URL, params=page_params, timeout=30)
            resp.raise_for_status()
        except requests.RequestException as exc:
            print(f"ERROR: {exc}")
            if all_trials:
                print(f"  continuing with {len(all_trials)} trials retrieved")
                break
            raise RuntimeError(f"API request failed: {exc}") from exc

        payload = resp.json()
        studies = payload.get("studies", [])
        all_trials.extend(_flatten_study(s) for s in studies)
        print(f"got {len(studies)} (total available: {payload.get('totalCount', '?')})")
        page_token = payload.get("nextPageToken")
        if not page_token:
            break
        time.sleep(RATE_LIMIT_DELAY)

    print(f"\nokay Retrieved {len(all_trials)} trials from ClinicalTrials.gov")
    print("=" * 70 + "\n")
    return all_trials


def _build_params(conditions: List[str],
                  statuses: List[str],
                  intervention_filter: Optional[str],
                  phases: Optional[List[str]],
                  sponsor_filter: Optional[str]) -> Dict[str, Any]:
    params: Dict[str, Any] = {
        "query.cond": " OR ".join(f'"{c}"' for c in conditions),
        "filter.overallStatus": ",".join(statuses),
        "pageSize": PAGE_SIZE,
        "countTotal": "true",
        "format": "json",
    }
    if intervention_filter:
        params["query.intr"] = intervention_filter
    if phases:
        params["filter.phase"] = ",".join(phases)
    if sponsor_filter:
        params["query.spons"] = sponsor_filter
    return params


def _flatten_study(study: Dict[str, Any]) -> Dict[str, Any]:
    proto = study.get("protocolSection", {})
    ident = proto.get("identificationModule", {})
    status_mod = proto.get("statusModule", {})
    sponsor_mod = proto.get("sponsorCollaboratorsModule", {})
    cond_mod = proto.get("conditionsModule", {})
    arms_mod = proto.get("armsInterventionsModule", {})
    design = proto.get("designModule", {})
    contacts_mod = proto.get("contactsLocationsModule", {})
    outcomes_mod = proto.get("outcomesModule", {})
    eligibility_mod = proto.get("eligibilityModule", {})
    oversight_mod = proto.get("oversightModule", {})
    description_mod = proto.get("descriptionModule", {})
    design_info = design.get("designInfo", {})
    masking_info = design_info.get("maskingInfo", {})

    interventions = [
        {"type": x.get("type", ""), "name": x.get("name", ""),
         "description": x.get("description", "")}
        for x in arms_mod.get("interventions", [])
    ]
    arms = [
        {"label": a.get("label", ""), "type": a.get("type", ""),
         "description": a.get("description", "")}
        for a in arms_mod.get("arms", [])
    ]
    collaborators = [
        {"name": c.get("name", ""), "class": c.get("class", "")}
        for c in sponsor_mod.get("collaborators", [])
    ]
    locations = contacts_mod.get("locations", [])
    countries = sorted({loc.get("country", "")
                         for loc in locations if loc.get("country")})

    primary_outcomes = [
        {"measure": po.get("measure", ""),
         "timeFrame": po.get("timeFrame", "")}
        for po in outcomes_mod.get("primaryOutcomes", [])
    ]

    start_date = status_mod.get("startDateStruct", {}).get("date", "")
    completion_date = (status_mod.get("primaryCompletionDateStruct", {}).get("date", "")
                       or status_mod.get("completionDateStruct", {}).get("date", ""))

    return {
        "nct_id":            ident.get("nctId", ""),
        "brief_title":       ident.get("briefTitle", ""),
        "official_title":    ident.get("officialTitle", ""),
        "overall_status":    status_mod.get("overallStatus", ""),
        "phases":            design.get("phases", []),
        "lead_sponsor":      sponsor_mod.get("leadSponsor", {}).get("name", ""),
        "sponsor_class":     sponsor_mod.get("leadSponsor", {}).get("class", ""),
        "conditions":        cond_mod.get("conditions", []),
        "interventions":     interventions,
        "enrollment":        design.get("enrollmentInfo", {}).get("count"),
        "start_date":        start_date,
        "completion_date":   completion_date,
        "study_type":        design.get("studyType", ""),
        "countries":         countries,
        "arms":              arms,
        "collaborators":     collaborators,
        "allocation":        design_info.get("allocation", ""),
        "masking":           masking_info.get("masking", ""),
        "intervention_model": design_info.get("interventionModel", ""),
        "primary_outcomes":  primary_outcomes,
        "min_age":           eligibility_mod.get("minimumAge", ""),
        "max_age":           eligibility_mod.get("maximumAge", ""),
        "sex":               eligibility_mod.get("sex", ""),
        "is_fda_regulated_drug": oversight_mod.get("isFdaRegulatedDrug"),
        "has_dmc":           oversight_mod.get("oversightHasDmc"),
        "brief_summary":     description_mod.get("briefSummary", ""),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--condition", action="append", required=True,
                        help="Repeatable condition / disease term")
    parser.add_argument("--phase", action="append", default=None,
                        help="Repeatable phase filter (PHASE1, PHASE2, ...)")
    parser.add_argument("--status", action="append", default=None,
                        help="Repeatable status filter")
    parser.add_argument("--sponsor", default=None)
    parser.add_argument("--max-pages", type=int, default=20)
    parser.add_argument("--out", default=None,
                        help="Write JSON dump to this path")
    args = parser.parse_args()

    trials = query_trials(
        conditions=args.condition,
        statuses=args.status,
        phases=args.phase,
        sponsor_filter=args.sponsor,
        max_pages=args.max_pages,
    )
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(trials, fh, indent=2, default=str)
        print(f"okay wrote {args.out}")


if __name__ == "__main__":
    main()
