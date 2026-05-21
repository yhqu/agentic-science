# ClinicalTrials.gov API v2 Reference

Free, unauthenticated REST API. Rate limit roughly 50 requests per minute per IP. Every parameter the workflow uses lives below.

## Endpoint

```
GET https://clinicaltrials.gov/api/v2/studies
```

Documentation: <https://clinicaltrials.gov/data-api/api>.

## Query parameters

| Parameter | Type | Description | Example |
|-----------|------|-------------|---------|
| `query.cond` | string | Condition or disease search | `"Crohn's Disease" OR "Ulcerative Colitis"` |
| `query.intr` | string | Intervention search | `risankizumab` |
| `query.spons` | string | Sponsor name search | `Takeda` |
| `query.locn` | string | Location search | `United States` |
| `query.term` | string | Free-text search across all fields | `anti-IL23 IBD` |
| `filter.overallStatus` | string | Comma-separated status filter | `RECRUITING,ACTIVE_NOT_RECRUITING` |
| `filter.phase` | string | Comma-separated phase filter | `PHASE2,PHASE3` |
| `pageSize` | integer | Results per page (max 1000) | `1000` |
| `pageToken` | string | Pagination token from previous response | (opaque string) |
| `countTotal` | boolean | Return `totalCount` in the response | `true` |
| `format` | string | Response format | `json` (default) or `csv` |
| `sort` | string | Sort order | `LastUpdatePostDate:desc` |

## Status values

| API value | Meaning |
|-----------|---------|
| `RECRUITING` | Actively enrolling |
| `NOT_YET_RECRUITING` | Approved but not yet started |
| `ACTIVE_NOT_RECRUITING` | Ongoing, enrollment closed |
| `ENROLLING_BY_INVITATION` | Invitation-only enrollment |
| `COMPLETED` | Study completed |
| `TERMINATED` | Stopped before completion |
| `WITHDRAWN` | Withdrawn before enrollment |
| `SUSPENDED` | Temporarily paused |

## Phase values

| API value | Display |
|-----------|---------|
| `EARLY_PHASE1` | Phase 1 |
| `PHASE1` | Phase 1 |
| `PHASE2` | Phase 2 |
| `PHASE3` | Phase 3 |
| `PHASE4` | Phase 4 |
| `NA` | Not applicable |

Trials sometimes report multiple phases (`["PHASE2", "PHASE3"]`). The compiler stores both as `phase_normalized = "Phase 2/3"` and `phase_numeric = 2.5`.

## Response shape

```json
{
  "totalCount": 1234,
  "nextPageToken": "...",
  "studies": [
    {
      "protocolSection": {
        "identificationModule": {"nctId": "NCT...", "briefTitle": "...", "officialTitle": "..."},
        "statusModule": {"overallStatus": "RECRUITING",
                         "startDateStruct": {"date": "2024-01"},
                         "primaryCompletionDateStruct": {"date": "2026-06"}},
        "sponsorCollaboratorsModule": {"leadSponsor": {"name": "...", "class": "INDUSTRY"},
                                         "collaborators": [...]},
        "conditionsModule": {"conditions": ["Crohn's Disease"]},
        "armsInterventionsModule": {"interventions": [{"type": "DRUG", "name": "...",
                                                          "description": "..."}],
                                     "arms": [{"label": "Treatment",
                                                "type": "EXPERIMENTAL",
                                                "description": "..."}]},
        "designModule": {"studyType": "INTERVENTIONAL",
                          "phases": ["PHASE3"],
                          "enrollmentInfo": {"count": 500},
                          "designInfo": {"allocation": "RANDOMIZED",
                                          "interventionModel": "PARALLEL",
                                          "maskingInfo": {"masking": "DOUBLE"}}},
        "contactsLocationsModule": {"locations": [{"country": "United States"}, ...]},
        "outcomesModule": {"primaryOutcomes": [{"measure": "...", "timeFrame": "..."}]},
        "eligibilityModule": {"minimumAge": "18 Years", "maximumAge": "80 Years", "sex": "ALL"},
        "oversightModule": {"isFdaRegulatedDrug": true, "oversightHasDmc": true},
        "descriptionModule": {"briefSummary": "..."}
      }
    }
  ]
}
```

## Modules the skill consumes

| Module | Fields used | Purpose |
|--------|-------------|---------|
| `identificationModule` | nctId, briefTitle, officialTitle | trial identity |
| `statusModule` | overallStatus, startDateStruct, primary/completionDateStruct | status, timeline |
| `sponsorCollaboratorsModule` | leadSponsor.name, leadSponsor.class, collaborators | sponsorship |
| `conditionsModule` | conditions | indication |
| `armsInterventionsModule` | interventions, arms | mechanism + comparator |
| `designModule` | phases, enrollmentInfo, studyType, designInfo | phase + design |
| `contactsLocationsModule` | locations[].country | geography |
| `outcomesModule` | primaryOutcomes | endpoint |
| `eligibilityModule` | minimumAge, maximumAge, sex | patient population |
| `oversightModule` | isFdaRegulatedDrug, oversightHasDmc | regulatory signal |
| `descriptionModule` | briefSummary | secondary mechanism classification |

## Sponsor classes

| Value | Meaning |
|-------|---------|
| `INDUSTRY` | Pharma / biotech |
| `NIH` | National Institutes of Health |
| `FED` | Other US federal agency |
| `OTHER` | Academic, hospital, foundation |
| `OTHER_GOV` | Non-US government |
| `NETWORK` | Clinical research network |
| `INDIV` | Individual investigator |

## Pagination

Use `nextPageToken` from the response in subsequent requests:

```python
params = {"query.cond": "IBD", "pageSize": 1000, "countTotal": "true"}
trials = []
while True:
    r = requests.get(BASE_URL, params=params, timeout=30); r.raise_for_status()
    payload = r.json()
    trials.extend(payload["studies"])
    if not payload.get("nextPageToken"):
        break
    params["pageToken"] = payload["nextPageToken"]
    time.sleep(1.5)   # rate-limit guard
```

## Rate limiting

- ~50 requests/min per IP, in practice.
- 1.5 s between paginated requests is a safe default.
- No authentication; no key rotation needed.
- Surface 429 responses to the caller — back off and retry rather than spamming.
