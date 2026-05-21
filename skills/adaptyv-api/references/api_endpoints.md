# Adaptyv API Endpoint Catalog

A reference for every endpoint the foundry exposes, with example requests
and the response shape you can expect. Treat this as a companion to the
official Adaptyv docs — those are authoritative if there's a conflict.

← Back to [SKILL.md](../SKILL.md)
Related: [Experiment Lifecycle](experiment_lifecycle.md)

---

## Authentication and Base URL

Every request needs a bearer token. Read both from environment variables —
**never** hardcode either.

```python
import os
import requests

API_KEY = os.environ["ADAPTYV_API_KEY"]
BASE_URL = os.environ["ADAPTYV_API_BASE_URL"]
HEADERS = {"Authorization": f"Bearer {API_KEY}",
           "Content-Type": "application/json"}
```

The base URL differs between sandbox and production environments. Confirm
which one you're hitting before any cost-estimate call.

---

## Pagination

List endpoints share a pagination scheme:

| Param | Meaning | Default | Maximum |
|-------|---------|---------|---------|
| `limit` | items per page | 50 | 100 |
| `offset` | items to skip | 0 | — |

```python
params = {"limit": 100, "offset": 0}
items = []
while True:
    resp = requests.get(url, headers=HEADERS, params=params)
    page = resp.json()
    items.extend(page["items"])
    if len(page["items"]) < params["limit"]:
        break
    params["offset"] += params["limit"]
```

---

## Filtering with S-expressions

List endpoints accept a `filter` query parameter encoded as an S-expression.

| Operator | Meaning | Example |
|----------|---------|---------|
| `eq(field, value)` | field equals value | `eq(status, Draft)` |
| `lss(field, value)` | strictly less than | `lss(created_at, 2026-01-01)` |
| `leq(field, value)` | less or equal | `leq(replicates, 3)` |
| `gtr(field, value)` | strictly greater than | `gtr(total_cents, 100000)` |
| `geq(field, value)` | greater or equal | `geq(created_at, 2026-01-01)` |
| `and(expr, expr, …)` | logical AND | `and(eq(status,Draft),gtr(total_cents,5000))` |
| `or(expr, expr, …)` | logical OR | `or(eq(method,bli),eq(method,spr))` |

Quote literal values containing special characters using URL encoding.

---

## Targets

### List targets

```python
resp = requests.get(
    f"{BASE_URL}/targets",
    headers=HEADERS,
    params={"limit": 50, "search": "HER2", "selfservice_only": "true"},
)
targets = resp.json()
```

Response items contain `target_id`, `name`, `sequence`, `pdb_id`,
`molecular_weight`, and a `selfservice` flag indicating whether the target
can be ordered without staff intervention.

### Get a single target

```python
resp = requests.get(f"{BASE_URL}/targets/{target_id}", headers=HEADERS)
```

### Request a custom target

For sequences not in the catalog:

```python
resp = requests.post(
    f"{BASE_URL}/targets/request-custom",
    headers=HEADERS,
    json={
        "name": "Custom HER2 ECD variant",
        "product_id": "custom-her2-v3",
        "sequence": "MKTVA...EHL",
        "pdb_id": "1ABC",            # optional
        "molecular_weight": 70000.0, # in Da
    },
)
```

Custom targets enter staff review. Don't include the target in an
experiment until it's approved (response will contain `status: approved`).

---

## Cost Estimation

**Always the first call before any new experiment.**

```python
resp = requests.post(
    f"{BASE_URL}/experiments/cost-estimate",
    headers=HEADERS,
    json={
        "experiment_spec": {
            "experiment_type": "screening",
            "method": "bli",
            "target_id": "...",
            "sequences": {"A1": "EVQL...", "A2": "QVQL..."},
            "n_replicates": 3,
        }
    },
)
estimate = resp.json()
```

Response:

```json
{
  "breakdown": {
    "total_cents": 125000,
    "currency": "usd",
    "line_items": [
      {"label": "Screening BLI base", "cents": 80000},
      {"label": "Sequences × 2", "cents": 30000},
      {"label": "Replicates × 3", "cents": 15000}
    ]
  },
  "expected_turnaround_days": [14, 28]
}
```

`total_cents` is the value to confirm with the user. Convert to dollars and
quote both the minimum and maximum turnaround.

---

## Experiments

### Create (draft)

```python
resp = requests.post(
    f"{BASE_URL}/experiments",
    headers=HEADERS,
    json={
        "name": "HER2 screen — round 2",
        "skip_draft": False,        # always False outside fully automated pipelines
        "tags": ["project-x", "round-2"],
        "description": "Screening 40 designed VHHs against HER2 ECD.",
        "experiment_spec": {
            "experiment_type": "screening",
            "method": "bli",
            "target_id": "...",
            "sequences": {"VHH_01": "EVQ...", "VHH_02": "QVQ..."},
            "n_replicates": 3,
        },
    },
)
exp = resp.json()
# exp['experiment_id'], exp['status'] == 'draft'
```

### Submit

Move a draft to quote generation:

```python
resp = requests.post(
    f"{BASE_URL}/experiments/{experiment_id}/submit",
    headers=HEADERS,
    json={},
)
```

After this call, poll `get_experiment` until `stripe_quote_url` appears
(usually < 5 minutes; longer for custom targets).

### Get (any status)

```python
resp = requests.get(f"{BASE_URL}/experiments/{experiment_id}", headers=HEADERS)
exp = resp.json()
```

The response contains the experiment record, current `status`, the quote
URL (if generated), invoice info (if confirmed), and any available results.

### Update

Only mutable fields on drafts:

```python
resp = requests.patch(
    f"{BASE_URL}/experiments/{experiment_id}",
    headers=HEADERS,
    json={"name": "Renamed", "tags": ["new-tag"]},
)
```

### List

```python
resp = requests.get(
    f"{BASE_URL}/experiments",
    headers=HEADERS,
    params={
        "limit": 100,
        "search": "HER2",
        "filter": "and(eq(status,Draft),geq(created_at,2026-01-01))",
    },
)
```

### Confirm quote

After the user approves the quote:

```python
resp = requests.post(
    f"{BASE_URL}/experiments/{experiment_id}/confirm-quote",
    headers=HEADERS,
    json={},
)
invoice = resp.json()
# invoice['invoice_url'] = Stripe payment page
```

### Cancel

You can cancel a draft or a confirmed-but-not-yet-running experiment:

```python
resp = requests.post(
    f"{BASE_URL}/experiments/{experiment_id}/cancel",
    headers=HEADERS,
    json={"reason": "Design error — submitting a revised batch"},
)
```

Once an experiment enters `in_production`, cancellation may not be possible
or may incur a partial charge.

---

## Results

### Get results (when status is `done`)

```python
resp = requests.get(
    f"{BASE_URL}/experiments/{experiment_id}/results",
    headers=HEADERS,
)
results = resp.json()
```

Result schema by experiment type:

| Type | Key fields |
|------|-----------|
| `expression` | `expressed_percent`, `concentration_mg_ml`, `purity` |
| `screening` | `binding_yes_no`, `signal_intensity`, `signal_to_noise` |
| `affinity` | `KD_M`, `kon_M_s`, `koff_s`, `fit_quality`, raw sensogram URLs |
| `thermostability` | `Tm_C`, `Tagg_C`, melt-curve data URL |
| `fluorescence` | `intensity_RFU`, excitation/emission settings |

`KD_M` is in molar; values are returned in scientific notation as strings
(e.g. `"3.36e-09"`). Cast with `float()` before plotting.

### Download raw data

```python
resp = requests.get(
    f"{BASE_URL}/experiments/{experiment_id}/raw-data",
    headers=HEADERS,
    stream=True,
)
with open("raw_data.zip", "wb") as f:
    for chunk in resp.iter_content(chunk_size=8192):
        f.write(chunk)
```

Raw data is typically a ZIP of CSV/XML files from the instrument, plus
metadata JSON. Useful for re-fitting kinetics if you don't trust the
default fit.

---

## Experiment Types — Full Field Set

### `expression`

```python
{
    "experiment_type": "expression",
    "sequences": {"protein_01": "MVK..."},
    "n_replicates": 3,                # optional
}
```

No `target_id`. No `method`. Cell-free reactions report expression yield.

### `screening`

```python
{
    "experiment_type": "screening",
    "method": "bli",                  # or "spr"
    "target_id": "...",
    "sequences": {"binder_01": "EVQ..."},
    "n_replicates": 3,
    "target_concentration_nM": 100,   # optional
}
```

### `affinity`

```python
{
    "experiment_type": "affinity",
    "method": "spr",
    "target_id": "...",
    "sequences": {"binder_01": "EVQ..."},
    "n_replicates": 3,
    "analyte_concentrations_nM": [1, 3, 10, 30, 100, 300],  # optional
}
```

### `thermostability`

```python
{
    "experiment_type": "thermostability",
    "sequences": {"protein_01": "MVK..."},
    "n_replicates": 3,
    "temperature_range_C": [20, 95],   # optional
    "ramp_rate_C_per_min": 1.0,        # optional
}
```

### `fluorescence`

```python
{
    "experiment_type": "fluorescence",
    "sequences": {"variant_01": "MVK..."},
    "excitation_nm": 488,
    "emission_nm": 525,
}
```

---

## Webhooks (optional)

Adaptyv can push status updates to a URL you control:

```python
resp = requests.post(
    f"{BASE_URL}/webhooks",
    headers=HEADERS,
    json={
        "url": "https://yourdomain.example.com/adaptyv-callback",
        "events": ["experiment.status_changed", "experiment.results_ready"],
        "secret": "shared-signing-secret",
    },
)
```

Webhook deliveries are signed with the `secret`; verify the signature
before trusting the payload.

---

## Rate Limits

The default policy is approximately:
- 60 requests per minute per API key on list endpoints
- 10 requests per minute on create/update endpoints

When you hit a limit you'll get HTTP 429 with a `Retry-After` header. The
client in `scripts/adaptyv_client.py` handles this with exponential backoff.

---

## Error Codes

| Code | Meaning | Typical fix |
|------|---------|-------------|
| 400 | Bad request | Check the JSON payload |
| 401 | Unauthorized | Refresh the API key |
| 403 | Forbidden | The account isn't entitled to this endpoint |
| 404 | Not found | Wrong `experiment_id` or `target_id` |
| 409 | Conflict | Attempting illegal state transition |
| 422 | Unprocessable | Field validation failed; read the response body |
| 429 | Too many requests | Back off and retry |
| 5xx | Server error | Retry after a few minutes; contact support if persistent |

---

Last updated: 2026-05-20.
