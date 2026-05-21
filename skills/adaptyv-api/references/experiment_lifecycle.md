# Experiment Lifecycle

The state machine an Adaptyv experiment moves through from creation to
results. Each transition is triggered by an explicit API call; nothing
auto-advances except status moves controlled by Adaptyv staff.

← Back to [SKILL.md](../SKILL.md)
Related: [API Endpoints](api_endpoints.md)

---

## The State Machine

```
                        cancel any time
                        before in_production
                                ▲
                                │
  draft ──submit──▶ waiting_for_confirmation
   │                       │
   │ (still editable)      │ (quote generation, then user approval)
   │                       ▼
   │              confirm_quote
   │                       │
   │                       ▼
   │     waiting_for_materials  (if custom target / shipping required)
   │                       │
   │                       ▼
   │                  in_queue
   │                       │
   │                       ▼
   │               in_production
   │                       │
   │                       ▼
   │               data_analysis
   │                       │
   │                       ▼
   ▼                     done
cancelled
```

A transition that you control with an API call is labeled on the arrow.
Anything not labeled is internal to Adaptyv.

---

## Status-by-Status Detail

### `draft`

Created by `POST /experiments` with `skip_draft: false`. Fully editable via
`PATCH /experiments/{id}`. No money has been committed. You can delete or
cancel without consequence.

**What to do:**
- Verify the cost estimate matches what you presented to the user
- Sanity-check `sequences` for typos and accidental whitespace
- Confirm the `target_id` is the right target

### `waiting_for_confirmation`

The draft has been submitted. Adaptyv generates a Stripe quote in the
background; this takes a few minutes for catalog targets and up to a few
days when staff need to review custom inputs.

**Poll** `GET /experiments/{id}` until `stripe_quote_url` is non-null. The
helper `scripts/experiment_lifecycle.py:wait_for_quote` does this with
exponential backoff.

When the URL appears, **present it to the user** so they can review and
approve in the Stripe-hosted page. Only call `confirm_quote` after the user
explicitly approves.

### `confirm_quote` → invoice issued

Calling `POST /experiments/{id}/confirm-quote` accepts the quote and
generates an invoice. The response carries `invoice_url` — the Stripe
payment page. Present this to the user; payment is handled outside the API.

### `waiting_for_materials`

For experiments that need custom targets shipped to Adaptyv, or require any
material the foundry doesn't already stock. Usually a passive wait; nothing
for the caller to do unless Adaptyv emails asking for shipping info.

### `in_queue`

Materials are in, but the experiment hasn't started on the bench. Typically
1–7 days depending on instrument availability.

### `in_production`

The wet-lab work is running. For most types this is the longest single
phase:

| Type | Production wall-clock |
|------|----------------------|
| `expression` | 3–5 days |
| `screening` (BLI) | 5–7 days |
| `screening` (SPR) | 7–10 days |
| `affinity` (BLI) | 7–14 days |
| `affinity` (SPR) | 10–21 days |
| `thermostability` | 5–7 days |
| `fluorescence` | 3–5 days |

Status updates may come via webhook if you registered one.

### `data_analysis`

Adaptyv applies their analysis pipeline. For binding kinetics, this is
where the `KD`, `kon`, `koff` fits run. For thermostability, where Tm is
extracted from the melt curve. Usually 1–3 days.

### `done`

Results available via `GET /experiments/{id}/results`. Raw data via
`GET /experiments/{id}/raw-data` if you want to re-fit.

### `cancelled`

Reached either by explicit `POST /experiments/{id}/cancel` (before
`in_production`) or by Adaptyv staff after a problem they can't recover
from. A partial charge may apply if cancellation happens after materials
have been consumed.

---

## Polling Strategy

Use exponential backoff so you don't hit rate limits:

```python
import time

def poll(client, exp_id, target_status, max_wait_s=86400, max_interval_s=300):
    interval = 5
    elapsed = 0
    while elapsed < max_wait_s:
        exp = client.get_experiment(exp_id)
        if exp["status"] == target_status:
            return exp
        time.sleep(interval)
        elapsed += interval
        interval = min(interval * 2, max_interval_s)
    raise TimeoutError(f"Experiment {exp_id} did not reach {target_status}")
```

The reference helper `scripts/experiment_lifecycle.py` packages this for
the two most common waits: `wait_for_quote` and `wait_for_done`.

For batch use (dozens of experiments in parallel), poll the list endpoint
with a status filter instead of polling each experiment individually:

```python
resp = requests.get(
    f"{BASE_URL}/experiments",
    headers=HEADERS,
    params={
        "filter": "or(eq(status,done),eq(status,cancelled))",
        "limit": 100,
    },
)
```

---

## Quote Approval Pattern

The mandatory pattern looks like this:

```python
# 1. Cost estimate
estimate = client.estimate_cost(...)
total_usd = estimate["breakdown"]["total_cents"] / 100
user_response = ask_user(f"This will cost ${total_usd:.2f}. Proceed?")
if user_response != "yes":
    return

# 2. Create + submit
exp = client.create_experiment(...)
client.submit_experiment(exp["experiment_id"])

# 3. Wait for quote
quote_url = wait_for_quote(client, exp["experiment_id"])
present_to_user(quote_url)
user_response = ask_user("Quote approved?")
if user_response != "yes":
    client.cancel(exp["experiment_id"], reason="user did not approve quote")
    return

# 4. Confirm
invoice = client.confirm_quote(exp["experiment_id"])
present_to_user(invoice["invoice_url"])
```

Never skip the second human approval. The Stripe quote may include taxes,
shipping, or line items that the rough estimate didn't anticipate.

---

## Failure Modes During Production

| Symptom | Likely cause | Recovery |
|---------|--------------|----------|
| Stuck in `in_queue` for > 14 days | Instrument backlog or shipping delay | Email support; consider cancellation if urgent |
| `in_production` then back to `in_queue` | Reagent failure, re-run scheduled | Wait — Adaptyv re-runs at no charge for QC failures |
| Partial results (some sequences `done`, others `cancelled`) | Per-sequence QC failure | Re-submit the failed sequences as a new experiment |
| Results show no binding for a known binder | Target preparation issue | Open a support ticket with the quote ID |

---

## Tracking Multiple Experiments

For projects with many parallel experiments, keep a small local database
(SQLite, JSONL, or a Pandas DataFrame in a Parquet file) keyed by
`experiment_id` plus `tags`. Suggested columns:

```
experiment_id, name, type, method, target_id, n_sequences, n_replicates,
draft_created_at, submitted_at, quote_url, quote_approved_at,
confirmed_at, invoice_url, total_cents, current_status, last_polled_at,
done_at, results_url
```

The helper script writes a JSONL audit log automatically so you can recover
the timeline of any single experiment from that file alone.

---

## Cancellation Etiquette

You can cancel at any time before `in_production`. Reasons that justify
cancellation:

- Detected a sequence error in the draft
- The user is no longer prepared to pay
- A regulatory or compliance concern surfaces

If you've already confirmed the quote, contact Adaptyv before cancelling
to avoid leaving the foundry to discover the cancellation from a stale
state. The API allows it but human notification is good practice.

---

Last updated: 2026-05-20.
