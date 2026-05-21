---
id: "skill_049e136a73b54af3a6e70cf50cce7bc8"
name: "adaptyv-api"
display-name: "Adaptyv Foundry API"
short-description: "Programmatically run protein characterization assays on the Adaptyv Bio foundry — expression, BLI/SPR binding screening, affinity kinetics, thermostability, and fluorescence — through the experiment-draft / quote / confirm lifecycle. Use when you have a list of protein sequences to send out for wet-lab characterization."
category: "wet_lab"
keywords: "adaptyv, foundry api, BLI, SPR, protein expression, affinity, KD, thermostability, nanoDSF, cell-free expression, fluorescence, experiment lifecycle"
version: "1.0"
last-updated: "2026-05-20"
---

# Adaptyv Foundry API

Adaptyv runs wet-lab protein characterization at scale (cell-free expression,
BLI and SPR binding, nanoDSF thermostability, fluorescence). The API is the
programmatic entry point. This skill wraps the HTTP endpoints into a small
client and the experiment lifecycle into a function call you can run from a
notebook.

## When to Use This Skill

✅ Use when:
- You have a list of designed protein sequences (antibodies, nanobodies, mini-proteins, enzymes) ready for foundry characterization
- You want to screen 10–1000 binders against a known target by BLI or SPR
- You want quantitative affinity (`KD`, `kon`, `koff`) for promising binders
- You want to check thermostability (Tm by nanoDSF) before committing to scale-up
- You want a programmatic record of cost, quote, invoice, and results — not the web UI

❌ Avoid when:
- You only need a single one-off run — the web UI is faster
- You want untracked or anonymous submissions — the API logs every call
- You're characterizing nucleic acids, small molecules, or whole cells — Adaptyv is protein-only
- You need experiment types the platform doesn't offer (mass spec, cryo-EM, etc.)

**Quick triage:**

| You have | You want | Experiment type |
|----------|---------|-----------------|
| Sequences | Does it express? | `expression` |
| Sequences + target | Yes/no binding | `screening` (BLI or SPR) |
| Sequences + target | KD, kon, koff | `affinity` (BLI or SPR) |
| Sequences | Tm | `thermostability` |
| Sequences | Fluorescence intensity | `fluorescence` |

## Quick Start

```python
from scripts.adaptyv_client import AdaptyvClient

client = AdaptyvClient()  # reads ADAPTYV_API_KEY and ADAPTYV_API_BASE_URL from env

# 1. Estimate cost first — always
estimate = client.estimate_cost(
    experiment_type="screening",
    method="bli",
    target_id="<uuid from list_targets>",
    sequences={"Binder_01": "EVQLVESGGGLVQPGG..."},
    n_replicates=3,
)
print(f"Estimate: ${estimate['breakdown']['total_cents'] / 100:.2f}")

# 2. Create the experiment as a DRAFT
exp = client.create_experiment(
    name="HER2 binder screen — pilot",
    experiment_type="screening",
    method="bli",
    target_id="<uuid>",
    sequences={"Binder_01": "EVQLVESGGGLVQPGG..."},
    n_replicates=3,
)
print(f"Draft created: {exp['experiment_id']}")
```

Expected runtime: under 30 seconds. The actual wet-lab experiment runs after
quote confirmation and takes 2–6 weeks depending on type and queue.

## Installation

| Package | Version | License | Commercial use | Install |
|---------|---------|---------|----------------|---------|
| requests | ≥ 2.28 | Apache-2.0 | yes | `pip install requests` |
| python-dotenv | ≥ 1.0 | BSD-3 | yes | `pip install python-dotenv` (optional, for `.env` loading) |
| pydantic | ≥ 2.4 | MIT | yes | `pip install pydantic` (optional, for request validation) |

Set the credentials in your environment:

```bash
export ADAPTYV_API_KEY=...
export ADAPTYV_API_BASE_URL=https://api.adaptyvbio.com   # adjust to the URL Adaptyv gives you
```

Never hardcode the base URL — Adaptyv has different environments (sandbox,
staging, production) with different URLs.

## Inputs

**Required**
- `ADAPTYV_API_KEY` and `ADAPTYV_API_BASE_URL` in the environment
- `experiment_type`: `expression`, `screening`, `affinity`, `thermostability`, or `fluorescence`
- `sequences`: a dict of `{label: sequence}` — protein sequence as a string (no FASTA header)
- For binding assays (`screening`, `affinity`): a `target_id` from `list_targets` (or a custom-target request)

**Optional**
- `method`: `bli` or `spr` — required for `screening` and `affinity`
- `n_replicates`: integer (default platform-specific)
- `tags`: list of strings for record-keeping
- `description`: free-text notes attached to the experiment

**Custom targets:** if your target isn't in `list_targets`, submit it via
`POST /targets/request-custom` with sequence, PDB ID (if available), and
molecular weight. Custom targets need Adaptyv staff approval before they
become orderable.

## Outputs

The client returns parsed JSON in each step:

- `estimate_cost` → `{"breakdown": {"total_cents": ..., "line_items": [...]}}`
- `create_experiment` → `{"experiment_id": "...", "status": "draft", ...}`
- `submit_experiment` → confirmation that the draft moved to quote generation
- `get_experiment` → full experiment record including `stripe_quote_url` once available
- `confirm_quote` → invoice payload with payment link
- `get_results` (polled) → measurements with units (kD, KD in M, intensity, etc.)

**Files written by the helper scripts**
- `experiments_log.jsonl` — one line per API call (audit trail)
- `quote_<experiment_id>.html` — local copy of the Stripe-hosted quote when fetched

**Downstream consumers**
- Internal LIMS or experiment tracker
- `protein-design` skills that consume measured binding data
- `proteomics-diff-exp` workflows when validating predicted binders

## Clarification Questions

### Q1. ⚠️ CRITICAL: ASK THIS FIRST — Has the user authorized the spend?

Adaptyv experiments cost real money — typically $50 – $5,000 per run. Before
calling `create_experiment`:

1. Run `estimate_cost` and show the user the total
2. Get explicit approval ("yes, proceed with $X")
3. Always create with `skip_draft=False` (the default in this client)
4. Wait for the quote URL and ask the user to approve the quote in Stripe
5. Only then call `confirm_quote`

Skipping any step exposes the user to unintended charges.

### Q2. Which experiment type matches the question?

If unsure, ask the user. The wrong type can waste weeks. Map their question
to one of:
- "Does this fold?" → `expression`
- "Does this bind X?" → `screening` against target X
- "How tightly?" → `affinity` (after a positive screen)
- "Is it stable?" → `thermostability`

### Q3. BLI or SPR (binding assays only)?

- **BLI** (biolayer interferometry) — faster, label-free, well-suited for high-throughput screening
- **SPR** (surface plasmon resonance) — gold standard for kinetics, higher precision but slower throughput

Default to BLI for `screening`; pick SPR for `affinity` if precision matters.

### Q4. How many replicates?

Adaptyv defaults are reasonable. Bump `n_replicates` to 4 or 5 when the user
needs publication-quality data or is comparing closely-ranked candidates.

### Q5. Custom target or catalog target?

Catalog targets are immediately available. Custom targets need staff approval
and can add a 1–2 week lead time. Always check the catalog first via
`list_targets(search=...)`.

## Standard Workflow

The lifecycle is fixed; don't skip steps.

1. **Find the target** with `client.list_targets(search="HER2")` or request
   a custom one
2. **Estimate cost** with `client.estimate_cost(...)` — present the total to
   the user, get approval
3. **Create draft** with `client.create_experiment(skip_draft=False, ...)`
4. **Submit** with `client.submit_experiment(experiment_id)`
5. **Poll** for the quote URL: `client.get_experiment(experiment_id)` and
   look for `stripe_quote_url`. Polling helper:
   `scripts.experiment_lifecycle.wait_for_quote(client, experiment_id)`
6. **Present the quote URL** to the user and wait for their approval
7. **Confirm quote** with `client.confirm_quote(experiment_id)`
8. **Track progress** with `client.get_experiment(experiment_id)` —
   statuses progress through `waiting_for_materials` → `in_queue` →
   `in_production` → `data_analysis` → `done`
9. **Fetch results** with `client.get_results(experiment_id)` once status is
   `done`

## When Scripts Fail

1. **HTTP 401 / 403** — check `ADAPTYV_API_KEY` is set and not stale. Rotate
   if needed.
2. **HTTP 422** — the request body is invalid. Read the error response; the
   common culprits are missing `target_id` or a `sequences` dict with empty
   values.
3. **HTTP 429** — rate-limited. Back off; the helper exponential-backoff
   retries up to 5 times.
4. **HTTP 5xx** — Adaptyv backend issue. Retry after a few minutes.
5. **No `stripe_quote_url` after 5 minutes of polling** — the draft may
   contain something staff needs to review (custom target, unusual sequence).
   Email Adaptyv support and pause.
6. **Custom field unsupported** — Adaptyv adds experiment types and
   parameters over time. Re-check the `references/api_endpoints.md` reference
   for the latest field list; if you need a field not in the wrapper, call
   `client.request("POST", "/path", json=...)` directly.

## Decision Points

| Question | Default | When to change |
|----------|---------|----------------|
| `n_replicates` | 3 | Bump to 4-5 for publication; drop to 2 for very cheap pilot |
| `method` for screening | `bli` | `spr` when budget allows or precision matters |
| `skip_draft` | `False` always | Never set `True` outside an automated, fully-approved pipeline |
| Polling interval | 30 s | Slow to 5 min after the first hour to avoid rate limits |
| Cost approval threshold | every experiment | Same — there is no safe default |
| Custom-target use | only when catalog lacks it | Catalog targets ship immediately, custom ones don't |

## Common Issues

| Issue | Likely cause | Fix |
|-------|-------------|-----|
| `KeyError: 'ADAPTYV_API_KEY'` | Env var not exported | `export ADAPTYV_API_KEY=...` or load via `dotenv` |
| HTTP 401 Unauthorized | Stale or wrong key | Re-issue from the Adaptyv dashboard |
| HTTP 422 on `create_experiment` | Missing `target_id` for binding assay | Add a target or switch to `expression` |
| HTTP 422: invalid sequence | Non-amino-acid characters | Strip whitespace, remove FASTA headers |
| Cost estimate is much higher than expected | Replicate count or method | Verify `n_replicates`; BLI is usually cheaper than SPR |
| `stripe_quote_url` never appears | Custom target pending approval | Check email; contact support |
| Quote expires | Stripe quotes expire after ~30 days | Re-submit the experiment |
| Results not appearing after `done` | Race between status change and data ingestion | Wait 5 minutes and re-fetch |
| `429 Too Many Requests` | Polling too often | Use the wrapper's built-in backoff |
| `KD` returned as string | Adaptyv encodes scientific notation as `3.36e-09` | Cast with `float(...)` before plotting |
| Filter syntax error | S-expression typo | See `references/api_endpoints.md` for accepted operators |
| Sequence too long for expression | Length cap on cell-free expression | Split into fragments or use a heterologous host (not supported here) |

## Best Practices

- **Always run `estimate_cost` first.** It's free and prevents disasters.
- **Use `skip_draft=False` (the default).** The draft state exists to catch input errors before they cost money.
- **Tag experiments consistently.** Use `tags=["project-X", "round-2"]` so they're filterable later.
- **Log every API call.** The helper writes a JSONL audit trail. Keep it next to your design data.
- **Don't store the API key in code.** Pull from env; load via `.env` for notebooks.
- **Snapshot the quote.** Stripe URLs expire — save the rendered HTML if you need it for compliance.

## Suggested Next Steps

After an experiment completes:

1. **Pull results into your analysis notebook** via `client.get_results(...)`
2. **For `affinity`** — sanity-check the `kon`/`koff` fits before reporting `KD`. Bad fits produce wildly wrong `KD` values
3. **For `screening`** — rank binders by signal-to-noise and select top hits for `affinity`
4. **For `thermostability`** — Tm > 60°C is usually a green light for scale-up
5. **Hand off to a structure-prediction or downstream-modeling skill** if you want to relate measured affinity to designed features

## Related Skills

- **pcr-primer-design** — for ordering the DNA you'll send to Adaptyv as the cell-free expression template
- **pdf-report-generation** — for assembling an internal experiment summary once data lands
- **proteomics-diff-exp** — for downstream comparisons if you're combining Adaptyv data with mass-spec
- Any in-house protein-design skill — Adaptyv is the validation step at the end of a design cycle

## References

### Local documentation
- [references/api_endpoints.md](references/api_endpoints.md) — full endpoint catalog, request and response schemas
- [references/experiment_lifecycle.md](references/experiment_lifecycle.md) — state machine, transition rules, polling
  intervals, error handling

### External
- Adaptyv Bio website: https://www.adaptyvbio.com/
- API key management: Adaptyv dashboard (URL from the welcome email)
- Stripe quote management: https://stripe.com/docs/quotes (general background; specific URLs come per-experiment)

### Primary citations
- Foundry assay methods are described in Adaptyv's technical documentation (PDFs provided on request)
- For BLI / SPR background: Concepcion J et al. *Combinatorial Chemistry & High Throughput Screening* 12(8):791-800 (2009)
- For nanoDSF: Niesen FH et al. *Nature Protocols* 2(9):2212-2221 (2007)
