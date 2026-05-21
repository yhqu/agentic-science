"""End-to-end Adaptyv experiment lifecycle driver.

Walks an experiment through: cost estimate → draft → submit → wait for
quote → confirm → poll for results. Includes the two mandatory human-
approval steps (cost approval before draft, quote approval before confirm).

Inputs (CLI): experiment spec via JSON file + a few flags.
Outputs:
    - prints status updates as the experiment progresses
    - writes a JSONL audit log via the underlying client

Example invocation
------------------
    python -m scripts.experiment_lifecycle run --spec experiment_spec.json --name "HER2 screen" --yes-cost --yes-quote
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from typing import Any, Callable, Dict, Optional

try:
    from .adaptyv_client import AdaptyvClient
except ImportError:
    # Allow running as `python scripts/experiment_lifecycle.py`
    from adaptyv_client import AdaptyvClient  # type: ignore


def wait_for_quote(
    client: AdaptyvClient,
    experiment_id: str,
    *,
    max_wait_s: int = 1800,
    max_interval_s: int = 120,
    initial_interval_s: int = 5,
) -> str:
    """Block until `stripe_quote_url` is populated. Returns the URL."""
    interval = initial_interval_s
    elapsed = 0
    while elapsed < max_wait_s:
        exp = client.get_experiment(experiment_id)
        url = exp.get("stripe_quote_url")
        if url:
            return url
        time.sleep(interval)
        elapsed += interval
        interval = min(interval * 2, max_interval_s)
    raise TimeoutError(
        f"No quote URL after {max_wait_s}s for experiment {experiment_id}."
    )


def wait_for_done(
    client: AdaptyvClient,
    experiment_id: str,
    *,
    max_wait_s: int = 60 * 60 * 24 * 30,
    max_interval_s: int = 300,
    initial_interval_s: int = 30,
    on_status_change: Optional[Callable[[str], None]] = None,
) -> Dict[str, Any]:
    """Block until the experiment reaches `done` (or `cancelled`)."""
    terminal = {"done", "cancelled"}
    interval = initial_interval_s
    elapsed = 0
    last_status = None
    while elapsed < max_wait_s:
        exp = client.get_experiment(experiment_id)
        status = exp.get("status")
        if status != last_status:
            last_status = status
            if on_status_change:
                on_status_change(status)
        if status in terminal:
            return exp
        time.sleep(interval)
        elapsed += interval
        interval = min(int(interval * 1.5), max_interval_s)
    raise TimeoutError(f"Experiment {experiment_id} did not finish within budget.")


def run_lifecycle(
    spec: Dict[str, Any],
    name: str,
    *,
    tags: Optional[list] = None,
    description: Optional[str] = None,
    cost_approved: bool = False,
    quote_approved: bool = False,
    poll_results: bool = False,
    client: Optional[AdaptyvClient] = None,
) -> Dict[str, Any]:
    """Run the full lifecycle. `cost_approved` and `quote_approved` are
    mandatory human-in-the-loop checkpoints — pass `True` only after a real
    person has confirmed."""
    client = client or AdaptyvClient()

    estimate = client.estimate_cost(**spec)
    total_usd = estimate["breakdown"]["total_cents"] / 100
    print(f"[adaptyv] estimated cost: ${total_usd:.2f}")
    if not cost_approved:
        raise SystemExit(
            "Cost not approved. Re-run with --yes-cost only after a human "
            "confirms the displayed amount."
        )

    exp = client.create_experiment(
        name=name,
        tags=tags,
        description=description,
        **spec,
    )
    experiment_id = exp["experiment_id"]
    print(f"[adaptyv] draft created: {experiment_id}")

    client.submit_experiment(experiment_id)
    print(f"[adaptyv] draft submitted; waiting for quote ...")

    quote_url = wait_for_quote(client, experiment_id)
    print(f"[adaptyv] quote URL: {quote_url}")
    if not quote_approved:
        return {
            "experiment_id": experiment_id,
            "stripe_quote_url": quote_url,
            "status": "waiting_for_confirmation",
            "next_step": "human must approve quote in Stripe; re-run with --yes-quote",
        }

    invoice = client.confirm_quote(experiment_id)
    print(f"[adaptyv] quote confirmed; invoice: {invoice.get('invoice_url')}")

    if not poll_results:
        return {
            "experiment_id": experiment_id,
            "invoice": invoice,
            "status": "submitted",
        }

    final = wait_for_done(
        client,
        experiment_id,
        on_status_change=lambda s: print(f"[adaptyv] status -> {s}"),
    )
    if final["status"] == "done":
        results = client.get_results(experiment_id)
        return {"experiment_id": experiment_id, "status": "done", "results": results}
    return {"experiment_id": experiment_id, "status": final["status"], "raw": final}


def _cmd_run(args) -> int:
    with open(args.spec) as f:
        spec = json.load(f)
    result = run_lifecycle(
        spec=spec,
        name=args.name,
        tags=args.tag,
        description=args.description,
        cost_approved=args.yes_cost,
        quote_approved=args.yes_quote,
        poll_results=args.poll_results,
    )
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=2)
        print(f"\n✓ Lifecycle result written: {args.out}")
    else:
        print(json.dumps(result, indent=2))
        print(f"\n✓ Lifecycle reached: {result.get('status', 'unknown')}")
    return 0


def _cmd_wait_quote(args) -> int:
    client = AdaptyvClient()
    url = wait_for_quote(client, args.id)
    print(url)
    print(f"\n✓ Quote URL retrieved for {args.id}")
    return 0


def _cmd_wait_done(args) -> int:
    client = AdaptyvClient()
    final = wait_for_done(
        client,
        args.id,
        on_status_change=lambda s: print(f"[adaptyv] status -> {s}"),
    )
    print(json.dumps(final, indent=2))
    print(f"\n✓ Experiment {args.id} reached terminal status: {final['status']}")
    return 0


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    run = sub.add_parser("run", help="Run the full lifecycle")
    run.add_argument("--spec", required=True,
                     help="Path to JSON file with the experiment_spec body")
    run.add_argument("--name", required=True)
    run.add_argument("--description")
    run.add_argument("--tag", action="append", help="Repeat for multiple tags")
    run.add_argument("--yes-cost", action="store_true",
                     help="Confirm the cost estimate (human approval gate)")
    run.add_argument("--yes-quote", action="store_true",
                     help="Confirm the Stripe quote (human approval gate)")
    run.add_argument("--poll-results", action="store_true",
                     help="Block until done and fetch results")
    run.add_argument("--out")
    run.set_defaults(func=_cmd_run)

    wq = sub.add_parser("wait-quote")
    wq.add_argument("--id", required=True)
    wq.set_defaults(func=_cmd_wait_quote)

    wd = sub.add_parser("wait-done")
    wd.add_argument("--id", required=True)
    wd.set_defaults(func=_cmd_wait_done)

    args = p.parse_args()
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
