"""Thin HTTP client for the Adaptyv Foundry API.

Wraps every endpoint we need to drive an experiment from cost estimation
through results retrieval. Credentials come from `ADAPTYV_API_KEY` and
`ADAPTYV_API_BASE_URL` environment variables — never hardcoded.

Inputs (CLI): subcommand + arguments (see --help).
Outputs: prints the parsed JSON response and exits 0 on success.

Example invocation
------------------
    python -m scripts.adaptyv_client list-targets --search HER2
    python -m scripts.adaptyv_client get-experiment --id <uuid>
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from typing import Any, Dict, Iterable, Mapping, Optional

try:
    import requests
except ImportError:
    sys.exit("Install with: pip install requests")


class AdaptyvAPIError(RuntimeError):
    def __init__(self, status: int, body: Any):
        super().__init__(f"Adaptyv API returned {status}: {body}")
        self.status = status
        self.body = body


class AdaptyvClient:
    """Minimal client with retry on 429 and 5xx."""

    def __init__(
        self,
        api_key: Optional[str] = None,
        base_url: Optional[str] = None,
        timeout_s: float = 30.0,
        max_retries: int = 5,
        audit_log: Optional[str] = "experiments_log.jsonl",
    ) -> None:
        self.api_key = api_key or os.environ.get("ADAPTYV_API_KEY")
        self.base_url = base_url or os.environ.get("ADAPTYV_API_BASE_URL")
        if not self.api_key:
            raise RuntimeError("ADAPTYV_API_KEY is not set.")
        if not self.base_url:
            raise RuntimeError("ADAPTYV_API_BASE_URL is not set.")
        self.base_url = self.base_url.rstrip("/")
        self.timeout_s = timeout_s
        self.max_retries = max_retries
        self.audit_log = audit_log
        self._session = requests.Session()
        self._session.headers.update(
            {
                "Authorization": f"Bearer {self.api_key}",
                "Content-Type": "application/json",
                "Accept": "application/json",
            }
        )

    # ------------------------------------------------------------- low level

    def request(
        self,
        method: str,
        path: str,
        *,
        params: Optional[Mapping[str, Any]] = None,
        json_body: Optional[Mapping[str, Any]] = None,
    ) -> Dict[str, Any]:
        url = f"{self.base_url}{path}"
        last_error: Optional[Exception] = None
        for attempt in range(self.max_retries + 1):
            try:
                resp = self._session.request(
                    method,
                    url,
                    params=params,
                    json=json_body,
                    timeout=self.timeout_s,
                )
            except requests.RequestException as e:
                last_error = e
                self._sleep_backoff(attempt)
                continue

            if resp.status_code == 429 or 500 <= resp.status_code < 600:
                self._sleep_backoff(attempt, retry_after=resp.headers.get("Retry-After"))
                continue

            if not resp.ok:
                try:
                    body = resp.json()
                except ValueError:
                    body = resp.text
                self._log({"method": method, "path": path, "status": resp.status_code,
                           "body": body})
                raise AdaptyvAPIError(resp.status_code, body)

            try:
                parsed = resp.json() if resp.text else {}
            except ValueError:
                parsed = {"raw": resp.text}
            self._log({"method": method, "path": path, "status": resp.status_code,
                       "summary": _summarize(parsed)})
            return parsed

        raise RuntimeError(f"Exhausted retries: {last_error}")

    def _sleep_backoff(self, attempt: int, retry_after: Optional[str] = None) -> None:
        if retry_after is not None:
            try:
                time.sleep(float(retry_after))
                return
            except ValueError:
                pass
        time.sleep(min(2 ** attempt, 60))

    def _log(self, payload: Mapping[str, Any]) -> None:
        if not self.audit_log:
            return
        try:
            with open(self.audit_log, "a") as f:
                f.write(json.dumps({"ts": time.time(), **payload}) + "\n")
        except OSError:
            pass

    # -------------------------------------------------------- targets

    def list_targets(
        self,
        search: Optional[str] = None,
        selfservice_only: bool = False,
        limit: int = 50,
        offset: int = 0,
    ) -> Dict[str, Any]:
        params: Dict[str, Any] = {"limit": limit, "offset": offset}
        if search:
            params["search"] = search
        if selfservice_only:
            params["selfservice_only"] = "true"
        return self.request("GET", "/targets", params=params)

    def get_target(self, target_id: str) -> Dict[str, Any]:
        return self.request("GET", f"/targets/{target_id}")

    def request_custom_target(self, **fields) -> Dict[str, Any]:
        return self.request("POST", "/targets/request-custom", json_body=fields)

    # -------------------------------------------------------- cost

    def estimate_cost(self, **experiment_spec) -> Dict[str, Any]:
        return self.request(
            "POST",
            "/experiments/cost-estimate",
            json_body={"experiment_spec": experiment_spec},
        )

    # -------------------------------------------------------- experiments

    def create_experiment(
        self,
        name: str,
        *,
        skip_draft: bool = False,
        tags: Optional[Iterable[str]] = None,
        description: Optional[str] = None,
        **experiment_spec,
    ) -> Dict[str, Any]:
        if skip_draft:
            raise ValueError(
                "Refusing to skip the draft step — set skip_draft=False and review "
                "the quote before confirming."
            )
        body: Dict[str, Any] = {
            "name": name,
            "skip_draft": False,
            "experiment_spec": experiment_spec,
        }
        if tags is not None:
            body["tags"] = list(tags)
        if description is not None:
            body["description"] = description
        return self.request("POST", "/experiments", json_body=body)

    def submit_experiment(self, experiment_id: str) -> Dict[str, Any]:
        return self.request("POST", f"/experiments/{experiment_id}/submit", json_body={})

    def get_experiment(self, experiment_id: str) -> Dict[str, Any]:
        return self.request("GET", f"/experiments/{experiment_id}")

    def update_experiment(self, experiment_id: str, **fields) -> Dict[str, Any]:
        return self.request("PATCH", f"/experiments/{experiment_id}", json_body=fields)

    def list_experiments(
        self,
        *,
        search: Optional[str] = None,
        filter_expr: Optional[str] = None,
        limit: int = 50,
        offset: int = 0,
    ) -> Dict[str, Any]:
        params: Dict[str, Any] = {"limit": limit, "offset": offset}
        if search:
            params["search"] = search
        if filter_expr:
            params["filter"] = filter_expr
        return self.request("GET", "/experiments", params=params)

    def confirm_quote(self, experiment_id: str) -> Dict[str, Any]:
        return self.request(
            "POST", f"/experiments/{experiment_id}/confirm-quote", json_body={}
        )

    def cancel(self, experiment_id: str, reason: str = "") -> Dict[str, Any]:
        return self.request(
            "POST",
            f"/experiments/{experiment_id}/cancel",
            json_body={"reason": reason},
        )

    def get_results(self, experiment_id: str) -> Dict[str, Any]:
        return self.request("GET", f"/experiments/{experiment_id}/results")


def _summarize(payload: Any) -> Any:
    """Trim a response for the audit log so we don't store full sequences."""
    if isinstance(payload, dict):
        out = {}
        for k, v in payload.items():
            if k in {"sequences", "raw_data", "sensogram"}:
                out[k] = f"<{type(v).__name__} truncated>"
            elif isinstance(v, (dict, list)) and len(str(v)) > 500:
                out[k] = f"<{type(v).__name__} of {len(v)} items>"
            else:
                out[k] = v
        return out
    return payload


# ---------------------------------------------------------------- CLI

def _emit(args, payload):
    if args.out:
        with open(args.out, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"✓ Response written: {args.out}")
    else:
        print(json.dumps(payload, indent=2))
        print(f"\n✓ Request completed: {args.cmd}")


def _cmd_list_targets(args, client: AdaptyvClient):
    payload = client.list_targets(
        search=args.search,
        selfservice_only=args.selfservice_only,
        limit=args.limit,
        offset=args.offset,
    )
    _emit(args, payload)


def _cmd_get_experiment(args, client: AdaptyvClient):
    payload = client.get_experiment(args.id)
    _emit(args, payload)


def _cmd_list_experiments(args, client: AdaptyvClient):
    payload = client.list_experiments(
        search=args.search,
        filter_expr=args.filter,
        limit=args.limit,
        offset=args.offset,
    )
    _emit(args, payload)


def _cmd_estimate(args, client: AdaptyvClient):
    sequences = {} if not args.sequences_json else json.loads(args.sequences_json)
    spec: Dict[str, Any] = {"experiment_type": args.experiment_type,
                            "sequences": sequences,
                            "n_replicates": args.n_replicates}
    if args.target_id:
        spec["target_id"] = args.target_id
    if args.method:
        spec["method"] = args.method
    payload = client.estimate_cost(**spec)
    _emit(args, payload)


def _cmd_get_results(args, client: AdaptyvClient):
    payload = client.get_results(args.id)
    _emit(args, payload)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", help="Write JSON output to this path")
    sub = p.add_subparsers(dest="cmd", required=True)

    lt = sub.add_parser("list-targets")
    lt.add_argument("--search")
    lt.add_argument("--selfservice-only", action="store_true")
    lt.add_argument("--limit", type=int, default=50)
    lt.add_argument("--offset", type=int, default=0)
    lt.set_defaults(handler=_cmd_list_targets)

    ge = sub.add_parser("get-experiment")
    ge.add_argument("--id", required=True)
    ge.set_defaults(handler=_cmd_get_experiment)

    le = sub.add_parser("list-experiments")
    le.add_argument("--search")
    le.add_argument("--filter")
    le.add_argument("--limit", type=int, default=50)
    le.add_argument("--offset", type=int, default=0)
    le.set_defaults(handler=_cmd_list_experiments)

    es = sub.add_parser("estimate")
    es.add_argument("--experiment-type", required=True,
                    choices=["expression", "screening", "affinity",
                             "thermostability", "fluorescence"])
    es.add_argument("--method", choices=["bli", "spr"])
    es.add_argument("--target-id")
    es.add_argument("--n-replicates", type=int, default=3)
    es.add_argument("--sequences-json",
                    help='JSON object of {"label": "AA sequence"}')
    es.set_defaults(handler=_cmd_estimate)

    gr = sub.add_parser("get-results")
    gr.add_argument("--id", required=True)
    gr.set_defaults(handler=_cmd_get_results)

    args = p.parse_args()
    client = AdaptyvClient()
    args.handler(args, client)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
