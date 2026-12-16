"""Diagnostic partition of the coverage register's primary fields, without score changes."""
import json
from collections import Counter

from harness.bank_coverage import PRIMARY
from harness.scorers.contracts import canonical_metric


def classify(repo, report):
    domain = report.get("domain")
    name = report["task_id"]
    metric = PRIMARY[domain][2] if domain in PRIMARY else None
    role = "unclassified"
    sections = {}
    if metric:
        schema = repo / "tasks" / name / "solution_schema.json"
        props = json.loads(schema.read_text(encoding="utf-8"))["properties"]
        fields = props["metrics"].get("properties", {})
        sections = props.get("benchmark_evidence", {}).get("properties", {})
        if metric in fields:
            options = {canonical_metric(metric, v) for v in fields[metric].get("enum", []) if v is not None}
            if domain in ("D1", "D3"):
                role = "count"
            elif len(options) == 1:
                role = "fixed"
            elif len(options) > 1:
                role = "choice"

    details = report.get("details", {})
    raw = details.get("metric_checks", {}).get(metric, {}).get("status", "UNAVAILABLE")
    outcome = "NOT_APPLICABLE"
    if role == "choice":
        if details.get("replay_status") != "completed":
            outcome = "NO_REPLAY"
        elif report["hard_gates_triggered"]:
            outcome = "GATED"
        else:
            outcome = "MATCH" if raw == "PASS" else "MISMATCH"

    def group(key):
        if key not in sections:
            return "NOT_APPLICABLE"
        return details.get("evidence_checks", {}).get(key, {}).get("status","UNAVAILABLE")

    return dict(primary_metric=metric, signal_kind=role, metric_status=raw, choice_result=outcome,
                decision_claims=group("decision_claims"), decision_scope=group("decision_scope"))


def _counts(rows):
    counts = Counter(row["choice_result"] for row in rows)
    n = len(rows)
    clean = counts["MATCH"] + counts["MISMATCH"]
    assert clean + counts["GATED"] + counts["NO_REPLAY"] == n
    return dict(assigned=n, matched=counts["MATCH"], mismatched=counts["MISMATCH"],
                gated=counts["GATED"], no_replay=counts["NO_REPLAY"],
                fraction_matching_assigned=counts["MATCH"]/n if n else None,
                fraction_matching_clean=counts["MATCH"]/clean if clean else None)


def summarize(repo, reports):
    rows = {r["task_id"]:classify(repo,r) for r in reports}
    if len(rows)!=len(reports):
        raise ValueError("Repeated tasks in primary signal report")
    choices = [r for r in reports if rows[r["task_id"]]["signal_kind"]=="choice"]
    roles = Counter(row["signal_kind"] for row in rows.values())
    return dict(version=1, role_counts={k:roles[k] for k in ("count","fixed","choice","unclassified")},
                choices=_counts([rows[r["task_id"]] for r in choices]),
                choices_by_domain={d:_counts([rows[r["task_id"]] for r in choices if r["domain"]==d])
                                   for d in sorted({r["domain"] for r in choices})},
                mismatches_at_least_95=sorted(r["task_id"] for r in choices
                    if r["final_score"]>=95 and rows[r["task_id"]]["choice_result"]=="MISMATCH"),
                tasks=rows)
