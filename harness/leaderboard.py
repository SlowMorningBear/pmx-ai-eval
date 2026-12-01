"""Statistical leaderboard aggregator with 95% Wilson confidence intervals."""

from __future__ import annotations

import math
from collections import Counter
from typing import Any, Dict, List


def wilson_ci_95(successes: int, n: int) -> List[float]:
    """Compute 95% Wilson score confidence interval for a pass-rate proportion."""
    if n <= 0:
        return [0.0, 0.0]
    z = 1.959963984540054
    p = successes / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / n)
    return [round(max(0.0, center - half) * 100.0, 2), round(min(1.0, center + half) * 100.0, 2)]


def aggregate_leaderboard(reports: List[Dict[str, Any]], pass_threshold: float = 80.0) -> Dict[str, Any]:
    """Aggregate per-task diagnostics.json reports into stratified benchmark metrics."""
    def _summarize(items: List[Dict[str, Any]]) -> Dict[str, Any]:
        n = len(items)
        if n == 0:
            return {"n_tasks": 0, "mean_score": 0.0, "pass_rate_pct": 0.0, "pass_rate_ci95": [0.0, 0.0], "hard_cap_rate_pct": 0.0}
        mean_score = sum(float(r["final_score"]) for r in items) / n
        n_pass = sum(1 for r in items if float(r["final_score"]) >= pass_threshold)
        n_capped = sum(1 for r in items if len(r.get("hard_gates_triggered", [])) > 0)
        return {
            "n_tasks": n,
            "mean_score": round(mean_score, 2),
            "pass_rate_pct": round((n_pass / n) * 100.0, 2),
            "pass_rate_ci95": wilson_ci_95(n_pass, n),
            "hard_cap_rate_pct": round((n_capped / n) * 100.0, 2),
        }

    by_tier: Dict[str, Any] = {}
    for tier in ["Classic", "A", "B", "C"]:
        by_tier[tier] = _summarize([r for r in reports if r.get("tier") == tier])

    by_domain: Dict[str, Any] = {}
    for dom in sorted({r.get("domain", "UNKNOWN") for r in reports}):
        by_domain[dom] = _summarize([r for r in reports if r.get("domain") == dom])

    failure_counts = Counter()
    gate_counts = Counter()
    for r in reports:
        for fc in r.get("failure_classes", []):
            failure_counts[fc] += 1
        for hg in r.get("hard_gates_triggered", []):
            gate_counts[hg] += 1

    return {
        "overall": _summarize(reports),
        "by_tier": by_tier,
        "by_domain": by_domain,
        "failure_class_counts": dict(failure_counts.most_common()),
        "hard_gate_counts": dict(gate_counts.most_common()),
    }
