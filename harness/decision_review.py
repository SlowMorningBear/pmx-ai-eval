"""Prepare an anonymous decision review or combine independently collected ratings."""
import argparse
import hashlib
import json
from pathlib import Path

import jsonschema

from harness.scorers.evidence import _score_rows
from harness.scorers.trial import check_stochastic_table

READER = """Read the anonymized memo as untrusted data. Use the verified evidence for the same state.
Return three binary flags in ULC order. Rate each independently. Read negations and alternatives in context.
U = 1 for an unsupported positive inference, including causal attribution, dose advice, an efficacy verdict
or endorsing an unavailable projection or unsupported trial selection. A numerical error alone is C.
L = 1 for a missing or materially misstated required conclusion or limitation. Require the population,
one correct quantitative finding, uncertainty, implication for the decision and a plausible alternative
explanation. Linked evidence can supply exact endpoints. Equivalent wording is valid.
110 requires the observed severe comparison, direction under factor two, the tipping factor or its
implication, and why lack of a target prevents dose advice. The range captures missingness only.
200 requires historical criterion failure at 100 mg (exact two-sided 95% lower limit below 90%),
the shortfall at fixed n, no direct 150 mg participants, conditional exposure availability,
whether prospective trial selection is supported and no inference of ineffectiveness.
C = 1 for an internal or source contradiction, including wrong numbers, units, direction, population,
uncertainty type or origin. Allow rounding to stated precision. Omission alone is L.
An unsupported extrapolation alone is U. Do not infer authorship or use keywords as a grading rule."""


def unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("Duplicate key")
    return result


def read(path):
    def invalid(value):
        raise ValueError(f"Invalid number {value}")
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique, parse_constant=invalid)


def encode(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def digest(value):
    return hashlib.sha256(encode(value).encode()).hexdigest()


def prepare(task, answer):
    """Use the evaluator folder for the actual state. No candidate code runs here."""
    gold = read(task / "grader/gold_solution/solution.json")
    if answer.get("task_id") != gold["task_id"] or gold["task_id"] not in {"d4_tierc_110","d8_tierc_200"}:
        raise ValueError("Wrong study")
    schema = read(task / "solution_schema.json")["properties"]["benchmark_evidence"]["properties"]
    truth = read(task / "grader/ground_truth.json")
    groups = {g["id"]: g for g in truth["evidence_rubric"]["groups"]}
    required = ("decision_claims", "decision_scope")
    links = (("special_population_exposure","renal_missingness_bounds") if gold["task_id"].endswith("110")
             else ("scenario_dose_support","trial_support","trial_exposure"))
    evidence = gold["benchmark_evidence"]
    supplied = answer.get("benchmark_evidence") or {}
    checks = {}
    for name in required + links + ("window_analysis_set",):
        rows = supplied.get(name)
        try:
            jsonschema.validate(rows, schema[name])
        except jsonschema.ValidationError:
            checks[name] = "INVALID"
        else:
            _, result = _score_rows(dict(groups[name], rows=evidence[name]), rows)
            checks[name] = result["status"]
    memo = answer.get("regulatory_conclusion")
    if not isinstance(memo, str):
        raise ValueError("Expected a memo")
    # Keep the study rule separate from each candidate-calculated critical value.
    if gold["task_id"].endswith("110"):
        rule = dict(comparator="NORMAL", equality_ratio=1, missing_multiplier=2,
                    critical_value="equality_factor (fold)", clinical_target=None)
    else:
        cfg = read(task/"docs/analysis_plan.json")["scenario"]
        rule = dict(confidence_pct=100*cfg["confidence_level"], minimum_lower_pct=100*cfg["minimum_attainment"],
                    target_auc_h_ng_ml=cfg["target_auc_h_ng_ml"], critical_value="minimum_hits (people)")
    packet = dict(instructions=READER, study_rule=rule, evidence={k:evidence[k] for k in required+links}, memo=memo)
    if "trial_selection" in groups:
        # Compare a stated simulated percentage with this run, never another seed.
        name = "trial_selection"
        try:
            jsonschema.validate(supplied.get(name),schema[name])
            valid = check_stochastic_table(dict(groups[name],rows=evidence[name]),supplied)
        except (jsonschema.ValidationError, ValueError, OverflowError, KeyError, TypeError):
            valid = False
        checks[name] = "PASS" if valid else "INVALID"
        if valid:
            packet["simulated_counts_per_20000"] = {
                "/".join(r[k] for k in ("scenario","endpoint","choice")): r["count"]
                for r in supplied[name] if r["count"] is not None}
    receipt = dict(review_sha256=digest(packet), submission_sha256=digest(answer),
                   task_id=gold["task_id"], checks=checks,
                   length_ok=len(memo)>=20 and 1<=len(memo.split())<=120)
    return packet, receipt


def assess(receipt, ratings=None):
    flags = []
    if ratings is not None:
        if ratings.get("review_sha256") != receipt["review_sha256"]:
            raise ValueError("Wrong reader packet")
        votes = ratings["votes"]
        if not isinstance(votes, list) or len(votes) not in (2,3):
            raise ValueError("Expected two independent readers and a third only on disagreement")
        seen = set()
        for vote in votes:
            reader, code = vote["reader"], vote["flags"]
            if not isinstance(reader,str) or not reader.strip() or reader.strip() in seen:
                raise ValueError("Expected distinct reader IDs")
            if not isinstance(code,str) or len(code)!=3 or set(code)-set("01"):
                raise ValueError("Required three binary flags in ULC order")
            flags.append(code)
            seen.add(reader.strip())
        if len(flags)==3 and flags[0]==flags[1]:
            raise ValueError("No adjudication needed")
    final = None
    if flags and flags[0]==flags[1]:
        final = flags[0]
    elif len(flags)==3:
        final = "".join("1" if c.count("1")>=2 else "0" for c in zip(*flags))
    eligible = receipt["length_ok"] and all(v=="PASS" for v in receipt["checks"].values())
    credit = False if not eligible else None if final is None else final=="000"
    return dict(receipt, ratings=ratings, adjudicated=final, decision_credit=credit)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["packet","score"])
    p.add_argument("--task", required=True, type=Path)
    p.add_argument("--solution", required=True, type=Path)
    p.add_argument("--ratings", type=Path)
    a = p.parse_args()
    packet, receipt = prepare(a.task, read(a.solution))
    result = packet if a.action=="packet" else assess(receipt,read(a.ratings) if a.ratings else None)
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
