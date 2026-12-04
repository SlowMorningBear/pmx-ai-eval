"""Dispatch between the prespecified model extensions in the calibration corpus."""

from __future__ import annotations

from synthetic_factory.expanded_workflow import build_expanded_evidence
from synthetic_factory.reference_workflow import evaluate_release_task
from synthetic_factory.release_pbpk import build_pbpk_substudy, evaluate_pbpk_substudy
from synthetic_factory.release_poppk import build_poppk_substudy, evaluate_poppk_substudy
from synthetic_factory.release_qsp import build_qsp_substudy, evaluate_qsp_substudy


def build_release_substudy(task_id, tier, family):
    builders = {"poppk": build_poppk_substudy, "pbpk": build_pbpk_substudy, "qsp": build_qsp_substudy}
    return builders[family](task_id, tier)


def evaluate_release_substudy(plan, tables):
    model = plan["model_kind"]
    if model == "poppk":
        return evaluate_poppk_substudy(plan, tables)
    if model == "pbpk":
        return evaluate_pbpk_substudy(plan, tables)
    if model == "qsp":
        return evaluate_qsp_substudy(plan, tables)
    raise ValueError(f"Unknown model substudy {model!r}.")


def _release_modeled_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan):
    return build_expanded_evidence(workspace, joined, profiles, primary, assignment, diagnostics, plan,
                                   model_evaluator=evaluate_release_substudy)


def evaluate_modeled_task(workspace, write_outputs=False):
    return evaluate_release_task(workspace, write_outputs, evidence_builder=_release_modeled_evidence)
