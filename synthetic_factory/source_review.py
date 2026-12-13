"""As-of specimen adjudication for the two fixed historical PK studies."""
from datetime import datetime, timezone
import json

import numpy as np
import pandas as pd

from synthetic_factory.reference_exposure import standardize_records, summarize_exposure


def _source_utc(value):
    instant = datetime.strptime(value, "%Y-%m-%dT%H:%M:%SZ")
    return instant.replace(tzinfo=timezone.utc)


def source_history(history, specimens):
    """Validate the whole ledger before computing any snapshot."""
    events = {}
    ids = set()
    for row in history.sort_values(["effective_utc", "source_id"]).itertuples(index=False):
        key = (row.USUBJID, row.PERIOD, row.NOMTIME)
        if key not in specimens or not row.source_id.strip() or row.source_id in ids or not row.reason.strip():
            raise ValueError("Invalid source ID, specimen or reason")
        ids.add(row.source_id)
        when = _source_utc(row.effective_utc)
        chain = events.setdefault(key, [])
        if row.version != len(chain)+1 or row.supersedes != (chain[-1].source_id if chain else ""):
            raise ValueError("Invalid source predecessor or version")
        if chain:
            prev = chain[-1]
            if (when <= _source_utc(prev.effective_utc) or row.field != prev.field or
                    (prev.status, row.status) != ("CONFIRMED", "UNRESOLVED")):
                raise ValueError("Invalid source transition")
        elif (row.field, row.status) not in {("identity", "CONFIRMED"), ("shape", "OPEN")}:
            raise ValueError("Invalid initial decision")
        chain.append(row)
    return events


def source_asof(events, baseline, view, settings):
    cutoff = _source_utc(settings["through"])
    rejected, decisions = baseline.copy(), []
    for key, chain in sorted(events.items()):
        active = next((r for r in reversed(chain) if _source_utc(r.effective_utc) <= cutoff), None)
        status = active.status if active else "NONE"
        if status == "CONFIRMED" or (settings["exclude_unresolved"] and status == "UNRESOLVED"):
            rejected.add(key)
        elif status == "UNRESOLVED":
            rejected.discard(key)
        if key in rejected:
            action = "SENSITIVITY_EXCLUDE" if status == "UNRESOLVED" else "EXCLUDE"
        else:
            action = "RETAIN" if active is None else "RETAIN_FLAG"
        decisions.append(dict(view=view, subject=key[0], period=key[1], nominal=key[2],
                              event=active.source_id if active else "NONE", status=status, action=action))
    return rejected, decisions
