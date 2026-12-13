
### Export details

Report period-one SEQUENCE in source_population for D1. In source_decisions the column for the active source ID is named event. Limit rows to keys appearing anywhere in history.csv. If such a key has no active event, apply its baseline disposition. An exclusion found only in sample_adjudication.csv with no corresponding history key affects source_samples, source_periods and downstream results but never adds a decision row. This matters when the original ledger changes.

The five group weights are relative within each scoring dimension. Samples, decisions and membership use analysis_population. Periods use calculation. Summaries use diagnostics. The period fraction is twice the number of complete keyed matches divided by the sum of expected and submitted rows. No duplicate key earns credit. Independent transfer qualification uses all five tables regardless of weight.
