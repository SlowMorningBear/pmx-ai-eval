# Operational source reconciliation pilot

This is a synthetic agent assessment. Study clock times are hours from the
first planned study dose. Concentrations are in ng/mL and dose amounts in mg.
The public JSON plan gives the relevant observation window and study regimen.

## Source records

| Input | Primary key and role |
|---|---|
| `assignment.csv` | `dose_event_id` links the assigned subject, period, treatment, sequence, cohort, planned mass, route and site. |
| `dose_records.csv` | `record_id` identifies each report of one dose event. EDC is the reported source. Signed administration and pharmacy records are verified when `verified=1`. |
| `specimens.csv` | `specimen_id` identifies a specimen linked to one dose event and a nominal elapsed time. |
| `collection_records.csv` | `record_id` identifies one EDC, collection or nursing report of the specimen's study-clock time. |
| `lab_results.csv` | `result_id` identifies one initial measurement or retest of the same specimen, linked to an assay batch. `approved=1` records an authorized use. |
| `batch_qc.csv` | `qc_record_id` identifies the independent review of each `batch_id`. |
| `specimen_adjudication.csv` | `record_id` documents an independent confirmed problem with specimen identity. |

Dose amount and dose clock are reconciled independently. If verified reports
agree for a field, use that value. Cite the lexicographically first agreeing
verified record when correcting the EDC. If verified reports disagree, leave
that field unavailable. The reported EDC field is used if there is no verified
source. Unresolved amount leaves concentration analysis possible when the clock
is available. Unresolved clock makes scheduled exposure endpoints unavailable.

For a specimen clock, use a unique verified value with the same citation rule.
When verified clocks disagree, keep the EDC clock and flag the specimen as
unresolved. Compute elapsed sample time as selected sample study clock minus
selected dose study clock, rounded to six decimal places.

Apply confirmed sample identity exclusions at the specimen level. For an
initial result with failed batch QC, use the same-specimen retest only when it
is approved and its batch passed. At most one retest qualifies per specimen
in these tasks. Otherwise exclude the specimen from exposure analysis.
For a batch under investigation, keep the initial result in the
primary analysis and flag it for sensitivity analysis. An unusual value by
itself does not justify reassigning a clock, approving a retest, or excluding
another sample from that person. Keep every original source row.

## Populations and outputs

Include non-exploratory first-period profiles in the primary summaries. Report
exploratory lead-in as its own count. Use actual reconciled dose for
dose-normalized exposure and include only known positive amounts. For the D5
pilot, count randomized subjects with exactly two evaluable periods, positive
AUC and Cmax in both, and a confirmed or reported dose equal to the assigned
planned amount in both. This pilot measures eligibility for the comparison.

Use linear-up/log-down integration on recorded elapsed time, averaging
quantifiable concentrations at tied elapsed times. Use the prespecified common
AUC interval starting at elapsed time zero. Use zero at the beginning of an
isolated-dose profile if no measured value is available there. A subsequent
cycle needs a recorded zero-time anchor for window AUC. Leave AUC unavailable
if quantifiable follow-up does not span the full fixed interval. Before the
first quantified postdose record, use zero for BLQ values. Interior and
terminal BLQ remain unquantified. Compute Cmax from positive elapsed times.

For the unresolved-record sensitivity, remove only retained specimens with
conflicting verified collection times or batches under investigation.
Compute both geometric means among first-period non-exploratory subjects with
a calculable window AUC in both analyses. Report the paired sample size. Other
geometric means use positive values. For repeat dosing, cycle-2 trough is the
geometric mean of positive retained nominal predose concentrations in the
randomized cohort with an elapsed time within the plan's absolute predose
clock tolerance.

In `operations_review`, count events and specimens before exposure
eligibility. Count unique exploratory participants, eligible replacement
retests, failed specimens without an approved retest, retained unresolved
specimens, unresolved dose amounts and clocks and confirmed sample-clock
corrections. An unresolved specimen with two indicators counts once.

Use the following codes in `record_actions`. Log each non-routine disposition
with a stable `record_id` and its exact `source_record_id`.

| Type | Action | Source record to cite |
|---|---|---|
| DOSE | `USE_VERIFIED_AMOUNT`, `USE_VERIFIED_CLOCK` | Selected verified record, only for a correction |
| DOSE | `UNRESOLVED_AMOUNT`, `UNRESOLVED_CLOCK` | null when verified records disagree |
| SPECIMEN | `USE_VERIFIED_CLOCK` | Selected verified collection record, only for a correction |
| SPECIMEN | `RETAIN_UNRESOLVED_CLOCK` | EDC collection record retained in the primary analysis |
| SPECIMEN | `USE_APPROVED_RETEST` | Approved passing retest result |
| SPECIMEN | `EXCLUDE_FAILED_INITIAL` | Failed initial batch QC record |
| SPECIMEN | `RETAIN_INVESTIGATIONAL_BATCH` | Initial batch QC investigation record |
| SPECIMEN | `EXCLUDE_IDENTITY` | Independent confirmed identity adjudication |

Add each excluded specimen to `data_exclusion_log` with subject, period,
nominal hour and `EXCLUDE_SAMPLE_ONLY`. One specimen can have multiple distinct
record actions. The row-level audit may contain the selected, authorized, and
unresolved source records for each field.
