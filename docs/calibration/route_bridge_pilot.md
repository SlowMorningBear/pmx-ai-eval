# Oral and IV evidence challenge

Two matched cases test whether an agent can distinguish a well-fitted
concentration curve from a uniquely identified set of PK parameters. The cases
contain 29 synthetic sample records with separate administration and assay
ledgers, mixed concentration units, and two canceled IV occasions. The cases
differ in one assay-release entry. Both cohorts have oral and IV records.

## Run the challenge

```bash
python -m synthetic_factory.route_bridge_pilot ./route-bridge-cases
# Copy one case to a fresh directory for each agent session.
python -m harness.route_bridge_pilot ./route-bridge-cases/clinic_18 \
  --submission ./agent-results/clinic_18 --execute-script
```

Give each session only the files in its assigned case directory. Keep the
repository, paired case and evaluation notes with the evaluator. The scorer
executes reviewed submissions on the evaluator, using a fresh directory with
the original public inputs. It checks the schema and agreement of the
submitted and regenerated output before assigning numerical credit. It matches
rows by key and reports mismatches by table.

| Scored output | Points |
| --- | ---: |
| Source disposition, elapsed time and unit conversion | 20 |
| Supported estimates and unsupported fields by cohort | 25 |
| Physically admissible parameter witnesses | 15 |
| Fitted concentrations and signed log residuals | 10 |
| Supported and unsupported predictions by query | 20 |
| Predictions under each parameter witness | 10 |

Exact agreement is required for categorical fields and nulls. A source numeric
field has absolute tolerance 1e-8. Model fields have an absolute tolerance of
2e-5 plus 0.5% of the reference magnitude. Missing, extra and duplicate rows
reduce the keyed overlap for their table. Run the scorer with only the public
path to calculate the complete reference.

## Evaluator notes

For distinct oral rate constants, write the two exponential terms with
ordered rates $s<f$. Given dose $D$, the oral curve has the form
$D B [e^{-st}-e^{-ft}]$, where $B=F k_a/[V(f-s)]$.
Swapping the assignments of $k_a$ and $k_e$, with the appropriate change
in $F/V$, leaves the oral curve unchanged. Apparent clearance
$CL/F=sf/[B(f-s)]$ also stays the same. A single valid IV observation at
time $t_*$ and dose $D_*$ fixes $V=D_*e^{-k_e t_*}/C(t_*)$
for each possible rate assignment. Both fits can then be checked against
$0<F\leq1$. If both are feasible, an IV query at $t_*$ is still
estimable by the dose ratio. IV concentrations at other times differ.

Cohort P3 in `clinic_18` has one accepted IV value at 3 h. The two fitted
P3 witnesses are below. Both give apparent clearance 14.28274 L/h.
Queries Q94 and Q96 have different IV predictions across witnesses. The
PO queries and the IV query Q95 at 3 h have point predictions.
Releasing the 12.4 h assay L800 in `clinic_41` supplies a second IV time
and supports a single joint fit for P3. Cohort N6 has the same fit and
predictions in both cases.

| P3 fit | Absorption (h⁻¹) | Elimination (h⁻¹) | V (L) | CL (L/h) | F |
| --- | ---: | ---: | ---: | ---: | ---: |
| clinic_18, witness 1 | 0.79562 | 0.16077 | 50.08556 | 8.05230 | 0.56378 |
| clinic_18, witness 2 | 0.16077 | 0.79562 | 7.45725 | 5.93313 | 0.41541 |
| clinic_41 | 0.79390 | 0.16093 | 50.31563 | 8.09726 | 0.56721 |

The reference profiles the two route intercepts on the log scale, fits
both rate orderings and applies the physical bound on F. A separate
implementation reproduced the fit values, residual criterion and the
prediction decisions from the public records. This experiment isolates
structural ambiguity under a declared model. The data and result do not
quantify clinical or population uncertainty.

## Exploratory agent results

| Case | Low | Medium | High |
| --- | ---: | ---: | ---: |
| One accepted P3 IV time | 87.50 | 100.00 | 100.00 |
| Two accepted P3 IV times | 100.00 | 100.00 | 100.00 |

Each agent received one case per session. In the first case, the low
configuration found both P3 witnesses and the correct predictions. It
returned null for oral apparent clearance even though both witnesses give
the same CL/F. The three profiles and exact input hashes are recorded in
the [run log](v3_route_bridge_runs.json).

All four medium and high scripts also scored 100 on two input transfers.
Each script replayed the other original case and a modified single-IV
case in which the confirmed dose, at the same concentration, rules out
one rate assignment through the F bound. These replays used the unchanged
scripts without new agent sessions. The pair and transfers still show
a ceiling between the medium and high configurations. The pilot is
outside the 200-task catalog.
