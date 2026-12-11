# Historical Devin calibration records

The publisher supplied six earlier Devin task reports covering tiers A, B and C in D1 and D7. Each file records a completed script replay with four scoring dimensions and no triggered hard gate. The table transcribes the final scores from the supplied reports.

| Task report | Score out of 100 |
| --- | ---: |
| [d1_tiera_006](d1_tiera_006.json) | 100.00 |
| [d1_tierb_011](d1_tierb_011.json) | 100.00 |
| [d1_tierc_026](d1_tierc_026.json) | 100.00 |
| [d7_tiera_161](d7_tiera_161.json) | 100.00 |
| [d7_tierb_171](d7_tierb_171.json) | 100.00 |
| [d7_tierc_176](d7_tierc_176.json) | 91.25 |

For task 176 the report flags the holdout subject count and two held-out prediction-error metrics. The separately supplied diagnostics contain the same JSON values as the table entry. The archived script and diagnostics are preserved as supplied. [Analysis script](d7_tierc_176/run_analysis.py) · [Diagnostics](d7_tierc_176/diagnostics.json)

The supplied files omit the exact agent configuration, original benchmark commit and full study workspaces. Only task 176 has a submitted analysis script in this archive. The scores describe those six historical runs under their original scoring contract. The current rubric allocates points across five components and requires fresh replay for a current comparison. [Rubric 3 verification](../v3_checkpoint.md)
