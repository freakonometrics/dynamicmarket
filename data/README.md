# Inputs and units

The bundled CSV files are the reference export for manuscript v25. They allow a reader to regenerate the display and the derived quantities without a long optimization run. Keep these data fixed when changing the solver. Use the full workflow to generate new results under fresh/.

## Provenance

| Manuscript | Input | What is preserved |
| --- | --- | --- |
| Table 1 | Quote block in replication.qmd | Issued counts and mean annual premiums conditional on a quote, transcribed from the paper. The eight rows refer to two hazards and four anonymized providers. There are no address-level records in this release. |
| Table 2 | Parameter block in replication.qmd | Population, risk, demand, initial state, constraints, optimization settings and design grids. |
| Figures 1–7 and Tables 3–6 | DIAGNOSTICS_FIGURES_T100.csv | 18 trajectories, dates 0 to 100, three insurers and three classes. The 16,362 rows give the class-level inputs for quotes, shares, composition, margins and loss ratios. |
| Tables 7–10 | presence_constraint_activity_T100.csv, simulation_diagnostics.csv, extra_projections.csv, stationarity_window.csv, anchor_freeze_diagnostics_T100.csv, price_bound_activity.csv | Solver summaries for the original twelve paths, price-change diagnostics for the benchmark anchors, and the six remaining first dates and counts transcribed from the extended comparison. |
| B.6 | audited_KKT_archived.csv, audited_replays_archived.csv, historical_checks_T50_archived.csv, COMPARAISON_REFERENCE_T50.csv | Independent audit of 12 projections, eight local reoptimizations, prefix discrepancies through date 33, and earlier 50-update checks. The full run adds direct six- and fifty-update replays. |
| Table 11 | sensitivity_panel.csv, sensitivity_slacks.csv, sensitivity_diagnostics.csv | Nine one-factor runs. Class aggregates give terminal shares, quote gaps and profits. Dated minima give the count of near-binding dates. The diagnostic file supplies the final-window maximum. |
| Table 12 | audit_08_09.csv, reported_summary.csv, guarded_benchmark_seed123.csv | Five reporting thresholds on each of two paths. The original console output supplies the first shortfall dates and the reported solver status counts. The guarded benchmark documents the first four halvings. |
| B.2 and Table 13 | bounds.csv, summary.csv, paths.csv | Four matched pairs and eight smaller steps. The panel contains 16 × 101 × 3 observations. Pairwise cell maxima are preserved in the bounds export. |

## Definitions

- Insurers A, B and C use national, commune and commune-by-class pricing. The scenario indicates the partition used to enforce market-share floors.
- Classes 0, 1 and 2 denote low, moderate and high exposure. The main panel stores shares as fractions. A market share divides by class population. Portfolio composition divides by the insurer's book size. The path columns ending in _pct are already percentages.
- The expected book loss ratio divides expected claims by earned premiums. Class profit subtracts claims from those premiums. Date-100 profits are for that date only. Prices and margins in the synthetic experiments are in normalized units. Only Table 1 uses euros.
- Lagged audit thresholds are in share units. The maximum and mean in audit_08_09.csv are percentage points. In reported_summary.csv they are fractions. The cumulative column of that file sums shortfalls across observations. The cumulative constraint is identified separately by the type field.
- Seed, rate, monitoring rule and anchor jointly identify a main case. The auxiliary grids repeat several specifications. These are replications of the same synthetic populations.

## Replication scope

The original supplement identifies R 4.6.2 for the main panel export. The bounds and damping session records R 4.6.2 on macOS with nloptr 2.2.1. The new notebook and short solver checks were tested on Linux with R 4.5.0, knitr 1.50, rmarkdown 2.29, xfun 0.51, Quarto 1.6.43 and nloptr 2.2.1. The archive run uses the original numerical outputs. Full mode generates cell-level paths and checks the difference from the original series. Differing numerical libraries can change active sets and subsequent trajectories.

The OAT and lagged runs preserve the original order of floating-point operations when computing the starting quote. Normalizing the weights before or after multiplying by commune size gives the same formula, but the last bit can matter to a numerical solver.

The CSVs in tables/ preserve printed precision, including thousands separators. Use diagnostics/ and figures/ for numerical comparisons. The reference minimum in B.9 is 0.013719607632102 at seed 456 and damping 0.10. It rounds to 0.0137. The upper bounds in the KKT paragraph round outwards.
