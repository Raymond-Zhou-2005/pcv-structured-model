# Age–dose aggregation and the eight manuscript figures

This directory extends the v1.0.1 research archive. It contains the new
experiments, [error bound and proof](Proof.md), eight result tables and the
[PDF](figures/PDF) and [editable SVG](figures/SVG) versions of Figs 1–8.
The draft itself is distributed separately. Figure numbers in the older
paper/ directory refer to the November 2026 archive.

## Reproduction

From the repository root use Python 3.12 with the pinned requirements.
Run the integrity check in a fresh checkout before any regeneration.
Use normal Python execution with assertions enabled. Arial is required for
the reference figures. The numerical checks are independent of fonts.

~~~sh
python -m pip install -r requirements.txt
python verify_release.py
python aggregation/run.py
python aggregation/analyze.py
python aggregation/replay.py
python aggregation/check_results.py
python aggregation/draw_aggregation.py
python aggregation/draw_panels.py
python aggregation/check_results.py --figures
~~~

These commands use the existing application solver, archived inputs and
trajectory files. They write to aggregation/build/ and leave the reference
tables and figures in place. The optional last check compares the rendered
PDFs at 144 dpi and checks both sets of SVGs for editable text and absence of
raster images. Different system fonts and rendering libraries can affect pixels.

To recompute the original 144 configurations, numerical experiments and
cohort simulations, run the following in a second clean checkout. The original
pipeline rewrites generated outputs. Then repeat the aggregation commands
above in that checkout, starting with run.py.

~~~sh
python verify_release.py
python reproduce.py --with-cohort
~~~

## What the comparisons measure

The same solver advances five representations over 120 monthly steps.
Each has 24 product-by-mechanism scenarios, 12 matched indirect-protection-off
scenarios and an unvaccinated comparator. The 185 runs include 37 structured
controls. The four reconstructions use independence, minimum ages alone,
age and rollout constraints, or pooling confined to the post-visit age block.
Only the last rule retains the younger joint distribution. The two simplest
rules can assign children born before rollout to the programme.

A fixed-mechanism comparison changes representation. In contrast, 000 versus
111 changes delivery (D), waning (W) and gradual indirect protection (G).
With G = 0 the annual target remains active. Setting H = 1 removes indirect
protection. Each product runs separately. The signed error is the reconstructed
prediction minus the structured prediction, expressed as a percentage of
the absolute structured value where indicated. Benefits use each method's own
unvaccinated baseline. Net savings equal negative incremental costs.

In 111, the rollout-constrained reconstruction raised episodes by 8.7–11.5%
and lowered QALY gains by 7.3–7.7% and net savings by 3.8–5.3%.
In 110, net savings increased by 0.2–2.2%. The two-point bound establishes
information loss. Error direction depends on the outcome and reconstruction.
These are deterministic comparisons under the study assumptions.

## Evidence map

| File in data/ | Rows | Contents |
|---|---:|---|
| swap.csv | 8 | Two 50,000-child populations under four prediction rules, one month, Fig 3A |
| runs.csv | 185 | Ten-year totals and per-100,000-birth outcomes |
| diagnostics.csv | 185 | Margin and balance errors, eligibility, state and multiplier bounds |
| reference_errors.csv | 37 | Structured minus archived values for 13 outcomes |
| contrasts.csv | 144 | Four alternatives by 36 vaccinated scenarios, Fig 3B–D |
| replay111.csv | 15 | Fixed monthly margins and dose counts in 111, per 100,000 births |
| interactions.csv | 1,200 | Paired changes in signed and absolute errors when mechanisms change |
| net_benefit.csv | 144 | Savings and QALY differences, positive crossover in USD per QALY where defined |

| Figure | Source |
|---|---|
| 1–2 | Clinical pathways and mathematical representations in draw_panels.py |
| 3 | swap.csv and contrasts.csv from this analysis, rendered by draw_aggregation.py |
| 4 | Final/outputs/runs, including states.npz, herd.csv and monthly.csv |
| 5 | Final/outputs factorial, Shapley, herd contribution and interaction tables |
| 6 | Final/outputs/schedules.csv |
| 7 | revision/data sensitivity, AOM and mortality tables plus Final/outputs/factorial.csv |
| 8 | revision/data CTMC, manufactured solution and refinement tables plus revision/outputs absorbing-event and replicate tables |

Final/outputs is under research/inputs. Both drawing scripts also generate TIFFs locally.

## Reproduction record

The reference run used Python 3.12.7 on Windows with NumPy 1.26.4,
pandas 2.2.2 and SciPy 1.13.1. The original solver and inputs are from
v1.0.1 (e9694477f7604eccc8933e79c5118098af9ce8d3).
The baseline rerun passed 811/811 repository checks including all 144
state arrays at relative tolerance 1e-12 and absolute tolerance 1e-7.
Two state arrays were bitwise equal. The CFR and constructed CTMC audits
passed 2,595/2,595 and 128/128 checks. The four cohort scenarios used
1,000 replicates each and passed 16/16 mean comparisons.

The reconstruction checker compares regenerated data against stored data
with relative tolerance 1e-10 and absolute tolerance 1e-7. For residuals
against archived structured outcomes it applies the original analysis
tolerances (1e-9 relative, 1e-7 absolute) to the underlying quantities.
It also tests reported rounding, direction changes and the fixed-dose replay.
The parameter ledgers in the parent archive describe the assumptions behind
the inputs. Numerical agreement does not establish empirical validity.
