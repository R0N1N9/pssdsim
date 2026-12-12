# pssdsim: guide for researchers

*Technical description of the model, what is grounded in data and what is assumed, current results, limits, and how to reproduce. For a plain-language overview, see [GUIDE.md](GUIDE.md).*

Status: **hypothesis model with one fitted number.** Population susceptibility is fitted to a single published incidence estimate; nothing else is fitted to patient, animal or survey data. Not medical advice; no output is a treatment protocol.

## Purpose

Formalise the six mechanism hypotheses in [pssdatlas `research/proposal.md`](https://github.com/R0N1N9/pssdatlas/blob/main/research/proposal.md) as a coupled dynamical system, to (1) check that a "persistent state after drug clearance" is internally coherent, (2) find which quantities persistence depends on, (3) generate testable predictions, and (4) eventually support the design of the Stage B case-control study.

## Model

Eight state variables in [0, 1], integrated with fixed-step RK4 (`dt` = 2 days in analyses, 1 day for displayed trajectories) in `pssdsim/mechanisms.py`:

| Variable | Hypothesis | Healthy value | Driven down/up by |
|---|---|---|---|
| `N` neurosteroid tone | H1 | 1 | `I`, `E`, `H` |
| `P` peripheral small-fibre integrity | H2 | 1 | `I`, low `N`, `E` (recovery scaled by `N`) |
| `R` reward/dopamine tone | H3 | 1 | `C`, `I`, `E` |
| `V` end-organ vascular/tissue integrity | H4 | 1 | `H`, low `R`, `I`, `E` |
| `I` gut-brain/hypothalamic inflammation | H5 | 0 | self, low `N`, `H`, `E` |
| `H` autonomic hyperarousal/sleep loss | H6 | 0 | `C`, low `N`, `I`, `E` |
| `C` 5-HT2C rebound | H6a | 0 | self (gated by `E`), `E`, `H`, low `R` |
| `E` slow epigenetic/receptor "lock" | — | 0 | chronic load from `I`, `C`, low `N`, `H` |

Couplings use Hill functions (thresholds 0.48–0.52, coefficients 2.2–2.5). Self-reinforcing loops through `I`, `C` and `E` create a second stable state. The healthy state is an exact fixed point with no drug. Health index = 0.6 × weighted mean of `N, P, R, V` + 0.4 × (1 − weighted mean of `I, H, C, E`).

**Constants.** Every rate, threshold, coupling and drug-mapping weight is a named entry in `DEFAULT_CONSTANTS` (`mechanisms.py`). A `Model` is those defaults times a dict of multipliers, so any of them can be perturbed.

**People.** `PatientParameters` holds an overall `feedback_gain` and seven axis vulnerabilities. The population is log-normal: `feedback_gain` with sigma 0.30 around a fitted median, vulnerabilities with sigma 0.20 around 1. Below a gain of about 0.75 no second stable state exists.

**Drugs.** `make_trigger_drug` maps ChEMBL pKi at SLC6A4, SRD5A1/2, DRD2, HTR2C, HRH1 and ADRA2A/C onto on-drug perturbation rates and withdrawal rebound spikes (rebound peaks about 5 days after stopping, gone by 60). There are no floor terms: a drug with no mapped binding does nothing. CellGemma and FAERS are not inputs.

**Risk.** For a drug, dose and duration, `tipping_gain` bisects for the smallest `feedback_gain` that leaves a person below health 0.70 at 180 days after the last dose. Population risk is the log-normal tail above that gain, averaged over 24 sampled vulnerability sets.

**Treatment targets.** Eight abstract targets (`interventions.py`), each a set of boost/suppress rates. A strategy is a subset, applied together at intensity 0.8 for 120 days with a 14-day taper, followed by 90 untreated days. Outcome per patient: lasting (health >= 0.85 at the end), relapsed (gain of >= 0.15 on treatment, then lost) or none.

## What is grounded in data and what is assumed

| Element | Source | Grounded? |
|---|---|---|
| Which axes exist and how they are wired | Hypotheses H1-H6 from the atlas proposal | Literature-motivated structure, not fitted |
| Relative drug push | ChEMBL pKi via `pssdsim/data/atlas_snapshot.json` | Ordering from data; mapping weights **assumed**; pKi is affinity, not occupancy at a clinical dose |
| Population median `feedback_gain` | Fitted so mean SSRI risk at 180 days is 0.46% (Ben-Sheetrit et al. 2023) | **One fitted number**, to one retrospective estimate |
| Overall drug push scale (`DRUG_SCALE` = 0.35) | Chosen so a standard dose sits on the rising part of the dose-response curve | **Assumed**; not identifiable from one incidence figure |
| All rates, gains, Hill thresholds, couplings, target strengths | Hand-set | **Assumed** |
| FAERS genital-numbness reporting ratios | Held out | Used only to test the drug ranking |

## Current results

Full numbers: `docs/report.md`.

**Held-out check.** Spearman rank correlation between predicted risk and FAERS primary-suspect ROR, over the 6 drugs with both: -0.03. Mirtazapine has the highest ROR (25.8) and near-zero predicted risk; the pKi mapping has no route by which a drug without SERT, SRD5A or strong D2 engagement tips the system. The result is the same across `DRUG_SCALE` 0.25-0.60. Six drugs cannot confirm a model; they can fail one, and here they do.

**Robustness** (`analysis.treatment_robustness`; 100 model versions, every constant in `PERTURBABLE` multiplied by exp(N(0, 0.30)); four stuck archetypes per version, each placed 1.10-1.80x above their own tipping gain; all 255 target subsets):

- A stuck state existed in all 100 versions.
- Lasting recovery, best subset of each size: 18% (1 target), 67% (2), 92% (3), 98% (4).
- Average gain from adding a target: neurosteroid +31 points, chromatin reset +30, gut-brain inflammation +30, 5-HT2C +22, reward +11, sleep/autonomic +11, peripheral 0, vascular 0.
- Staggering starts versus starting together: 98% either way.
- `P` and `V` contribute nothing because in the current structure they are followers and cannot drive persistence. This under-represents H2 and H4, which recent human data (QST abnormalities, smooth-muscle loss) suggest may matter.

## Known limitations

- Persistence is a designed property of the equations; the model cannot currently discriminate bistability from slow monostable recovery or irreversible damage.
- No time-course data constrain any rate.
- The health index weights are arbitrary.
- The attractor a person lands in depends on their parameters, not on the trigger drug. That is a prediction real symptom data could contradict.
- Perturbations are independent and log-normal; correlated or structural error (wrong wiring) is not covered.

## The evidence page

`chemistry.py` and `verifier.py` are independent of the model. Compounds: SMILES fetched from PubChem, sanitised with RDKit, with CNS MPO, Lipinski/Veber and PAINS/Brenk alerts. Citations: each PMID resolved against Europe PMC, each quote matched verbatim against title or abstract, each labelled with an evidence tier. Results are cached in `pssdsim/data/verified_workbench.json` and rendered to `docs/workbench.html`. A passed check establishes that a paper says what is quoted, not that a hypothesis is true or a compound is useful.

## Roadmap

1. **Calibration targets** from published numbers: rat T0 vs T1 transcriptome effect retention (≈ 50% in NAc, ≈ 0 in hypothalamus; pssdatlas `analysis/REANALYSIS.md`), on-treatment vs persistent numbness rates (30.8% vs 13.2%; Pirani et al. 2025), recovery-time distributions from patient surveys, cross-class FAERS ordering. Fit with approximate Bayesian computation.
2. **Fix the drug mapping** so the held-out FAERS ordering is reproduced without fitting to it (the mirtazapine miss points at missing H1/alpha-2/5-HT2 routes).
3. **Model comparison** against slow-monostable and irreversible-damage alternatives. Discriminating observation: transient recovery "windows" after fever, anaesthesia or stress (reported at the 2026 Enduring Sexual Dysfunction World Congress), which a bistable model predicts after a large perturbation.
4. **Give `P` and `V` their own feedback** (e.g. disuse-driven smooth-muscle loss) so H2 and H4 are represented fairly.
5. **Virtual study designer:** which measurement panel best separates subgroups and how many patients Stage B needs.

## Reproducing

Python 3.10+, no dependencies for the model. RDKit and network access are needed only for `verify-workbench`. Node is used by one test that checks the browser port of the model against the Python.

```bash
python3 -m pssdsim sync-atlas                       # refresh data snapshot from pssdatlas
python3 -m unittest discover -s tests -v            # tests
python3 -m pssdsim simulate --drug paroxetine --days 180 --gain 1.0
python3 -m pssdsim build --variants 100 --out docs  # all analyses and both pages, about 4 minutes
python3 -m pssdsim verify-workbench                 # re-check papers and structures
```

Runs are seeded (`--seed`). A GitHub Action (`.github/workflows/build.yml`) syncs the atlas, re-checks the evidence page, runs tests and rebuilds `docs/` once a day.
