# pssdsim: guide for researchers

*Technical description of the model, what is grounded in data and what is assumed, current results, limits, and how to reproduce. For a plain-language overview, see [GUIDE.md](GUIDE.md).*

Status: **uncalibrated hypothesis model.** No parameter has been fitted to patient, animal or survey data. Not medical advice; no output is a treatment protocol.

## Purpose

Formalise the six mechanism hypotheses in [pssdatlas `research/proposal.md`](https://github.com/R0N1N9/pssdatlas/blob/main/research/proposal.md) as a coupled dynamical system, to (1) check that a "persistent state after drug clearance" is internally coherent, (2) find which quantities persistence depends on, (3) generate testable predictions, and (4) eventually support the design of the Stage B case-control study.

## Model

Eight state variables in [0, 1], integrated with fixed-step RK4 (`dt` = 1 day; 2 days during search) in `pssdsim/mechanisms.py`:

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

**Patients.** `PatientParameters` holds 16 per-patient values: an overall `feedback_gain`, seven axis vulnerabilities and eight recovery/clearance rates. Four susceptible subgroups plus `resilient_control` are defined in `cohorts.py`, with ±8% jitter.

**Drugs.** `make_trigger_drug` maps each trigger drug's ChEMBL pKi at SLC6A4, SRD5A1/2, DRD2, HTR2C, HRH1 and ADRA2A/C, CellGemma hit counts and a FAERS sensory signal onto on-drug perturbation rates and withdrawal rebound spikes (rebound peaks ~5 days after stopping, gone by 60).

**Interventions.** Eight pathway-level intervention classes (`interventions.py`), each a set of boost/suppress rates on the axes, scheduled as steps with start day, duration, intensity in [0, 1] and taper. These are abstractions, not drugs or doses.

**Search.** `SelfEvolvingDiscoverer` (genetic algorithm with elitism, crossover, mutation, and periodic injection of harder "adversarial" virtual patients) maximises health 90 days after a 120-day treatment window, penalised for relapse and burden; outputs a Pareto front of durable health vs burden.

## What is grounded in data and what is assumed

| Element | Source | Grounded? |
|---|---|---|
| Which axes exist and how they are wired | Hypotheses H1–H6 from the atlas proposal | Literature-motivated structure, not fitted |
| Drug perturbation profiles | ChEMBL pKi, CellGemma, FAERS via `pssdsim/data/atlas_snapshot.json` | Relative ordering from data; the mapping coefficients are assumed |
| All rates, gains, Hill thresholds, coupling coefficients | Hand-set | **Assumed** |
| Subgroup parameter sets | Hand-set, labelled with atlas evidence (e.g. HTR2C rs3813929) | **Assumed** |
| Intervention effect sizes | Hand-set | **Assumed** |

## Current results

**Under nominal parameters** (`docs/report.md`): susceptible virtual patients lock at health ≈ 0.30; resilient controls return to ≈ 1.0; single-pathway interventions relapse to baseline; the best evolved 4-pathway combination returns all tuned-cohort patients to ≈ 1.0 at +90 days.

**Sensitivity** (`python3 -m pssdsim sensitivity`; Morris screening, 20 trajectories × 4 levels, plus 300 Monte Carlo samples; every `PatientParameters` field multiplied by a log-uniform factor in [1/2, 2]; `mixed_severe`, olanzapine; `docs/sensitivity/`):

- Lock-in after 365 untreated days in 93% of samples (80–87% for other subgroups; 2% around `resilient_control`).
- The best evolved combination gives a durable response in 72% of locked samples (57% with a [1/3, 3] range), versus 100% on the tuned cohort.
- Lock-in is dominated by `feedback_gain` (Morris μ* 0.58), then `epigenetic_stickiness` (0.24) and `k_rec_N` (0.18). Protocol success is dominated by `feedback_gain` (0.75) and `htr2c_risk` (0.25), with σ ≈ μ*, i.e. strong interactions.
- Peripheral (`P`) and vascular (`V`) parameters have μ* ≤ 0.03: in the current structure these axes are followers and cannot drive persistence. This under-represents H2 and H4, which recent human data (QST abnormalities, smooth-muscle loss) suggest may matter.
- Not yet covered: the fixed coupling coefficients and Hill thresholds (structural uncertainty).

## Known limitations

- Persistence is a designed property of the equations; the model cannot currently discriminate bistability from slow monostable recovery or irreversible damage.
- No time-course data constrain any rate.
- The health index weights are arbitrary.
- One day is the smallest time step; withdrawal dynamics faster than that are not represented.
- The evolutionary search optimises against the same unfitted model it is evaluated on.

## Roadmap

1. **Calibration targets** from published numbers: rat T0 vs T1 transcriptome effect retention (≈ 50% in NAc, ≈ 0 in hypothalamus; pssdatlas `analysis/REANALYSIS.md`), on-treatment vs persistent numbness rates (30.8% vs 13.2%; Pirani et al. 2025), recovery-time distributions from patient surveys, cross-class FAERS ordering. Fit with approximate Bayesian computation.
2. **Structural sensitivity** over coupling coefficients and Hill thresholds.
3. **Model comparison** against slow-monostable and irreversible-damage alternatives. Discriminating observation: transient recovery "windows" after fever, anaesthesia or stress (reported at the 2026 Enduring Sexual Dysfunction World Congress), which a bistable model predicts after a large perturbation.
4. **Give `P` and `V` their own feedback** (e.g. disuse-driven smooth-muscle loss) so H2 and H4 are represented fairly.
5. **Virtual study designer:** which measurement panel best separates subgroups and how many patients Stage B needs.

## Reproducing

Python 3.10+, no dependencies.

```bash
python3 -m pssdsim sync-atlas                       # refresh data snapshot from pssdatlas
python3 -m unittest discover -s tests -v            # tests
python3 -m pssdsim simulate --drug olanzapine --subgroup mixed_severe
python3 -m pssdsim evolve --generations 20 --population 26 --out outputs/
python3 -m pssdsim sensitivity --out docs/sensitivity   # ~10 s
```

Runs are seeded (`--seed`). A GitHub Action (`.github/workflows/evolve.yml`) syncs the atlas, runs tests, continues evolution from `data/evolution_state.json`, reruns the sensitivity analysis and publishes the dashboard twice a day.
