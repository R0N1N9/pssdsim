> [!IMPORTANT]
> **pssdsim has moved into [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas)** (December 2026), as `pssd/sim/`.
> The code, data, tests and pages live there now (`python -m pssd.sim`, pages in `docs/sim/`), and they're refreshed by the
> Atlas's single weekly workflow, which also writes a [weekly research report](https://github.com/R0N1N9/pssdatlas/blob/main/reports/latest.md).
> This repository is kept read-only for history and gets no further updates.

# pssdsim

**Live page:** https://r0n1n9.github.io/pssdsim/

An interactive explorer for one hypothesis about why symptoms can persist after a drug is stopped (PSSD, PFS and related syndromes), built on data from [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas).

> **Not medical advice.** This is a model of an idea, not evidence about people. It does not show that any treatment is safe or effective. No constant in the model is measured.

## The idea

Several body systems hold each other in balance. A strong enough push can tip them into a second balance that props itself up. Picture a marble: the drug pushes it uphill, and for most people it rolls home when the drug stops. For a few, there is a second valley.

The model is eight coupled equations, one per system (neurosteroids, sensory nerves, reward, vascular, gut-brain inflammation, autonomic arousal, 5-HT2C rebound, slow chromatin memory).

## What the page answers

| Question | How it is answered |
|---|---|
| Why would someone stay stuck? | Run one virtual person through a drug and watch the marble. |
| How common would that be? | A virtual population. One number is fitted (typical susceptibility) to one published incidence estimate (0.46%, Ben-Sheetrit et al. 2023). Each drug's push comes only from its ChEMBL receptor binding. |
| Does it match the real world? | FDA adverse-event reports (FAERS) are **held out** of the model and used to check its drug ranking. The page reports the result either way. |
| What gets someone unstuck, in the model? | All 255 combinations of 8 treatment targets, each tried across 100 versions of the model with every constant varied by about ±35%. Results are a share of cases, never a single number. |

## The evidence page

[`workbench.html`](https://r0n1n9.github.io/pssdsim/workbench.html) is separate from the model. For each idea it lists the papers behind it, the compounds researchers have linked to it (structures from PubChem, properties from RDKit), and the experiment still missing. Every paper is looked up by its PubMed ID and every quote is matched word for word against the title or abstract. A passed check means the paper says what is quoted, not that the idea is right.

Plain-language overview: [GUIDE.md](GUIDE.md). Method and limits: [RESEARCHERS.md](RESEARCHERS.md).

## What it cannot do

- Tell you anything about a real person or a real medicine.
- Confirm itself. With six comparable drugs the FAERS check can only fail the model, and currently it does: see the report.

## Run it

Python 3.10+, no dependencies. Node is optional and only used by one test.

```bash
python3 -m unittest discover -s tests -v
```

```bash
python3 -m pssdsim build --out docs
```

```bash
python3 -m pssdsim simulate --drug paroxetine --days 180 --gain 1.0
```

```bash
python3 -m pssdsim sync-atlas
```

```bash
pip install rdkit && python3 -m pssdsim verify-workbench
```

`build` takes about four minutes and writes `docs/index.html`, `docs/workbench.html` and `docs/report.md`. `verify-workbench` needs RDKit and network access; everything else has no dependencies. A GitHub Action runs it daily against the latest atlas data.

## Layout

| File | Role |
|---|---|
| `pssdsim/mechanisms.py` | The equations. Every constant is in `DEFAULT_CONSTANTS`. |
| `pssdsim/cohorts.py` | Drug push from receptor binding; the virtual population. |
| `pssdsim/interventions.py` | Treatment targets and the treat-then-stop test. |
| `pssdsim/analysis.py` | Calibration, the FAERS check, robustness across model versions. |
| `pssdsim/web/model.js` | Browser port of the model. A test checks it against the Python. |
| `pssdsim/web/template.html` | The model page. |
| `pssdsim/chemistry.py`, `pssdsim/verifier.py` | Structure and citation checks for the evidence page. |
| `pssdsim/web/workbench.html` | The evidence page. |

## Assumptions worth knowing

- **Drug push scale** (`DRUG_SCALE` in `analysis.py`) cannot be pinned down from one incidence figure. It is set so a standard dose sits on the rising part of the dose-response curve. The FAERS check is repeated across other values.
- **Receptor binding is not dose.** pKi says how tightly a drug binds, not how much of it reaches the target at a clinical dose.
- **Where you end up depends on the person, not the drug.** That is a property of the model and a prediction that real symptom data could contradict.
