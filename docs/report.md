# pssdsim report

> A model of one hypothesis about why symptoms can persist after a drug is stopped. It is not evidence about people and nothing here is treatment advice. No constant in the model is measured; results are reported across many perturbed versions of it.

Data: [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas) @ `39038f41ab`. Generated 2026-12-11.

## 1. How common would getting stuck be?

One number is fitted: the population's typical feedback gain (median `0.4231`), chosen so the average SSRI leaves 0.46% of virtual people stuck after 180 days (Ben-Sheetrit et al. 2023; one retrospective estimate, true incidence unknown). Each drug's push comes only from its ChEMBL receptor binding.

| Drug | Class | Predicted share stuck |
|---|---|---|
| clomipramine | Tricyclic | 3.44% |
| finasteride | 5-alpha-reductase inhibitor | 3.32% |
| amitriptyline | Tricyclic | 1.82% |
| sertraline | SSRI | 1.41% |
| paroxetine | SSRI | 0.88% |
| fluoxetine | SSRI | 0.30% |
| ziprasidone | Antipsychotic | 0.27% |
| citalopram | SSRI | 0.14% |
| duloxetine | SNRI | 0.05% |
| vortioxetine | SSRI | 0.04% |
| escitalopram | SSRI | 0.03% |
| olanzapine | Antipsychotic | 0.02% |
| aripiprazole | Antipsychotic | 0.01% |
| paliperidone | Antipsychotic | 0.01% |
| clozapine | Antipsychotic | 0.01% |
| risperidone | Antipsychotic | 0.01% |
| trazodone | Other antidepressant | 0.00% |
| desvenlafaxine | SNRI | 0.00% |
| mirtazapine | Other antidepressant | 0.00% |
| venlafaxine | SNRI | 0.00% |
| haloperidol | Antipsychotic | 0.00% |
| fluvoxamine | SSRI | 0.00% |
| lurasidone | Antipsychotic | 0.00% |
| amisulpride | Antipsychotic | 0.00% |
| quetiapine | Antipsychotic | 0.00% |
| bupropion | Other antidepressant | not covered (binds no mapped receptor) |
| dutasteride | 5-alpha-reductase inhibitor | not covered (binds no mapped receptor) |
| isotretinoin | Retinoid | not covered (binds no mapped receptor) |

## 2. Reality check against FAERS (held out)

FAERS genital-numbness reporting ratios were not used to build the model. Across the 6 drugs with both receptor data and a FAERS ratio, the rank correlation between predicted risk and the FAERS ratio is **-0.03**.

The model's drug ranking does not match FAERS. With so few drugs this cannot confirm a model, but it can fail one, and here it does.

| Drug | FAERS cases | FAERS ratio (ROR) | Predicted share stuck |
|---|---|---|---|
| mirtazapine | 23 | 25.8 | 0.000% |
| aripiprazole | 14 | 9.9 | 0.012% |
| olanzapine | 5 | 3.9 | 0.023% |
| quetiapine | 7 | 3.4 | 0.000% |
| risperidone | 2 | 1.2 | 0.005% |
| bupropion | 10 | 6.2 | 0.000% |
| lamotrigine | 0 | - | no receptor data |
| lithium | 2 | 4.1 | no receptor data |
| buspirone | 0 | - | no receptor data |
| metformin | 6 | 1.0 | no receptor data |
| atorvastatin | 2 | 0.6 | no receptor data |
| omeprazole | 9 | 1.6 | no receptor data |
| amoxicillin | 1 | 0.7 | no receptor data |

Rank correlation under other assumed drug-push scales: 0.25: +0.03, 0.3: -0.03, 0.35: -0.03, 0.45: -0.03, 0.6: -0.03.

## 3. What gets a stuck virtual patient unstuck?

Every combination of the 8 targets was tried on 400 stuck virtual patients across 100 versions of the model (every constant varied by about ±34%). In 0 versions no stuck state existed at all. Lasting recovery means still well 90 days after a 120-day treatment ends.

| Targets at once | Best combination | Lasting recovery (best) | Typical | Worst |
|---|---|---|---|---|
| 1 | Restore calming brain steroids | 18% | 3% | 0% |
| 2 | Restore calming brain steroids + Loosen slow cellular memory | 67% | 18% | 0% |
| 3 | Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Loosen slow cellular memory | 92% | 37% | 0% |
| 4 | Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Loosen slow cellular memory | 98% | 67% | 8% |
| 5 | Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Settle sleep and the stress response + Loosen slow cellular memory | 100% | 86% | 22% |
| 6 | Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Settle sleep and the stress response + Loosen slow cellular memory + Support pleasure and drive circuits | 100% | 94% | 51% |
| 7 | Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Settle sleep and the stress response + Loosen slow cellular memory + Support pleasure and drive circuits + Support blood flow and tissue | 100% | 99% | 94% |
| 8 | Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Settle sleep and the stress response + Loosen slow cellular memory + Support pleasure and drive circuits + Support sensory nerves + Support blood flow and tissue | 100% | 100% | 100% |

Average gain in lasting recovery from adding each target to a combination:

- Restore calming brain steroids (Neurosteroid / allopregnanolone axis (H1)): +31 points
- Loosen slow cellular memory (Chromatin / synaptic plasticity reset): +30 points
- Calm gut and brain inflammation (Gut-brain PPAR-alpha / butyrate axis (H5)): +30 points
- Quiet overactive serotonin 2C receptors (Selective 5-HT2C antagonism (H6a)): +22 points
- Support pleasure and drive circuits (Mesolimbic dopamine / melanocortin (H3)): +11 points
- Settle sleep and the stress response (Sleep architecture / parasympathetic reset (H6)): +11 points
- Support sensory nerves (Peripheral neuromodulation / small-fibre trophic (H2)): +0 points
- Support blood flow and tissue (Vascular / end-organ oxygenation (H4)): +0 points

Order of treatment: starting Calm gut and brain inflammation + Restore calming brain steroids + Quiet overactive serotonin 2C receptors + Loosen slow cellular memory all together gave lasting recovery in 98% of cases; staggering them gave 98%.

## What this does and does not show

- These results describe the model. Whether the model describes people is untested.
- The treatment targets are abstract pushes on a model variable, not drugs or doses.
- In the model, where a person ends up depends on the person, not on which drug tipped them. If symptom profiles in real patients differ systematically by trigger drug, that counts against it.
- Assumed drug-push scales tested: 0.25, 0.3, 0.35, 0.45, 0.6.
