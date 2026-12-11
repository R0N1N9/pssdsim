# pssdsim — Self-Evolving Intervention Discovery Report

> **Research Disclaimer:** `pssdsim` is an in-silico dynamical-systems hypothesis generator grounded in [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas) (H1–H6, ChEMBL pKi, Open Targets, FDA FAERS, AlphaGenome, and CellGemma). It is **not** medical advice and does not validate clinical safety or efficacy.

## 1. Empirical Grounding (`R0N1N9/pssdatlas`)
- **Synced Atlas Commit:** `39038f41ab`
- **ChEMBL Receptor Binding Profiles:** `28` drugs (`pKi` across `SLC6A4`, `SRD5A1/2`, `DRD2`, `HTR2C`, `HRH1`, `ADRA2A/C`)
- **Open Targets Druggability Map:** `41` targets
- **Co-Prescription-Cleaned FAERS Background:** `17,424,886` clean reports (`2026-12-10`)
- **CellGemma Cross-Class Negative-Control-Free Hits:** `10` genes (`+DPYSL2/CRMP2`, `-ARID4B`, `-WDR1`, `-SF3B4`, `+SAPCD2`, `+CGNL1`, `-PLEKHH2`, `-BMERB1`, `+MAP1A`, `+SLC2A1`)
- **AlphaGenome Priors:** `HTR2C rs3813929` (#2/31, 96.7th pct, `+0.0538` LFC) & `SRD5A2` Polycomb `H3K27me3` poise (`1906.0` brain / `1694.0` spinal cord)

## 2. Run Summary
- **Generations:** 20 (population size 26)
- **Benchmark cohort:** 12 virtual patients across 4 endophenotypes
- **Co-evolutionary stress-test cohort:** grew to 18 virtual patients
- **Evaluation horizon:** 120 days treatment + 90 days zero-treatment durability washout

## 3. Best Evolved Multi-Phase Protocol
- **Mean Baseline Health (post-drug lock-in):** `0.296`
- **Mean End-of-Treatment Health (Day 120):** `0.974`
- **Mean Durable Health (Day 210, 90d post-stop):** `0.998`
- **Durable Remission Rate:** `100.0%` (mean relapse drop: `0.000`)
- **Protocol Burden / Complexity Score:** `1.909` (4 steps)

| Pathway / Intervention | Axis | Atlas Targets | Window (Days) | Intensity | Taper | Open Targets (Marketed / Clinical) |
|---|---|---|---|---|---|---|
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | H5 | `PPARA, IL1B, TNF, ZO-1` | Day 10–105 (95d) | 0.60 | 0d | 0 marketed / 0 clinical |
| Chromatin / Synaptic Plasticity Reset Window | Epigenetic | `ARID4B, SRD5A2, TENM4, RUNX1T1, JADE2, NR2C2` | Day 30–110 (80d) | 0.63 | 18d | 3 marketed / 3 clinical |
| Selective 5-HT2C Rebound Antagonism (H6a) | H6a | `HTR2C` | Day 35–120 (85d) | 0.86 | 32d | 15 marketed / 44 clinical |
| Neurosteroid / Allopregnanolone Axis (H1) | H1 | `TSPO, AKR1C2, SRD5A1, SRD5A2, GABRA2` | Day 40–105 (65d) | 0.56 | 14d | 5 marketed / 8 clinical |

## 4. Subgroup Breakdown (Best Evolved Protocol)
| Subgroup | Mean Durable Health | Durable Remission Rate |
|---|---|---|
| Neurosteroid-Gut Axis (H1+H5) | `0.998` | `100.0%` |
| Peripheral Small-Fibre (H2) | `0.999` | `100.0%` |
| Autonomic / 5-HT2C Rebound (H6+H6a) | `0.998` | `100.0%` |
| Mixed Multi-Axis Lock-In (H1-H6) | `0.998` | `100.0%` |

## 5. Benchmark: Single-Target Monotherapies (Same Cohort)
| Monotherapy | End-of-Tx Health | Durable Health (+90d) | Relapse Drop | Remission Rate |
|---|---|---|---|---|
| Chromatin / Synaptic Plasticity Reset Window | `0.386` | `0.297` | `0.089` | `0.0%` |
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | `0.402` | `0.297` | `0.105` | `0.0%` |
| Neurosteroid / Allopregnanolone Axis (H1) | `0.386` | `0.297` | `0.089` | `0.0%` |
| Selective 5-HT2C Rebound Antagonism (H6a) | `0.349` | `0.297` | `0.052` | `0.0%` |
| Mesolimbic Reward / Dopaminergic-Melanocortin (H3) | `0.332` | `0.297` | `0.036` | `0.0%` |
| Peripheral Neuromodulation / Small-Fibre Trophic (H2) | `0.352` | `0.297` | `0.056` | `0.0%` |
| Sleep Architecture & Parasympathetic Reset (H6) | `0.343` | `0.297` | `0.046` | `0.0%` |
| Vascular / End-Organ Oxygenation Rehab (H4) | `0.337` | `0.297` | `0.040` | `0.0%` |

## 6. Pareto Front (Durable Health vs. Protocol Burden)
| # | Steps | Burden | Durable Health | Remission Rate | Pathways |
|---|---|---|---|---|---|
| 1 | 4 | `1.909` | `0.998` | `100.0%` | H6a, H1, Epigenetic, H5 |
| 2 | 4 | `2.008` | `0.999` | `100.0%` | H1, H6a, Epigenetic, H5 |
