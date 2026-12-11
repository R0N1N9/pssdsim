# pssdsim — Self-Evolving Intervention Discovery Report

> **Research Disclaimer:** `pssdsim` is an in-silico dynamical-systems hypothesis generator grounded in [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas) (H1–H6, ChEMBL pKi, Open Targets, FDA FAERS, AlphaGenome, and CellGemma). It is **not** medical advice and does not validate clinical safety or efficacy.

## 1. Empirical Grounding (`R0N1N9/pssdatlas`)
- **Synced Atlas Commit:** `9bab8b206f`
- **ChEMBL Receptor Binding Profiles:** `28` drugs (`pKi` across `SLC6A4`, `SRD5A1/2`, `DRD2`, `HTR2C`, `HRH1`, `ADRA2A/C`)
- **Open Targets Druggability Map:** `41` targets
- **Co-Prescription-Cleaned FAERS Background:** `17,424,886` clean reports (`2026-12-10`)
- **CellGemma Cross-Class Negative-Control-Free Hits:** `10` genes (`+DPYSL2/CRMP2`, `-ARID4B`, `-WDR1`, `-SF3B4`, `+SAPCD2`, `+CGNL1`, `-PLEKHH2`, `-BMERB1`, `+MAP1A`, `+SLC2A1`)
- **AlphaGenome Priors:** `HTR2C rs3813929` (#2/31, 96.7th pct, `+0.0538` LFC) & `SRD5A2` Polycomb `H3K27me3` poise (`1906.0` brain / `1694.0` spinal cord)

## 2. Run Summary
- **Generations:** 20 (population size 26)
- **Benchmark cohort:** 12 virtual patients across 4 endophenotypes
- **Co-evolutionary stress-test cohort:** grew to 15 virtual patients
- **Evaluation horizon:** 120 days treatment + 90 days zero-treatment durability washout

## 3. Best Evolved Multi-Phase Protocol
- **Mean Baseline Health (post-drug lock-in):** `0.302`
- **Mean End-of-Treatment Health (Day 120):** `0.959`
- **Mean Durable Health (Day 210, 90d post-stop):** `0.997`
- **Durable Remission Rate:** `100.0%` (mean relapse drop: `0.000`)
- **Protocol Burden / Complexity Score:** `1.890` (4 steps)

| Pathway / Intervention | Axis | Atlas Targets | Window (Days) | Intensity | Taper | Open Targets (Marketed / Clinical) |
|---|---|---|---|---|---|---|
| Selective 5-HT2C Rebound Antagonism (H6a) | H6a | `HTR2C` | Day 5–105 (100d) | 0.74 | 24d | 15 marketed / 44 clinical |
| Chromatin / Synaptic Plasticity Reset Window | Epigenetic | `ARID4B, SRD5A2, TENM4, RUNX1T1, JADE2, NR2C2` | Day 20–120 (100d) | 0.55 | 24d | 3 marketed / 3 clinical |
| Sleep Architecture & Parasympathetic Reset (H6) | H6 | `HRH1, ADRA2A, HCRTR2` | Day 30–100 (70d) | 0.78 | 6d | 90 marketed / 161 clinical |
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | H5 | `PPARA, IL1B, TNF, ZO-1` | Day 55–100 (45d) | 0.75 | 16d | 0 marketed / 0 clinical |

## 4. Subgroup Breakdown (Best Evolved Protocol)
| Subgroup | Mean Durable Health | Durable Remission Rate |
|---|---|---|
| Neurosteroid-Gut Axis (H1+H5) | `0.998` | `100.0%` |
| Peripheral Small-Fibre (H2) | `0.998` | `100.0%` |
| Autonomic / 5-HT2C Rebound (H6+H6a) | `0.998` | `100.0%` |
| Mixed Multi-Axis Lock-In (H1-H6) | `0.996` | `100.0%` |

## 5. Benchmark: Single-Target Monotherapies (Same Cohort)
| Monotherapy | End-of-Tx Health | Durable Health (+90d) | Relapse Drop | Remission Rate |
|---|---|---|---|---|
| Chromatin / Synaptic Plasticity Reset Window | `0.393` | `0.302` | `0.091` | `0.0%` |
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | `0.406` | `0.302` | `0.104` | `0.0%` |
| Neurosteroid / Allopregnanolone Axis (H1) | `0.390` | `0.302` | `0.088` | `0.0%` |
| Selective 5-HT2C Rebound Antagonism (H6a) | `0.356` | `0.302` | `0.054` | `0.0%` |
| Peripheral Neuromodulation / Small-Fibre Trophic (H2) | `0.357` | `0.302` | `0.056` | `0.0%` |
| Mesolimbic Reward / Dopaminergic-Melanocortin (H3) | `0.338` | `0.302` | `0.037` | `0.0%` |
| Sleep Architecture & Parasympathetic Reset (H6) | `0.348` | `0.302` | `0.047` | `0.0%` |
| Vascular / End-Organ Oxygenation Rehab (H4) | `0.342` | `0.302` | `0.040` | `0.0%` |

## 6. Pareto Front (Durable Health vs. Protocol Burden)
| # | Steps | Burden | Durable Health | Remission Rate | Pathways |
|---|---|---|---|---|---|
| 1 | 4 | `1.890` | `0.997` | `100.0%` | H6a, Epigenetic, H5, H6 |
| 2 | 4 | `1.951` | `0.999` | `100.0%` | H6a, H5, H6, Epigenetic |
