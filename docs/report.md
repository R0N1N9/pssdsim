# pssdsim — Self-Evolving Research Simulator Report

> **Important Note:** `pssdsim` is an open-source **computer simulation of research hypotheses** grounded in [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas). It is **not medical advice** and does not prove that any drug or supplement is safe or effective in humans. Its goal is to help patients and researchers see *why* symptoms might stay stuck and *which combinations* are worth studying in real lab and clinical trials.

## In Plain English: What Did the Simulator Find?

**The 'Stuck Switch' Idea:** Normally, when you stop a medication, your body rolls back to its normal healthy state. This simulator models the hypothesis that in PSSD and related post-drug syndromes, several body systems (brain steroids, gut/brain inflammation, sleep/stress wiring, serotonin receptors, and slow cellular 'memory') push on each other in a self-reinforcing loop—locking the body in a second 'stuck' state even after the medication is completely gone.

In this computer simulation, untreated virtual patients stay stuck around `0.30` on a 0–1 health scale (`1.00` = normal baseline) even months after stopping the drug. Testing any single target alone only gave a brief lift before virtual patients slid back to `0.30` after stopping. By contrast, the self-evolving search found a **4-part timed strategy** combining calming gut and brain inflammation via the gut-brain axis (such as butyrate/PPAR-alpha), helping reset the slow cellular 'memory' (epigenetic lock) that keeps symptoms stuck, restoring calming brain steroids (like allopregnanolone) that quiet stress and inflammation, and quieting overactive 5-HT2C serotonin receptors that can blunt pleasure and deep sleep. In the simulation, this broke the stuck feedback loop so **`100%`** of virtual patients stayed recovered (average health **`1.00`**) even 90 days after everything was stopped.

## 1. Empirical Grounding (`R0N1N9/pssdatlas`)
- **Synced Atlas Commit:** `39038f41ab`
- **ChEMBL Receptor Binding Profiles:** `28` drugs (`pKi` across `SLC6A4`, `SRD5A1/2`, `DRD2`, `HTR2C`, `HRH1`, `ADRA2A/C`)
- **Open Targets Druggability Map:** `41` targets
- **Co-Prescription-Cleaned FAERS Background:** `17,424,886` clean reports (`2026-12-10`)
- **CellGemma Cross-Class Negative-Control-Free Hits:** `10` genes (`+DPYSL2/CRMP2`, `-ARID4B`, `-WDR1`, `-SF3B4`, `+SAPCD2`, `+CGNL1`, `-PLEKHH2`, `-BMERB1`, `+MAP1A`, `+SLC2A1`)
- **AlphaGenome Priors:** `HTR2C rs3813929` (#2/31, 96.7th pct, `+0.0538` LFC) & `SRD5A2` Polycomb `H3K27me3` poise (`1906.0` brain / `1694.0` spinal cord)

## 2. Run Summary
- **Generations:** 12 (population size 24)
- **Benchmark cohort:** 12 virtual patients across 4 endophenotypes
- **Co-evolutionary stress-test cohort:** grew to 19 virtual patients
- **Evaluation horizon:** 120 days treatment + 90 days zero-treatment durability washout

## 3. Best Evolved Multi-Phase Protocol
- **Mean Baseline Health (post-drug lock-in):** `0.303`
- **Mean End-of-Treatment Health (Day 120):** `0.985`
- **Mean Durable Health (Day 210, 90d post-stop):** `0.999`
- **Durable Remission Rate:** `100.0%` (mean relapse drop: `0.000`)
- **Protocol Burden / Complexity Score:** `2.131` (4 steps)

| Pathway / Intervention | Axis | Atlas Targets | Window (Days) | Intensity | Taper | Open Targets (Marketed / Clinical) |
|---|---|---|---|---|---|---|
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | H5 | `PPARA, IL1B, TNF, ZO-1` | Day 0–90 (90d) | 0.79 | 0d | 0 marketed / 0 clinical |
| Chromatin / Synaptic Plasticity Reset Window | Epigenetic | `ARID4B, SRD5A2, TENM4, RUNX1T1, JADE2, NR2C2` | Day 15–80 (65d) | 1.00 | 20d | 3 marketed / 3 clinical |
| Neurosteroid / Allopregnanolone Axis (H1) | H1 | `TSPO, AKR1C2, SRD5A1, SRD5A2, GABRA2` | Day 30–115 (85d) | 0.75 | 14d | 5 marketed / 8 clinical |
| Selective 5-HT2C Rebound Antagonism (H6a) | H6a | `HTR2C` | Day 35–95 (60d) | 0.82 | 26d | 15 marketed / 44 clinical |

## 4. Subgroup Breakdown (Best Evolved Protocol)
| Subgroup | Mean Durable Health | Durable Remission Rate |
|---|---|---|
| Neurosteroid-Gut Axis (H1+H5) | `0.999` | `100.0%` |
| Peripheral Small-Fibre (H2) | `0.999` | `100.0%` |
| Autonomic / 5-HT2C Rebound (H6+H6a) | `0.999` | `100.0%` |
| Mixed Multi-Axis Lock-In (H1-H6) | `0.999` | `100.0%` |

## 5. Benchmark: Single-Target Monotherapies (Same Cohort)
| Monotherapy | End-of-Tx Health | Durable Health (+90d) | Relapse Drop | Remission Rate |
|---|---|---|---|---|
| Chromatin / Synaptic Plasticity Reset Window | `0.399` | `0.304` | `0.095` | `0.0%` |
| Gut-Brain PPARa / Butyrate / Microbiota (H5) | `0.414` | `0.303` | `0.111` | `0.0%` |
| Neurosteroid / Allopregnanolone Axis (H1) | `0.398` | `0.303` | `0.095` | `0.0%` |
| Selective 5-HT2C Rebound Antagonism (H6a) | `0.360` | `0.303` | `0.056` | `0.0%` |
| Mesolimbic Reward / Dopaminergic-Melanocortin (H3) | `0.340` | `0.303` | `0.037` | `0.0%` |
| Peripheral Neuromodulation / Small-Fibre Trophic (H2) | `0.358` | `0.303` | `0.055` | `0.0%` |
| Sleep Architecture & Parasympathetic Reset (H6) | `0.351` | `0.303` | `0.048` | `0.0%` |
| Vascular / End-Organ Oxygenation Rehab (H4) | `0.343` | `0.303` | `0.040` | `0.0%` |

## 6. Pareto Front (Durable Health vs. Protocol Burden)
| # | Steps | Burden | Durable Health | Remission Rate | Pathways |
|---|---|---|---|---|---|
| 1 | 4 | `2.131` | `0.999` | `100.0%` | H6a, H5, Epigenetic, H1 |
| 2 | 5 | `2.359` | `0.999` | `100.0%` | H5, H6a, Epigenetic, H1, H2 |
| 3 | 5 | `2.405` | `1.000` | `100.0%` | H6a, H5, Epigenetic, H1, H2 |
