# pssdsim

**Live Interactive Simulator & Plain-English Dashboard:** https://r0n1n9.github.io/pssdsim/

**In-silico systems-pharmacology simulator and self-evolving intervention discovery engine grounded in [R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas).**

> **Important Note (Not Medical Advice):** `pssdsim` is an open-source **computer simulation of research hypotheses** built from published studies and datasets in `pssdatlas`. It does **not** prove that any drug or supplement is safe or effective in humans. Its purpose is to help PSSD sufferers and researchers understand *why* symptoms might stay stuck and *which multi-target ideas* deserve real laboratory and clinical trials.

---

## In Plain English (No Science Background Needed)

- **Why can PSSD stay stuck after stopping a medication?** Imagine a marble sitting in a "healthy" valley. Normally, taking a medication pushes the marble uphill, and when you stop the medication, it rolls back into the healthy valley. This simulator explores the idea that in PSSD, several body systems—calming brain steroids, gut/brain inflammation, sleep/stress wiring, serotonin receptors, and slow cellular "memory"—push on each other in a feedback loop, trapping the marble in a second **"stuck" valley** even after the drug is completely out of your body.
- **Why do single pills or supplements often wear off?** In this simulation, pushing on just *one* system at a time nudges the marble partway up the hill while you take it—but once you stop, the other stuck systems pull it back down.
- **What is this tool doing?** Every 12 hours on autopilot, `pssdsim` pulls the latest real-world FDA, lab, and AI-cell data from `R0N1N9/pssdatlas`, tests hundreds of timed multi-target combinations on virtual patients, checks whether they **stay recovered 90 days after everything is stopped**, and updates the live dashboard at https://r0n1n9.github.io/pssdsim/.

---

## Scientific Concept: Why Bistable Attractors Matter

A central puzzle of persistent post-drug syndromes (PSSD, PFS, and related post-antipsychotic / post-mirtazapine syndromes) is **persistence after drug clearance**. `pssdsim` formalizes the 6 mechanistic hypotheses from `R0N1N9/pssdatlas` into an **8-variable coupled nonlinear ODE system** with Hill-type positive feedback and slow transcriptional/epigenetic memory:

| State | Axis (`pssdatlas`) | Key Mapped Targets / Genes | Role in Coupled System |
|---|---|---|---|
| `N` | **H1: Neurosteroids** | `SRD5A1/2`, `AKR1C2`, `TSPO`, `GABRA2` | Allopregnanolone & GABA-A tone restraining inflammation (`I`) & hyperarousal (`H`) |
| `P` | **H2: Peripheral Sensory** | `NTRK1`, `PIEZO2`, `TRPV1`, `SCN9A` | Small-fibre & pudendal mechanosensory afferent integrity |
| `R` | **H3: Central Reward / DA** | `DRD2`, `BDNF`, `MC4R`, `CNR1` | Mesolimbic dopaminergic & hedonic tone |
| `V` | **H4: Vascular / End-Organ** | `NOS1`, `PDE5A`, `TGFB1`, `AR`, `OXTR` | Nocturnal oxygenation & anti-fibrotic tissue reserve |
| `I` | **H5: Gut-Brain Inflammation** | `PPARA`, `IL1B`, `TNF`, `ZO-1` | Colonic/hypothalamic neuroinflammation suppressing `N`, `R`, and `P` |
| `H` | **H6: Autonomic Hyperarousal** | `HRH1`, `ADRA2A`, `HCRTR2` | Sympathetic overdrive & REM sleep / nocturnal erection disruption |
| `C` | **H6a: 5-HT2C Rebound** | `HTR2C` (`rs3813929`), `HTR1A` | Post-withdrawal 5-HT2C overactivity restraining `R` and deep sleep |
| `E` | **Epigenetic / Chromatin Lock** | `TENM4`, `RUNX1T1`, `JADE2`, `NR2C2` | Slow hysteresis variable stabilizing the persistent pathological basin |

### Emergent Properties
1. **Resilience vs. Lock-In:** Resilient virtual patients recover to full homeostasis (`health → 1.0`) after drug washout, while genetically/physiologically susceptible virtual patients lock stably into a persistent pathological attractor (`health ≈ 0.25–0.33`) even months after drug clearance.
2. **Monotherapy Relapse:** Single-target interventions produce partial on-treatment gains but typically fail to cross the multi-axis separatrix and relapse during the 90-day zero-treatment washout check.
3. **Self-Evolving Co-Evolutionary Discovery:** `SelfEvolvingDiscoverer` evolves timed, multi-phase, tapered intervention protocols across stratified virtual patient endophenotypes, periodically injecting harder mutated stress-test patients around the worst failure modes (`co-evolutionary adversarial cohort refinement`), and outputs a **Pareto frontier** trading off **Durable Remission (+90d post-stop)** vs. **Protocol Burden / Simplicity**.

---

## Quick Start (Zero External Dependencies — Python 3.10+)

```bash
# Refresh empirical snapshot from R0N1N9/pssdatlas (ChEMBL pKi, Open Targets, FAERS, AlphaGenome, CellGemma)
python3 -m pssdsim sync-atlas

# Run the full test suite
python3 -m unittest discover -s tests -v

# Simulate a single virtual patient through drug exposure & washout
python3 -m pssdsim simulate --drug ssri_paroxetine --subgroup mixed_severe

# Run self-evolving protocol discovery & export report.md, results.json, dashboard.html
python3 -m pssdsim evolve --generations 20 --population 26 --out outputs/
```

Open `docs/index.html` (or `outputs/dashboard.html`) in a browser to explore the evolutionary trajectory, Pareto front, protocol Gantt schedule, empirical `pssdatlas` CellGemma/AlphaGenome grounding, and live interactive 8-axis ODE sandbox.

