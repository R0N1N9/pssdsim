"""Report generation (Markdown, JSON, and standalone interactive HTML dashboard)."""

from __future__ import annotations

import json
from typing import Any, Dict, List

from .atlas_sync import load_atlas_snapshot
from .cohorts import SUBGROUPS, TRIGGER_DRUGS, make_trigger_drug
from .evolution import EvolutionResult, ProtocolEvaluation
from .interventions import INTERVENTION_CATALOG, open_targets_leads_for_intervention
from .mechanisms import AXIS_METADATA
from .repurposing import all_translational_leads
from .synergy import compute_pairwise_synergy_matrix, discover_subgroup_precision_protocols
from .verifier import load_verified_workbench


def evolution_to_dict(
    result: EvolutionResult,
    include_translational: bool = True,
) -> Dict[str, Any]:
    """Serialize an EvolutionResult into a JSON-friendly dictionary."""
    best = result.best_evaluation
    snap = load_atlas_snapshot()

    # Pick one representative trajectory per subgroup from the best protocol
    rep_trajectories: Dict[str, Dict[str, Any]] = {}
    for out in best.outcomes:
        if out.subgroup not in rep_trajectories:
            traj = out.trajectory
            rep_trajectories[out.subgroup] = {
                "patient_id": out.patient_id,
                "subgroup": out.subgroup,
                "subgroup_label": SUBGROUPS.get(out.subgroup, {}).get("label", out.subgroup),
                "trigger_key": out.trigger_key,
                "trigger_name": TRIGGER_DRUGS.get(out.trigger_key, out.trigger_key),
                "baseline_health": round(out.baseline_health, 4),
                "end_treatment_health": round(out.end_treatment_health, 4),
                "durable_health": round(out.durable_health, 4),
                "durable_remission": out.durable_remission,
                "times": traj.times,
                "health": [round(h, 4) for h in traj.health_scores],
                "axes": {
                    axis: [round(getattr(st, axis), 4) for st in traj.states]
                    for axis in ("N", "P", "R", "V", "I", "H", "C", "E")
                },
            }

    # Export empirically parameterized trigger drug profiles + real ChEMBL pKi affinities
    _chembl_map = {
        "ssri_paroxetine": "paroxetine",
        "ssri_sertraline": "sertraline",
        "ssri_fluoxetine": "fluoxetine",
        "finasteride": "finasteride",
        "olanzapine": "olanzapine",
        "quetiapine": "quetiapine",
        "aripiprazole": "aripiprazole",
        "mirtazapine": "mirtazapine",
    }
    _key_receptors = ("SLC6A4", "HTR2C", "DRD2", "HRH1", "ADRA2A", "ADRA2C", "SRD5A1", "SRD5A2", "HTR1A", "HTR2A")
    drug_profiles: Dict[str, Dict[str, Any]] = {}
    for key in TRIGGER_DRUGS:
        ex = make_trigger_drug(key)
        raw_bind = snap.get("chembl_binding", {}).get(_chembl_map.get(key, key), {})
        pki_subset = {r: raw_bind[r] for r in _key_receptors if r in raw_bind}
        drug_profiles[key] = {
            "name": ex.name,
            "drug_class": ex.drug_class,
            "suppress_N": ex.suppress_N,
            "stress_P": ex.stress_P,
            "suppress_R": ex.suppress_R,
            "stress_V": ex.stress_V,
            "induce_I": ex.induce_I,
            "induce_H": ex.induce_H,
            "induce_C": ex.induce_C,
            "wd_H": ex.withdrawal_H_spike,
            "wd_C": ex.withdrawal_C_spike,
            "wd_I": ex.withdrawal_I_spike,
            "chembl_pki": pki_subset,
        }

    synergy_data = (
        compute_pairwise_synergy_matrix(
            result.benchmark_cohort,
            treatment_days=result.config.treatment_days,
            post_washout_days=result.config.post_washout_days,
        )
        if include_translational
        else {}
    )
    precision_subgroups = (
        discover_subgroup_precision_protocols(
            seed=result.config.seed,
            generations=8,
            population_size=16,
        )
        if include_translational
        else {}
    )

    return {
        "disclaimer": (
            "In-silico systems-pharmacology hypothesis-generation simulator grounded in "
            "R0N1N9/pssdatlas (H1-H6, ChEMBL pKi, Open Targets, FAERS, AlphaGenome, CellGemma). "
            "Not medical advice; all outputs require experimental and clinical validation."
        ),
        "atlas_grounding": {
            "source_repo": snap.get("source_repo", "R0N1N9/pssdatlas"),
            "source_commit_sha": snap.get("source_commit_sha", ""),
            "bundle_schema_version": snap.get("bundle_schema_version", ""),
            "bundle_generated": snap.get("bundle_generated", ""),
            "faers_date": snap.get("faers_date", ""),
            "faers_n_clean_reports": snap.get("faers_n_clean_reports", 0),
            "n_chembl_drugs": len(snap.get("chembl_binding", {})),
            "n_open_targets": len(snap.get("open_targets", {})),
            "n_persistence_genes": len(snap.get("persistence_genes", [])),
            "faers_stratified": snap.get("faers_stratified", []),
            "cellgemma_neg_control_free_hits": snap.get("cellgemma_neg_control_free_hits", []),
            "alphagenome": snap.get("alphagenome", {}),
        },
        "drug_profiles": drug_profiles,
        "config": {
            "generations": result.config.generations,
            "population_size": result.config.population_size,
            "treatment_days": result.config.treatment_days,
            "post_washout_days": result.config.post_washout_days,
            "n_per_subgroup": result.config.n_per_subgroup,
            "seed": result.config.seed,
            "benchmark_cohort_size": len(result.benchmark_cohort),
            "final_active_cohort_size": len(result.active_cohort),
        },
        "history": [
            {
                "generation": h.generation,
                "best_fitness": round(h.best_fitness, 4),
                "mean_fitness": round(h.mean_fitness, 4),
                "best_durable_health": round(h.best_durable_health, 4),
                "best_remission_rate": round(h.best_remission_rate, 4),
                "best_burden": round(h.best_burden, 4),
                "cohort_size": h.cohort_size,
                "adversarial_added": h.adversarial_added,
            }
            for h in result.history
        ],
        "best_protocol": best.summary_dict(),
        "pareto_front": [ev.summary_dict() for ev in result.pareto_front],
        "monotherapy_benchmarks": [ev.summary_dict() for ev in result.monotherapy_benchmarks],
        "synergy_matrix": synergy_data,
        "subgroup_precision_protocols": precision_subgroups,
        "translational_leads": all_translational_leads(),
        "verified_workbench": load_verified_workbench(),
        "representative_trajectories": rep_trajectories,
        "axis_metadata": AXIS_METADATA,
        "subgroups": SUBGROUPS,
        "intervention_catalog": {
            k: {
                "id": v.id,
                "name": v.name,
                "axis": v.axis,
                "atlas_targets": v.atlas_targets,
                "mechanism": v.mechanism,
                "burden_weight": v.burden_weight,
                "needs_taper": v.needs_taper,
                "open_targets": open_targets_leads_for_intervention(k),
            }
            for k, v in INTERVENTION_CATALOG.items()
        },
    }


_PLAIN_PATHWAY_DESC: Dict[str, str] = {
    "neurosteroid_mod": "restoring calming brain steroids (like allopregnanolone) that quiet stress and inflammation",
    "peripheral_neuromod": "supporting small sensory nerves involved in genital and skin sensation",
    "reward_da_mod": "supporting dopamine reward pathways linked to pleasure, libido, and emotional feeling",
    "vascular_rehab": "supporting blood flow, nocturnal oxygenation, and healthy erectile tissue",
    "gut_ppara_butyrate": "calming gut and brain inflammation via the gut-brain axis (such as butyrate/PPAR-alpha)",
    "sleep_autonomic_reset": "calming the 'wired/fight-or-flight' nervous system and restoring deep sleep",
    "htr2c_antagonist": "quieting overactive 5-HT2C serotonin receptors that can blunt pleasure and deep sleep",
    "plasticity_reset": "helping reset the slow cellular 'memory' (epigenetic lock) that keeps symptoms stuck",
}


def _plain_english_protocol_summary(best: ProtocolEvaluation) -> str:
    phrases = [
        _PLAIN_PATHWAY_DESC.get(s.intervention_id, s.intervention_id)
        for s in sorted(best.protocol.steps, key=lambda x: (x.start_day, x.intervention_id))
    ]
    if len(phrases) > 1:
        joined = ", ".join(phrases[:-1]) + ", and " + phrases[-1]
    elif phrases:
        joined = phrases[0]
    else:
        joined = "no active pathways"
    return (
        f"In this computer simulation, untreated virtual patients stay stuck around "
        f"`{best.mean_baseline_health:.2f}` on a 0–1 health scale (`1.00` = normal baseline) even months after stopping the drug. "
        f"Testing any single target alone only gave a brief lift before virtual patients slid back to `{best.mean_baseline_health:.2f}` after stopping. "
        f"The search found a **{len(best.protocol.steps)}-part combination of pathways** ({joined}) that, inside this model, "
        f"moved **`{best.remission_rate:.0%}`** of the virtual patients it was tuned on back to the healthy state "
        f"(average health **`{best.mean_durable_health:.2f}`**) 90 days after everything was stopped. "
        f"**This follows from how the model was written, not from data:** the model's parameters are set by hand and have "
        f"not been fitted to any patient or animal measurements. When those parameters are varied (see `docs/sensitivity/sensitivity.md`), "
        f"the same combination works in only part of the range. It is not a treatment protocol and says nothing about doses or timing in people."
    )


def render_markdown_report(result: EvolutionResult) -> str:
    """Render a clean Markdown research report summarizing the evolutionary discovery run."""
    best = result.best_evaluation
    snap = load_atlas_snapshot()
    sha = str(snap.get("source_commit_sha", ""))[:10] or "local"
    cg_hits = snap.get("cellgemma_neg_control_free_hits", [])

    lines: List[str] = [
        "# pssdsim — Self-Evolving Research Simulator Report",
        "",
        "> **Important Note:** `pssdsim` is an open-source **computer simulation of research hypotheses** grounded in "
        "[R0N1N9/pssdatlas](https://github.com/R0N1N9/pssdatlas). It is **not medical advice** and does not prove that any "
        "drug or supplement is safe or effective in humans. Its goal is to help patients and researchers see *why* symptoms "
        "might stay stuck and *which combinations* are worth studying in real lab and clinical trials.",
        "",
        "> **Calibration status: uncalibrated.** Rates, gains and thresholds are chosen by hand, not fitted to data. "
        "Persistence after stopping the drug happens because the equations were written to allow it, so the model cannot "
        "yet tell us whether PSSD really works this way. Percentages below describe virtual patients only.",
        "",
        "## In Plain English: What Did the Simulator Find?",
        "",
        "**The 'Stuck Switch' Idea:** Normally, when you stop a medication, your body rolls back to its normal healthy state. "
        "This simulator models the hypothesis that in PSSD and related post-drug syndromes, several body systems (brain steroids, "
        "gut/brain inflammation, sleep/stress wiring, serotonin receptors, and slow cellular 'memory') push on each other in a "
        "self-reinforcing loop—locking the body in a second 'stuck' state even after the medication is completely gone.",
        "",
        _plain_english_protocol_summary(best),
        "",
        "## 1. Empirical Grounding (`R0N1N9/pssdatlas`)",
        f"- **Synced Atlas Commit:** `{sha}`",
        f"- **ChEMBL Receptor Binding Profiles:** `{len(snap.get('chembl_binding', {}))}` drugs (`pKi` across `SLC6A4`, `SRD5A1/2`, `DRD2`, `HTR2C`, `HRH1`, `ADRA2A/C`)",
        f"- **Open Targets Druggability Map:** `{len(snap.get('open_targets', {}))}` targets",
        f"- **Co-Prescription-Cleaned FAERS Background:** `{snap.get('faers_n_clean_reports', 0):,}` clean reports (`{snap.get('faers_date', '')}`)",
        f"- **CellGemma Cross-Class Negative-Control-Free Hits:** `{len(cg_hits)}` genes (`+DPYSL2/CRMP2`, `-ARID4B`, `-WDR1`, `-SF3B4`, `+SAPCD2`, `+CGNL1`, `-PLEKHH2`, `-BMERB1`, `+MAP1A`, `+SLC2A1`)",
        "- **AlphaGenome Priors:** `HTR2C rs3813929` (#2/31, 96.7th pct, `+0.0538` LFC) & `SRD5A2` Polycomb `H3K27me3` poise (`1906.0` brain / `1694.0` spinal cord)",
        "",
        "## 2. Run Summary",
        f"- **Generations:** {result.config.generations} (population size {result.config.population_size})",
        f"- **Benchmark cohort:** {len(result.benchmark_cohort)} virtual patients across {len(best.subgroup_durable_health)} endophenotypes",
        f"- **Co-evolutionary stress-test cohort:** grew to {len(result.active_cohort)} virtual patients",
        f"- **Evaluation horizon:** {int(result.config.treatment_days)} days treatment + {int(result.config.post_washout_days)} days zero-treatment durability washout",
        "",
        "## 3. Best Evolved Pathway Combination (model result under assumed parameters)",
        f"- **Mean Baseline Health (post-drug lock-in):** `{best.mean_baseline_health:.3f}`",
        f"- **Mean End-of-Treatment Health (Day {int(result.config.treatment_days)}):** `{best.mean_end_treatment_health:.3f}`",
        f"- **Mean Durable Health (Day {int(result.config.treatment_days + result.config.post_washout_days)}, 90d post-stop):** `{best.mean_durable_health:.3f}`",
        f"- **Simulated Durable Response Rate (virtual patients, uncalibrated):** `{best.remission_rate:.1%}` (mean relapse drop: `{best.mean_relapse_drop:.3f}`)",
        f"- **Protocol Burden / Complexity Score:** `{best.burden_score:.3f}` ({len(best.protocol.steps)} steps)",
        "",
        "| Pathway / Intervention | Axis | Atlas Targets | Window (Days) | Intensity | Taper | Open Targets (Marketed / Clinical) |",
        "|---|---|---|---|---|---|---|",
    ]

    for s in sorted(best.protocol.steps, key=lambda x: (x.start_day, x.intervention_id)):
        spec = INTERVENTION_CATALOG[s.intervention_id]
        ot_info = open_targets_leads_for_intervention(s.intervention_id)
        ot_str = f"{ot_info['total_marketed_drugs']} marketed / {ot_info['total_clinical_candidates']} clinical"
        lines.append(
            f"| {spec.name} | {spec.axis} | `{spec.atlas_targets}` | "
            f"Day {int(s.start_day)}–{int(s.start_day + s.duration_days)} ({int(s.duration_days)}d) | "
            f"{s.intensity:.2f} | {int(s.taper_days)}d | {ot_str} |"
        )

    lines.extend([
        "",
        "## 4. Subgroup Breakdown (Best Evolved Protocol)",
        "| Subgroup | Mean Durable Health | Simulated Durable Response Rate |",
        "|---|---|---|",
    ])
    for sg, dur in best.subgroup_durable_health.items():
        label = SUBGROUPS.get(sg, {}).get("label", sg)
        rem = best.subgroup_remission_rate.get(sg, 0.0)
        lines.append(f"| {label} | `{dur:.3f}` | `{rem:.1%}` |")

    lines.extend([
        "",
        "## 5. Benchmark: Single-Target Monotherapies (Same Cohort)",
        "| Monotherapy | End-of-Tx Health | Durable Health (+90d) | Relapse Drop | Simulated Response Rate |",
        "|---|---|---|---|---|",
    ])
    for m in result.monotherapy_benchmarks:
        lines.append(
            f"| {m.protocol.name.replace('Monotherapy: ', '')} | `{m.mean_end_treatment_health:.3f}` | "
            f"`{m.mean_durable_health:.3f}` | `{m.mean_relapse_drop:.3f}` | `{m.remission_rate:.1%}` |"
        )

    lines.extend([
        "",
        "## 6. Pareto Front (Durable Health vs. Protocol Burden)",
        "| # | Steps | Burden | Durable Health | Simulated Response Rate | Pathways |",
        "|---|---|---|---|---|---|",
    ])
    for i, ev in enumerate(result.pareto_front, 1):
        axes = ", ".join(INTERVENTION_CATALOG[s.intervention_id].axis for s in ev.protocol.steps)
        lines.append(
            f"| {i} | {len(ev.protocol.steps)} | `{ev.burden_score:.3f}` | "
            f"`{ev.mean_durable_health:.3f}` | `{ev.remission_rate:.1%}` | {axes} |"
        )

    return "\n".join(lines) + "\n"


def render_html_dashboard(result: EvolutionResult) -> str:
    """Render a self-contained interactive HTML simulator & evolution dashboard."""
    payload = json.dumps(evolution_to_dict(result))
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>pssdsim — Self-Evolving PSSD Mechanistic Simulator</title>
<style>
  :root {{
    --bg: #0b101b;
    --panel: #131b2e;
    --panel-2: #19243d;
    --border: #253454;
    --text: #e6edf7;
    --muted: #8fa3c4;
    --accent: #38bdf8;
    --green: #34d399;
    --amber: #fbbf24;
    --rose: #fb7185;
    --violet: #a78bfa;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; padding: 24px;
    font-family: Inter, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg); color: var(--text);
    line-height: 1.5;
  }}
  .container {{ max-width: 1280px; margin: 0 auto; }}
  header {{
    display: flex; flex-wrap: wrap; justify-content: space-between; align-items: flex-end;
    gap: 16px; border-bottom: 1px solid var(--border); padding-bottom: 16px; margin-bottom: 20px;
  }}
  h1 {{ margin: 0; font-size: 1.75rem; letter-spacing: -0.02em; }}
  .subtitle {{ color: var(--muted); font-size: 0.92rem; margin-top: 4px; }}
  .badge {{
    display: inline-block; padding: 4px 10px; border-radius: 999px;
    font-size: 0.78rem; font-weight: 600; background: rgba(56,189,248,0.14); color: var(--accent);
    border: 1px solid rgba(56,189,248,0.35);
  }}
  .disclaimer {{
    background: rgba(251,191,36,0.09); border: 1px solid rgba(251,191,36,0.3);
    color: #fde68a; padding: 10px 14px; border-radius: 10px; font-size: 0.85rem; margin-bottom: 20px;
  }}
  .grid-4 {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 14px; margin-bottom: 20px; }}
  .grid-2 {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(480px, 1fr)); gap: 18px; margin-bottom: 20px; }}
  .card {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 14px; padding: 18px;
  }}
  .card h2 {{ margin: 0 0 10px; font-size: 1.05rem; color: var(--text); display: flex; justify-content: space-between; align-items: center; }}
  .metric-label {{ font-size: 0.78rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.05em; }}
  .metric-val {{ font-size: 1.85rem; font-weight: 700; margin-top: 4px; }}
  .metric-sub {{ font-size: 0.82rem; color: var(--muted); margin-top: 2px; }}
  .green {{ color: var(--green); }}
  .accent {{ color: var(--accent); }}
  .amber {{ color: var(--amber); }}
  .rose {{ color: var(--rose); }}
  canvas {{ width: 100%; height: 280px; display: block; background: #0e1525; border-radius: 10px; border: 1px solid var(--border); }}
  .controls {{ display: flex; flex-wrap: wrap; gap: 12px; align-items: center; margin-bottom: 14px; }}
  label {{ font-size: 0.84rem; color: var(--muted); display: flex; flex-direction: column; gap: 4px; }}
  select, input[type="range"] {{
    background: var(--panel-2); color: var(--text); border: 1px solid var(--border);
    border-radius: 8px; padding: 6px 10px; font-size: 0.86rem;
  }}
  button {{
    background: linear-gradient(135deg, #0284c7, #2563eb); color: #fff; border: none;
    border-radius: 8px; padding: 8px 14px; font-weight: 600; font-size: 0.86rem; cursor: pointer;
  }}
  button.secondary {{ background: var(--panel-2); border: 1px solid var(--border); color: var(--text); }}
  button:hover {{ filter: brightness(1.1); }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
  th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid var(--border); }}
  th {{ color: var(--muted); font-weight: 600; font-size: 0.78rem; text-transform: uppercase; }}
  .gantt-row {{ display: flex; align-items: center; gap: 10px; margin: 8px 0; font-size: 0.83rem; }}
  .gantt-label {{ width: 230px; flex-shrink: 0; color: var(--text); }}
  .gantt-track {{ flex: 1; height: 22px; background: #0e1525; border-radius: 6px; position: relative; border: 1px solid var(--border); overflow: hidden; }}
  .gantt-bar {{ position: absolute; top: 2px; bottom: 2px; border-radius: 4px; display: flex; align-items: center; padding-left: 6px; font-size: 0.72rem; font-weight: 600; color: #0b101b; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 10px; margin-top: 8px; font-size: 0.78rem; color: var(--muted); }}
  .legend span {{ display: inline-flex; align-items: center; gap: 5px; }}
  .dot {{ width: 10px; height: 10px; border-radius: 50%; display: inline-block; }}
  .pill-grid {{ display: flex; flex-wrap: wrap; gap: 8px; margin-top: 8px; }}
  .pill {{
    padding: 6px 10px; border-radius: 8px; border: 1px solid var(--border);
    background: var(--panel-2); font-size: 0.8rem; cursor: pointer; user-select: none;
  }}
  .pill.active {{ border-color: var(--green); background: rgba(52,211,153,0.16); color: #a7f3d0; }}
  .wb-tabs {{
    position: sticky; top: 0; z-index: 20;
    display: flex; flex-wrap: wrap; gap: 8px;
    background: rgba(11,16,27,0.94); backdrop-filter: blur(8px);
    padding: 10px 0; margin-bottom: 16px; border-bottom: 1px solid var(--border);
  }}
  .wb-tab {{
    background: var(--panel); border: 1px solid var(--border); color: var(--muted);
    border-radius: 999px; padding: 7px 14px; font-size: 0.84rem; font-weight: 600; cursor: pointer;
  }}
  .wb-tab:hover {{ color: var(--text); border-color: var(--accent); }}
  .wb-tab.active {{ background: rgba(56,189,248,0.18); border-color: var(--accent); color: #e0f2fe; }}
</style>
</head>
<body>
<div class="container">
  <header style="margin-bottom:10px;padding-bottom:12px;">
    <div>
      <h1>OpenCure × pssdsim — Evidence-to-Molecule &amp; Live Biological Workbench</h1>
      <div class="subtitle" id="hdr-subtitle">Computer simulation exploring why post-drug symptoms can stay stuck — grounded in <strong>R0N1N9/pssdatlas</strong></div>
    </div>
    <div style="display:flex;gap:10px;align-items:center;flex-wrap:wrap;">
      <span id="hdr-gate-pill" class="badge" style="background:rgba(52,211,153,0.16);color:var(--green);border-color:rgba(52,211,153,0.45);">✅ 4/4 Gates Verified · RDKit</span>
      <button id="btn-mode-toggle" class="secondary" style="border-color:var(--accent);color:var(--accent);">Mode: Plain English (Switch to Scientific)</button>
    </div>
  </header>

  <div class="wb-tabs" id="wb-tabs">
    <button class="wb-tab active" data-tab="sim">🧬 Live Brain, Cell &amp; Receptor Sim</button>
    <button class="wb-tab" data-tab="molecules">🧪 Molecular Inspector (RDKit 2D)</button>
    <button class="wb-tab" data-tab="stress">⚖️ Hypothesis Stress-Tester</button>
    <button class="wb-tab" data-tab="evolution">📊 Evolution, Subgroups &amp; Synergy</button>
    <button class="wb-tab" data-tab="verify">✅ 4-Gate Scoreboard &amp; Exports</button>
    <button class="wb-tab" data-tab="all">View All</button>
  </div>

  <div class="disclaimer">
    <strong>Important Note (Not Medical Advice):</strong> This is an open-source <strong>computer simulation of research hypotheses</strong> built from published studies and datasets in <code>R0N1N9/pssdatlas</code>. It does <strong>not</strong> prove that any medication or supplement is safe or effective in people—its purpose is to help patients and researchers explore <em>why</em> symptoms can stay stuck after stopping a drug and <em>which multi-target ideas</em> deserve real clinical research.
  </div>

  <div class="disclaimer" style="border-color:#fbbf24;">
    <strong>Calibration status: uncalibrated.</strong> The model's rates and gains are set by hand, not fitted to any patient or animal data. Virtual patients get stuck because the equations were written to allow it, and the "best combination" below was tuned to those assumed numbers. When the numbers are varied, it works in only part of the range (<a href="sensitivity/sensitivity.md" style="color:var(--accent)">sensitivity analysis</a>). Nothing here is a treatment protocol, a dose, or a schedule for people.
  </div>

  <div class="card plain-only" style="margin-bottom:20px;border-color:rgba(56,189,248,0.35);background:linear-gradient(180deg,#131e36,#131b2e);">
    <h2>
      <span>In Plain English: What Is This &amp; How Do I Read It?</span>
      <span class="badge">Patient-Friendly Guide</span>
    </h2>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:14px;font-size:0.88rem;color:#d6e2f5;">
      <div>
        <strong style="color:var(--accent)">1. The "Stuck Switch" Idea</strong><br/>
        Imagine a marble resting in a "healthy" valley. Normally, taking a drug nudges the marble uphill, and when you stop the drug, it rolls back home. This simulator models the idea that in PSSD, several body systems (brain calming steroids, gut/brain inflammation, stress/sleep wiring, serotonin receptors, and slow cellular "memory") push on each other in a loop—trapping the marble in a second <em>stuck</em> valley even after the drug is completely gone.
      </div>
      <div>
        <strong style="color:var(--amber)">2. Why Single Fixes Often Wear Off</strong><br/>
        In the simulation, pushing on just <em>one</em> system at a time (a single pill or supplement) lifts the marble partway up the hill while you take it—but once you stop, the other stuck systems pull it right back down ("relapse").
      </div>
      <div>
        <strong style="color:var(--green)">3. What "Self-Evolving" Means</strong><br/>
        Every 12 hours, this computer program tests hundreds of timed combinations of research targets, checks whether virtual patients <strong>stay recovered 90 days after everything is stopped</strong>, and tries to find the simplest, gentlest combinations that break the loop.
      </div>
      <div>
        <strong style="color:var(--violet)">4. How to Read the 0–1 Health Score</strong><br/>
        <code>1.00</code> = normal pre-drug baseline.<br/>
        <code>~0.30</code> = stuck in persistent post-drug symptoms.<br/>
        <code>0.85+</code> lasting 90 days after stopping = a <strong>simulated durable response</strong> (virtual patients only).
      </div>
    </div>
  </div>

  <div class="grid-4" id="kpi-grid"></div>

  <div class="grid-2">
    <div class="card">
      <h2>
        <span>How the Computer Learned Over Generations</span>
        <span style="font-size:0.78rem;color:var(--muted)" id="evo-meta"></span>
      </h2>
      <div style="font-size:0.82rem;color:var(--muted);margin-bottom:8px;">
        Each step left-to-right is a new generation of computer-tested combinations. Green climbing toward <code>1.00</code> means virtual patients stayed recovered 90 days after stopping. Red dashed lines show where the simulator added harder "stress-test" virtual patients.
      </div>
      <canvas id="evoCanvas" width="600" height="280"></canvas>
      <div class="legend">
        <span><i class="dot" style="background:#34d399"></i>Best Lasting Health (+90d after stopping)</span>
        <span><i class="dot" style="background:#38bdf8"></i>% of Virtual Patients Recovered</span>
        <span><i class="dot" style="background:#a78bfa"></i>Best Overall Score</span>
        <span><i class="dot" style="background:#fbbf24"></i>Average Population Score</span>
      </div>
    </div>

    <div class="card">
      <h2>
        <span>Top Computer-Found Timed Strategy</span>
        <span style="font-size:0.78rem;color:var(--green)" id="proto-meta"></span>
      </h2>
      <div id="plain-proto-summary" style="font-size:0.86rem;color:#d6e2f5;background:rgba(52,211,153,0.08);border:1px solid rgba(52,211,153,0.25);padding:10px 12px;border-radius:10px;margin-bottom:12px;"></div>
      <div id="gantt-container"></div>
      <div style="margin-top:12px;font-size:0.8rem;color:var(--muted)">
        Bars show when each theoretical target is active (Days 0–120). Everything stops by Day 120; virtual patients are then watched for 90 more days with zero treatment to make sure they don't relapse.
      </div>
    </div>
  </div>

  <div class="card" style="margin-bottom:20px;">
    <h2>
      <span>Symptom Profile &amp; Precision Research Matcher</span>
      <span class="badge">Tailored by Subgroup (pssdatlas Stage B/C)</span>
    </h2>
    <div style="font-size:0.84rem;color:var(--muted);margin-bottom:12px;">
      Not everyone with PSSD has the exact same stuck systems. Click a symptom profile below to see <strong>why it gets stuck</strong>, <strong>objective biomarker tests</strong> researchers propose to confirm it, the <strong>model-generated pathway combination</strong> for that subgroup (uncalibrated), and <strong>real research-stage leads</strong> (with safety caveats).
    </div>
    <div class="grid-4" id="sg-cards" style="margin-bottom:14px;"></div>
    <div id="sg-detail" style="background:#0e1525;border:1px solid var(--border);border-radius:12px;padding:16px;"></div>
  </div>

  <div class="card" style="margin-bottom:20px;">
    <h2>
      <span>Try It Yourself — Interactive Simulator Sandbox</span>
      <div style="display:flex;gap:8px;flex-wrap:wrap;">
        <button id="btn-live-evolve" style="background:linear-gradient(135deg,#059669,#10b981);">⚡ Evolve Custom Strategy Now</button>
        <button id="btn-apply-evolved">Load Top Computer-Found Strategy</button>
      </div>
    </h2>
    <div style="font-size:0.84rem;color:var(--muted);margin-bottom:12px;">
      Pick any medication and virtual patient below, then either toggle pathway buttons manually OR click <strong>⚡ Evolve Custom Strategy Now</strong> to watch your browser evolve a brand-new strategy in real time. Watch the bright <strong>green line (Overall Health)</strong> after Day 260 when everything stops!
    </div>
    <div class="controls">
      <label>Trigger Medication (Real Lab/FDA Data)
        <select id="sel-drug"></select>
      </label>
      <label>Virtual Patient Type (Main Stuck System)
        <select id="sel-subgroup">
          <option value="mixed_severe">Mixed Severe (Multiple Systems Stuck)</option>
          <option value="neurosteroid_gut">Brain Steroids + Gut Inflammation (H1+H5)</option>
          <option value="peripheral_sensory">Genital/Skin Nerve Numbness (H2)</option>
          <option value="autonomic_htr2c">Wired/Insomnia + 5-HT2C Rebound (H6+H6a)</option>
          <option value="resilient_control">Resilient Person (Recovers Naturally After Stopping)</option>
        </select>
      </label>
      <label>How "Sticky" the Loop Is: <span id="lbl-gain">1.26</span>
        <input type="range" id="rng-gain" min="0.4" max="1.6" step="0.02" value="1.26" />
      </label>
      <label>Intervention Strength: <span id="lbl-int">0.75</span>
        <input type="range" id="rng-int" min="0.2" max="1.0" step="0.05" value="0.75" />
      </label>
      <button class="secondary" id="btn-clear-iv">Turn Off All Interventions</button>
    </div>
    <div style="font-size:0.82rem;color:var(--muted);margin-bottom:4px;">Click to toggle target systems ON/OFF (active Days 180–260, then stopped for 90 days to test lasting recovery):</div>
    <div class="pill-grid" id="iv-pills"></div>

    <div style="margin-top:14px;padding:12px;background:#0e1525;border:1px solid var(--border);border-radius:12px;">
      <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:8px;margin-bottom:8px;">
        <div style="font-size:0.86rem;font-weight:700;color:var(--violet);">🧬 Genetic Mutations &amp; Vulnerability Toggles (AlphaGenome &amp; CellGemma Priors)</div>
        <div style="font-size:0.78rem;color:var(--muted)">Toggle mutations ON/OFF to see how they shift whether the body can return to baseline</div>
      </div>
      <div class="pill-grid" id="mut-pills" style="margin-top:0;"></div>
    </div>

    <div style="margin-top:14px;padding:14px;background:#0c1220;border:1px solid rgba(56,189,248,0.3);border-radius:12px;">
      <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:10px;margin-bottom:10px;">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <button id="btn-play" style="padding:6px 12px;">⏸ Pause Live</button>
          <button id="btn-replay" class="secondary" style="padding:6px 10px;">↺ Day 0</button>
          <select id="sel-speed" style="padding:5px 8px;font-size:0.8rem;">
            <option value="0.35">1× Speed</option>
            <option value="0.9" selected>3× Speed</option>
            <option value="2.2">8× Speed</option>
          </select>
          <span id="live-phase-badge" class="badge">Day 0 · Baseline</span>
        </div>
        <div style="display:flex;align-items:center;gap:8px;flex:1;min-width:220px;max-width:440px;">
          <span style="font-size:0.78rem;color:var(--muted);white-space:nowrap;">Scrub Day:</span>
          <input type="range" id="rng-day" min="0" max="350" step="1" value="0" style="flex:1;" />
          <strong id="lbl-day" style="font-size:0.84rem;min-width:54px;text-align:right;">Day 0</strong>
        </div>
      </div>

      <div class="grid-2" style="margin-bottom:12px;">
        <div>
          <div style="font-size:0.8rem;font-weight:600;color:var(--accent);margin-bottom:4px;">Live Brain–Gut–Nerve Circuit (Neurotransmitters, Inflammation &amp; Nerve Impulses)</div>
          <canvas id="bioBrainCanvas" width="580" height="310" style="height:310px;"></canvas>
        </div>
        <div>
          <div style="font-size:0.8rem;font-weight:600;color:var(--violet);margin-bottom:4px;">Live Neuron Membrane, Drug-Receptor Docking (Real ChEMBL pKi) &amp; Chromatin Lock</div>
          <canvas id="bioCellCanvas" width="580" height="310" style="height:310px;"></canvas>
        </div>
      </div>

      <div>
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <div style="font-size:0.82rem;font-weight:700;color:var(--green);">Degree of Return to Baseline (Live at Current Day vs. Final Day 350 Post-Stop)</div>
          <div id="rtb-overall" style="font-size:0.84rem;font-weight:700;"></div>
        </div>
        <div id="rtb-bars" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:8px;"></div>
      </div>
    </div>

    <div style="margin-top:14px;">
      <canvas id="sandboxCanvas" width="1180" height="300"></canvas>
      <div class="legend">
        <span><i class="dot" style="background:#34d399"></i><strong>Overall Health (higher = better)</strong></span>
        <span><i class="dot" style="background:#38bdf8"></i>N: Brain calming steroids</span>
        <span><i class="dot" style="background:#60a5fa"></i>P: Nerve/skin sensation</span>
        <span><i class="dot" style="background:#a78bfa"></i>R: Pleasure &amp; emotion (dopamine)</span>
        <span><i class="dot" style="background:#fb7185"></i>I: Gut/brain inflammation (lower = better)</span>
        <span><i class="dot" style="background:#fbbf24"></i>H: Wired/insomnia stress</span>
        <span><i class="dot" style="background:#f97316"></i>C: Overactive 5-HT2C receptor</span>
        <span><i class="dot" style="background:#e879f9"></i>E: Slow cell "memory" (stuck switch)</span>
      </div>
      <div id="sandbox-summary" style="margin-top:10px;font-size:0.88rem;color:var(--text)"></div>
    </div>
  </div>

  <div class="grid-2">
    <div class="card">
      <h2>Single Targets Alone vs. Combined Strategy</h2>
      <div style="font-size:0.81rem;color:var(--muted);margin-bottom:8px;">
        <strong>End-Tx</strong> = health while taking it. <strong>Lasting (+90d)</strong> = health 90 days after stopping. Notice how single targets lift health slightly, then slide back down ("Relapse").
      </div>
      <table id="mono-table">
        <thead>
          <tr><th>Target System</th><th>End-Tx</th><th>Lasting (+90d)</th><th>Relapse</th><th>Recovered</th></tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>

    <div class="card">
      <h2>Best Trade-Offs (Recovery vs. Simplicity)</h2>
      <div style="font-size:0.81rem;color:var(--muted);margin-bottom:8px;">
        <strong>Burden</strong> measures how complex/heavy a combination is (lower = simpler and gentler). This table lists the best balances between high lasting recovery and lower burden.
      </div>
      <table id="pareto-table">
        <thead>
          <tr><th>Parts</th><th>Burden</th><th>Lasting Health</th><th>Recovered</th><th>Systems Targeted</th></tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </div>

  <div class="card" style="margin-bottom:20px;">
    <h2>
      <span>8×8 Pathway Synergy Map — Which Pairs Work Best Together?</span>
      <span style="font-size:0.78rem;color:var(--muted)">Click any cell to test that pair in the Sandbox above</span>
    </h2>
    <div style="font-size:0.82rem;color:var(--muted);margin-bottom:10px;">
      Each box tests a 2-system combination across all virtual patients. Brighter green = higher health score 90 days after stopping (or stronger on-treatment synergy). Notice how some pairs boost each other far more than the sum of each target alone.
    </div>
    <div style="overflow-x:auto;"><table id="synergy-table"></table></div>
  </div>

  <div class="card" style="margin-bottom:20px;">
    <h2>
      <span>Real Research Data Feeding This Simulator (from R0N1N9/pssdatlas)</span>
      <span style="font-size:0.78rem;color:var(--accent)" id="atlas-meta"></span>
    </h2>
    <div style="font-size:0.82rem;color:var(--muted);margin-bottom:8px;">
      <strong>What do these datasets mean?</strong>
      <strong>CellGemma</strong> is an AI cell model predicting which genes change across SSRIs and other psych drugs (filtered to remove genes also hit by non-PSSD control drugs).
      <strong>FAERS ROR</strong> is the FDA's real-world side-effect database: a number much greater than <code>1.0</code> (marked ★) means genital numbness was reported far more often for that drug than expected by chance, even after removing SSRI/finasteride co-prescriptions.
      <strong>AlphaGenome</strong> predicts how DNA variants and chromatin ("off-switches") affect brain genes.
    </div>
    <div id="atlas-priors" style="font-size:0.85rem;color:var(--muted);margin-bottom:12px;"></div>
    <div class="grid-2" style="margin-bottom:0;">
      <div>
        <div style="font-size:0.82rem;font-weight:600;color:var(--text);margin-bottom:6px;">CellGemma: Shared Genes Hit Across Drug Classes (0 Control Hits)</div>
        <table id="cellgemma-table">
          <thead>
            <tr><th>Cell Type</th><th>Up/Down</th><th>Gene</th><th>Drugs That Hit It</th></tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
      <div>
        <div style="font-size:0.82rem;font-weight:600;color:var(--text);margin-bottom:6px;">FDA FAERS: Genital Numbness Signal by Sex (SSRI &amp; Finasteride Excluded)</div>
        <table id="faers-strat-table">
          <thead>
            <tr><th>Drug</th><th>Class</th><th>Male (cases/ROR)</th><th>Female (cases/ROR)</th><th>Primary Suspect</th></tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
    </div>
  </div>
</div>

<script>
const DATA = {payload};

// --- KPI Cards ---
const best = DATA.best_protocol;
const bestMono = DATA.monotherapy_benchmarks[0];
const kpis = [
  {{ label: "Untreated Stuck Baseline", val: best.mean_baseline_health.toFixed(2), sub: "Out of 1.00 (90d after stopping drug)", cls: "rose" }},
  {{ label: "Best Single Target (+90d)", val: bestMono.mean_durable_health.toFixed(2), sub: `Recovered: ${{(bestMono.remission_rate*100).toFixed(0)}}% (slid back -${{bestMono.mean_relapse_drop.toFixed(2)}})`, cls: "amber" }},
  {{ label: "Top Simulated Combination (+90d)", val: best.mean_durable_health.toFixed(2), sub: `Lasting health 90d after stopping (${{best.protocol.num_steps}} parts)`, cls: "green" }},
  {{ label: "Virtual Patients Responding (model only)", val: `${{(best.remission_rate*100).toFixed(0)}}%`, sub: `Complexity/burden score: ${{best.burden_score.toFixed(2)}}`, cls: "accent" }},
];
document.getElementById("kpi-grid").innerHTML = kpis.map(k => `
  <div class="card">
    <div class="metric-label">${{k.label}}</div>
    <div class="metric-val ${{k.cls}}">${{k.val}}</div>
    <div class="metric-sub">${{k.sub}}</div>
  </div>
`).join("");

document.getElementById("evo-meta").textContent =
  `${{DATA.config.generations}} gens · cohort ${{DATA.config.benchmark_cohort_size}} → ${{DATA.config.final_active_cohort_size}} virtual patients`;
document.getElementById("proto-meta").textContent =
  `${{(best.remission_rate*100).toFixed(0)}}% lasted +90d · Burden ${{best.burden_score.toFixed(2)}}`;

// --- Plain-English Summary of Best Evolved Strategy ---
const PLAIN_NAMES = {{
  neurosteroid_mod: "restoring calming brain steroids (H1)",
  peripheral_neuromod: "supporting small sensory nerves (H2)",
  reward_da_mod: "supporting dopamine pleasure/motivation circuits (H3)",
  vascular_rehab: "supporting blood flow & tissue oxygenation (H4)",
  gut_ppara_butyrate: "calming gut & brain inflammation (H5)",
  sleep_autonomic_reset: "calming wired stress & restoring deep sleep (H6)",
  htr2c_antagonist: "quieting overactive 5-HT2C serotonin receptors (H6a)",
  plasticity_reset: "resetting slow cellular 'memory' / epigenetic lock",
}};
const stepPhrases = best.protocol.steps.map(s => PLAIN_NAMES[s.intervention_id] || s.name);
const joinedSteps = stepPhrases.length > 1
  ? stepPhrases.slice(0, -1).join(", ") + ", and " + stepPhrases[stepPhrases.length - 1]
  : (stepPhrases[0] || "none");
document.getElementById("plain-proto-summary").innerHTML =
  `<strong>Plain-English Takeaway:</strong> Inside this uncalibrated model, single targets wore off after stopping, while a combination of <strong>${{best.protocol.num_steps}} pathways</strong> (${{joinedSteps}}) moved <strong>${{(best.remission_rate*100).toFixed(0)}}% of virtual patients</strong> back to health (${{best.mean_durable_health.toFixed(2)}}/1.00) 90 days after stopping. That is a consequence of the model's assumed numbers, not evidence that this would work in people.`;

// --- Atlas Empirical Grounding Panel ---
const ag = DATA.atlas_grounding || {{}};
const bundleTag = ag.bundle_schema_version ? ` · bundle v${{ag.bundle_schema_version}}` : "";
document.getElementById("atlas-meta").textContent =
  `commit ${{(ag.source_commit_sha || "").slice(0, 10)}}${{bundleTag}} · ${{ag.n_chembl_drugs || 0}} ChEMBL drugs · ${{ag.n_open_targets || 0}} Open Targets · ${{(ag.faers_n_clean_reports || 0).toLocaleString()}} clean FAERS`;
const alpha = ag.alphagenome || {{}};
const rs = alpha.htr2c_rs3813929 || {{}};
const srd = alpha.srd5a2_polycomb || {{}};
document.getElementById("atlas-priors").innerHTML =
  `<strong>AlphaGenome Priors:</strong> <code>HTR2C rs3813929</code> rank #${{rs.rank_of_31 || 2}}/31 (${{rs.percentile || 96.7}}th pct, +${{rs.median_lfc || 0.0538}} LFC) · ` +
  `<code>SRD5A2</code> Polycomb <code>H3K27me3</code> poise (brain ${{srd.brain_mean_signal || 1906}}, spinal ${{srd.spinal_cord_mean_signal || 1694}}) · ` +
  `<strong>Melcangi/Giatti Persistence Genes:</strong> ${{ag.n_persistence_genes || 0}} nominally persistent washout genes.`;
document.querySelector("#cellgemma-table tbody").innerHTML =
  (ag.cellgemma_neg_control_free_hits || []).map(h => `
    <tr>
      <td><code>${{h.context.replace("human_", "")}}</code></td>
      <td class="${{h.direction === '+' ? 'green' : 'rose'}}"><strong>${{h.direction}}</strong></td>
      <td><strong><code>${{h.gene}}</code></strong></td>
      <td>${{(h.all_drugs || []).join(", ")}}</td>
    </tr>
  `).join("");
const fmtRor = (a, ror, sig) => ror ? `<span class="${{sig ? 'rose' : ''}}">${{a}} / ${{Number(ror).toFixed(2)}}${{sig ? ' ★' : ''}}</span>` : `${{a || 0}} / —`;
document.querySelector("#faers-strat-table tbody").innerHTML =
  (ag.faers_stratified || []).slice(0, 10).map(r => `
    <tr>
      <td><strong>${{r.drug}}</strong></td>
      <td style="color:var(--muted)">${{r.group || ""}}</td>
      <td>${{fmtRor(r.male_a, r.male_ror, r.male_signal)}}</td>
      <td>${{fmtRor(r.female_a, r.female_ror, r.female_signal)}}</td>
      <td>${{fmtRor(r.primary_suspect_a, r.primary_suspect_ror, r.primary_suspect_signal)}}</td>
    </tr>
  `).join("");

// --- Plot Evolution History ---
(function drawEvo() {{
  const canvas = document.getElementById("evoCanvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height, pad = 38;
  ctx.clearRect(0, 0, W, H);
  const hist = DATA.history;
  if (!hist.length) return;

  ctx.strokeStyle = "#1e2c48"; ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {{
    const y = pad + (H - 2*pad) * (i / 4);
    ctx.beginPath(); ctx.moveTo(pad, y); ctx.lineTo(W - 14, y); ctx.stroke();
    ctx.fillStyle = "#7c91b5"; ctx.font = "11px sans-serif";
    ctx.fillText((1 - i*0.25).toFixed(2), 6, y + 4);
  }}

  const xOf = (i) => pad + (W - pad - 16) * (i / Math.max(1, hist.length - 1));
  const yOf = (v) => pad + (H - 2*pad) * (1 - Math.max(0, Math.min(1, v)));

  const series = [
    {{ key: "mean_fitness", color: "#fbbf24", width: 1.8 }},
    {{ key: "best_fitness", color: "#a78bfa", width: 2.0 }},
    {{ key: "best_remission_rate", color: "#38bdf8", width: 2.2 }},
    {{ key: "best_durable_health", color: "#34d399", width: 2.8 }},
  ];
  for (const s of series) {{
    ctx.strokeStyle = s.color; ctx.lineWidth = s.width;
    ctx.beginPath();
    hist.forEach((h, i) => {{
      const x = xOf(i), y = yOf(h[s.key]);
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }});
    ctx.stroke();
  }}
  hist.forEach((h, i) => {{
    if (h.adversarial_added > 0) {{
      const x = xOf(i);
      ctx.strokeStyle = "rgba(251,113,133,0.45)";
      ctx.setLineDash([4, 4]);
      ctx.beginPath(); ctx.moveTo(x, pad); ctx.lineTo(x, H - pad); ctx.stroke();
      ctx.setLineDash([]);
    }}
  }});
}})();

// --- Gantt Chart for Best Protocol ---
const barColors = ["#34d399", "#38bdf8", "#a78bfa", "#fbbf24", "#fb7185"];
document.getElementById("gantt-container").innerHTML = best.protocol.steps.map((s, idx) => {{
  const left = (s.start_day / DATA.config.treatment_days) * 100;
  const width = (s.duration_days / DATA.config.treatment_days) * 100;
  const col = barColors[idx % barColors.length];
  const ot = (DATA.intervention_catalog[s.intervention_id] || {{}}).open_targets || {{}};
  const otNote = ot.total_marketed_drugs ? ` · ${{ot.total_marketed_drugs}} OT drugs` : "";
  return `
    <div class="gantt-row">
      <div class="gantt-label"><strong>${{s.axis}}</strong> · ${{s.name.split(" (")[0]}}<div style="font-size:0.72rem;color:var(--muted)">${{otNote.replace(/^ · /, "")}}</div></div>
      <div class="gantt-track">
        <div class="gantt-bar" style="left:${{left}}%;width:${{width}}%;background:${{col}};">
          d${{Math.round(s.start_day)}}–${{Math.round(s.end_day)}} (int ${{s.intensity.toFixed(2)}})
        </div>
      </div>
    </div>
  `;
}}).join("");

// --- Tables ---
document.querySelector("#mono-table tbody").innerHTML =
  DATA.monotherapy_benchmarks.map(m => `
    <tr>
      <td>${{m.protocol.name.replace("Monotherapy: ", "")}}</td>
      <td>${{m.mean_end_treatment_health.toFixed(3)}}</td>
      <td class="amber">${{m.mean_durable_health.toFixed(3)}}</td>
      <td class="rose">-${{m.mean_relapse_drop.toFixed(3)}}</td>
      <td>${{(m.remission_rate*100).toFixed(0)}}%</td>
    </tr>
  `).join("") + `
    <tr style="background:rgba(52,211,153,0.08);font-weight:600;">
      <td>★ Best Evolved (${{best.protocol.num_steps}} steps)</td>
      <td>${{best.mean_end_treatment_health.toFixed(3)}}</td>
      <td class="green">${{best.mean_durable_health.toFixed(3)}}</td>
      <td class="green">-${{best.mean_relapse_drop.toFixed(3)}}</td>
      <td class="green">${{(best.remission_rate*100).toFixed(0)}}%</td>
    </tr>
  `;

document.querySelector("#pareto-table tbody").innerHTML =
  DATA.pareto_front.map(ev => `
    <tr>
      <td>${{ev.protocol.num_steps}}</td>
      <td>${{ev.burden_score.toFixed(3)}}</td>
      <td class="${{ev.mean_durable_health >= 0.85 ? 'green' : 'amber'}}">${{ev.mean_durable_health.toFixed(3)}}</td>
      <td>${{(ev.remission_rate*100).toFixed(0)}}%</td>
      <td>${{ev.protocol.steps.map(s => s.axis).join(", ")}}</td>
    </tr>
  `).join("");

// --- Live Client-Side ODE Sandbox (Empirically Parameterized from DATA.drug_profiles) ---
const DRUGS = DATA.drug_profiles;
const selDrug = document.getElementById("sel-drug");
selDrug.innerHTML = Object.entries(DRUGS).map(([k, d]) => `<option value="${{k}}">${{d.name}}</option>`).join("");

const SUBGROUP_PARAMS = {{
  neurosteroid_gut:  {{ g:1.16, srd:1.42, neu:0.90, rew:1.00, vas:1.05, gut:1.42, htr:0.90, epi:1.12 }},
  peripheral_sensory:{{ g:1.12, srd:1.05, neu:1.65, rew:1.00, vas:1.15, gut:1.10, htr:1.00, epi:1.08 }},
  autonomic_htr2c:   {{ g:1.16, srd:1.00, neu:0.90, rew:1.28, vas:1.22, gut:1.00, htr:1.55, epi:1.15 }},
  mixed_severe:      {{ g:1.26, srd:1.30, neu:1.30, rew:1.25, vas:1.25, gut:1.30, htr:1.30, epi:1.25 }},
  resilient_control: {{ g:0.45, srd:0.75, neu:0.75, rew:0.75, vas:0.75, gut:0.75, htr:0.75, epi:0.70 }},
}};
const IV_SPECS = {{
  neurosteroid_mod:      {{ label:"H1 Neurosteroid", bN:0.145, sI:0.030, sH:0.030 }},
  peripheral_neuromod:   {{ label:"H2 Peripheral Neuromod", bP:0.120, bV:0.020 }},
  reward_da_mod:         {{ label:"H3 Reward/DA", bR:0.130, rE:0.015 }},
  vascular_rehab:        {{ label:"H4 Vascular Rehab", bV:0.125, bP:0.015 }},
  gut_ppara_butyrate:    {{ label:"H5 Gut/PPARa", sI:0.155, bN:0.028 }},
  sleep_autonomic_reset: {{ label:"H6 Sleep/Autonomic", sH:0.160, bV:0.025 }},
  htr2c_antagonist:      {{ label:"H6a 5-HT2C Antag", sC:0.165, bR:0.025, sH:0.022 }},
  plasticity_reset:      {{ label:"Epigenetic Plasticity", rE:0.095, bR:0.018 }},
}};

const activeIvs = new Set(best.protocol.steps.map(s => s.intervention_id));
const pillBox = document.getElementById("iv-pills");
function renderPills() {{
  pillBox.innerHTML = Object.entries(IV_SPECS).map(([id, sp]) => `
    <div class="pill ${{activeIvs.has(id) ? 'active' : ''}}" data-id="${{id}}">${{sp.label}}</div>
  `).join("");
  pillBox.querySelectorAll(".pill").forEach(el => {{
    el.onclick = () => {{
      const id = el.dataset.id;
      if (activeIvs.has(id)) activeIvs.delete(id); else activeIvs.add(id);
      renderPills(); runSandbox();
    }};
  }});
}}

function hill(x, k, n) {{ if (x <= 0) return 0; const xn = Math.pow(x, n); return xn / (Math.pow(k, n) + xn); }}
function clamp(x) {{ return x < 0 ? 0 : (x > 1 ? 1 : x); }}
function hIndex(y) {{
  const func = 0.25*y[0] + 0.25*y[1] + 0.30*y[2] + 0.20*y[3];
  const burd = 0.30*y[4] + 0.25*y[5] + 0.25*y[6] + 0.20*y[7];
  return clamp(0.60*func + 0.40*(1 - burd));
}}

const MUTATION_SPECS = [
  {{ id: "htr2c_rs3813929", label: "HTR2C rs3813929 (-759 C/T)", sub: "AlphaGenome #2/31 (+5.4% brain expr)", key: "htr", mult: 1.40 }},
  {{ id: "srd5a2_poise",    label: "SRD5A2 H3K27me3 Poise",       sub: "Polycomb brain/spinal lock",        key: "srd", mult: 1.38 }},
  {{ id: "dpysl2_crmp2",    label: "DPYSL2 / Nav1.7 Sensitivity", sub: "CellGemma DRG nerve hit",           key: "neu", mult: 1.45 }},
  {{ id: "arid4b_hdac",     label: "ARID4B Sin3-HDAC Stickiness", sub: "CellGemma chromatin lock",          key: "epi", mult: 1.32 }},
  {{ id: "ppara_gut",       label: "PPARa Gut-Brain Reactivity",  sub: "Microbiota/butyrate vulnerability", key: "gut", mult: 1.35 }},
];
const activeMuts = new Set(["htr2c_rs3813929", "arid4b_hdac"]);

function renderMutationPills() {{
  const box = document.getElementById("mut-pills");
  if (!box) return;
  box.innerHTML = MUTATION_SPECS.map(m => `
    <div class="pill ${{activeMuts.has(m.id) ? 'active' : ''}}" data-mut="${{m.id}}" style="${{activeMuts.has(m.id) ? 'border-color:var(--violet);background:rgba(167,139,250,0.18);color:#ede9fe;' : ''}}">
      <strong>${{m.label}}</strong> <span style="opacity:0.75;font-size:0.72rem;">(${{m.sub}})</span>
    </div>
  `).join("");
  box.querySelectorAll("[data-mut]").forEach(el => {{
    el.onclick = () => {{
      const id = el.dataset.mut;
      if (activeMuts.has(id)) activeMuts.delete(id); else activeMuts.add(id);
      renderMutationPills();
      runSandbox();
    }};
  }});
}}

function effectiveSubgroupParams() {{
  const base = SUBGROUP_PARAMS[document.getElementById("sel-subgroup").value];
  const out = Object.assign({{}}, base);
  MUTATION_SPECS.forEach(m => {{
    if (activeMuts.has(m.id)) out[m.key] = Math.min(2.1, out[m.key] * m.mult);
  }});
  return out;
}}

let latestHist = [];
let animDay = 0;
let isPlaying = true;
let animTick = 0;

function drawSandboxTimeline(playheadDay) {{
  const canvas = document.getElementById("sandboxCanvas");
  if (!canvas || !latestHist.length) return;
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height, pad = 38, T = 350;
  ctx.clearRect(0, 0, W, H);
  const xOf = (t) => pad + (W - pad - 16) * (t / T);
  const yOf = (v) => pad + (H - 2*pad) * (1 - v);

  const phases = [
    {{ x0: 0, x1: 90, col: "rgba(251,113,133,0.08)", lbl: "On Drug (d0-90)" }},
    {{ x0: 90, x1: 180, col: "rgba(251,191,36,0.06)", lbl: "Washout Lock-In (d90-180)" }},
    {{ x0: 180, x1: 260, col: "rgba(56,189,248,0.09)", lbl: "Intervention (d180-260)" }},
    {{ x0: 260, x1: 350, col: "rgba(52,211,153,0.06)", lbl: "Durability Check (d260-350)" }},
  ];
  phases.forEach(p => {{
    ctx.fillStyle = p.col;
    ctx.fillRect(xOf(p.x0), pad, xOf(p.x1) - xOf(p.x0), H - 2*pad);
    ctx.fillStyle = "#8fa3c4"; ctx.font = "11px sans-serif";
    ctx.fillText(p.lbl, xOf(p.x0) + 6, pad + 14);
  }});

  ctx.strokeStyle = "#1e2c48"; ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {{
    const yy = pad + (H - 2*pad)*(i/4);
    ctx.beginPath(); ctx.moveTo(pad, yy); ctx.lineTo(W-16, yy); ctx.stroke();
    ctx.fillStyle = "#7c91b5"; ctx.fillText((1-i*0.25).toFixed(2), 6, yy+4);
  }}

  const lines = [
    {{ fn: d => d.y[0], col: "#38bdf8", w: 1.5 }},
    {{ fn: d => d.y[1], col: "#60a5fa", w: 1.5 }},
    {{ fn: d => d.y[2], col: "#a78bfa", w: 1.5 }},
    {{ fn: d => d.y[4], col: "#fb7185", w: 1.6 }},
    {{ fn: d => d.y[5], col: "#fbbf24", w: 1.6 }},
    {{ fn: d => d.y[6], col: "#f97316", w: 1.6 }},
    {{ fn: d => d.y[7], col: "#e879f9", w: 2.0 }},
    {{ fn: d => d.h,    col: "#34d399", w: 3.0 }},
  ];
  lines.forEach(ln => {{
    ctx.strokeStyle = ln.col; ctx.lineWidth = ln.w;
    ctx.beginPath();
    latestHist.forEach((d, idx) => {{
      const x = xOf(d.t), yy = yOf(ln.fn(d));
      if (idx === 0) ctx.moveTo(x, yy); else ctx.lineTo(x, yy);
    }});
    ctx.stroke();
  }});

  // Vertical live playhead synced with Brain & Cell animation
  const px = xOf(Math.max(0, Math.min(T, playheadDay)));
  ctx.strokeStyle = "rgba(255,255,255,0.75)";
  ctx.lineWidth = 1.6;
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(px, pad); ctx.lineTo(px, H - pad); ctx.stroke();
  ctx.setLineDash([]);
}}

function runSandbox() {{
  const drug = DRUGS[document.getElementById("sel-drug").value];
  const sg = effectiveSubgroupParams();
  const g = parseFloat(document.getElementById("rng-gain").value);
  const ivInt = parseFloat(document.getElementById("rng-int").value);
  document.getElementById("lbl-gain").textContent = g.toFixed(2);
  document.getElementById("lbl-int").textContent = ivInt.toFixed(2);

  const T = 350;
  let y = [1, 1, 1, 1, 0, 0, 0, 0];
  const hist = [{{ t: 0, y: y.slice(), h: hIndex(y) }}];

  function deriv(t, s) {{
    const [N, P, R, V, I, H, C, E] = s;
    const onD = (t <= 90) ? 1.0 : 0.0;
    const dtPost = t - 90;
    const wd = (t > 90 && dtPost <= 60) ? Math.max(0, (dtPost/5)*Math.exp(1 - dtPost/5)) : 0.0;

    let bN=0, bP=0, bR=0, bV=0, sI=0, sH=0, sC=0, rE=0;
    if (t >= 180 && t <= 260) {{
      const taper = (t > 246) ? (260 - t) / 14 : 1.0;
      const lvl = ivInt * Math.max(0, taper);
      activeIvs.forEach(id => {{
        const sp = IV_SPECS[id];
        bN += lvl*(sp.bN||0); bP += lvl*(sp.bP||0); bR += lvl*(sp.bR||0); bV += lvl*(sp.bV||0);
        sI += lvl*(sp.sI||0); sH += lvl*(sp.sH||0); sC += lvl*(sp.sC||0);
        if (sp.rE) {{
          const gate = Math.max(0.25, Math.min(1.0, 1.15 - 0.55*(I+H+C)/3));
          rE += lvl*sp.rE*gate;
        }}
      }});
    }}

    const hI = hill(I, 0.48, 2.5), hH = hill(H, 0.48, 2.5), hC = hill(C, 0.48, 2.5), hE = hill(E, 0.50, 2.5);
    const hNdef = hill(1-N, 0.48, 2.5), hRdef = hill(1-R, 0.52, 2.2);

    const dN = 0.060*(1-N) + bN*(1-N) - (onD*drug.suppress_N + g*sg.srd*(0.052*hI + 0.036*hE + 0.018*hH))*N;
    const dP = 0.028*(0.5+0.5*N)*(1-P) + bP*(1-P) - (onD*drug.stress_P + g*sg.neu*(0.030*hI + 0.022*hNdef + 0.016*hE))*P;
    const dR = 0.055*(1-R) + bR*(1-R) - (onD*drug.suppress_R + g*sg.rew*(0.048*hC + 0.036*hI + 0.028*hE))*R;
    const dV = 0.035*(1-V) + bV*(1-V) - (onD*drug.stress_V + g*sg.vas*(0.030*hH + 0.018*hRdef + 0.014*hI + 0.012*hE))*V;
    const dI = (onD*drug.induce_I + wd*drug.wd_I + g*sg.gut*(0.052*hI*(0.35+0.65*hNdef) + 0.046*hNdef + 0.028*hH + 0.030*hE))*(1-I) - (0.065*(0.55+0.45*N)+sI)*I;
    const dH = (onD*drug.induce_H + wd*drug.wd_H + g*(0.054*hC + 0.044*hNdef + 0.030*hI + 0.028*hE))*(1-H) - (0.075*(0.55+0.45*N)+sH)*H;
    const dC = (onD*drug.induce_C + wd*drug.wd_C + g*sg.htr*(0.044*hC*(0.4+0.6*hE) + 0.038*hE + 0.026*hH + 0.018*hRdef))*(1-C) - (0.055+sC)*C;
    const load = 0.34*hI + 0.28*hC + 0.24*hNdef + 0.14*hH;
    const dE = g*sg.epi*(0.042*load + 0.020*hE*load)*(1-E) - (0.022/Math.max(0.5, sg.epi) + rE)*E;
    return [dN, dP, dR, dV, dI, dH, dC, dE];
  }}

  for (let t = 0; t < T; t++) {{
    const k1 = deriv(t, y);
    const y2 = y.map((v, i) => clamp(v + 0.5*k1[i]));
    const k2 = deriv(t + 0.5, y2);
    const y3 = y.map((v, i) => clamp(v + 0.5*k2[i]));
    const k3 = deriv(t + 0.5, y3);
    const y4 = y.map((v, i) => clamp(v + k3[i]));
    const k4 = deriv(t + 1, y4);
    y = y.map((v, i) => clamp(v + (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])/6));
    hist.push({{ t: t+1, y: y.slice(), h: hIndex(y) }});
  }}

  latestHist = hist;
  drawSandboxTimeline(animDay);

  const d180 = hist[180], d260 = hist[260], d350 = hist[350];
  const status = (d350.h >= 0.85 && d350.y[7] <= 0.25)
    ? '<strong class="green">DURABLE REMISSION (Returned to Baseline &amp; Stayed Unlocked)</strong>'
    : (d260.h - d350.h > 0.08
      ? '<strong class="amber">RELAPSED AFTER STOPPING (Did Not Cross Tipping Point)</strong>'
      : '<strong class="rose">LOCKED IN PERSISTENT ATTRACTOR</strong>');
  document.getElementById("sandbox-summary").innerHTML =
    `Day 180 (Post-Washout): <strong>${{(d180.h*100).toFixed(0)}}%</strong> → Day 260 (End-Tx): <strong>${{(d260.h*100).toFixed(0)}}%</strong> → Day 350 (+90d Zero-Tx): <strong>${{(d350.h*100).toFixed(0)}}% return to baseline</strong> (Chromatin lock E=${{(d350.y[7]*100).toFixed(0)}}%) · ${{status}}`;

  renderBioFrame(Math.round(animDay));
}}

// --- Live 60fps Brain–Gut–Nerve & Neuron–Receptor–Chromatin Visualizer ---
function drawParticlesAlong(ctx, x1, y1, x2, y2, count, speed, color, phase, radius) {{
  ctx.fillStyle = color;
  for (let i = 0; i < count; i++) {{
    const u = ((phase * speed + i / Math.max(1, count)) % 1 + 1) % 1;
    const x = x1 + (x2 - x1) * u;
    const y = y1 + (y2 - y1) * u;
    ctx.beginPath();
    ctx.arc(x, y, radius || 3.2, 0, Math.PI * 2);
    ctx.fill();
  }}
}}

function renderBioFrame(dayIdx) {{
  if (!latestHist.length) return;
  const idx = Math.max(0, Math.min(350, dayIdx));
  const snap = latestHist[idx];
  const finalSnap = latestHist[350];
  const [N, P, R, V, I, H, C, E] = snap.y;
  const drugKey = document.getElementById("sel-drug").value;
  const drug = DRUGS[drugKey];
  const pki = drug.chembl_pki || {{}};
  const onDrug = idx <= 90;
  const inTx = idx >= 180 && idx <= 260 && activeIvs.size > 0;
  const phaseLabel = idx <= 90
    ? `Day ${{idx}} · On ${{drug.name.split(" (")[0]}} (Drug Docking)`
    : (idx <= 180 ? `Day ${{idx}} · Washout (Checking Lock-In)`
      : (idx <= 260 ? `Day ${{idx}} · Timed Intervention Active`
        : `Day ${{idx}} · Post-Stop Return-to-Baseline Check`));
  document.getElementById("live-phase-badge").textContent = phaseLabel;
  document.getElementById("lbl-day").textContent = `Day ${{idx}}`;
  document.getElementById("rng-day").value = idx;

  const tSec = animTick * 0.025;

  // === PANEL A: BRAIN–GUT–NERVE CIRCUIT ===
  const bc = document.getElementById("bioBrainCanvas");
  if (bc) {{
    const ctx = bc.getContext("2d");
    const W = bc.width, Ht = bc.height;
    ctx.clearRect(0, 0, W, Ht);

    // Subtle brain silhouette outline
    ctx.strokeStyle = "rgba(56,189,248,0.18)";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.ellipse(290, 92, 165, 76, 0, 0, Math.PI * 2);
    ctx.stroke();

    // Connecting pathways
    const paths = [
      {{ x1: 185, y1: 105, x2: 395, y2: 105, col: "#a78bfa", n: Math.max(1, Math.round(R * 6)), sp: 0.4 + R * 0.8 }}, // Dopamine reward
      {{ x1: 185, y1: 118, x2: 395, y2: 118, col: "#f97316", n: Math.round(C * 6), sp: 0.6 + C * 1.1 }},             // 5-HT2C brake
      {{ x1: 165, y1: 245, x2: 205, y2: 135, col: "#fb7185", n: Math.round(I * 7), sp: 0.45 + I * 0.9 }},            // Gut->Brain inflammation
      {{ x1: 395, y1: 130, x2: 415, y2: 245, col: "#fbbf24", n: Math.round(H * 7), sp: 0.6 + H * 1.3 }},             // Sympathetic hyperarousal
      {{ x1: 400, y1: 245, x2: 375, y2: 130, col: "#60a5fa", n: Math.max(1, Math.round(P * 6)), sp: 0.35 + P * 0.9 }}, // Sensory afferent
    ];
    paths.forEach(p => {{
      ctx.strokeStyle = "rgba(143,163,196,0.22)";
      ctx.lineWidth = 2;
      ctx.beginPath(); ctx.moveTo(p.x1, p.y1); ctx.lineTo(p.x2, p.y2); ctx.stroke();
      if (p.n > 0) drawParticlesAlong(ctx, p.x1, p.y1, p.x2, p.y2, p.n, p.sp, p.col, tSec, 3.3);
    }});

    // Helper for pulsing organ/region node
    function drawRegion(x, y, r, title, sub, score, col, pulseAmp) {{
      const pr = r + Math.sin(tSec * (2 + pulseAmp * 6)) * (2 + pulseAmp * 4);
      const grad = ctx.createRadialGradient(x, y, 4, x, y, pr + 10);
      grad.addColorStop(0, col);
      grad.addColorStop(1, "rgba(11,16,27,0)");
      ctx.fillStyle = grad;
      ctx.beginPath(); ctx.arc(x, y, pr + 10, 0, Math.PI * 2); ctx.fill();

      ctx.fillStyle = "#111a2e";
      ctx.strokeStyle = col;
      ctx.lineWidth = 2.4;
      ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2); ctx.fill(); ctx.stroke();

      ctx.fillStyle = "#e6edf7"; ctx.font = "bold 11.5px sans-serif"; ctx.textAlign = "center";
      ctx.fillText(title, x, y - 4);
      ctx.fillStyle = col; ctx.font = "bold 12px sans-serif";
      ctx.fillText(`${{Math.round(score * 100)}}%`, x, y + 12);
      ctx.fillStyle = "#8fa3c4"; ctx.font = "10px sans-serif";
      ctx.fillText(sub, x, y + r + 14);
      ctx.textAlign = "left";
    }}

    drawRegion(190, 96, 36, "Hypothalamus", `Steroids N:${{Math.round(N*100)}}% · 5-HT2C:${{Math.round(C*100)}}%`, N, N > 0.7 ? "#34d399" : "#38bdf8", C);
    drawRegion(390, 96, 36, "Reward / NAc", `Dopamine R:${{Math.round(R*100)}}% · Stress H:${{Math.round(H*100)}}%`, R, H > 0.5 ? "#fbbf24" : "#a78bfa", H);
    drawRegion(160, 245, 34, "Gut-Brain Axis", `Inflammation I:${{Math.round(I*100)}}%`, 1 - I, I > 0.45 ? "#fb7185" : "#34d399", I);
    drawRegion(415, 245, 34, "DRG & Tissue", `Nerves P:${{Math.round(P*100)}}% · Flow V:${{Math.round(V*100)}}%`, (P + V) / 2, P > 0.7 ? "#34d399" : "#60a5fa", 1 - P);

    // Status pill inside canvas
    ctx.fillStyle = onDrug ? "rgba(251,113,133,0.22)" : (inTx ? "rgba(52,211,153,0.22)" : "rgba(56,189,248,0.14)");
    ctx.fillRect(10, 8, 225, 22);
    ctx.fillStyle = onDrug ? "#fda4af" : (inTx ? "#6ee7b7" : "#bae6fd");
    ctx.font = "bold 11px sans-serif";
    ctx.fillText(onDrug ? "● DRUG ACTIVE IN CIRCUITS" : (inTx ? "● MULTI-AXIS INTERVENTION" : "● DRUG-FREE (TESTING BASELINE)"), 18, 23);
  }}

  // === PANEL B: NEURON MEMBRANE, REAL ChEMBL RECEPTOR DOCKING & CHROMATIN NUCLEUS ===
  const cc = document.getElementById("bioCellCanvas");
  if (cc) {{
    const ctx = cc.getContext("2d");
    const W = cc.width, Ht = cc.height;
    ctx.clearRect(0, 0, W, Ht);

    // Cell membrane arc (top half = extracellular / synapse, bottom half = inside neuron)
    ctx.fillStyle = "rgba(30,44,72,0.45)";
    ctx.fillRect(0, 118, W, Ht - 118);
    ctx.strokeStyle = "#38bdf8";
    ctx.lineWidth = 3;
    ctx.beginPath(); ctx.moveTo(0, 118); ctx.lineTo(W, 118); ctx.stroke();
    ctx.fillStyle = "#8fa3c4"; ctx.font = "10.5px sans-serif";
    ctx.fillText("SYNAPSE / EXTRACELLULAR SPACE (Neurotransmitters & Drug Ligands)", 12, 16);
    ctx.fillText("INSIDE NEURON (Signaling & Nucleus / DNA Chromatin)", 12, 136);

    // 6 Membrane Receptors with REAL ChEMBL pKi values for selected drug
    const receptors = [
      {{ sym: "SLC6A4", lbl: "SERT",    x: 60,  pki: pki.SLC6A4 || 0, col: "#38bdf8" }},
      {{ sym: "HTR2C",  lbl: "5-HT2C",  x: 152, pki: pki.HTR2C  || 0, col: "#f97316" }},
      {{ sym: "DRD2",   lbl: "DRD2",    x: 244, pki: pki.DRD2   || 0, col: "#a78bfa" }},
      {{ sym: "HRH1",   lbl: "H1/ADRA2",x: 336, pki: Math.max(pki.HRH1||0, pki.ADRA2A||0, pki.ADRA2C||0), col: "#fbbf24" }},
      {{ sym: "SRD5A2", lbl: "SRD5A2",  x: 428, pki: Math.max(pki.SRD5A2||0, pki.SRD5A1||0), col: "#34d399" }},
      {{ sym: "SCN9A",  lbl: "Nav1.7",  x: 520, pki: 0, col: "#60a5fa", isNav: true }},
    ];

    receptors.forEach((rc, i) => {{
      const bound = onDrug && rc.pki >= 6.0;
      const rebound = !onDrug && ((rc.sym === "HTR2C" && C > 0.35) || (rc.sym === "HRH1" && H > 0.35));
      // Receptor pocket on membrane
      ctx.fillStyle = bound ? "rgba(251,113,133,0.35)" : (rebound ? "rgba(249,115,22,0.32)" : "rgba(56,189,248,0.16)");
      ctx.strokeStyle = bound ? "#fb7185" : (rebound ? "#f97316" : rc.col);
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.roundRect(rc.x - 28, 96, 56, 40, 8);
      ctx.fill(); ctx.stroke();

      ctx.fillStyle = "#e6edf7"; ctx.font = "bold 10.5px sans-serif"; ctx.textAlign = "center";
      ctx.fillText(rc.lbl, rc.x, 114);
      ctx.fillStyle = bound ? "#fda4af" : "#94a3b8"; ctx.font = "9.5px sans-serif";
      const subTxt = rc.isNav ? `CRMP2:${{Math.round(P*100)}}%` : (rc.pki > 0 ? `pKi ${{rc.pki.toFixed(1)}}` : "indirect");
      ctx.fillText(subTxt, rc.x, 129);

      // Animated docking drug ligand above strongly bound receptors during Days 0-90
      if (bound) {{
        const dy = 52 + Math.sin(tSec * 4 + i) * 6;
        ctx.fillStyle = "#fb7185";
        ctx.beginPath(); ctx.arc(rc.x, dy, 8, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = "#0b101b"; ctx.font = "bold 8px sans-serif";
        ctx.fillText("RX", rc.x, dy + 3);
        ctx.strokeStyle = "rgba(251,113,133,0.6)"; ctx.setLineDash([2, 2]);
        ctx.beginPath(); ctx.moveTo(rc.x, dy + 9); ctx.lineTo(rc.x, 94); ctx.stroke();
        ctx.setLineDash([]);
      }} else if (rebound) {{
        // Flashing rebound aura after withdrawal
        const a = 0.25 + 0.35 * Math.abs(Math.sin(tSec * 5 + i));
        ctx.fillStyle = `rgba(249,115,22,${{a.toFixed(2)}})`;
        ctx.beginPath(); ctx.arc(rc.x, 72, 12, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = "#fed7aa"; ctx.font = "bold 9px sans-serif";
        ctx.fillText("REBOUND", rc.x, 54);
      }} else {{
        // Floating normal neurotransmitter dots
        const ny = 42 + ((tSec * 22 + i * 19) % 42);
        ctx.fillStyle = rc.col;
        ctx.beginPath(); ctx.arc(rc.x + Math.sin(tSec * 2 + i) * 10, ny, 3.2, 0, Math.PI * 2); ctx.fill();
      }}
      ctx.textAlign = "left";
    }});

    // === CELL NUCLEUS & EPIGENETIC CHROMATIN LOCK (E) ===
    const nx = 290, ny = 228, nrx = 235, nry = 64;
    const lockCol = E > 0.40 ? "#e879f9" : (E > 0.20 ? "#fbbf24" : "#34d399");
    ctx.fillStyle = E > 0.40 ? "rgba(232,121,249,0.10)" : "rgba(52,211,153,0.08)";
    ctx.strokeStyle = lockCol;
    ctx.lineWidth = 2;
    ctx.beginPath(); ctx.ellipse(nx, ny, nrx, nry, 0, 0, Math.PI * 2); ctx.fill(); ctx.stroke();

    // Animated DNA / Chromatin wave: tightly coiled when E is high, open & relaxed when E is low
    const freq = 0.03 + E * 0.11;
    const amp = 10 + E * 16;
    ctx.strokeStyle = lockCol;
    ctx.lineWidth = 2.4;
    ctx.beginPath();
    for (let x = nx - 180; x <= nx + 180; x += 4) {{
      const yOff = Math.sin((x - nx) * freq + tSec * (1.2 - 0.7 * E)) * amp;
      if (x === nx - 180) ctx.moveTo(x, ny + yOff); else ctx.lineTo(x, ny + yOff);
    }}
    ctx.stroke();

    ctx.fillStyle = "#e6edf7"; ctx.font = "bold 11.5px sans-serif"; ctx.textAlign = "center";
    const chromStatus = E > 0.40 ? "CHROMATIN LOCKED SHUT (SRD5A2 H3K27me3 / ARID4B)" : (E > 0.20 ? "CHROMATIN PARTIALLY UNLOCKING" : "CHROMATIN OPEN — BASELINE GENE EXPRESSION");
    ctx.fillText(chromStatus, nx, ny - 36);
    ctx.fillStyle = lockCol; ctx.font = "bold 11px sans-serif";
    ctx.fillText(`Epigenetic Lock E = ${{Math.round(E * 100)}}%  ·  Active Mutations: ${{activeMuts.size}}/5`, nx, ny + 48);
    ctx.textAlign = "left";
  }}

  // === RETURN-TO-BASELINE METERS ===
  const rtbDomains = [
    {{ lbl: "Brain Steroids (N)",        now: N,     fin: finalSnap.y[0], col: "#38bdf8" }},
    {{ lbl: "Nerve Sensation (P)",       now: P,     fin: finalSnap.y[1], col: "#60a5fa" }},
    {{ lbl: "Pleasure / Dopamine (R)",   now: R,     fin: finalSnap.y[2], col: "#a78bfa" }},
    {{ lbl: "Vascular / Tissue (V)",     now: V,     fin: finalSnap.y[3], col: "#34d399" }},
    {{ lbl: "Inflammation Cleared (I)",  now: 1 - I, fin: 1 - finalSnap.y[4], col: "#fb7185" }},
    {{ lbl: "Calm / Sleep Wiring (H)",   now: 1 - H, fin: 1 - finalSnap.y[5], col: "#fbbf24" }},
    {{ lbl: "5-HT2C Normalized (C)",     now: 1 - C, fin: 1 - finalSnap.y[6], col: "#f97316" }},
    {{ lbl: "Chromatin Unlocked (E)",    now: 1 - E, fin: 1 - finalSnap.y[7], col: "#e879f9" }},
  ];
  const rtbOverall = document.getElementById("rtb-overall");
  if (rtbOverall) {{
    const pctNow = Math.round(snap.h * 100);
    const pctFin = Math.round(finalSnap.h * 100);
    rtbOverall.innerHTML = `Now: <span class="${{pctNow>=85?'green':(pctNow>=55?'amber':'rose')}}">${{pctNow}}%</span> · Final +90d Post-Stop: <span class="${{pctFin>=85?'green':(pctFin>=55?'amber':'rose')}}">${{pctFin}}%</span>`;
  }}
  const rtbBox = document.getElementById("rtb-bars");
  if (rtbBox) {{
    rtbBox.innerHTML = rtbDomains.map(d => {{
      const pNow = Math.round(d.now * 100);
      const pFin = Math.round(d.fin * 100);
      return `
        <div style="background:#111a2e;border:1px solid var(--border);border-radius:8px;padding:6px 8px;font-size:0.76rem;">
          <div style="display:flex;justify-content:space-between;margin-bottom:4px;">
            <span style="color:#cbd5e1">${{d.lbl}}</span>
            <span><strong style="color:${{d.col}}">${{pNow}}%</strong> <span style="color:var(--muted)">(final ${{pFin}}%)</span></span>
          </div>
          <div style="height:6px;background:#090e1a;border-radius:4px;overflow:hidden;">
            <div style="height:100%;width:${{pNow}}%;background:${{d.col}};border-radius:4px;"></div>
          </div>
        </div>
      `;
    }}).join("");
  }}
  drawSandboxTimeline(idx);
}}

document.getElementById("btn-play").onclick = () => {{
  isPlaying = !isPlaying;
  document.getElementById("btn-play").textContent = isPlaying ? "⏸ Pause Live" : "▶ Play Live";
}};
document.getElementById("btn-replay").onclick = () => {{
  animDay = 0; isPlaying = true;
  document.getElementById("btn-play").textContent = "⏸ Pause Live";
  renderBioFrame(0);
}};
document.getElementById("rng-day").oninput = (e) => {{
  isPlaying = false;
  document.getElementById("btn-play").textContent = "▶ Play Live";
  animDay = parseFloat(e.target.value);
  renderBioFrame(Math.round(animDay));
}};

function liveLoop() {{
  animTick++;
  if (isPlaying && latestHist.length) {{
    const spd = parseFloat(document.getElementById("sel-speed").value || "0.9");
    animDay += spd;
    if (animDay > 350) animDay = 0;
  }}
  if (animTick % 2 === 0 && latestHist.length) {{
    renderBioFrame(Math.round(animDay));
  }}
  requestAnimationFrame(liveLoop);
}}

document.getElementById("sel-subgroup").onchange = (e) => {{
  document.getElementById("rng-gain").value = SUBGROUP_PARAMS[e.target.value].g;
  runSandbox();
}};
document.getElementById("sel-drug").onchange = runSandbox;
document.getElementById("rng-gain").oninput = runSandbox;
document.getElementById("rng-int").oninput = runSandbox;
document.getElementById("btn-clear-iv").onclick = () => {{ activeIvs.clear(); renderPills(); runSandbox(); }};
document.getElementById("btn-apply-evolved").onclick = () => {{
  activeIvs.clear();
  best.protocol.steps.forEach(s => activeIvs.add(s.intervention_id));
  renderPills(); runSandbox();
}};

// --- Plain English / Scientific Mode Toggle ---
let plainMode = true;
try {{
  const saved = localStorage.getItem("pssdsim-mode");
  if (saved === "scientific") plainMode = false;
}} catch (e) {{}}

function applyMode() {{
  const btn = document.getElementById("btn-mode-toggle");
  const sub = document.getElementById("hdr-subtitle");
  document.querySelectorAll(".plain-only").forEach(el => {{
    el.style.display = plainMode ? "" : "none";
  }});
  const plainBanner = document.getElementById("plain-proto-summary");
  if (plainBanner) plainBanner.style.display = plainMode ? "" : "none";
  btn.textContent = plainMode
    ? "Mode: Plain English (Switch to Scientific)"
    : "Mode: Scientific (Switch to Plain English)";
  sub.innerHTML = plainMode
    ? "Computer simulation exploring why post-drug symptoms can stay stuck — grounded in <strong>R0N1N9/pssdatlas</strong>"
    : "8-Axis Coupled Nonlinear ODE Dynamical System (H1–H6 + Epigenetic Lock) grounded in <strong>R0N1N9/pssdatlas</strong>";
  try {{ localStorage.setItem("pssdsim-mode", plainMode ? "plain" : "scientific"); }} catch (e) {{}}
}}
document.getElementById("btn-mode-toggle").onclick = () => {{
  plainMode = !plainMode;
  applyMode();
}};

// --- Interactive Symptom Profile & Precision Research Matcher ---
const SG_DATA = DATA.subgroup_precision_protocols || {{}};
const TRANS_LEADS = DATA.translational_leads || {{}};
let selectedSg = Object.keys(SG_DATA)[0] || "mixed_severe";

function renderSubgroupMatcher() {{
  const cardsEl = document.getElementById("sg-cards");
  const detailEl = document.getElementById("sg-detail");
  const keys = Object.keys(SG_DATA);
  if (!keys.length) {{
    detailEl.innerHTML = "<span style='color:var(--muted)'>Precision subgroup analysis not computed in this run.</span>";
    return;
  }}
  cardsEl.innerHTML = keys.map(k => {{
    const g = SG_DATA[k];
    const active = k === selectedSg;
    return `
      <div class="card" data-sg="${{k}}" style="cursor:pointer;padding:14px;border-color:${{active ? 'var(--accent)' : 'var(--border)'}};background:${{active ? 'rgba(56,189,248,0.12)' : 'var(--panel-2)'}};">
        <div style="font-weight:700;font-size:0.92rem;color:${{active ? '#e0f2fe' : 'var(--text)'}}">${{g.plain_title}}</div>
        <div style="font-size:0.78rem;color:var(--muted);margin-top:4px;">${{g.protocol.num_steps}} steps · Lasting health <strong class="green">${{g.durable_health.toFixed(2)}}</strong> (${{(g.remission_rate*100).toFixed(0)}}%)</div>
      </div>
    `;
  }}).join("");

  cardsEl.querySelectorAll("[data-sg]").forEach(el => {{
    el.onclick = () => {{ selectedSg = el.dataset.sg; renderSubgroupMatcher(); }};
  }});

  const g = SG_DATA[selectedSg];
  const stepsHtml = g.protocol.steps.map(s => {{
    const tl = TRANS_LEADS[s.intervention_id] || {{ leads: [] }};
    const leadCards = (tl.leads || []).map(ld => `
      <div style="margin-top:6px;padding:8px 10px;background:var(--panel);border:1px solid var(--border);border-radius:8px;font-size:0.81rem;">
        <div><strong>${{ld.name}}</strong> <span class="badge" style="font-size:0.7rem;padding:2px 7px;margin-left:6px;">${{ld.readiness}}</span></div>
        <div style="color:#cbd5e1;margin-top:3px;">${{ld.plain_english}}</div>
        <div style="color:#fde68a;font-size:0.76rem;margin-top:3px;">⚠ ${{ld.safety_note}}</div>
      </div>
    `).join("");
    return `
      <div style="margin-bottom:10px;">
        <div style="font-size:0.86rem;"><strong class="accent">${{s.axis}}</strong> · ${{s.name}} <span style="color:var(--muted)">(Days ${{Math.round(s.start_day)}}–${{Math.round(s.end_day)}}, intensity ${{s.intensity.toFixed(2)}})</span></div>
        ${{leadCards}}
      </div>
    `;
  }}).join("");

  const testsHtml = (g.stage_b_tests || []).map(t => `<li>${{t}}</li>`).join("");
  detailEl.innerHTML = `
    <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:10px;margin-bottom:10px;">
      <div>
        <div style="font-size:1.05rem;font-weight:700;">${{g.plain_title}}</div>
        <div style="font-size:0.83rem;color:var(--muted);margin-top:2px;"><strong>Common symptoms:</strong> ${{g.plain_symptoms}}</div>
      </div>
      <button id="btn-load-sg-sandbox">Load This Subgroup &amp; Strategy Into Sandbox ↓</button>
    </div>
    <div style="font-size:0.85rem;color:#d6e2f5;margin-bottom:10px;"><strong>Why this profile gets stuck (Plain English):</strong> ${{g.why_stuck_plain}}</div>
    <div class="grid-2" style="margin-bottom:0;">
      <div>
        <div style="font-size:0.84rem;font-weight:700;color:var(--green);margin-bottom:6px;">Model-Generated ${{g.protocol.num_steps}}-Pathway Combination &amp; Research Leads (Uncalibrated Model, Not Medical Advice)</div>
        ${{stepsHtml}}
      </div>
      <div>
        <div style="font-size:0.84rem;font-weight:700;color:var(--amber);margin-bottom:6px;">Objective Biomarker Tests Proposed in pssdatlas (Stage B)</div>
        <ul style="margin:0;padding-left:18px;font-size:0.84rem;color:#cbd5e1;line-height:1.6;">${{testsHtml}}</ul>
        <div style="margin-top:12px;padding:10px;background:rgba(56,189,248,0.08);border:1px solid rgba(56,189,248,0.25);border-radius:8px;font-size:0.81rem;color:#bae6fd;">
          <strong>Simulation Outcome:</strong> Untreated baseline <code>${{g.baseline_health.toFixed(2)}}</code> → <strong>${{g.durable_health.toFixed(2)}}</strong> lasting health (+90d zero-tx) · <strong>${{(g.remission_rate*100).toFixed(0)}}%</strong> of virtual patients responded (model only) · Burden <code>${{g.burden_score.toFixed(2)}}</code>.
        </div>
      </div>
    </div>
  `;
  document.getElementById("btn-load-sg-sandbox").onclick = () => {{
    document.getElementById("sel-subgroup").value = selectedSg;
    document.getElementById("rng-gain").value = SUBGROUP_PARAMS[selectedSg].g;
    activeIvs.clear();
    g.protocol.steps.forEach(s => activeIvs.add(s.intervention_id));
    renderPills();
    runSandbox();
    document.getElementById("sandboxCanvas").scrollIntoView({{ behavior: "smooth", block: "center" }});
  }};
}}

// --- 8x8 Pathway Synergy Heatmap ---
function renderSynergyHeatmap() {{
  const tbl = document.getElementById("synergy-table");
  const syn = DATA.synergy_matrix;
  if (!syn || !syn.intervention_ids) {{
    tbl.innerHTML = "<tr><td style='color:var(--muted)'>Synergy matrix not computed.</td></tr>";
    return;
  }}
  const ids = syn.intervention_ids;
  const lbl = syn.labels;
  let html = "<thead><tr><th>System</th>" + ids.map(id => `<th style='text-align:center'>${{lbl[id]}}</th>`).join("") + "</tr></thead><tbody>";
  ids.forEach((a, i) => {{
    html += `<tr><td><strong>${{lbl[a]}}</strong></td>`;
    ids.forEach((b, j) => {{
      const cell = syn.matrix[a][b];
      const val = cell.durable;
      const endV = cell.end_tx;
      const boost = Math.max(0, Math.min(1, (endV - 0.30) / 0.55));
      const bg = val >= 0.85
        ? `rgba(52,211,153,0.45)`
        : `rgba(56,189,248,${{(0.06 + 0.35 * boost).toFixed(2)}})`;
      const synTag = (i !== j && cell.synergy_end_tx > 0.015) ? `<div style="font-size:0.68rem;color:#a7f3d0">+${{cell.synergy_end_tx.toFixed(2)}} syn</div>` : "";
      html += `<td data-a="${{a}}" data-b="${{b}}" style="cursor:pointer;text-align:center;background:${{bg}};border:1px solid var(--border);padding:6px;">
        <div style="font-weight:600;font-size:0.8rem;">${{endV.toFixed(2)}} → ${{val.toFixed(2)}}</div>${{synTag}}
      </td>`;
    }});
    html += "</tr>";
  }});
  html += "</tbody>";
  tbl.innerHTML = html;
  tbl.querySelectorAll("td[data-a]").forEach(td => {{
    td.onclick = () => {{
      activeIvs.clear();
      activeIvs.add(td.dataset.a);
      activeIvs.add(td.dataset.b);
      renderPills();
      runSandbox();
      document.getElementById("sandboxCanvas").scrollIntoView({{ behavior: "smooth", block: "center" }});
    }};
  }});
}}

// --- Live In-Browser Custom Evolution ---
document.getElementById("btn-live-evolve").onclick = () => {{
  const btn = document.getElementById("btn-live-evolve");
  btn.textContent = "⏳ Evolving...";
  setTimeout(() => {{
    const drug = DRUGS[document.getElementById("sel-drug").value];
    const sg = effectiveSubgroupParams();
    const g = parseFloat(document.getElementById("rng-gain").value);
    const ivInt = parseFloat(document.getElementById("rng-int").value);
    const allIds = Object.keys(IV_SPECS);

    function evalSubset(subset) {{
      let y = [1, 1, 1, 1, 0, 0, 0, 0];
      const set = new Set(subset);
      for (let t = 0; t < 350; t += 2) {{
        const [N, P, R, V, I, H, C, E] = y;
        const onD = (t <= 90) ? 1.0 : 0.0;
        const dtPost = t - 90;
        const wd = (t > 90 && dtPost <= 60) ? Math.max(0, (dtPost/5)*Math.exp(1 - dtPost/5)) : 0.0;
        let bN=0, bP=0, bR=0, bV=0, sI=0, sH=0, sC=0, rE=0;
        if (t >= 180 && t <= 260) {{
          const taper = (t > 246) ? (260 - t) / 14 : 1.0;
          const lvl = ivInt * Math.max(0, taper);
          set.forEach(id => {{
            const sp = IV_SPECS[id];
            bN += lvl*(sp.bN||0); bP += lvl*(sp.bP||0); bR += lvl*(sp.bR||0); bV += lvl*(sp.bV||0);
            sI += lvl*(sp.sI||0); sH += lvl*(sp.sH||0); sC += lvl*(sp.sC||0);
            if (sp.rE) rE += lvl*sp.rE*Math.max(0.25, Math.min(1.0, 1.15 - 0.55*(I+H+C)/3));
          }});
        }}
        const hI = hill(I, 0.48, 2.5), hH = hill(H, 0.48, 2.5), hC = hill(C, 0.48, 2.5), hE = hill(E, 0.50, 2.5);
        const hNdef = hill(1-N, 0.48, 2.5), hRdef = hill(1-R, 0.52, 2.2);
        const dN = 0.060*(1-N) + bN*(1-N) - (onD*drug.suppress_N + g*sg.srd*(0.052*hI + 0.036*hE + 0.018*hH))*N;
        const dP = 0.028*(0.5+0.5*N)*(1-P) + bP*(1-P) - (onD*drug.stress_P + g*sg.neu*(0.030*hI + 0.022*hNdef + 0.016*hE))*P;
        const dR = 0.055*(1-R) + bR*(1-R) - (onD*drug.suppress_R + g*sg.rew*(0.048*hC + 0.036*hI + 0.028*hE))*R;
        const dV = 0.035*(1-V) + bV*(1-V) - (onD*drug.stress_V + g*sg.vas*(0.030*hH + 0.018*hRdef + 0.014*hI + 0.012*hE))*V;
        const dI = (onD*drug.induce_I + wd*drug.wd_I + g*sg.gut*(0.052*hI*(0.35+0.65*hNdef) + 0.046*hNdef + 0.028*hH + 0.030*hE))*(1-I) - (0.065*(0.55+0.45*N)+sI)*I;
        const dH = (onD*drug.induce_H + wd*drug.wd_H + g*(0.054*hC + 0.044*hNdef + 0.030*hI + 0.028*hE))*(1-H) - (0.075*(0.55+0.45*N)+sH)*H;
        const dC = (onD*drug.induce_C + wd*drug.wd_C + g*sg.htr*(0.044*hC*(0.4+0.6*hE) + 0.038*hE + 0.026*hH + 0.018*hRdef))*(1-C) - (0.055+sC)*C;
        const load = 0.34*hI + 0.28*hC + 0.24*hNdef + 0.14*hH;
        const dE = g*sg.epi*(0.042*load + 0.020*hE*load)*(1-E) - (0.022/Math.max(0.5, sg.epi) + rE)*E;
        y = [clamp(N+2*dN), clamp(P+2*dP), clamp(R+2*dR), clamp(V+2*dV), clamp(I+2*dI), clamp(H+2*dH), clamp(C+2*dC), clamp(E+2*dE)];
      }}
      const dur = hIndex(y);
      return dur - 0.06 * subset.length;
    }}

    // Fast evolutionary search over 2-to-4-pathway combinations in-browser
    let pop = [];
    for (let i = 0; i < 24; i++) {{
      const k = 2 + (i % 3);
      const sh = allIds.slice().sort(() => Math.random() - 0.5).slice(0, k);
      pop.push(sh);
    }}
    let bestSub = pop[0], bestScore = -999;
    for (let gen = 0; gen < 8; gen++) {{
      const scored = pop.map(s => ({{ s, sc: evalSubset(s) }})).sort((a, b) => b.sc - a.sc);
      if (scored[0].sc > bestScore) {{ bestScore = scored[0].sc; bestSub = scored[0].s; }}
      const elites = scored.slice(0, 6).map(x => x.s);
      const next = elites.slice();
      while (next.length < 24) {{
        const p1 = elites[Math.floor(Math.random()*elites.length)];
        const p2 = elites[Math.floor(Math.random()*elites.length)];
        let child = Array.from(new Set(p1.concat(p2))).sort(() => Math.random() - 0.5).slice(0, 2 + Math.floor(Math.random()*3));
        if (Math.random() < 0.5) {{
          const cand = allIds[Math.floor(Math.random()*allIds.length)];
          if (!child.includes(cand) && child.length < 4) child.push(cand);
          else if (child.length > 2) child.pop();
        }}
        next.push(child);
      }}
      pop = next;
    }}

    activeIvs.clear();
    bestSub.forEach(id => activeIvs.add(id));
    renderPills();
    runSandbox();
    btn.textContent = "⚡ Evolve Custom Strategy Now";
  }}, 20);
}};

// --- OpenCure 4-Gate Workbench, Molecular Inspector, Stress-Tester & Exports ---
function downloadTextFile(filename, text, mime) {{
  const blob = new Blob([text], {{ type: mime || "text/plain;charset=utf-8" }});
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => {{ URL.revokeObjectURL(a.href); a.remove(); }}, 200);
}}

function renderOpenCureWorkbench() {{
  const wb = DATA.verified_workbench || {{}};
  const sb = wb.scoreboard || {{}};
  const mols = wb.molecules || [];
  const stress = wb.hypothesis_stress_tester || [];

  const badge = document.getElementById("wb-gate-badge");
  if (badge) {{
    badge.textContent = sb.all_gates_green ? "4/4 GATES GREEN · ZERO HALLUCINATIONS" : "PARTIAL / OFFLINE VERIFICATION";
  }}
  const stamp = document.getElementById("wb-meta-stamp");
  if (stamp && sb.rdkit_version) {{
    stamp.textContent = `RDKit ${{sb.rdkit_version}} · Verified ${{(sb.verified_at_utc || "").slice(0, 16).replace("T", " ")}} UTC (${{sb.pipeline_latency_seconds || 0}}s)`;
  }}

  const sbBox = document.getElementById("wb-scoreboard");
  if (sbBox && sb.total_molecules !== undefined) {{
    const cards = [
      {{ lbl: "Gate 1: Citation Validity", val: `${{sb.citation_validity_pct}}%`, sub: `${{sb.citation_validity_passed}}/${{sb.total_citations}} PMIDs live-resolved`, cls: "green" }},
      {{ lbl: "Gate 2: Quote Entailment",  val: `${{sb.quote_entailment_pct}}%`,  sub: `${{sb.quote_entailment_passed}}/${{sb.total_citations}} verbatim abstract match`, cls: "green" }},
      {{ lbl: "Gate 3: RDKit Chemistry",   val: `${{sb.smiles_validity_pct}}%`,   sub: `${{sb.smiles_validity_passed}}/${{sb.total_molecules}} PubChem SMILES sanitized`, cls: "accent" }},
      {{ lbl: "Gate 4: Evidence Tiers",    val: `${{sb.evidence_tier_pct}}%`,     sub: `${{sb.evidence_tier_passed}}/${{sb.total_citations}} human/rodent separated`, cls: "violet" }},
    ];
    sbBox.innerHTML = cards.map(c => `
      <div style="background:#0e1525;border:1px solid var(--border);border-radius:10px;padding:12px;">
        <div class="metric-label">${{c.lbl}}</div>
        <div class="metric-val ${{c.cls}}" style="font-size:1.5rem;">${{c.val}}</div>
        <div class="metric-sub">${{c.sub}}</div>
      </div>
    `).join("");
  }}

  // One-click researcher exports
  document.getElementById("btn-exp-sdf").onclick = () => downloadTextFile("pssdsim_opencure_molecules.sdf", wb.sdf || "", "chemical/x-mdl-sdfile");
  document.getElementById("btn-exp-bib").onclick = () => downloadTextFile("pssdsim_opencure_citations.bib", wb.bibtex || "", "application/x-bibtex");
  document.getElementById("btn-exp-json").onclick = () => downloadTextFile("pssdsim_opencure_workbench.json", JSON.stringify(wb, null, 2), "application/json");
  document.getElementById("btn-exp-csv").onclick = () => {{
    const header = ["name","axis","target_genes","pubchem_cid","mw","clogp","tpsa","hbd","hba","qed","cns_mpo","cns_bbb_class","lipinski_violations","pains_count","brenk_count","evidence_tier","canonical_smiles"];
    const rows = [header.join(",")].concat(mols.map(m => header.map(k => {{
      const v = k === "pains_count" ? (m.pains_alerts||[]).length : (k === "brenk_count" ? (m.brenk_alerts||[]).length : m[k]);
      return `"${{String(v ?? "").replace(/"/g, '""')}}"`;
    }}).join(",")));
    downloadTextFile("pssdsim_opencure_molecules.csv", rows.join("\\n"), "text/csv");
  }};

  // Molecular Inspector
  let activeAxis = "ALL";
  let selectedMolName = mols.length ? mols[0].name : "";
  const axes = ["ALL"].concat(Array.from(new Set(mols.map(m => m.axis))));

  function renderMolDetail(m) {{
    const det = document.getElementById("mol-detail");
    if (!det || !m) return;
    const pains = (m.pains_alerts || []).length ? `<span class="rose">${{m.pains_alerts.join(", ")}}</span>` : `<span class="green">0 alerts (Clean)</span>`;
    const brenk = (m.brenk_alerts || []).length ? `<span class="amber">${{m.brenk_alerts.join(", ")}}</span>` : `<span class="green">0 alerts (Clean)</span>`;
    const comps = m.cns_components || {{}};
    const cnsBars = [
      ["MW (≤360 ideal)", comps.mw],
      ["cLogP (≤3 ideal)", comps.clogp],
      ["TPSA (40-90 ideal)", comps.tpsa],
      ["HBD (0 ideal)", comps.hbd],
    ].map(([k, v]) => `
      <div style="font-size:0.75rem;margin-bottom:5px;">
        <div style="display:flex;justify-content:space-between;color:#cbd5e1;"><span>${{k}}</span><strong>${{((v||0)*100).toFixed(0)}}%</strong></div>
        <div style="height:5px;background:#090e1a;border-radius:4px;overflow:hidden;"><div style="height:100%;width:${{((v||0)*100).toFixed(0)}}%;background:var(--accent);"></div></div>
      </div>
    `).join("");

    det.innerHTML = `
      <div style="display:grid;grid-template-columns:270px 1fr;gap:16px;align-items:start;">
        <div style="text-align:center;background:#090e1a;border:1px solid var(--border);border-radius:10px;padding:8px;">
          ${{m.svg_2d || ""}}
          <div style="font-size:0.74rem;color:var(--muted);margin-top:4px;">Formula: <code>${{m.formula}}</code> · <a href="${{m.pubchem_url}}" target="_blank" rel="noopener" style="color:var(--accent);">PubChem CID ${{m.pubchem_cid}} ↗</a></div>
        </div>
        <div>
          <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px;">
            <div>
              <strong style="font-size:1.05rem;">${{m.name}}</strong>
              <span class="badge" style="margin-left:6px;">${{m.axis}}</span>
              <span class="badge" style="margin-left:4px;background:rgba(167,139,250,0.16);color:#ddd6fe;border-color:rgba(167,139,250,0.4);">${{m.evidence_tier}}</span>
            </div>
            <span style="font-size:0.8rem;color:var(--green);font-weight:700;">CNS MPO: ${{m.cns_mpo}}/6.0 (${{m.cns_bbb_class}})</span>
          </div>
          <div style="font-size:0.84rem;color:#d6e2f5;margin-bottom:6px;"><strong>Plain English:</strong> ${{m.plain_english}}</div>
          <div style="font-size:0.8rem;color:#fde68a;margin-bottom:10px;">⚠ <strong>Safety / Research Caveat:</strong> ${{m.safety_alert}}</div>
          <div class="grid-2" style="margin-bottom:0;gap:12px;">
            <div style="font-size:0.8rem;color:#cbd5e1;line-height:1.65;">
              <strong>Targets:</strong> <code>${{m.target_genes}}</code><br/>
              <strong>Status:</strong> ${{m.clinical_status}}<br/>
              <strong>Physicochemical (RDKit):</strong> MW <code>${{m.mw}}</code> · cLogP <code>${{m.clogp}}</code> · TPSA <code>${{m.tpsa}} Å²</code> · HBD/HBA <code>${{m.hbd}}/${{m.hba}}</code> · QED <code>${{m.qed}}</code> · Lipinski violations: <code>${{m.lipinski_violations}}</code><br/>
              <strong>PAINS:</strong> ${{pains}} · <strong>Brenk:</strong> ${{brenk}}<br/>
              <strong>InChIKey:</strong> <code style="font-size:0.72rem;">${{m.inchikey}}</code>
            </div>
            <div>
              <div style="font-size:0.78rem;font-weight:700;color:var(--accent);margin-bottom:6px;">CNS Blood–Brain Barrier Component Profile</div>
              ${{cnsBars}}
            </div>
          </div>
        </div>
      </div>
    `;
  }}

  function renderMols() {{
    const fBox = document.getElementById("mol-axis-filters");
    if (fBox) {{
      fBox.innerHTML = axes.map(ax => `
        <button class="secondary" data-ax="${{ax}}" style="padding:4px 10px;font-size:0.76rem;${{activeAxis===ax ? 'border-color:var(--accent);color:var(--accent);' : ''}}">${{ax}}</button>
      `).join("");
      fBox.querySelectorAll("[data-ax]").forEach(b => {{ b.onclick = () => {{ activeAxis = b.dataset.ax; renderMols(); }}; }});
    }}
    const filtered = activeAxis === "ALL" ? mols : mols.filter(m => m.axis === activeAxis);
    if (filtered.length && !filtered.some(m => m.name === selectedMolName)) selectedMolName = filtered[0].name;
    const grid = document.getElementById("mol-grid");
    if (grid) {{
      grid.innerHTML = filtered.map(m => {{
        const sel = m.name === selectedMolName;
        const mpoCol = m.cns_mpo >= 4.0 ? "var(--green)" : "var(--amber)";
        return `
          <div class="card" data-mol="${{m.name}}" style="cursor:pointer;padding:10px;border-color:${{sel ? 'var(--accent)' : 'var(--border)'}};background:${{sel ? 'rgba(56,189,248,0.10)' : 'var(--panel-2)'}};">
            <div style="display:flex;justify-content:space-between;align-items:center;font-size:0.84rem;font-weight:700;margin-bottom:4px;">
              <span>${{m.name.split(" (")[0]}}</span>
              <span class="badge" style="font-size:0.68rem;padding:2px 6px;">${{m.axis}}</span>
            </div>
            <div style="border-radius:8px;overflow:hidden;border:1px solid var(--border);background:#0e1525;">${{m.svg_2d || ""}}</div>
            <div style="display:flex;justify-content:space-between;font-size:0.74rem;margin-top:6px;color:var(--muted);">
              <span>MW ${{m.mw}} · cLogP ${{m.clogp}}</span>
              <strong style="color:${{mpoCol}}">MPO ${{m.cns_mpo}}</strong>
            </div>
          </div>
        `;
      }}).join("");
      grid.querySelectorAll("[data-mol]").forEach(el => {{
        el.onclick = () => {{ selectedMolName = el.dataset.mol; renderMols(); }};
      }});
    }}
    const cur = filtered.find(m => m.name === selectedMolName) || filtered[0];
    if (cur) renderMolDetail(cur);
  }}
  renderMols();

  // Hypothesis Stress-Tester
  const stBox = document.getElementById("stress-tester-list");
  if (stBox) {{
    stBox.innerHTML = stress.map(h => {{
      const isContrary = h.axis === "Contrary";
      const citsHtml = (h.citations || []).map(c => `
        <div style="margin-top:8px;padding:10px;background:#0e1525;border:1px solid var(--border);border-radius:8px;font-size:0.82rem;">
          <div style="display:flex;flex-wrap:wrap;justify-content:space-between;gap:6px;">
            <a href="${{c.pubmed_url}}" target="_blank" rel="noopener" style="color:var(--accent);font-weight:700;text-decoration:none;">PMID ${{c.pmid}} ↗ — ${{c.title}}</a>
            <span class="badge" style="font-size:0.7rem;padding:2px 7px;${{isContrary ? 'background:rgba(251,113,133,0.16);color:#fda4af;border-color:rgba(251,113,133,0.4);' : ''}}">${{c.evidence_tier}}</span>
          </div>
          <div style="color:#d6e2f5;margin-top:4px;"><strong>Plain English:</strong> ${{c.plain_takeaway}}</div>
          <div style="color:#94a3b8;font-style:italic;margin-top:4px;border-left:2px solid var(--green);padding-left:8px;">
            “${{c.verbatim_quote}}” <span style="font-style:normal;color:var(--green);font-size:0.72rem;">[✓ Verified verbatim in ${{c.quote_source}}]</span>
          </div>
          <div style="color:#fde68a;font-size:0.77rem;margin-top:5px;"><strong>Missing experiment to prove/falsify:</strong> ${{c.missing_experiment}}</div>
        </div>
      `).join("");
      return `
        <div style="background:var(--panel-2);border:1px solid ${{isContrary ? 'rgba(251,113,133,0.4)' : 'var(--border)'}};border-radius:12px;padding:14px;">
          <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:8px;">
            <div>
              <strong style="font-size:0.96rem;color:${{isContrary ? 'var(--rose)' : 'var(--text)'}}">${{h.axis}} · ${{h.title}}</strong>
              <span style="font-size:0.8rem;color:var(--muted);margin-left:8px;">${{h.subtitle}}</span>
            </div>
            <span style="font-size:0.76rem;color:var(--muted)">${{h.n_verified_citations}} verified citations · Tiers: ${{(h.evidence_tiers||[]).join(", ")}}</span>
          </div>
          ${{citsHtml}}
        </div>
      `;
    }}).join("");
  }}
}}

// --- Sticky Workbench Tab Controller ---
function setupWorkbenchTabs() {{
  const map = {{
    sim:       ["sandboxCanvas"],
    molecules: ["mol-grid"],
    stress:    ["stress-tester-list"],
    evolution: ["evoCanvas", "sg-cards", "mono-table", "synergy-table"],
    verify:    ["wb-scoreboard", "cellgemma-table"],
  }};
  const allSectionEls = new Set();
  const tabEls = {{}};
  Object.entries(map).forEach(([tab, ids]) => {{
    tabEls[tab] = [];
    ids.forEach(id => {{
      const el = document.getElementById(id);
      if (!el) return;
      const topCard = el.closest(".grid-2") || el.closest(".card");
      if (topCard) {{
        tabEls[tab].push(topCard);
        allSectionEls.add(topCard);
      }}
    }});
  }});

  window.switchWorkbenchTab = function(tab) {{
    document.querySelectorAll("#wb-tabs .wb-tab").forEach(b => {{
      b.classList.toggle("active", b.dataset.tab === tab);
    }});
    const kpi = document.getElementById("kpi-grid");
    if (kpi) kpi.style.display = (tab === "evolution" || tab === "all") ? "" : "none";
    allSectionEls.forEach(el => {{
      el.style.display = (tab === "all" || (tabEls[tab] && tabEls[tab].includes(el))) ? "" : "none";
    }});
  }};

  document.querySelectorAll("#wb-tabs .wb-tab").forEach(b => {{
    b.onclick = () => window.switchWorkbenchTab(b.dataset.tab);
  }});
  window.switchWorkbenchTab("sim");
}}

renderSubgroupMatcher();
renderSynergyHeatmap();
renderMutationPills();
renderPills();
renderOpenCureWorkbench();
applyMode();
runSandbox();
setupWorkbenchTabs();
requestAnimationFrame(liveLoop);
</script>
</body>
</html>
"""
