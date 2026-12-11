"""Pairwise pathway synergy matrix, bottleneck sensitivity, and subgroup precision protocols."""

from __future__ import annotations

from typing import Any, Dict, List

from .cohorts import SUBGROUPS, VirtualPatient
from .evolution import EvolutionConfig, SelfEvolvingDiscoverer, evaluate_protocol_on_cohort
from .interventions import INTERVENTION_CATALOG, InterventionStep, Protocol
from .repurposing import SUBGROUP_BIOMARKERS


def compute_pairwise_synergy_matrix(
    cohort: List[VirtualPatient],
    treatment_days: float = 120.0,
    post_washout_days: float = 90.0,
) -> Dict[str, Any]:
    """Evaluate all 8 single pathways and all 28 pairs to quantify nonlinear synergy."""
    ids = list(INTERVENTION_CATALOG.keys())
    cfg = EvolutionConfig(
        generations=1,
        population_size=1,
        treatment_days=treatment_days,
        post_washout_days=post_washout_days,
        dt=2.0,
    )

    def make_step(iv_id: str) -> InterventionStep:
        spec = INTERVENTION_CATALOG[iv_id]
        return InterventionStep(
            intervention_id=iv_id,
            start_day=0.0,
            duration_days=treatment_days,
            intensity=0.85,
            taper_days=14.0 if spec.needs_taper else 7.0,
        )

    singles: Dict[str, Dict[str, float]] = {}
    for iv_id in ids:
        ev = evaluate_protocol_on_cohort(Protocol(name=iv_id, steps=[make_step(iv_id)]), cohort, cfg)
        singles[iv_id] = {
            "baseline": round(ev.mean_baseline_health, 4),
            "end_tx": round(ev.mean_end_treatment_health, 4),
            "durable": round(ev.mean_durable_health, 4),
            "gain_end_tx": round(ev.mean_end_treatment_health - ev.mean_baseline_health, 4),
            "gain_durable": round(ev.mean_durable_health - ev.mean_baseline_health, 4),
            "remission": round(ev.remission_rate, 4),
        }

    pairs: List[Dict[str, Any]] = []
    matrix: Dict[str, Dict[str, Dict[str, float]]] = {a: {} for a in ids}

    for i, a in enumerate(ids):
        matrix[a][a] = {
            "durable": singles[a]["durable"],
            "end_tx": singles[a]["end_tx"],
            "synergy_durable": 0.0,
            "synergy_end_tx": 0.0,
            "remission": singles[a]["remission"],
        }
        for j in range(i + 1, len(ids)):
            b = ids[j]
            ev = evaluate_protocol_on_cohort(
                Protocol(name=f"{a}+{b}", steps=[make_step(a), make_step(b)]),
                cohort,
                cfg,
            )
            gain_dur = ev.mean_durable_health - ev.mean_baseline_health
            gain_end = ev.mean_end_treatment_health - ev.mean_baseline_health
            # Super-additive synergy above the sum of individual gains
            syn_dur = gain_dur - (singles[a]["gain_durable"] + singles[b]["gain_durable"])
            syn_end = gain_end - (singles[a]["gain_end_tx"] + singles[b]["gain_end_tx"])
            cell = {
                "durable": round(ev.mean_durable_health, 4),
                "end_tx": round(ev.mean_end_treatment_health, 4),
                "synergy_durable": round(syn_dur, 4),
                "synergy_end_tx": round(syn_end, 4),
                "remission": round(ev.remission_rate, 4),
            }
            matrix[a][b] = cell
            matrix[b][a] = cell
            pairs.append({
                "a": a,
                "b": b,
                "a_axis": INTERVENTION_CATALOG[a].axis,
                "b_axis": INTERVENTION_CATALOG[b].axis,
                **cell,
            })

    pairs.sort(key=lambda x: (x["durable"], x["synergy_end_tx"]), reverse=True)
    return {
        "intervention_ids": ids,
        "labels": {k: f"{INTERVENTION_CATALOG[k].axis}" for k in ids},
        "singles": singles,
        "matrix": matrix,
        "top_synergistic_pairs": pairs[:8],
    }


def discover_subgroup_precision_protocols(
    seed: int = 42,
    generations: int = 10,
    population_size: int = 18,
) -> Dict[str, Dict[str, Any]]:
    """Evolve a dedicated minimal-burden precision protocol for each PSSD subgroup."""
    out: Dict[str, Dict[str, Any]] = {}
    for idx, sg in enumerate(SUBGROUPS.keys()):
        cfg = EvolutionConfig(
            generations=generations,
            population_size=population_size,
            elite_count=3,
            max_steps=4,
            n_per_subgroup=2,
            coevolution_interval=5,
            max_adversarial_patients=1,
            burden_penalty_weight=0.105,  # Extra pressure for minimal, gentle subgroup protocols
            seed=seed + idx * 31,
            dt=2.0,
        )
        res = SelfEvolvingDiscoverer(cfg).run(subgroups=[sg])
        best = res.best_evaluation
        bio = SUBGROUP_BIOMARKERS.get(sg, {})
        out[sg] = {
            "subgroup": sg,
            "label": SUBGROUPS[sg]["label"],
            "description": SUBGROUPS[sg]["description"],
            "plain_title": bio.get("plain_title", SUBGROUPS[sg]["label"]),
            "plain_symptoms": bio.get("plain_symptoms", ""),
            "why_stuck_plain": bio.get("why_stuck_plain", ""),
            "stage_b_tests": bio.get("stage_b_tests", []),
            "baseline_health": round(best.mean_baseline_health, 4),
            "durable_health": round(best.mean_durable_health, 4),
            "remission_rate": round(best.remission_rate, 4),
            "burden_score": round(best.burden_score, 4),
            "protocol": best.protocol.to_dict(),
        }
    return out
