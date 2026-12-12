"""Persistent evolutionary memory and novel-finding detector.

Allows pssdsim to evolve continuously across scheduled runs (e.g., GitHub Actions)
by saving and resuming:
  - Cumulative generation count & run count
  - Live protocol population & Pareto archive
  - Co-evolved adversarial stress-test virtual patients
  - Historical best records & discovered remission pathway signatures

Novel findings are detected strictly when a cycle achieves something new
(new minimal pathway combination, new lowest-burden Pareto record, fewer steps
for >=95% remission, or new empirical data absorbed from R0N1N9/pssdatlas).
"""

from __future__ import annotations

from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from .atlas_sync import load_atlas_snapshot
from .cohorts import VirtualPatient, make_trigger_drug
from .evolution import EvolutionResult, GenerationRecord, ProtocolEvaluation
from .interventions import INTERVENTION_CATALOG, InterventionStep, Protocol, open_targets_leads_for_intervention
from .mechanisms import PatientParameters, PatientState


DEFAULT_STATE_PATH = Path("data/evolution_state.json")


def pathway_signature(protocol: Protocol) -> str:
    """Canonical sorted signature of biological axes in a protocol."""
    axes = sorted({INTERVENTION_CATALOG[s.intervention_id].axis for s in protocol.steps})
    return "+".join(axes)


def serialize_protocol(proto: Protocol) -> Dict[str, Any]:
    return {
        "name": proto.name,
        "steps": [
            {
                "intervention_id": s.intervention_id,
                "start_day": s.start_day,
                "duration_days": s.duration_days,
                "intensity": s.intensity,
                "taper_days": s.taper_days,
            }
            for s in proto.steps
        ],
    }


def deserialize_protocol(data: Dict[str, Any]) -> Protocol:
    steps = [
        InterventionStep(
            intervention_id=s["intervention_id"],
            start_day=float(s["start_day"]),
            duration_days=float(s["duration_days"]),
            intensity=float(s["intensity"]),
            taper_days=float(s["taper_days"]),
        )
        for s in data.get("steps", [])
        if s.get("intervention_id") in INTERVENTION_CATALOG
    ]
    return Protocol(name=str(data.get("name", "Restored")), steps=steps)


def serialize_patient(vp: VirtualPatient) -> Dict[str, Any]:
    return {
        "patient_id": vp.patient_id,
        "subgroup": vp.subgroup,
        "trigger_key": vp.trigger_key,
        "params": asdict(vp.params),
        "locked_state": asdict(vp.locked_state),
    }


def deserialize_patient(data: Dict[str, Any]) -> VirtualPatient:
    params = PatientParameters(**data["params"])
    locked = PatientState(**data["locked_state"])
    exposure = make_trigger_drug(data["trigger_key"])
    return VirtualPatient(
        patient_id=data["patient_id"],
        subgroup=data["subgroup"],
        trigger_key=data["trigger_key"],
        params=params,
        exposure=exposure,
        locked_state=locked,
    )


def load_evolution_state(path: Path = DEFAULT_STATE_PATH) -> Optional[Dict[str, Any]]:
    """Load persisted evolutionary state if it exists."""
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def detect_novel_findings(
    prev_state: Optional[Dict[str, Any]],
    result: EvolutionResult,
) -> Dict[str, Any]:
    """Compare the current cycle's results against prior state and return structured novel findings."""
    snap = load_atlas_snapshot()
    current_sha = str(snap.get("source_commit_sha", ""))
    best = result.best_evaluation

    findings: List[Dict[str, Any]] = []

    if prev_state is None:
        # First-ever persistent run establishes the baseline (not flagged as a noisy alert,
        # unless we want to record baseline initialization cleanly).
        return {
            "has_novel_findings": False,
            "is_initial_baseline": True,
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "atlas_commit_sha": current_sha,
            "findings": [],
        }

    prev_rec = prev_state.get("best_record", {})
    prev_sha = str(prev_state.get("atlas_commit_sha", ""))
    prev_sigs = set(prev_rec.get("discovered_pathway_signatures", []))
    prev_lowest_burden = prev_rec.get("lowest_remission_burden")
    prev_min_steps = prev_rec.get("min_remission_steps")
    prev_best_fitness = float(prev_rec.get("best_fitness", -999.0))

    # 1. New empirical data absorbed from R0N1N9/pssdatlas
    if current_sha and prev_sha and current_sha != prev_sha:
        findings.append({
            "type": "new_atlas_data",
            "title": f"New empirical data absorbed from R0N1N9/pssdatlas ({prev_sha[:7]} → {current_sha[:7]})",
            "details": (
                f"pssdsim synced commit `{current_sha[:10]}` from `R0N1N9/pssdatlas` "
                f"({len(snap.get('cellgemma_neg_control_free_hits', []))} CellGemma neg-control-free hits, "
                f"{len(snap.get('chembl_binding', {}))} ChEMBL drugs, {len(snap.get('open_targets', {}))} Open Targets) "
                f"and re-evolved protocols against the updated parameterization."
            ),
        })

    # Inspect all Pareto-front + best protocols achieving >= 95% durable remission
    remission_candidates: List[ProtocolEvaluation] = [
        ev for ev in ([best] + list(result.pareto_front))
        if ev.remission_rate >= 0.95
    ]

    # 2. Novel pathway combination achieving >=95% durable remission
    new_sigs_seen: List[Tuple[str, ProtocolEvaluation]] = []
    seen_this_cycle = set(prev_sigs)
    for ev in remission_candidates:
        sig = pathway_signature(ev.protocol)
        if sig and sig not in seen_this_cycle:
            seen_this_cycle.add(sig)
            new_sigs_seen.append((sig, ev))

    for sig, ev in new_sigs_seen:
        findings.append({
            "type": "novel_pathway_combination",
            "title": f"New pathway combination with simulated durable response: {sig}",
            "details": (
                f"Simulated durable response in **{ev.remission_rate:.0%} of virtual patients** (mean health `{ev.mean_durable_health:.3f}` "
                f"at +90d zero-treatment washout) with burden `{ev.burden_score:.3f}` using `{len(ev.protocol.steps)}` steps: `{sig}`."
            ),
            "signature": sig,
            "burden": round(ev.burden_score, 4),
            "durable_health": round(ev.mean_durable_health, 4),
        })

    # 3. New minimal-step or minimal-burden Pareto breakthrough (>=3% burden drop)
    if remission_candidates:
        lightest = min(remission_candidates, key=lambda e: e.burden_score)
        fewest = min(remission_candidates, key=lambda e: (len(e.protocol.steps), e.burden_score))

        if prev_min_steps is not None and len(fewest.protocol.steps) < int(prev_min_steps):
            sig = pathway_signature(fewest.protocol)
            findings.append({
                "type": "fewer_steps_breakthrough",
                "title": f"Fewer-pathway model record: {len(fewest.protocol.steps)} steps (down from {prev_min_steps}) for ≥95% simulated response",
                "details": (
                    f"Reduced required intervention count from `{prev_min_steps}` to **`{len(fewest.protocol.steps)}`** "
                    f"while keeping a `{fewest.remission_rate:.0%}` simulated durable response (`{fewest.mean_durable_health:.3f}` health, "
                    f"burden `{fewest.burden_score:.3f}`, pathways `{sig}`)."
                ),
            })
        elif prev_lowest_burden is not None and lightest.burden_score < float(prev_lowest_burden) * 0.97:
            pct = (1.0 - lightest.burden_score / float(prev_lowest_burden)) * 100.0
            sig = pathway_signature(lightest.protocol)
            findings.append({
                "type": "lower_burden_pareto_record",
                "title": f"New lowest-burden Pareto record: {lightest.burden_score:.3f} (-{pct:.1f}% vs prior {float(prev_lowest_burden):.3f})",
                "details": (
                    f"Found a lower-burden combination in the model (`{sig}`, {len(lightest.protocol.steps)} steps) cutting protocol burden by "
                    f"**{pct:.1f}%** (`{float(prev_lowest_burden):.3f}` → `{lightest.burden_score:.3f}`) at "
                    f"`{lightest.remission_rate:.0%}` simulated durable response (`{lightest.mean_durable_health:.3f}` health)."
                ),
            })

    # 4. Significant overall fitness jump (>= +0.025)
    if best.fitness > prev_best_fitness + 0.025:
        findings.append({
            "type": "fitness_record",
            "title": f"New overall fitness record: {best.fitness:.4f} (up from {prev_best_fitness:.4f})",
            "details": (
                f"Multi-objective fitness climbed from `{prev_best_fitness:.4f}` to **`{best.fitness:.4f}`** "
                f"(durable health `{best.mean_durable_health:.3f}`, remission `{best.remission_rate:.0%}`, burden `{best.burden_score:.3f}`)."
            ),
        })

    return {
        "has_novel_findings": len(findings) > 0,
        "is_initial_baseline": False,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "atlas_commit_sha": current_sha,
        "findings": findings,
    }


def save_evolution_state(
    path: Path,
    prev_state: Optional[Dict[str, Any]],
    result: EvolutionResult,
    final_population: List[Protocol],
) -> Dict[str, Any]:
    """Merge current cycle into persistent evolutionary state and save to disk."""
    snap = load_atlas_snapshot()
    best = result.best_evaluation

    prev_runs = int(prev_state.get("run_count", 0)) if prev_state else 0
    prev_gens = int(prev_state.get("total_generations", 0)) if prev_state else 0
    prev_history = list(prev_state.get("history", [])) if prev_state else []
    prev_rec = prev_state.get("best_record", {}) if prev_state else {}

    # Offset generation numbers so history is strictly monotonic across cycles
    new_history_entries = [
        {
            "generation": prev_gens + h.generation,
            "best_fitness": round(h.best_fitness, 4),
            "mean_fitness": round(h.mean_fitness, 4),
            "best_durable_health": round(h.best_durable_health, 4),
            "best_remission_rate": round(h.best_remission_rate, 4),
            "best_burden": round(h.best_burden, 4),
            "cohort_size": h.cohort_size,
            "adversarial_added": h.adversarial_added,
        }
        for h in result.history
    ]
    combined_history = (prev_history + new_history_entries)[-240:]

    # Track all discovered >=95% remission pathway signatures & best records
    sigs = set(prev_rec.get("discovered_pathway_signatures", []))
    lowest_burden = prev_rec.get("lowest_remission_burden")
    min_steps = prev_rec.get("min_remission_steps")
    best_fitness = max(float(prev_rec.get("best_fitness", -999.0)), best.fitness)

    for ev in [best] + list(result.pareto_front):
        if ev.remission_rate >= 0.95:
            sigs.add(pathway_signature(ev.protocol))
            if lowest_burden is None or ev.burden_score < float(lowest_burden):
                lowest_burden = round(ev.burden_score, 4)
            if min_steps is None or len(ev.protocol.steps) < int(min_steps):
                min_steps = len(ev.protocol.steps)

    # Retain up to 6 hardest adversarial patients from active_cohort
    adv_patients = [vp for vp in result.active_cohort if vp.patient_id.startswith("ADV-")][-6:]

    state: Dict[str, Any] = {
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "run_count": prev_runs + 1,
        "total_generations": prev_gens + len(result.history),
        "atlas_commit_sha": str(snap.get("source_commit_sha", "")),
        "best_record": {
            "best_fitness": round(best_fitness, 4),
            "best_durable_health": round(best.mean_durable_health, 4),
            "best_remission_rate": round(best.remission_rate, 4),
            "lowest_remission_burden": lowest_burden,
            "min_remission_steps": min_steps,
            "discovered_pathway_signatures": sorted(sigs),
        },
        "best_protocol": serialize_protocol(best.protocol),
        "population": [serialize_protocol(p) for p in final_population],
        "adversarial_patients": [serialize_patient(vp) for vp in adv_patients],
        "history": combined_history,
    }

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(state, indent=2), encoding="utf-8")
    return state


def render_novelty_markdown(novelty: Dict[str, Any], result: EvolutionResult, state: Dict[str, Any]) -> str:
    """Format novel findings as a concise, plain-English GitHub Issue / notification body."""
    best = result.best_evaluation
    plain_map = {
        "neurosteroid_mod": "calming brain steroids (H1)",
        "peripheral_neuromod": "small sensory nerve support (H2)",
        "reward_da_mod": "dopamine pleasure/motivation circuits (H3)",
        "vascular_rehab": "blood flow & tissue oxygenation (H4)",
        "gut_ppara_butyrate": "gut & brain anti-inflammation (H5)",
        "sleep_autonomic_reset": "sleep & calming the wired stress system (H6)",
        "htr2c_antagonist": "quieting overactive 5-HT2C receptors (H6a)",
        "plasticity_reset": "resetting slow cellular 'memory' (epigenetic lock)",
    }
    step_words = [
        plain_map.get(s.intervention_id, s.intervention_id)
        for s in sorted(best.protocol.steps, key=lambda x: (x.start_day, x.intervention_id))
    ]
    plain_combo = ", ".join(step_words[:-1]) + ", and " + step_words[-1] if len(step_words) > 1 else ", ".join(step_words)

    lines = [
        f"## pssdsim Autonomous Discovery Alert — Run #{state['run_count']} (Gen {state['total_generations']})",
        "",
        "> *Computer-simulated research alert from `R0N1N9/pssdsim` — not medical advice. The model is uncalibrated: its parameters are set by hand, not fitted to data, so these are properties of the model, not findings about people.*",
        "",
        "### In Plain English",
        (
            f"The autonomous simulator finished cycle **#{state['run_count']}** (generation `{state['total_generations']}`) "
            f"and produced a model result that differs from previous runs. "
            f"Its current top pathway combination involves **{len(best.protocol.steps)} systems** ({plain_combo}), "
            f"keeping **`{best.remission_rate:.0%}`** of virtual patients recovered in the model "
            f"(average health **`{best.mean_durable_health:.2f}` / 1.00**) even 90 days after everything is stopped."
        ),
        "",
        "### What Changed (Novel Findings)",
    ]
    for f in novelty.get("findings", []):
        lines.append(f"- **{f['title']}**")
        lines.append(f"  {f['details']}")

    lines.extend([
        "",
        "### Current Best Pathway Combination (model only)",
        f"- **Lasting Health (+90d after stopping):** `{best.mean_durable_health:.3f}` | **Virtual patients responding:** `{best.remission_rate:.0%}` | **Complexity/Burden:** `{best.burden_score:.3f}`",
        "",
        "| Pathway | Axis | Window | Intensity | Taper | Open Targets |",
        "|---|---|---|---|---|---|",
    ])
    for s in sorted(best.protocol.steps, key=lambda x: (x.start_day, x.intervention_id)):
        spec = INTERVENTION_CATALOG[s.intervention_id]
        ot = open_targets_leads_for_intervention(s.intervention_id)
        lines.append(
            f"| {spec.name} | {spec.axis} | d{int(s.start_day)}–{int(s.start_day + s.duration_days)} | "
            f"{s.intensity:.2f} | {int(s.taper_days)}d | {ot['total_marketed_drugs']} marketed / {ot['total_clinical_candidates']} clinical |"
        )

    lines.extend([
        "",
        "### Interactive Dashboard & Full Report",
        "- Interactive Simulator (with Plain-English Guide): https://r0n1n9.github.io/pssdsim/",
        f"- Synced `pssdatlas` commit: `{state.get('atlas_commit_sha', '')[:10]}`",
        f"- Distinct pathway combinations with simulated durable response so far: `{len(state['best_record']['discovered_pathway_signatures'])}`",
    ])
    return "\n".join(lines) + "\n"
