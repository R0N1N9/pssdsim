"""Mechanistic target-class interventions and sequenced protocol evaluator.

All interventions represent abstract pathway-level research hypotheses mapped to
gene targets in R0N1N9/pssdatlas (not clinical dosing instructions or medical advice).
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Tuple

from .atlas_sync import load_atlas_snapshot
from .cohorts import VirtualPatient
from .mechanisms import (
    InterventionDrive,
    PatientState,
    SimulationResult,
    clamp,
    health_index,
    simulate_trajectory,
)


@dataclass(frozen=True)
class InterventionSpec:
    """Pathway-level action profile for a research intervention class."""

    id: str
    name: str
    axis: str
    atlas_targets: str
    mechanism: str
    # Maximal pathway drive at intensity = 1.0 (per day)
    boost_N: float = 0.0
    boost_P: float = 0.0
    boost_R: float = 0.0
    boost_V: float = 0.0
    suppress_I: float = 0.0
    suppress_H: float = 0.0
    suppress_C: float = 0.0
    reset_E: float = 0.0
    # Relative safety / off-target / complexity cost weight (lower is safer/simpler)
    burden_weight: float = 1.0
    # Whether abrupt cessation causes mild rebound if taper_days < 14
    needs_taper: bool = False


INTERVENTION_CATALOG: Dict[str, InterventionSpec] = {
    "neurosteroid_mod": InterventionSpec(
        id="neurosteroid_mod",
        name="Neurosteroid / Allopregnanolone Axis (H1)",
        axis="H1",
        atlas_targets="TSPO, AKR1C2, SRD5A1, SRD5A2, GABRA2",
        mechanism="Restores neuroactive steroid / GABA-A inhibitory tone; counters SRD5A2 Polycomb H3K27me3 repression.",
        boost_N=0.145,
        suppress_I=0.030,
        suppress_H=0.030,
        burden_weight=1.15,
        needs_taper=True,
    ),
    "peripheral_neuromod": InterventionSpec(
        id="peripheral_neuromod",
        name="Peripheral Neuromodulation / Small-Fibre Trophic (H2)",
        axis="H2",
        atlas_targets="NTRK1, PIEZO2, TRPV1, SCN9A, DPYSL2, WDR1",
        mechanism="Pudendal/peripheral neuromodulation & trophic support for small sensory fibres (CellGemma DRG/CRMP2 axis).",
        boost_P=0.120,
        boost_V=0.020,
        burden_weight=0.65,
        needs_taper=False,
    ),
    "reward_da_mod": InterventionSpec(
        id="reward_da_mod",
        name="Mesolimbic Reward / Dopaminergic-Melanocortin (H3)",
        axis="H3",
        atlas_targets="DRD2, MC4R, CNR1, BDNF",
        mechanism="Supports reward-circuit dopaminergic tone, hedonic drive, and BDNF plasticity.",
        boost_R=0.130,
        reset_E=0.015,
        burden_weight=1.25,
        needs_taper=True,
    ),
    "vascular_rehab": InterventionSpec(
        id="vascular_rehab",
        name="Vascular / End-Organ Oxygenation Rehab (H4)",
        axis="H4",
        atlas_targets="NOS1, PDE5A, TGFB1, OXTR",
        mechanism="Restores nocturnal oxygenation and counters hypoxic smooth-muscle fibrosis.",
        boost_V=0.125,
        boost_P=0.015,
        burden_weight=0.70,
        needs_taper=False,
    ),
    "gut_ppara_butyrate": InterventionSpec(
        id="gut_ppara_butyrate",
        name="Gut-Brain PPARa / Butyrate / Microbiota (H5)",
        axis="H5",
        atlas_targets="PPARA, IL1B, TNF, ZO-1",
        mechanism="Reduces colonic & hypothalamic neuroinflammation and supports peripheral neurosteroid synthesis.",
        suppress_I=0.155,
        boost_N=0.028,
        burden_weight=0.55,
        needs_taper=False,
    ),
    "sleep_autonomic_reset": InterventionSpec(
        id="sleep_autonomic_reset",
        name="Sleep Architecture & Parasympathetic Reset (H6)",
        axis="H6",
        atlas_targets="HRH1, ADRA2A, HCRTR2",
        mechanism="Lowers sympathetic hyperarousal and restores REM sleep / nocturnal erection coupling.",
        suppress_H=0.160,
        boost_V=0.025,
        burden_weight=0.75,
        needs_taper=False,
    ),
    "htr2c_antagonist": InterventionSpec(
        id="htr2c_antagonist",
        name="Selective 5-HT2C Rebound Antagonism (H6a)",
        axis="H6a",
        atlas_targets="HTR2C",
        mechanism="Dampens post-withdrawal 5-HT2C overactivity (AlphaGenome rs3813929 96.7th pct), releasing dopamine & deep sleep.",
        suppress_C=0.165,
        boost_R=0.025,
        suppress_H=0.022,
        burden_weight=1.20,
        needs_taper=True,
    ),
    "plasticity_reset": InterventionSpec(
        id="plasticity_reset",
        name="Chromatin / Synaptic Plasticity Reset Window",
        axis="Epigenetic",
        atlas_targets="ARID4B, SRD5A2, TENM4, RUNX1T1, JADE2, NR2C2",
        mechanism="Accelerates decay of Sin3-HDAC (ARID4B) & Polycomb H3K27me3 chromatin lock once acute load is reduced.",
        reset_E=0.095,
        boost_R=0.018,
        burden_weight=1.35,
        needs_taper=False,
    ),
}


def open_targets_leads_for_intervention(iv_id: str) -> Dict[str, object]:
    """Look up real Open Targets druggability & sample marketed drugs from atlas_snapshot.json."""
    spec = INTERVENTION_CATALOG[iv_id]
    snap = load_atlas_snapshot()
    ot = snap.get("open_targets", {})
    genes = [g.strip() for g in spec.atlas_targets.split(",") if g.strip()]
    total_marketed = 0
    total_clinical = 0
    sample_drugs: List[str] = []
    matched_genes: List[str] = []
    for g in genes:
        if g in ot:
            matched_genes.append(g)
            total_marketed += int(ot[g].get("n_marketed", 0))
            total_clinical += int(ot[g].get("clinical_candidates", 0))
            for d in ot[g].get("sample_marketed_drugs", [])[:3]:
                if d not in sample_drugs:
                    sample_drugs.append(d)
    return {
        "matched_open_targets_genes": matched_genes,
        "total_marketed_drugs": total_marketed,
        "total_clinical_candidates": total_clinical,
        "sample_drugs": sample_drugs[:6],
    }


@dataclass
class InterventionStep:
    """A single scheduled intervention block within a multi-phase protocol."""

    intervention_id: str
    start_day: float
    duration_days: float
    intensity: float = 0.8   # in [0.1, 1.0]
    taper_days: float = 14.0  # gradual ramp-down at end of duration

    def active_level(self, t: float) -> float:
        """Return effective intensity in [0, 1] at day t (with smooth taper)."""
        end_day = self.start_day + self.duration_days
        if t < self.start_day or t > end_day:
            return 0.0
        if self.taper_days > 0.0 and t > (end_day - self.taper_days):
            frac = max(0.0, (end_day - t) / self.taper_days)
            return self.intensity * frac
        return self.intensity

    def to_dict(self) -> Dict[str, object]:
        spec = INTERVENTION_CATALOG[self.intervention_id]
        return {
            "intervention_id": self.intervention_id,
            "name": spec.name,
            "axis": spec.axis,
            "start_day": round(self.start_day, 1),
            "duration_days": round(self.duration_days, 1),
            "end_day": round(self.start_day + self.duration_days, 1),
            "intensity": round(self.intensity, 3),
            "taper_days": round(self.taper_days, 1),
        }


@dataclass
class Protocol:
    """A timed, potentially multi-phase intervention protocol."""

    name: str
    steps: List[InterventionStep]

    def drive_at(self, t: float, state: PatientState) -> InterventionDrive:
        bN = bP = bR = bV = sI = sH = sC = rE = 0.0
        for step in self.steps:
            lvl = step.active_level(t)
            if lvl <= 0.0:
                continue
            spec = INTERVENTION_CATALOG[step.intervention_id]
            bN += lvl * spec.boost_N
            bP += lvl * spec.boost_P
            bR += lvl * spec.boost_R
            bV += lvl * spec.boost_V
            sI += lvl * spec.suppress_I
            sH += lvl * spec.suppress_H
            sC += lvl * spec.suppress_C
            # Plasticity reset is state-gated: most effective when acute inflammation/hyperarousal are moderated
            if spec.reset_E > 0.0:
                calm_gate = clamp(1.15 - 0.55 * (state.I + state.H + state.C) / 3.0, 0.25, 1.0)
                rE += lvl * spec.reset_E * calm_gate

            # Abrupt stop penalty for taper-sensitive agents (simulated as brief H/C bounce if taper < 7d)
            if spec.needs_taper and step.taper_days < 7.0:
                end_day = step.start_day + step.duration_days
                if end_day < t <= end_day + 10.0:
                    sH -= 0.012 * step.intensity
                    sC -= 0.012 * step.intensity

        return InterventionDrive(
            boost_N=bN,
            boost_P=bP,
            boost_R=bR,
            boost_V=bV,
            suppress_I=max(0.0, sI),
            suppress_H=max(0.0, sH),
            suppress_C=max(0.0, sC),
            reset_E=rE,
        )

    def burden_score(self) -> float:
        """Cumulative dose-weighted safety, complexity, and polypharmacy burden."""
        if not self.steps:
            return 0.0
        dose_burden = 0.0
        for step in self.steps:
            spec = INTERVENTION_CATALOG[step.intervention_id]
            eff_days = max(0.0, step.duration_days - 0.5 * min(step.taper_days, step.duration_days))
            dose_burden += spec.burden_weight * step.intensity * (eff_days / 120.0)
            if spec.needs_taper and step.taper_days < 10.0:
                dose_burden += 0.15
        # Small complexity penalty per additional distinct step
        polypharmacy = 0.06 * len(self.steps)
        return dose_burden + polypharmacy

    def to_dict(self) -> Dict[str, object]:
        return {
            "name": self.name,
            "num_steps": len(self.steps),
            "burden_score": round(self.burden_score(), 4),
            "steps": [s.to_dict() for s in sorted(self.steps, key=lambda x: (x.start_day, x.intervention_id))],
        }


@dataclass
class PatientProtocolOutcome:
    """Evaluation of a protocol on a single virtual patient (treatment + post-treatment washout)."""

    patient_id: str
    subgroup: str
    trigger_key: str
    baseline_health: float
    end_treatment_health: float
    durable_health: float
    relapse_drop: float
    durable_remission: bool
    final_state: PatientState
    trajectory: SimulationResult


def evaluate_protocol_on_patient(
    protocol: Protocol,
    patient: VirtualPatient,
    treatment_days: float = 120.0,
    post_washout_days: float = 90.0,
    dt: float = 1.0,
    record_every: int = 2,
) -> PatientProtocolOutcome:
    """Run a protocol starting from a patient's post-washout locked state, then verify durability."""
    total_days = treatment_days + post_washout_days
    baseline_h = health_index(patient.locked_state)

    sim = simulate_trajectory(
        params=patient.params,
        exposure=None,
        intervention_fn=protocol.drive_at,
        initial_state=patient.locked_state,
        t_start=0.0,
        t_end=total_days,
        dt=dt,
        record_every=record_every,
    )

    end_tx_h = sim.health_at(treatment_days)
    durable_h = sim.final_health
    relapse = max(0.0, end_tx_h - durable_h)
    remission = (durable_h >= 0.85) and (sim.final_state.E <= 0.25)

    return PatientProtocolOutcome(
        patient_id=patient.patient_id,
        subgroup=patient.subgroup,
        trigger_key=patient.trigger_key,
        baseline_health=baseline_h,
        end_treatment_health=end_tx_h,
        durable_health=durable_h,
        relapse_drop=relapse,
        durable_remission=remission,
        final_state=sim.final_state,
        trajectory=sim,
    )


def baseline_monotherapies(duration_days: float = 120.0) -> List[Protocol]:
    """Generate single-target reference protocols for benchmarking against evolved protocols."""
    out: List[Protocol] = []
    for iv_id, spec in INTERVENTION_CATALOG.items():
        out.append(
            Protocol(
                name=f"Monotherapy: {spec.name}",
                steps=[
                    InterventionStep(
                        intervention_id=iv_id,
                        start_day=0.0,
                        duration_days=duration_days,
                        intensity=0.85,
                        taper_days=14.0 if spec.needs_taper else 7.0,
                    )
                ],
            )
        )
    return out
