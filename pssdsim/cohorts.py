"""Virtual patient cohorts, empirically parameterized trigger drugs, and endophenotypes.

Grounded in real datasets synced from R0N1N9/pssdatlas (pssdsim/data/atlas_snapshot.json):
  - ChEMBL pKi receptor affinities (SLC6A4, SRD5A1/2, DRD2, HTR2C, HRH1, ADRA2A/C)
  - CellGemma 2026-12-11 negative-control-free cross-class perturbation hits
    (DRG sensory neurons: SAPCD2, BMERB1, CGNL1, PLEKHH2, SF3B4, WDR1;
     Hypothalamus/NAc: DPYSL2/CRMP2, ARID4B, MAP1A, SLC2A1)
  - Co-prescription-cleaned FDA FAERS disproportionality signals
  - AlphaGenome regulatory priors (HTR2C rs3813929, SRD5A2 H3K27me3 poise)
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from typing import Dict, List, Optional, Tuple

from .atlas_sync import load_atlas_snapshot
from .mechanisms import DrugExposure, PatientParameters, PatientState, simulate_trajectory


def _pki_norm(pki: float, floor: float = 5.5, ceil: float = 9.5) -> float:
    """Normalize a ChEMBL pKi value to [0, 1]."""
    if pki <= floor:
        return 0.0
    return min(1.0, (pki - floor) / (ceil - floor))


def _cellgemma_drug_hits(snapshot: Dict, chembl_name: str) -> Tuple[int, int, bool, bool]:
    """Return (drg_hits, hypo_nac_hits, has_dpysl2, has_arid4b) for a drug."""
    drg = 0
    hypo = 0
    has_dpysl2 = False
    has_arid4b = False
    for h in snapshot.get("cellgemma_neg_control_free_hits", []):
        if chembl_name in h.get("all_drugs", []):
            if "drg" in h.get("context", ""):
                drg += 1
            else:
                hypo += 1
            if h.get("gene") == "DPYSL2":
                has_dpysl2 = True
            if h.get("gene") == "ARID4B":
                has_arid4b = True
    return drg, hypo, has_dpysl2, has_arid4b


def _faers_sensory_boost(snapshot: Dict, chembl_name: str) -> float:
    """Return bounded log-scaled sensory signal boost from clean & primary-suspect FAERS RORs."""
    drug_rows = snapshot.get("faers_clean", {}).get(chembl_name, {})
    best_ror = 1.0
    for rxn in ("GENITAL HYPOAESTHESIA", "GENITAL ANAESTHESIA"):
        info = drug_rows.get(rxn)
        if info and info.get("clean_signal") and info.get("clean_ror"):
            best_ror = max(best_ror, float(info["clean_ror"]))
    for srow in snapshot.get("faers_stratified", []):
        if srow.get("drug") == chembl_name and srow.get("primary_suspect_signal") and srow.get("primary_suspect_ror"):
            best_ror = max(best_ror, float(srow["primary_suspect_ror"]))
    if best_ror <= 1.0:
        return 0.0
    return min(0.016, 0.0032 * math.log(best_ror))


_DRUG_META: Dict[str, Tuple[str, str, str]] = {
    "ssri_paroxetine": ("paroxetine", "Paroxetine (SSRI)", "SSRI"),
    "ssri_sertraline": ("sertraline", "Sertraline (SSRI)", "SSRI"),
    "ssri_fluoxetine": ("fluoxetine", "Fluoxetine (SSRI)", "SSRI"),
    "finasteride": ("finasteride", "Finasteride (5-ARI)", "5-ARI"),
    "olanzapine": ("olanzapine", "Olanzapine (Antipsychotic)", "Antipsychotic"),
    "quetiapine": ("quetiapine", "Quetiapine (Antipsychotic)", "Antipsychotic"),
    "aripiprazole": ("aripiprazole", "Aripiprazole (Antipsychotic)", "Antipsychotic"),
    "mirtazapine": ("mirtazapine", "Mirtazapine (Alpha-2/5-HT2/H1)", "Other antidepressant"),
}


TRIGGER_DRUGS: Dict[str, str] = {k: v[1] for k, v in _DRUG_META.items()}


def make_trigger_drug(
    key: str,
    start_day: float = 0.0,
    end_day: float = 90.0,
    dose_intensity: float = 1.0,
) -> DrugExposure:
    """Derive a trigger drug exposure profile from real ChEMBL pKi + CellGemma + FAERS data."""
    if key not in _DRUG_META:
        raise ValueError(f"Unknown trigger drug '{key}'. Available: {sorted(_DRUG_META)}")

    chembl_name, display_name, drug_class = _DRUG_META[key]
    snap = load_atlas_snapshot()
    binding = snap.get("chembl_binding", {}).get(chembl_name, {})

    # Normalized ChEMBL receptor engagements in [0, 1]
    sert = _pki_norm(binding.get("SLC6A4", 0.0), 6.0, 10.0)
    srd5a = max(_pki_norm(binding.get("SRD5A2", 0.0), 5.5, 9.0), 0.7 * _pki_norm(binding.get("SRD5A1", 0.0), 5.5, 9.0))
    drd2 = _pki_norm(binding.get("DRD2", 0.0), 5.5, 9.0)
    htr2c = _pki_norm(binding.get("HTR2C", 0.0), 5.5, 8.8)
    hrh1 = _pki_norm(binding.get("HRH1", 0.0), 5.5, 9.0)
    adra2 = max(
        _pki_norm(binding.get("ADRA2A", 0.0), 5.5, 8.5),
        _pki_norm(binding.get("ADRA2C", 0.0), 5.5, 8.5),
    )

    # CellGemma 2026-12-11 negative-control-free cross-class perturbation burden
    drg_hits, hypo_hits, has_dpysl2, has_arid4b = _cellgemma_drug_hits(snap, chembl_name)
    drg_load = min(1.0, drg_hits / 6.0)
    hypo_load = min(1.0, hypo_hits / 4.0)
    faers_sens = _faers_sensory_boost(snap, chembl_name)

    # Map empirical receptor & CellGemma/FAERS profiles to pathway perturbation rates:
    # H1 (N): SRD5A1/2 blockade (finasteride) or chronic SERT/neurosteroid disruption
    suppress_N = 0.022 + 0.062 * srd5a + 0.026 * sert + 0.012 * (1.0 if has_arid4b else 0.0)
    # H2 (P): DRG CellGemma cytoskeletal/splicing hits + DPYSL2/CRMP2 (Nav1.7 trafficking) + FAERS sensory signal
    stress_P = 0.012 + 0.016 * drg_load + (0.006 if has_dpysl2 else 0.0) + 0.008 * sert + faers_sens
    # H3 (R): D2 blockade + SERT emotional blunting + hypothalamus/NAc CellGemma hits
    suppress_R = 0.024 + 0.036 * drd2 + 0.026 * sert + 0.014 * hypo_load
    # H4 (V): 5-ARI androgen/tissue stress + autonomic/D2 vascular stress
    stress_V = 0.012 + 0.022 * srd5a + 0.010 * drd2
    # H5 (I): 5-ARI gut neurosteroid drop + metabolic H1/5-HT2C gut-brain inflammation + SERT gut stress
    induce_I = 0.020 + 0.042 * srd5a + 0.022 * hrh1 + 0.014 * sert
    # H6 (H) & H6a (C): On-drug baseline + abrupt withdrawal rebound driven by H1/ADRA2/HTR2C/SERT adaptation
    induce_H = 0.014 + 0.010 * sert + 0.008 * srd5a
    induce_C = 0.022 + 0.036 * sert + 0.026 * htr2c + (0.008 if has_arid4b else 0.0)

    withdrawal_H_spike = 0.024 + 0.042 * hrh1 + 0.034 * adra2 + 0.028 * sert
    withdrawal_C_spike = 0.022 + 0.052 * htr2c + 0.036 * sert + 0.018 * adra2
    withdrawal_I_spike = 0.018 + 0.040 * srd5a + 0.018 * hrh1 + 0.014 * sert

    return DrugExposure(
        name=display_name,
        drug_class=drug_class,
        start_day=start_day,
        end_day=end_day,
        dose_intensity=dose_intensity,
        suppress_N=round(suppress_N, 4),
        stress_P=round(stress_P, 4),
        suppress_R=round(suppress_R, 4),
        stress_V=round(stress_V, 4),
        induce_I=round(induce_I, 4),
        induce_H=round(induce_H, 4),
        induce_C=round(induce_C, 4),
        withdrawal_H_spike=round(withdrawal_H_spike, 4),
        withdrawal_C_spike=round(withdrawal_C_spike, 4),
        withdrawal_I_spike=round(withdrawal_I_spike, 4),
    )


SUBGROUPS: Dict[str, Dict[str, str]] = {
    "neurosteroid_gut": {
        "label": "Neurosteroid-Gut Axis (H1+H5)",
        "description": "SRD5A2 H3K27me3 chromatin poise + allopregnanolone & gut-brain neuroinflammation vulnerability.",
    },
    "peripheral_sensory": {
        "label": "Peripheral Small-Fibre (H2)",
        "description": "DRG sensory neuron cytoskeletal/Nav1.7 (DPYSL2/WDR1/SCN9A) vulnerability (genital anaesthesia).",
    },
    "autonomic_htr2c": {
        "label": "Autonomic / 5-HT2C Rebound (H6+H6a)",
        "description": "AlphaGenome HTR2C rs3813929 promoter gain (96.7th pct) + autonomic hyperarousal & sleep-erection loss.",
    },
    "mixed_severe": {
        "label": "Mixed Multi-Axis Lock-In (H1-H6)",
        "description": "Broad multi-axis susceptibility with sticky Sin3-HDAC (ARID4B) / Polycomb epigenetic lock.",
    },
}


@dataclass
class VirtualPatient:
    """A virtual patient with parameters, trigger drug, and precomputed post-washout baseline."""

    patient_id: str
    subgroup: str
    trigger_key: str
    params: PatientParameters
    exposure: DrugExposure
    locked_state: PatientState


def _subgroup_base_params(subgroup: str) -> PatientParameters:
    if subgroup == "neurosteroid_gut":
        return PatientParameters(
            feedback_gain=1.16,
            srd5a_vulnerability=1.42,
            gut_vulnerability=1.42,
            neuropathy_vulnerability=0.90,
            reward_vulnerability=1.00,
            vascular_vulnerability=1.05,
            htr2c_risk=0.90,
            epigenetic_stickiness=1.12,
        )
    if subgroup == "peripheral_sensory":
        return PatientParameters(
            feedback_gain=1.12,
            srd5a_vulnerability=1.05,
            gut_vulnerability=1.10,
            neuropathy_vulnerability=1.65,
            reward_vulnerability=1.00,
            vascular_vulnerability=1.15,
            htr2c_risk=1.00,
            epigenetic_stickiness=1.08,
        )
    if subgroup == "autonomic_htr2c":
        return PatientParameters(
            feedback_gain=1.16,
            srd5a_vulnerability=1.00,
            gut_vulnerability=1.00,
            neuropathy_vulnerability=0.90,
            reward_vulnerability=1.28,
            vascular_vulnerability=1.22,
            htr2c_risk=1.55,
            epigenetic_stickiness=1.15,
        )
    if subgroup == "mixed_severe":
        return PatientParameters(
            feedback_gain=1.26,
            srd5a_vulnerability=1.30,
            gut_vulnerability=1.30,
            neuropathy_vulnerability=1.30,
            reward_vulnerability=1.25,
            vascular_vulnerability=1.25,
            htr2c_risk=1.30,
            epigenetic_stickiness=1.25,
        )
    if subgroup == "resilient_control":
        return PatientParameters(
            feedback_gain=0.45,
            srd5a_vulnerability=0.75,
            gut_vulnerability=0.75,
            neuropathy_vulnerability=0.75,
            reward_vulnerability=0.75,
            vascular_vulnerability=0.75,
            htr2c_risk=0.75,
            epigenetic_stickiness=0.70,
        )
    raise ValueError(f"Unknown subgroup: {subgroup}")


def _jitter_params(base: PatientParameters, rng: random.Random, scale: float = 0.08) -> PatientParameters:
    def j(val: float, lo: float = 0.35, hi: float = 2.1) -> float:
        out = val * (1.0 + rng.uniform(-scale, scale))
        return max(lo, min(hi, out))

    return PatientParameters(
        feedback_gain=j(base.feedback_gain, 0.35, 1.90),
        srd5a_vulnerability=j(base.srd5a_vulnerability),
        neuropathy_vulnerability=j(base.neuropathy_vulnerability),
        reward_vulnerability=j(base.reward_vulnerability),
        vascular_vulnerability=j(base.vascular_vulnerability),
        gut_vulnerability=j(base.gut_vulnerability),
        htr2c_risk=j(base.htr2c_risk),
        epigenetic_stickiness=j(base.epigenetic_stickiness, 0.5, 1.85),
    )


def create_virtual_patient(
    patient_id: str,
    subgroup: str,
    trigger_key: str,
    rng: Optional[random.Random] = None,
    jitter: float = 0.08,
    exposure_days: float = 90.0,
    washout_days: float = 90.0,
) -> VirtualPatient:
    """Simulate drug exposure + untreated washout to obtain a virtual patient's post-washout state."""
    base = _subgroup_base_params(subgroup)
    params = _jitter_params(base, rng, jitter) if (rng is not None and jitter > 0) else base
    exposure = make_trigger_drug(trigger_key, start_day=0.0, end_day=exposure_days)
    sim = simulate_trajectory(
        params=params,
        exposure=exposure,
        t_start=0.0,
        t_end=exposure_days + washout_days,
        dt=1.0,
    )
    return VirtualPatient(
        patient_id=patient_id,
        subgroup=subgroup,
        trigger_key=trigger_key,
        params=params,
        exposure=exposure,
        locked_state=sim.final_state,
    )


def build_cohort(
    n_per_subgroup: int = 3,
    seed: int = 42,
    subgroups: Optional[List[str]] = None,
) -> List[VirtualPatient]:
    """Build a stratified virtual cohort spanning all PSSD/post-drug subgroups & trigger classes."""
    rng = random.Random(seed)
    target_subgroups = subgroups or list(SUBGROUPS.keys())

    subgroup_triggers: Dict[str, List[str]] = {
        "neurosteroid_gut": ["finasteride", "ssri_paroxetine", "ssri_fluoxetine"],
        "peripheral_sensory": ["ssri_sertraline", "ssri_paroxetine", "mirtazapine"],
        "autonomic_htr2c": ["olanzapine", "mirtazapine", "quetiapine"],
        "mixed_severe": ["ssri_paroxetine", "finasteride", "olanzapine", "aripiprazole"],
    }

    cohort: List[VirtualPatient] = []
    idx = 0
    for sg in target_subgroups:
        triggers = subgroup_triggers.get(sg, list(TRIGGER_DRUGS.keys()))
        for k in range(n_per_subgroup):
            trig = triggers[k % len(triggers)]
            vp = create_virtual_patient(
                patient_id=f"VP-{idx + 1:03d}",
                subgroup=sg,
                trigger_key=trig,
                rng=rng,
                jitter=0.08,
            )
            cohort.append(vp)
            idx += 1
    return cohort


def spawn_harder_variant(
    parent: VirtualPatient,
    new_id: str,
    rng: random.Random,
    severity_bump: float = 0.06,
) -> VirtualPatient:
    """Co-evolutionary helper: mutate a resistant patient into a slightly harder stress-test case."""
    p = parent.params
    bumped = PatientParameters(
        feedback_gain=min(1.85, p.feedback_gain * (1.0 + rng.uniform(0.0, severity_bump))),
        srd5a_vulnerability=min(1.95, p.srd5a_vulnerability * (1.0 + rng.uniform(-0.04, severity_bump))),
        neuropathy_vulnerability=min(1.95, p.neuropathy_vulnerability * (1.0 + rng.uniform(-0.04, severity_bump))),
        reward_vulnerability=min(1.95, p.reward_vulnerability * (1.0 + rng.uniform(-0.04, severity_bump))),
        vascular_vulnerability=min(1.95, p.vascular_vulnerability * (1.0 + rng.uniform(-0.04, severity_bump))),
        gut_vulnerability=min(1.95, p.gut_vulnerability * (1.0 + rng.uniform(-0.04, severity_bump))),
        htr2c_risk=min(1.95, p.htr2c_risk * (1.0 + rng.uniform(-0.04, severity_bump))),
        epigenetic_stickiness=min(1.75, p.epigenetic_stickiness * (1.0 + rng.uniform(0.0, severity_bump))),
    )
    sim = simulate_trajectory(
        params=bumped,
        exposure=parent.exposure,
        t_start=0.0,
        t_end=parent.exposure.end_day + 90.0,
        dt=1.0,
    )
    return VirtualPatient(
        patient_id=new_id,
        subgroup=parent.subgroup,
        trigger_key=parent.trigger_key,
        params=bumped,
        exposure=parent.exposure,
        locked_state=sim.final_state,
    )
