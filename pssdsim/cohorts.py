"""Trigger drugs and the virtual population.

A trigger drug's push on each system is computed from one kind of real data only:
its ChEMBL receptor binding affinities (pKi), synced from R0N1N9/pssdatlas. A drug
that binds none of the mapped receptors pushes on nothing.

FDA adverse-event data (FAERS) is deliberately NOT an input. It is held out and
used in ``analysis.py`` to check the model's drug ranking against the real world.

The virtual population is a distribution of people. Most have a ``feedback_gain``
too low for a stuck state to exist; a tail does not. Where the middle of that
distribution sits is the one fitted number (see ``calibrate.py``).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from typing import Dict, List, Optional, Sequence, Tuple

from .atlas_sync import load_atlas_snapshot
from .mechanisms import (
    DEFAULT_MODEL,
    HEALTHY,
    DrugExposure,
    Model,
    PatientParameters,
    health_of,
    simulate_final,
)

# Health below this, 180 days after the last dose, counts as "stuck".
STUCK_HEALTH = 0.70
FOLLOW_UP_DAYS = 180.0

DRUG_CLASSES: Dict[str, str] = {
    "citalopram": "SSRI", "escitalopram": "SSRI", "fluoxetine": "SSRI", "fluvoxamine": "SSRI",
    "paroxetine": "SSRI", "sertraline": "SSRI", "vortioxetine": "SSRI",
    "desvenlafaxine": "SNRI", "duloxetine": "SNRI", "venlafaxine": "SNRI",
    "amitriptyline": "Tricyclic", "clomipramine": "Tricyclic",
    "mirtazapine": "Other antidepressant", "trazodone": "Other antidepressant",
    "bupropion": "Other antidepressant",
    "finasteride": "5-alpha-reductase inhibitor", "dutasteride": "5-alpha-reductase inhibitor",
    "amisulpride": "Antipsychotic", "aripiprazole": "Antipsychotic", "clozapine": "Antipsychotic",
    "haloperidol": "Antipsychotic", "lurasidone": "Antipsychotic", "olanzapine": "Antipsychotic",
    "paliperidone": "Antipsychotic", "quetiapine": "Antipsychotic", "risperidone": "Antipsychotic",
    "ziprasidone": "Antipsychotic",
    "isotretinoin": "Retinoid",
}

SSRIS: Tuple[str, ...] = ("citalopram", "escitalopram", "fluoxetine", "fluvoxamine", "paroxetine", "sertraline")


def available_drugs() -> List[str]:
    """Every drug with receptor-binding data in the atlas snapshot."""
    return sorted(load_atlas_snapshot().get("chembl_binding", {}))


TRIGGER_DRUGS: Dict[str, str] = {d: f"{d.capitalize()} ({DRUG_CLASSES.get(d, 'Other')})" for d in available_drugs()}


def _pki_norm(pki: float, floor: float, ceil: float) -> float:
    """Map a pKi to a 0-1 engagement score (0 at or below ``floor``, 1 at ``ceil``)."""
    if pki <= floor:
        return 0.0
    return min(1.0, (pki - floor) / (ceil - floor))


def receptor_engagement(drug: str) -> Dict[str, float]:
    """Normalised 0-1 engagement of the six mapped receptor groups, from ChEMBL pKi."""
    b = load_atlas_snapshot().get("chembl_binding", {}).get(drug, {})
    return {
        "sert": _pki_norm(b.get("SLC6A4", 0.0), 6.0, 10.0),
        "srd5a": max(
            _pki_norm(b.get("SRD5A2", 0.0), 5.5, 9.0),
            0.7 * _pki_norm(b.get("SRD5A1", 0.0), 5.5, 9.0),
        ),
        "drd2": _pki_norm(b.get("DRD2", 0.0), 5.5, 9.0),
        "htr2c": _pki_norm(b.get("HTR2C", 0.0), 5.5, 8.8),
        "hrh1": _pki_norm(b.get("HRH1", 0.0), 5.5, 9.0),
        "adra2": max(
            _pki_norm(b.get("ADRA2A", 0.0), 5.5, 8.5),
            _pki_norm(b.get("ADRA2C", 0.0), 5.5, 8.5),
        ),
    }


# Which model constant carries each (push, receptor) term.
PUSH_TERMS: Dict[str, Tuple[Tuple[str, str], ...]] = {
    "suppress_N": (("d_N_srd5a", "srd5a"), ("d_N_sert", "sert")),
    "stress_P": (("d_P_sert", "sert"),),
    "suppress_R": (("d_R_drd2", "drd2"), ("d_R_sert", "sert")),
    "stress_V": (("d_V_srd5a", "srd5a"), ("d_V_drd2", "drd2")),
    "induce_I": (("d_I_srd5a", "srd5a"), ("d_I_hrh1", "hrh1"), ("d_I_sert", "sert")),
    "induce_H": (("d_H_sert", "sert"), ("d_H_srd5a", "srd5a")),
    "induce_C": (("d_C_sert", "sert"), ("d_C_htr2c", "htr2c")),
    "withdrawal_H_spike": (("w_H_hrh1", "hrh1"), ("w_H_adra2", "adra2"), ("w_H_sert", "sert")),
    "withdrawal_C_spike": (("w_C_htr2c", "htr2c"), ("w_C_sert", "sert"), ("w_C_adra2", "adra2")),
    "withdrawal_I_spike": (("w_I_srd5a", "srd5a"), ("w_I_hrh1", "hrh1"), ("w_I_sert", "sert")),
}


def make_trigger_drug(
    drug: str,
    start_day: float = 0.0,
    end_day: float = 90.0,
    dose_intensity: float = 1.0,
    model: Model = DEFAULT_MODEL,
) -> DrugExposure:
    """Build a drug's push profile from its receptor binding. No binding, no push."""
    if drug not in TRIGGER_DRUGS:
        raise ValueError(f"Unknown drug '{drug}'. Available: {sorted(TRIGGER_DRUGS)}")
    eng = receptor_engagement(drug)
    pushes = {
        field: sum(model.c[const] * eng[rec] for const, rec in terms)
        for field, terms in PUSH_TERMS.items()
    }
    return DrugExposure(
        name=drug.capitalize(),
        drug_class=DRUG_CLASSES.get(drug, "Other"),
        start_day=start_day,
        end_day=end_day,
        dose_intensity=dose_intensity,
        **pushes,
    )


# ---------------------------------------------------------------------------
# Population
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Population:
    """Log-normal spread of people. ``gain_median`` is fitted by calibrate.py."""

    gain_median: float = 0.431
    gain_sigma: float = 0.30
    vulnerability_sigma: float = 0.20


DEFAULT_POPULATION = Population()

Vulnerabilities = Tuple[float, float, float, float, float, float, float]


def sample_vulnerabilities(n: int, seed: int = 7, sigma: float = DEFAULT_POPULATION.vulnerability_sigma) -> List[Vulnerabilities]:
    """n people's seven system vulnerabilities (first person is the exact average)."""
    rng = random.Random(seed)
    out: List[Vulnerabilities] = [(1.0,) * 7]
    while len(out) < n:
        out.append(tuple(math.exp(rng.gauss(0.0, sigma)) for _ in range(7)))
    return out[:n]


def person(gain: float, vuln: Sequence[float] = (1.0,) * 7) -> PatientParameters:
    return PatientParameters(gain, *vuln)


def outcome_health(
    params: PatientParameters,
    exposure: DrugExposure,
    model: Model = DEFAULT_MODEL,
    dt: float = 2.0,
) -> float:
    """Health ``FOLLOW_UP_DAYS`` after the last dose."""
    y, _ = simulate_final(params, exposure, None, HEALTHY, exposure.end_day + FOLLOW_UP_DAYS, dt, model)
    return health_of(y)


GAIN_LO, GAIN_HI = 0.2, 4.0


def tipping_gain(
    exposure: DrugExposure,
    vuln: Sequence[float] = (1.0,) * 7,
    model: Model = DEFAULT_MODEL,
    iterations: int = 9,
) -> float:
    """Smallest feedback gain at which this person ends up stuck after this exposure.

    Returns ``math.inf`` if even the most susceptible person recovers.
    """
    if outcome_health(person(GAIN_HI, vuln), exposure, model) >= STUCK_HEALTH:
        return math.inf
    lo, hi = GAIN_LO, GAIN_HI
    for _ in range(iterations):
        mid = math.sqrt(lo * hi)
        if outcome_health(person(mid, vuln), exposure, model) < STUCK_HEALTH:
            hi = mid
        else:
            lo = mid
    return hi


def _tail(gain: float, pop: Population) -> float:
    """Share of the population with feedback gain above ``gain``."""
    if math.isinf(gain):
        return 0.0
    z = (math.log(gain) - math.log(pop.gain_median)) / pop.gain_sigma
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def population_risk(
    drug: str,
    days: float = 180.0,
    dose: float = 1.0,
    model: Model = DEFAULT_MODEL,
    pop: Population = DEFAULT_POPULATION,
    n_people: int = 24,
    seed: int = 7,
) -> float:
    """Share of the virtual population left stuck after taking ``drug``."""
    exposure = make_trigger_drug(drug, end_day=days, dose_intensity=dose, model=model)
    people = sample_vulnerabilities(n_people, seed, pop.vulnerability_sigma)
    return sum(_tail(tipping_gain(exposure, v, model), pop) for v in people) / len(people)


# ---------------------------------------------------------------------------
# Stuck virtual patients, used to test treatments
# ---------------------------------------------------------------------------
@dataclass
class VirtualPatient:
    patient_id: str
    label: str
    drug: str
    params: PatientParameters
    stuck_state: Tuple[float, ...]


# Four archetypes: (id, label, trigger drug, which vulnerabilities are raised)
ARCHETYPES: Tuple[Tuple[str, str, str, Vulnerabilities], ...] = (
    ("neurosteroid_gut", "Neurosteroid and gut led", "finasteride", (1.4, 0.9, 1.0, 1.05, 1.4, 0.9, 1.1)),
    ("peripheral_sensory", "Sensory nerve led", "sertraline", (1.05, 1.65, 1.0, 1.15, 1.1, 1.0, 1.1)),
    ("autonomic_htr2c", "Arousal and 5-HT2C led", "olanzapine", (1.0, 0.9, 1.3, 1.2, 1.0, 1.55, 1.15)),
    ("mixed", "Mixed, all systems", "paroxetine", (1.3, 1.3, 1.25, 1.25, 1.3, 1.3, 1.25)),
)


def stuck_patients(model: Model = DEFAULT_MODEL, margin: float = 1.25, days: float = 180.0) -> List[VirtualPatient]:
    """One stuck patient per archetype, each ``margin`` above their own tipping point.

    An archetype that cannot get stuck under ``model`` is left out; callers should
    treat an empty list as "this version of the model has no stuck state".
    """
    out: List[VirtualPatient] = []
    for pid, label, drug, vuln in ARCHETYPES:
        exposure = make_trigger_drug(drug, end_day=days, model=model)
        g = tipping_gain(exposure, vuln, model, iterations=7)
        if math.isinf(g):
            continue
        params = person(min(GAIN_HI, g * margin), vuln)
        y, _ = simulate_final(params, exposure, None, HEALTHY, days + FOLLOW_UP_DAYS, 2.0, model)
        if health_of(y) < STUCK_HEALTH:
            out.append(VirtualPatient(pid, label, drug, params, y))
    return out
