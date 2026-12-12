"""Treatment targets and how a combination of them is tested on a stuck virtual patient.

A target is an abstract push on one system of the model ("calm inflammation"), not a
drug, dose, or recommendation. Its strength is an assumption like every other
constant, and is perturbed in robustness runs (constant ``iv_<id>``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

from .mechanisms import DEFAULT_MODEL, Drive, InterventionFn, Model, PatientParameters, health_of, simulate_final


@dataclass(frozen=True)
class Target:
    id: str
    plain: str           # what it does, in everyday words
    name: str            # scientific name
    axis: str            # model variable it mainly acts on
    genes: str
    # effect per day at full intensity: (boost N, P, R, V, suppress I, H, C, reset E)
    effect: Drive


TARGETS: Dict[str, Target] = {
    t.id: t
    for t in (
        Target("gut_ppara_butyrate", "Calm gut and brain inflammation", "Gut-brain PPAR-alpha / butyrate axis (H5)",
               "I", "PPARA, IL1B, TNF, ZO-1", (0.028, 0, 0, 0, 0.155, 0, 0, 0)),
        Target("neurosteroid_mod", "Restore calming brain steroids", "Neurosteroid / allopregnanolone axis (H1)",
               "N", "TSPO, AKR1C2, SRD5A1, SRD5A2, GABRA2", (0.145, 0, 0, 0, 0.030, 0.030, 0, 0)),
        Target("htr2c_antagonist", "Quiet overactive serotonin 2C receptors", "Selective 5-HT2C antagonism (H6a)",
               "C", "HTR2C", (0, 0, 0.025, 0, 0, 0.022, 0.165, 0)),
        Target("sleep_autonomic_reset", "Settle sleep and the stress response", "Sleep architecture / parasympathetic reset (H6)",
               "H", "HRH1, ADRA2A, HCRTR2", (0, 0, 0, 0.025, 0, 0.160, 0, 0)),
        Target("plasticity_reset", "Loosen slow cellular memory", "Chromatin / synaptic plasticity reset",
               "E", "ARID4B, SRD5A2, TENM4, RUNX1T1, JADE2, NR2C2", (0, 0, 0.018, 0, 0, 0, 0, 0.095)),
        Target("reward_da_mod", "Support pleasure and drive circuits", "Mesolimbic dopamine / melanocortin (H3)",
               "R", "DRD2, MC4R, CNR1, BDNF", (0, 0, 0.130, 0, 0, 0, 0, 0.015)),
        Target("peripheral_neuromod", "Support sensory nerves", "Peripheral neuromodulation / small-fibre trophic (H2)",
               "P", "NTRK1, PIEZO2, TRPV1, SCN9A, DPYSL2, WDR1", (0, 0.120, 0, 0.020, 0, 0, 0, 0)),
        Target("vascular_rehab", "Support blood flow and tissue", "Vascular / end-organ oxygenation (H4)",
               "V", "NOS1, PDE5A, TGFB1, OXTR", (0, 0.015, 0, 0.125, 0, 0, 0, 0)),
    )
}
TARGET_IDS: Tuple[str, ...] = tuple(TARGETS)

TREATMENT_DAYS = 120.0
FOLLOW_UP_DAYS = 90.0
INTENSITY = 0.8
TAPER_DAYS = 14.0
RECOVERED_HEALTH = 0.85
RESPONSE_GAIN = 0.15

# Staggered schedule: calm the fast drivers first, add the slow reset later.
STAGGER_START: Dict[str, float] = {
    "gut_ppara_butyrate": 0.0, "sleep_autonomic_reset": 0.0, "htr2c_antagonist": 0.0,
    "neurosteroid_mod": 14.0, "reward_da_mod": 14.0, "peripheral_neuromod": 14.0,
    "vascular_rehab": 14.0, "plasticity_reset": 28.0,
}


def schedule(target_ids: Sequence[str], staggered: bool = False) -> List[Tuple[str, float, float]]:
    """(target, start day, end day) for each target in a strategy."""
    return [(tid, STAGGER_START[tid] if staggered else 0.0, TREATMENT_DAYS) for tid in target_ids]


def drive_fn(steps: Sequence[Tuple[str, float, float]], model: Model = DEFAULT_MODEL) -> InterventionFn:
    """Treatment drive over time for a schedule, under ``model``.

    The chromatin reset is assumed to work best once inflammation, arousal and 5-HT2C
    activity are calmer (the ``gate`` below). That is an assumption of the hypothesis,
    and one reason order can matter in the model.
    """
    prepared = [
        (start, end, tuple(e * model.c[f"iv_{tid}"] for e in TARGETS[tid].effect))
        for tid, start, end in steps
    ]

    def fn(t: float, y: Sequence[float]) -> Drive:
        out = [0.0] * 8
        for start, end, eff in prepared:
            if t < start or t > end:
                continue
            level = INTENSITY
            if t > end - TAPER_DAYS:
                level *= (end - t) / TAPER_DAYS
            for i in range(7):
                out[i] += level * eff[i]
            if eff[7]:
                gate = 1.15 - 0.55 * (y[4] + y[5] + y[6]) / 3.0
                gate = 0.25 if gate < 0.25 else (1.0 if gate > 1.0 else gate)
                out[7] += level * eff[7] * gate
        return tuple(out)

    return fn


def treat(
    params: PatientParameters,
    stuck_state: Sequence[float],
    target_ids: Sequence[str],
    staggered: bool = False,
    model: Model = DEFAULT_MODEL,
    dt: float = 2.0,
) -> Dict[str, object]:
    """Treat for 120 days, then watch for 90 days with nothing.

    outcome: "lasting" (still well 90 days after stopping), "relapsed" (better on
    treatment, then slid back) or "none".
    """
    h0 = health_of(stuck_state)
    fn = drive_fn(schedule(target_ids, staggered), model) if target_ids else None
    final, marks = simulate_final(
        params, None, fn, stuck_state, TREATMENT_DAYS + FOLLOW_UP_DAYS, dt, model, checkpoints=(TREATMENT_DAYS,)
    )
    h_on, h_end = health_of(marks[0]), health_of(final)
    if h_end >= RECOVERED_HEALTH:
        outcome = "lasting"
    elif h_on >= h0 + RESPONSE_GAIN:
        outcome = "relapsed"
    else:
        outcome = "none"
    return {"start": h0, "on_treatment": h_on, "after": h_end, "outcome": outcome}
