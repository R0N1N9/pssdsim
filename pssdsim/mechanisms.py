"""Coupled nonlinear ODE model of the "stuck switch" hypothesis for persistent post-drug syndromes.

Eight normalised state variables, mapped to the hypotheses in R0N1N9/pssdatlas:

  N  neurosteroid / GABA-A tone            (H1)   healthy = 1
  P  peripheral sensory integrity          (H2)   healthy = 1
  R  central reward / dopamine tone        (H3)   healthy = 1
  V  vascular / end-organ integrity        (H4)   healthy = 1
  I  gut-brain inflammation                (H5)   healthy = 0
  H  autonomic hyperarousal                (H6)   healthy = 0
  C  5-HT2C rebound                        (H6a)  healthy = 0
  E  slow epigenetic / chromatin memory           healthy = 0

Every numeric constant of the model lives in ``DEFAULT_CONSTANTS`` so that it can be
perturbed: a ``Model`` is the default constants times a set of multipliers. Analyses
never report a result from the default constants alone; they report how often a
result holds across many perturbed models (see ``analysis.py``).

None of the constants is measured. This is a hypothesis explorer, not a validated
clinical model, and not medical advice.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import math
from typing import Callable, Dict, List, Optional, Sequence, Tuple


AXES: Tuple[str, ...] = ("N", "P", "R", "V", "I", "H", "C", "E")

AXIS_METADATA: Dict[str, Dict[str, str]] = {
    "N": {
        "name": "Neurosteroids (H1)",
        "plain": "Calming brain steroids",
        "direction": "higher_better",
        "genes": "SRD5A1, SRD5A2, AKR1C2, TSPO, GABRA2",
        "description": "Allopregnanolone synthesis and GABA-A inhibitory tone.",
    },
    "P": {
        "name": "Peripheral Sensory (H2)",
        "plain": "Genital and skin sensation",
        "direction": "higher_better",
        "genes": "NTRK1, PIEZO2, TRPV1, SCN9A, TRPM8",
        "description": "Small-fibre and pudendal mechanosensory afferent integrity.",
    },
    "R": {
        "name": "Reward / Dopamine (H3)",
        "plain": "Pleasure and drive",
        "direction": "higher_better",
        "genes": "DRD2, BDNF, MC4R, CNR1",
        "description": "Mesolimbic dopamine, hedonic tone, and emotional resonance.",
    },
    "V": {
        "name": "Vascular / End-Organ (H4)",
        "plain": "Blood flow and tissue health",
        "direction": "higher_better",
        "genes": "NOS1, PDE5A, TGFB1, AR, OXTR",
        "description": "Nocturnal oxygenation, smooth-muscle health, anti-fibrotic reserve.",
    },
    "I": {
        "name": "Gut-Brain Inflammation (H5)",
        "plain": "Gut and brain inflammation",
        "direction": "lower_better",
        "genes": "PPARA, IL1B, TNF, ZO-1",
        "description": "Colonic/hypothalamic neuroinflammation and butyrate deficit.",
    },
    "H": {
        "name": "Autonomic Hyperarousal (H6)",
        "plain": "Wired, poor sleep",
        "direction": "lower_better",
        "genes": "HRH1, ADRA2A, HCRTR2",
        "description": "Sympathetic overdrive and loss of REM sleep / nocturnal erection coupling.",
    },
    "C": {
        "name": "5-HT2C Rebound (H6a)",
        "plain": "Overactive serotonin 2C receptors",
        "direction": "lower_better",
        "genes": "HTR2C (rs3813929), HTR1A",
        "description": "Overactive 5-HT2C signalling suppressing dopamine, deep sleep, and drive.",
    },
    "E": {
        "name": "Epigenetic / Chromatin Lock",
        "plain": "Slow cellular memory",
        "direction": "lower_better",
        "genes": "TENM4, RUNX1T1, JADE2, NR2C2",
        "description": "Slow transcriptional/chromatin memory stabilising the persistent state.",
    },
}


# ---------------------------------------------------------------------------
# Every tunable number of the model. Names are stable: the browser port of the
# model (docs/index.html) reads the same names.
# ---------------------------------------------------------------------------
DEFAULT_CONSTANTS: Dict[str, float] = {
    # Half-saturation points of the Hill couplings
    "K_I": 0.48, "K_H": 0.48, "K_C": 0.48, "K_E": 0.50, "K_Ndef": 0.48, "K_Rdef": 0.52,
    # Homeostatic recovery / clearance rates (per day)
    "k_rec_N": 0.060, "k_rec_P": 0.028, "k_rec_R": 0.055, "k_rec_V": 0.035,
    "k_clear_I": 0.065, "k_clear_H": 0.075, "k_clear_C": 0.055, "k_clear_E": 0.022,
    # Coupling strengths: <target>_<source>
    "N_I": 0.052, "N_E": 0.036, "N_H": 0.018,
    "P_I": 0.030, "P_N": 0.022, "P_E": 0.016,
    "R_C": 0.048, "R_I": 0.036, "R_E": 0.028,
    "V_H": 0.030, "V_R": 0.018, "V_I": 0.014, "V_E": 0.012,
    "I_I": 0.052, "I_N": 0.046, "I_H": 0.028, "I_E": 0.030,
    "H_C": 0.054, "H_N": 0.044, "H_I": 0.030, "H_E": 0.028,
    "C_C": 0.044, "C_E": 0.038, "C_H": 0.026, "C_R": 0.018,
    "E_load": 0.042, "E_self": 0.020,
    # Trigger-drug push per unit of normalised receptor engagement (per day).
    # d_<axis>_<receptor>; see cohorts.make_trigger_drug.
    "d_N_srd5a": 0.062, "d_N_sert": 0.026,
    "d_P_sert": 0.014,
    "d_R_drd2": 0.036, "d_R_sert": 0.026,
    "d_V_srd5a": 0.022, "d_V_drd2": 0.010,
    "d_I_srd5a": 0.042, "d_I_hrh1": 0.022, "d_I_sert": 0.014,
    "d_H_sert": 0.010, "d_H_srd5a": 0.008,
    "d_C_sert": 0.036, "d_C_htr2c": 0.026,
    "w_H_hrh1": 0.042, "w_H_adra2": 0.034, "w_H_sert": 0.028,
    "w_C_htr2c": 0.052, "w_C_sert": 0.036, "w_C_adra2": 0.018,
    "w_I_srd5a": 0.040, "w_I_hrh1": 0.018, "w_I_sert": 0.014,
    # Overall scale of every trigger-drug push (set by calibrate.py)
    "drug_scale": 1.0,
    # Strength of each treatment target (multiplies every effect of that target)
    "iv_neurosteroid_mod": 1.0, "iv_peripheral_neuromod": 1.0, "iv_reward_da_mod": 1.0,
    "iv_vascular_rehab": 1.0, "iv_gut_ppara_butyrate": 1.0, "iv_sleep_autonomic_reset": 1.0,
    "iv_htr2c_antagonist": 1.0, "iv_plasticity_reset": 1.0,
}

# Constants that define the fitted population rather than the mechanism; they are
# not perturbed in robustness runs.
_NOT_PERTURBED = {"drug_scale"}
PERTURBABLE: Tuple[str, ...] = tuple(k for k in DEFAULT_CONSTANTS if k not in _NOT_PERTURBED)

HILL_N = 2.5
HILL_N_RDEF = 2.2


class Model:
    """The default constants times a dict of multipliers (missing names -> 1.0)."""

    __slots__ = ("mult", "c") + tuple(DEFAULT_CONSTANTS)

    def __init__(self, mult: Optional[Dict[str, float]] = None):
        self.mult: Dict[str, float] = dict(mult or {})
        self.c: Dict[str, float] = {}
        for name, base in DEFAULT_CONSTANTS.items():
            val = base * self.mult.get(name, 1.0)
            self.c[name] = val
            setattr(self, name, val)


DEFAULT_MODEL = Model()


def hill(x: float, k: float, n: float = HILL_N) -> float:
    """Smooth Hill activation in [0, 1] for x >= 0."""
    if x <= 0.0:
        return 0.0
    xn = x ** n
    return xn / (k ** n + xn)


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return lo if x < lo else (hi if x > hi else x)


@dataclass
class PatientState:
    """Normalised 8-axis physiological state vector."""

    N: float = 1.0
    P: float = 1.0
    R: float = 1.0
    V: float = 1.0
    I: float = 0.0
    H: float = 0.0
    C: float = 0.0
    E: float = 0.0

    def as_tuple(self) -> Tuple[float, ...]:
        return (self.N, self.P, self.R, self.V, self.I, self.H, self.C, self.E)

    @classmethod
    def from_tuple(cls, vals: Sequence[float]) -> "PatientState":
        return cls(*(clamp(v) for v in vals))

    def to_dict(self) -> Dict[str, float]:
        return {k: round(v, 4) for k, v in asdict(self).items()}


HEALTHY: Tuple[float, ...] = (1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0)


def health_of(y: Sequence[float]) -> float:
    """Composite health index in [0, 1] (1 = healthy baseline) of a raw state tuple."""
    functional = 0.25 * y[0] + 0.25 * y[1] + 0.30 * y[2] + 0.20 * y[3]
    burden = 0.30 * y[4] + 0.25 * y[5] + 0.25 * y[6] + 0.20 * y[7]
    return clamp(0.60 * functional + 0.40 * (1.0 - burden))


def health_index(state: PatientState) -> float:
    return health_of(state.as_tuple())


@dataclass
class PatientParameters:
    """What differs between virtual people.

    ``feedback_gain`` scales every cross-system coupling; it decides whether a second,
    stuck state exists at all. The vulnerabilities tilt individual systems.
    """

    feedback_gain: float = 1.0
    srd5a_vulnerability: float = 1.0       # H1
    neuropathy_vulnerability: float = 1.0  # H2
    reward_vulnerability: float = 1.0      # H3
    vascular_vulnerability: float = 1.0    # H4
    gut_vulnerability: float = 1.0         # H5
    htr2c_risk: float = 1.0                # H6a
    epigenetic_stickiness: float = 1.0     # E

    def as_tuple(self) -> Tuple[float, ...]:
        return (
            self.feedback_gain, self.srd5a_vulnerability, self.neuropathy_vulnerability,
            self.reward_vulnerability, self.vascular_vulnerability, self.gut_vulnerability,
            self.htr2c_risk, self.epigenetic_stickiness,
        )


@dataclass
class DrugExposure:
    """Push of a trigger drug on each system while taken, and after an abrupt stop."""

    name: str
    drug_class: str
    start_day: float = 0.0
    end_day: float = 90.0
    dose_intensity: float = 1.0

    suppress_N: float = 0.0
    stress_P: float = 0.0
    suppress_R: float = 0.0
    stress_V: float = 0.0
    induce_I: float = 0.0
    induce_H: float = 0.0
    induce_C: float = 0.0

    withdrawal_H_spike: float = 0.0
    withdrawal_C_spike: float = 0.0
    withdrawal_I_spike: float = 0.0

    def push_tuple(self) -> Tuple[float, ...]:
        return (
            self.suppress_N, self.stress_P, self.suppress_R, self.stress_V,
            self.induce_I, self.induce_H, self.induce_C,
            self.withdrawal_H_spike, self.withdrawal_C_spike, self.withdrawal_I_spike,
        )


# Treatment drive at time t: (boost_N, boost_P, boost_R, boost_V,
#                             suppress_I, suppress_H, suppress_C, reset_E), per day.
Drive = Tuple[float, float, float, float, float, float, float, float]
NO_DRIVE: Drive = (0.0,) * 8
InterventionFn = Callable[[float, Sequence[float]], Drive]


@dataclass
class SimulationResult:
    """Time series of a simulation run."""

    times: List[float]
    states: List[PatientState]
    health_scores: List[float]

    @property
    def final_state(self) -> PatientState:
        return self.states[-1]

    @property
    def final_health(self) -> float:
        return self.health_scores[-1]

    def _nearest(self, day: float) -> int:
        return min(range(len(self.times)), key=lambda i: abs(self.times[i] - day))

    def state_at(self, day: float) -> PatientState:
        return self.states[self._nearest(day)]

    def health_at(self, day: float) -> float:
        return self.health_scores[self._nearest(day)]


def drug_factors(t: float, exposure: Optional[DrugExposure]) -> Tuple[float, float]:
    """(on-drug factor, withdrawal-rebound factor) at day t.

    The rebound after an abrupt stop peaks at day 5 and is gone by day 60.
    """
    if exposure is None or t < exposure.start_day:
        return 0.0, 0.0
    if t <= exposure.end_day:
        return exposure.dose_intensity, 0.0
    dt_post = t - exposure.end_day
    if dt_post > 60.0:
        return 0.0, 0.0
    return 0.0, exposure.dose_intensity * (dt_post / 5.0) * math.exp(1.0 - dt_post / 5.0)


def derivatives(
    t: float,
    y: Sequence[float],
    params: PatientParameters,
    exposure: Optional[DrugExposure] = None,
    intervention_fn: Optional[InterventionFn] = None,
    model: Model = DEFAULT_MODEL,
) -> Tuple[float, ...]:
    """d/dt of the 8-axis system. Exactly zero at the healthy state with no drug and no treatment."""
    m = model
    N, P, R, V, I, H, C, E = [0.0 if v < 0.0 else (1.0 if v > 1.0 else v) for v in y]
    g = params.feedback_gain

    if exposure is not None:
        on, wd = drug_factors(t, exposure)
        s = m.drug_scale
        dr_N = s * on * exposure.suppress_N
        dr_P = s * on * exposure.stress_P
        dr_R = s * on * exposure.suppress_R
        dr_V = s * on * exposure.stress_V
        dr_I = s * (on * exposure.induce_I + wd * exposure.withdrawal_I_spike)
        dr_H = s * (on * exposure.induce_H + wd * exposure.withdrawal_H_spike)
        dr_C = s * (on * exposure.induce_C + wd * exposure.withdrawal_C_spike)
    else:
        dr_N = dr_P = dr_R = dr_V = dr_I = dr_H = dr_C = 0.0

    if intervention_fn is not None:
        bN, bP, bR, bV, sI, sH, sC, rE = intervention_fn(t, (N, P, R, V, I, H, C, E))
    else:
        bN = bP = bR = bV = sI = sH = sC = rE = 0.0

    h_I = hill(I, m.K_I)
    h_H = hill(H, m.K_H)
    h_C = hill(C, m.K_C)
    h_E = hill(E, m.K_E)
    h_Nd = hill(1.0 - N, m.K_Ndef)
    h_Rd = hill(1.0 - R, m.K_Rdef, HILL_N_RDEF)

    # N: suppressed by inflammation, chromatin lock and hyperarousal
    dN = (m.k_rec_N + bN) * (1.0 - N) - (
        dr_N + g * params.srd5a_vulnerability * (m.N_I * h_I + m.N_E * h_E + m.N_H * h_H)
    ) * N

    # P: damaged by inflammation, neurosteroid loss and chromatin lock
    dP = (m.k_rec_P * (0.5 + 0.5 * N) + bP) * (1.0 - P) - (
        dr_P + g * params.neuropathy_vulnerability * (m.P_I * h_I + m.P_N * h_Nd + m.P_E * h_E)
    ) * P

    # R: suppressed by 5-HT2C overactivity, inflammation and chromatin lock
    dR = (m.k_rec_R + bR) * (1.0 - R) - (
        dr_R + g * params.reward_vulnerability * (m.R_C * h_C + m.R_I * h_I + m.R_E * h_E)
    ) * R

    # V: harmed by lost sleep-related oxygenation, low reward tone, inflammation, lock
    dV = (m.k_rec_V + bV) * (1.0 - V) - (
        dr_V
        + g * params.vascular_vulnerability * (m.V_H * h_H + m.V_R * h_Rd + m.V_I * h_I + m.V_E * h_E)
    ) * V

    # I: self-reinforcing once neurosteroid restraint falls
    dI = (
        dr_I
        + g * params.gut_vulnerability * (
            m.I_I * h_I * (0.35 + 0.65 * h_Nd) + m.I_N * h_Nd + m.I_H * h_H + m.I_E * h_E
        )
    ) * (1.0 - I) - (m.k_clear_I * (0.55 + 0.45 * N) + sI) * I

    # H: driven by 5-HT2C rebound, lost GABA-A restraint and inflammation
    dH = (
        dr_H + g * (m.H_C * h_C + m.H_N * h_Nd + m.H_I * h_I + m.H_E * h_E)
    ) * (1.0 - H) - (m.k_clear_H * (0.55 + 0.45 * N) + sH) * H

    # C: reinforced by chromatin lock, hyperarousal and low reward tone
    dC = (
        dr_C
        + g * params.htr2c_risk * (
            m.C_C * h_C * (0.4 + 0.6 * h_E) + m.C_E * h_E + m.C_H * h_H + m.C_R * h_Rd
        )
    ) * (1.0 - C) - (m.k_clear_C + sC) * C

    # E: slow integrator of chronic load on the other systems
    load = 0.34 * h_I + 0.28 * h_C + 0.24 * h_Nd + 0.14 * h_H
    stick = params.epigenetic_stickiness
    dE = g * stick * (m.E_load + m.E_self * h_E) * load * (1.0 - E) - (
        m.k_clear_E / (stick if stick > 0.5 else 0.5) + rE
    ) * E

    return (dN, dP, dR, dV, dI, dH, dC, dE)


def _rk4_step(t, y, dt, params, exposure, intervention_fn, model):
    k1 = derivatives(t, y, params, exposure, intervention_fn, model)
    k2 = derivatives(t + 0.5 * dt, [y[i] + 0.5 * dt * k1[i] for i in range(8)], params, exposure, intervention_fn, model)
    k3 = derivatives(t + 0.5 * dt, [y[i] + 0.5 * dt * k2[i] for i in range(8)], params, exposure, intervention_fn, model)
    k4 = derivatives(t + dt, [y[i] + dt * k3[i] for i in range(8)], params, exposure, intervention_fn, model)
    out = []
    for i in range(8):
        v = y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        out.append(0.0 if v < 0.0 else (1.0 if v > 1.0 else v))
    return out


def simulate_final(
    params: PatientParameters,
    exposure: Optional[DrugExposure] = None,
    intervention_fn: Optional[InterventionFn] = None,
    initial: Sequence[float] = HEALTHY,
    t_end: float = 360.0,
    dt: float = 2.0,
    model: Model = DEFAULT_MODEL,
    checkpoints: Sequence[float] = (),
) -> Tuple[Tuple[float, ...], List[Tuple[float, ...]]]:
    """Fast integration that returns only the final state (and states at checkpoints)."""
    y = list(initial)
    n_steps = max(1, int(round(t_end / dt)))
    marks = sorted(checkpoints)
    seen: List[Tuple[float, ...]] = []
    mi = 0
    for step in range(n_steps):
        y = _rk4_step(step * dt, y, dt, params, exposure, intervention_fn, model)
        while mi < len(marks) and (step + 1) * dt >= marks[mi] - 1e-9:
            seen.append(tuple(y))
            mi += 1
    return tuple(y), seen


def simulate_trajectory(
    params: PatientParameters,
    exposure: Optional[DrugExposure] = None,
    intervention_fn: Optional[InterventionFn] = None,
    initial_state: Optional[PatientState] = None,
    t_start: float = 0.0,
    t_end: float = 360.0,
    dt: float = 1.0,
    record_every: int = 1,
    model: Model = DEFAULT_MODEL,
) -> SimulationResult:
    """Integrate the system with 4th-order Runge-Kutta and record the trajectory."""
    y = list((initial_state or PatientState()).as_tuple())
    n_steps = max(1, int(round((t_end - t_start) / dt)))

    s0 = PatientState.from_tuple(y)
    times: List[float] = [t_start]
    states: List[PatientState] = [s0]
    scores: List[float] = [health_index(s0)]

    for step in range(1, n_steps + 1):
        y = _rk4_step(t_start + (step - 1) * dt, y, dt, params, exposure, intervention_fn, model)
        if step % record_every == 0 or step == n_steps:
            st = PatientState.from_tuple(y)
            times.append(round(t_start + step * dt, 4))
            states.append(st)
            scores.append(health_index(st))

    return SimulationResult(times=times, states=states, health_scores=scores)
