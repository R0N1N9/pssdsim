"""Coupled nonlinear ODE model of persistent post-drug syndrome mechanisms.

Grounded in the 6 mechanistic hypotheses (H1-H6) from R0N1N9/pssdatlas:
  - N (H1): Neurosteroid / allopregnanolone & GABA-A tone (SRD5A1/2, AKR1C2, TSPO)
  - P (H2): Peripheral small-fibre / pudendal sensory integrity (NTRK1, PIEZO2, TRPV1, SCN9A)
  - R (H3): Central mesolimbic reward & dopaminergic tone (DRD2, BDNF, MC4R)
  - V (H4): End-organ vascular & smooth-muscle tissue integrity (NOS1, PDE5A, TGFB1, AR)
  - I (H5): Gut-brain & hypothalamic neuroinflammation (PPARa, butyrate, IL1B, TNF)
  - H (H6): Autonomic hyperarousal & sleep-erection set-point dysregulation (HRH1, ADRA2)
  - C (H6a): Serotonin 5-HT2C receptor rebound / overactivity (HTR2C, rs3813929)
  - E (Epigenetic/chromatin lock): Slow receptor-adaptation & transcriptional memory
    (TENM4, RUNX1T1, JADE2, NR2C2, SRD5A2 regulatory state) that creates hysteresis.

All functional variables (N, P, R, V) have healthy baseline = 1.0 (0.0 = severely impaired).
All pathological variables (I, H, C, E) have healthy baseline = 0.0 (1.0 = maximal pathology).

DISCLAIMER: This is a mathematical hypothesis-generation simulator, not a validated
clinical model and not medical advice.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Callable, Dict, List, Optional, Tuple


AXES: Tuple[str, ...] = ("N", "P", "R", "V", "I", "H", "C", "E")

AXIS_METADATA: Dict[str, Dict[str, str]] = {
    "N": {
        "name": "Neurosteroids (H1)",
        "direction": "higher_better",
        "genes": "SRD5A1, SRD5A2, AKR1C2, TSPO, GABRA2",
        "description": "Allopregnanolone synthesis and GABA-A inhibitory tone.",
    },
    "P": {
        "name": "Peripheral Sensory (H2)",
        "direction": "higher_better",
        "genes": "NTRK1, PIEZO2, TRPV1, SCN9A, TRPM8",
        "description": "Small-fibre & pudendal mechanosensory afferent integrity.",
    },
    "R": {
        "name": "Reward / Dopamine (H3)",
        "direction": "higher_better",
        "genes": "DRD2, BDNF, MC4R, CNR1",
        "description": "Mesolimbic dopamine, hedonic tone, and emotional resonance.",
    },
    "V": {
        "name": "Vascular / End-Organ (H4)",
        "direction": "higher_better",
        "genes": "NOS1, PDE5A, TGFB1, AR, OXTR",
        "description": "Nocturnal oxygenation, smooth-muscle health, and anti-fibrotic reserve.",
    },
    "I": {
        "name": "Gut-Brain Inflammation (H5)",
        "direction": "lower_better",
        "genes": "PPARA, IL1B, TNF, ZO-1",
        "description": "Colonic/hypothalamic neuroinflammation and SCFA/butyrate deficit.",
    },
    "H": {
        "name": "Autonomic Hyperarousal (H6)",
        "direction": "lower_better",
        "genes": "HRH1, ADRA2A, HCRTR2",
        "description": "Sympathetic overdrive and loss of REM sleep / nocturnal erection coupling.",
    },
    "C": {
        "name": "5-HT2C Rebound (H6a)",
        "direction": "lower_better",
        "genes": "HTR2C (rs3813929), HTR1A",
        "description": "Overactive 5-HT2C signalling suppressing dopamine, deep sleep, and drive.",
    },
    "E": {
        "name": "Epigenetic / Chromatin Lock",
        "direction": "lower_better",
        "genes": "TENM4, RUNX1T1, JADE2, NR2C2",
        "description": "Slow transcriptional/chromatin memory stabilizing the persistent attractor.",
    },
}


def hill(x: float, k: float, n: float = 2.0) -> float:
    """Smooth Hill activation function in [0, 1] for x >= 0."""
    if x <= 0.0:
        return 0.0
    xn = x ** n
    return xn / (k ** n + xn)


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return lo if x < lo else (hi if x > hi else x)


@dataclass
class PatientState:
    """Normalized 8-axis physiological state vector."""

    N: float = 1.0  # H1 Neurosteroid tone (1 = healthy)
    P: float = 1.0  # H2 Peripheral sensory integrity (1 = healthy)
    R: float = 1.0  # H3 Central reward/dopamine tone (1 = healthy)
    V: float = 1.0  # H4 End-organ vascular/tissue integrity (1 = healthy)
    I: float = 0.0  # H5 Gut-brain / hypothalamic neuroinflammation (0 = healthy)
    H: float = 0.0  # H6 Autonomic hyperarousal / insomnia (0 = healthy)
    C: float = 0.0  # H6a 5-HT2C rebound hyperactivity (0 = healthy)
    E: float = 0.0  # Epigenetic / chromatin lock memory (0 = healthy)

    def as_tuple(self) -> Tuple[float, ...]:
        return (self.N, self.P, self.R, self.V, self.I, self.H, self.C, self.E)

    @classmethod
    def from_tuple(cls, vals: Tuple[float, ...]) -> "PatientState":
        return cls(*(clamp(v, 0.0, 1.0) for v in vals))

    def to_dict(self) -> Dict[str, float]:
        return {k: round(v, 4) for k, v in asdict(self).items()}


def health_index(state: PatientState) -> float:
    """Composite functional health index in [0, 1] (1.0 = full healthy baseline).

    Weights core symptom-driving axes (N, P, R, V, and absence of I, H, C)
    plus epigenetic reset (1 - E).
    """
    functional = 0.25 * state.N + 0.25 * state.P + 0.30 * state.R + 0.20 * state.V
    burden = 0.30 * state.I + 0.25 * state.H + 0.25 * state.C + 0.20 * state.E
    return clamp(0.60 * functional + 0.40 * (1.0 - burden), 0.0, 1.0)


@dataclass
class PatientParameters:
    """Individual biological & genetic susceptibility parameters.

    Higher `feedback_gain` and specific axis vulnerabilities (e.g., `htr2c_risk`,
    `srd5a_vulnerability`, `neuropathy_vulnerability`, `gut_vulnerability`)
    lower the barrier to locking into the persistent post-drug attractor.
    """

    # Overall bistable feedback strength (resilient ~0.45, susceptible ~0.95-1.25)
    feedback_gain: float = 1.0

    # Axis-specific susceptibility multipliers (centered around 1.0)
    srd5a_vulnerability: float = 1.0       # H1: SRD5A1/2 / AKR1C2 reserve deficit
    neuropathy_vulnerability: float = 1.0  # H2: small-fibre vulnerability
    reward_vulnerability: float = 1.0      # H3: mesolimbic / DRD2 / BDNF vulnerability
    vascular_vulnerability: float = 1.0    # H4: hypoxic fibrosis (TGFB1) vulnerability
    gut_vulnerability: float = 1.0         # H5: microbiota / PPARa vulnerability
    htr2c_risk: float = 1.0                # H6a: HTR2C rs3813929 promoter gain
    epigenetic_stickiness: float = 1.0     # Resistance of E to reset

    # Homeostatic recovery rates (per day)
    k_rec_N: float = 0.060
    k_rec_P: float = 0.028
    k_rec_R: float = 0.055
    k_rec_V: float = 0.035
    k_clear_I: float = 0.065
    k_clear_H: float = 0.075
    k_clear_C: float = 0.055
    k_clear_E: float = 0.022  # Slow chromatin/receptor adaptation decay


@dataclass
class DrugExposure:
    """Pharmacological perturbation profile of a trigger drug during exposure & withdrawal."""

    name: str
    drug_class: str
    start_day: float = 0.0
    end_day: float = 90.0
    dose_intensity: float = 1.0

    # Direct on-drug perturbation rates (per day)
    suppress_N: float = 0.0
    stress_P: float = 0.0
    suppress_R: float = 0.0
    stress_V: float = 0.0
    induce_I: float = 0.0
    induce_H: float = 0.0
    induce_C: float = 0.0

    # Abrupt-withdrawal rebound spikes (decaying over ~21 days post-stop)
    withdrawal_H_spike: float = 0.0
    withdrawal_C_spike: float = 0.0
    withdrawal_I_spike: float = 0.0


@dataclass
class InterventionDrive:
    """Instantaneous pathway-level therapeutic drive at time t (per day)."""

    boost_N: float = 0.0      # e.g., TSPO / AKR1C2 / Allopregnanolone / neurosteroid support
    boost_P: float = 0.0      # e.g., NTRK1 / peripheral neuromodulation / TENS
    boost_R: float = 0.0      # e.g., DRD2 / MC4R / BDNF / dopaminergic reward support
    boost_V: float = 0.0      # e.g., NOS1 / PDE5 / anti-TGFB1 vascular rehab
    suppress_I: float = 0.0   # e.g., PPARa / butyrate / gut-brain anti-inflammatory
    suppress_H: float = 0.0   # e.g., sleep / autonomic parasympathetic reset
    suppress_C: float = 0.0   # e.g., HTR2C antagonism / inverse agonism
    reset_E: float = 0.0      # e.g., plasticity / chromatin remodeling support


@dataclass
class SimulationResult:
    """Time-series trajectory and summary metrics for a simulation run."""

    times: List[float]
    states: List[PatientState]
    health_scores: List[float]

    @property
    def final_state(self) -> PatientState:
        return self.states[-1]

    @property
    def final_health(self) -> float:
        return self.health_scores[-1]

    def state_at(self, day: float) -> PatientState:
        best_idx = min(range(len(self.times)), key=lambda i: abs(self.times[i] - day))
        return self.states[best_idx]

    def health_at(self, day: float) -> float:
        best_idx = min(range(len(self.times)), key=lambda i: abs(self.times[i] - day))
        return self.health_scores[best_idx]


def _drug_active_and_withdrawal(
    t: float, exposure: Optional[DrugExposure]
) -> Tuple[float, float]:
    """Return (on_drug_factor, withdrawal_rebound_factor) at day t."""
    if exposure is None or t < exposure.start_day:
        return 0.0, 0.0
    if t <= exposure.end_day:
        return exposure.dose_intensity, 0.0
    dt_post = t - exposure.end_day
    # Withdrawal rebound peaks shortly after abrupt stop and decays over ~21 days
    if dt_post > 60.0:
        return 0.0, 0.0
    rebound = exposure.dose_intensity * (dt_post / 5.0) * (2.718281828 ** (1.0 - dt_post / 5.0))
    return 0.0, max(0.0, rebound)


def derivatives(
    t: float,
    y: Tuple[float, ...],
    params: PatientParameters,
    exposure: Optional[DrugExposure] = None,
    intervention_fn: Optional[Callable[[float, PatientState], InterventionDrive]] = None,
) -> Tuple[float, ...]:
    """Compute d/dt for the 8-axis coupled dynamical system.

    At (1, 1, 1, 1, 0, 0, 0, 0) with zero drug and zero intervention,
    every derivative is identically 0.0.
    """
    N, P, R, V, I, H, C, E = (clamp(v, 0.0, 1.0) for v in y)
    state = PatientState(N, P, R, V, I, H, C, E)

    g = params.feedback_gain
    on_drug, wd = _drug_active_and_withdrawal(t, exposure)
    iv = intervention_fn(t, state) if intervention_fn is not None else InterventionDrive()

    # Deficits of functional axes (0 when healthy, 1 when maximally impaired)
    dN_def = 1.0 - N
    dR_def = 1.0 - R

    # Nonlinear Hill couplings (vanish cleanly at healthy fixed point)
    h_I = hill(I, 0.48, 2.5)
    h_H = hill(H, 0.48, 2.5)
    h_C = hill(C, 0.48, 2.5)
    h_E = hill(E, 0.50, 2.5)
    h_Ndef = hill(dN_def, 0.48, 2.5)
    h_Rdef = hill(dR_def, 0.52, 2.2)

    # Drug drives
    dr_N = on_drug * exposure.suppress_N if exposure else 0.0
    dr_P = on_drug * exposure.stress_P if exposure else 0.0
    dr_R = on_drug * exposure.suppress_R if exposure else 0.0
    dr_V = on_drug * exposure.stress_V if exposure else 0.0
    dr_I = (on_drug * exposure.induce_I + wd * exposure.withdrawal_I_spike) if exposure else 0.0
    dr_H = (on_drug * exposure.induce_H + wd * exposure.withdrawal_H_spike) if exposure else 0.0
    dr_C = (on_drug * exposure.induce_C + wd * exposure.withdrawal_C_spike) if exposure else 0.0

    # --- H1: Neurosteroid / Allopregnanolone (N) ---
    # Suppressed by gut-brain inflammation (I), epigenetic lock (E), and 5-HT2C/stress (H)
    dN = (
        params.k_rec_N * (1.0 - N)
        + iv.boost_N * (1.0 - N)
        - (
            dr_N
            + g * params.srd5a_vulnerability * (0.052 * h_I + 0.036 * h_E + 0.018 * h_H)
        ) * N
    )

    # --- H2: Peripheral Small-Fibre Sensory Integrity (P) ---
    # Damaged by inflammation (I), neurosteroid trophic loss (dN_def), and epigenetic lock (E)
    dP = (
        params.k_rec_P * (0.5 + 0.5 * N) * (1.0 - P)
        + iv.boost_P * (1.0 - P)
        - (
            dr_P
            + g * params.neuropathy_vulnerability * (0.030 * h_I + 0.022 * h_Ndef + 0.016 * h_E)
        ) * P
    )

    # --- H3: Central Reward / Dopamine Tone (R) ---
    # Suppressed by 5-HT2C hyperactivity (C), neuroinflammation (I), and epigenetic lock (E)
    dR = (
        params.k_rec_R * (1.0 - R)
        + iv.boost_R * (1.0 - R)
        - (
            dr_R
            + g * params.reward_vulnerability * (0.048 * h_C + 0.036 * h_I + 0.028 * h_E)
        ) * R
    )

    # --- H4: End-Organ Vascular & Tissue Integrity (V) ---
    # Depends on REM/nocturnal oxygenation (suppressed by H and low R); harmed by E & I
    hypoxic_stress = 0.030 * h_H + 0.018 * h_Rdef + 0.014 * h_I + 0.012 * h_E
    dV = (
        params.k_rec_V * (1.0 - V)
        + iv.boost_V * (1.0 - V)
        - (dr_V + g * params.vascular_vulnerability * hypoxic_stress) * V
    )

    # --- H5: Gut-Brain & Hypothalamic Neuroinflammation (I) ---
    # Self-reinforcing positive feedback when neurosteroid restraint (N) falls + sleep loss (H)
    dI = (
        (
            dr_I
            + g * params.gut_vulnerability * (
                0.052 * h_I * (0.35 + 0.65 * h_Ndef)
                + 0.046 * h_Ndef
                + 0.028 * h_H
                + 0.030 * h_E
            )
        ) * (1.0 - I)
        - (params.k_clear_I * (0.55 + 0.45 * N) + iv.suppress_I) * I
    )

    # --- H6: Autonomic Hyperarousal / Insomnia (H) ---
    # Driven by 5-HT2C rebound (C), loss of GABA-A/neurosteroid restraint (dN_def), inflammation (I)
    dH = (
        (
            dr_H
            + g * (
                0.054 * h_C
                + 0.044 * h_Ndef
                + 0.030 * h_I
                + 0.028 * h_E
            )
        ) * (1.0 - H)
        - (params.k_clear_H * (0.55 + 0.45 * N) + iv.suppress_H) * H
    )

    # --- H6a: 5-HT2C Rebound Hyperactivity (C) ---
    # Reinforced by epigenetic lock (E), autonomic arousal (H), and low reward tone (dR_def)
    dC = (
        (
            dr_C
            + g * params.htr2c_risk * (
                0.044 * h_C * (0.4 + 0.6 * h_E)
                + 0.038 * h_E
                + 0.026 * h_H
                + 0.018 * h_Rdef
            )
        ) * (1.0 - C)
        - (params.k_clear_C + iv.suppress_C) * C
    )

    # --- Epigenetic / Chromatin Lock (E) ---
    # Slow integrator of chronic multi-axis perturbation; stabilizes the persistent basin
    chronic_load = 0.34 * h_I + 0.28 * h_C + 0.24 * h_Ndef + 0.14 * h_H
    dE = (
        g * params.epigenetic_stickiness * (0.042 * chronic_load + 0.020 * h_E * chronic_load) * (1.0 - E)
        - (params.k_clear_E / max(0.5, params.epigenetic_stickiness) + iv.reset_E) * E
    )

    return (dN, dP, dR, dV, dI, dH, dC, dE)


def simulate_trajectory(
    params: PatientParameters,
    exposure: Optional[DrugExposure] = None,
    intervention_fn: Optional[Callable[[float, PatientState], InterventionDrive]] = None,
    initial_state: Optional[PatientState] = None,
    t_start: float = 0.0,
    t_end: float = 360.0,
    dt: float = 1.0,
    record_every: int = 1,
) -> SimulationResult:
    """Integrate the 8-axis ODE system using 4th-order Runge-Kutta (RK4)."""
    y = (initial_state or PatientState()).as_tuple()
    t = t_start
    n_steps = max(1, int(round((t_end - t_start) / dt)))

    times: List[float] = [t]
    s0 = PatientState.from_tuple(y)
    states: List[PatientState] = [s0]
    scores: List[float] = [health_index(s0)]

    for step in range(1, n_steps + 1):
        k1 = derivatives(t, y, params, exposure, intervention_fn)
        y2 = tuple(clamp(y[i] + 0.5 * dt * k1[i]) for i in range(8))
        k2 = derivatives(t + 0.5 * dt, y2, params, exposure, intervention_fn)
        y3 = tuple(clamp(y[i] + 0.5 * dt * k2[i]) for i in range(8))
        k3 = derivatives(t + 0.5 * dt, y3, params, exposure, intervention_fn)
        y4 = tuple(clamp(y[i] + dt * k3[i]) for i in range(8))
        k4 = derivatives(t + dt, y4, params, exposure, intervention_fn)

        y = tuple(
            clamp(y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
            for i in range(8)
        )
        t = t_start + step * dt

        if step % record_every == 0 or step == n_steps:
            st = PatientState.from_tuple(y)
            times.append(round(t, 4))
            states.append(st)
            scores.append(health_index(st))

    return SimulationResult(times=times, states=states, health_scores=scores)
