"""pssdsim: In-silico systems-pharmacology simulator and self-evolving
intervention discovery engine grounded in R0N1N9/pssdatlas (H1-H6).

Research hypothesis-generation tool only — not medical advice.
"""

from .mechanisms import (
    AXES,
    PatientState,
    PatientParameters,
    DrugExposure,
    SimulationResult,
    simulate_trajectory,
    health_index,
)
from .cohorts import (
    TRIGGER_DRUGS,
    SUBGROUPS,
    VirtualPatient,
    build_cohort,
)
from .interventions import (
    INTERVENTION_CATALOG,
    InterventionStep,
    Protocol,
    evaluate_protocol_on_patient,
)
from .evolution import (
    EvolutionConfig,
    EvolutionResult,
    SelfEvolvingDiscoverer,
)

__all__ = [
    "AXES",
    "PatientState",
    "PatientParameters",
    "DrugExposure",
    "SimulationResult",
    "simulate_trajectory",
    "health_index",
    "TRIGGER_DRUGS",
    "SUBGROUPS",
    "VirtualPatient",
    "build_cohort",
    "INTERVENTION_CATALOG",
    "InterventionStep",
    "Protocol",
    "evaluate_protocol_on_patient",
    "EvolutionConfig",
    "EvolutionResult",
    "SelfEvolvingDiscoverer",
]
