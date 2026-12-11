"""Self-evolving co-evolutionary intervention discovery engine.

Evolves timed, multi-phase, multi-target intervention protocols to escape the
persistent post-drug attractor across diverse virtual patient subgroups.

Self-evolution mechanism:
  1. Multi-objective evolutionary search over intervention combinations,
     sequencing (start/duration), intensities, and tapering schedules.
  2. Post-treatment washout verification (90 days zero-treatment) to reject
     temporary symptom masking and reward durable basin escape.
  3. Co-evolutionary adversarial cohort refinement: periodically identifies
     hard-to-cure / relapsing virtual patients and spawns harder mutated
     variants to pressure-test and harden discovered protocols.
  4. Pareto frontier tracking (Durable Health vs. Protocol Burden/Simplicity).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import random
from typing import Dict, List, Optional, Tuple

from .cohorts import SUBGROUPS, VirtualPatient, build_cohort, spawn_harder_variant
from .interventions import (
    INTERVENTION_CATALOG,
    InterventionStep,
    PatientProtocolOutcome,
    Protocol,
    baseline_monotherapies,
    evaluate_protocol_on_patient,
)


@dataclass
class EvolutionConfig:
    """Configuration for the self-evolving discovery run."""

    generations: int = 24
    population_size: int = 28
    elite_count: int = 4
    max_steps: int = 5
    treatment_days: float = 120.0
    post_washout_days: float = 90.0
    n_per_subgroup: int = 3
    coevolution_interval: int = 6
    max_adversarial_patients: int = 4
    burden_penalty_weight: float = 0.085
    relapse_penalty_weight: float = 0.35
    seed: int = 42
    dt: float = 2.0  # Fast RK4 step during search; final evaluation uses dt=1.0


@dataclass
class ProtocolEvaluation:
    """Aggregate evaluation of a protocol across a virtual cohort."""

    protocol: Protocol
    fitness: float
    mean_baseline_health: float
    mean_end_treatment_health: float
    mean_durable_health: float
    min_durable_health: float
    mean_relapse_drop: float
    remission_rate: float
    burden_score: float
    subgroup_durable_health: Dict[str, float]
    subgroup_remission_rate: Dict[str, float]
    worst_patient_id: str
    outcomes: List[PatientProtocolOutcome] = field(repr=False)

    def summary_dict(self) -> Dict[str, object]:
        return {
            "protocol": self.protocol.to_dict(),
            "fitness": round(self.fitness, 4),
            "mean_baseline_health": round(self.mean_baseline_health, 4),
            "mean_end_treatment_health": round(self.mean_end_treatment_health, 4),
            "mean_durable_health": round(self.mean_durable_health, 4),
            "min_durable_health": round(self.min_durable_health, 4),
            "mean_relapse_drop": round(self.mean_relapse_drop, 4),
            "remission_rate": round(self.remission_rate, 4),
            "burden_score": round(self.burden_score, 4),
            "subgroup_durable_health": {k: round(v, 4) for k, v in self.subgroup_durable_health.items()},
            "subgroup_remission_rate": {k: round(v, 4) for k, v in self.subgroup_remission_rate.items()},
            "worst_patient_id": self.worst_patient_id,
        }


@dataclass
class GenerationRecord:
    """Per-generation telemetry for plotting evolutionary progress."""

    generation: int
    best_fitness: float
    mean_fitness: float
    best_durable_health: float
    best_remission_rate: float
    best_burden: float
    cohort_size: int
    adversarial_added: int


@dataclass
class EvolutionResult:
    """Complete output of a self-evolving discovery run."""

    config: EvolutionConfig
    benchmark_cohort: List[VirtualPatient]
    active_cohort: List[VirtualPatient]
    history: List[GenerationRecord]
    best_evaluation: ProtocolEvaluation
    pareto_front: List[ProtocolEvaluation]
    monotherapy_benchmarks: List[ProtocolEvaluation]
    final_population: List[Protocol] = field(default_factory=list)


def evaluate_protocol_on_cohort(
    protocol: Protocol,
    cohort: List[VirtualPatient],
    config: EvolutionConfig,
    dt: Optional[float] = None,
) -> ProtocolEvaluation:
    """Evaluate a protocol across all virtual patients in a cohort."""
    step_dt = dt if dt is not None else config.dt
    outcomes: List[PatientProtocolOutcome] = [
        evaluate_protocol_on_patient(
            protocol=protocol,
            patient=vp,
            treatment_days=config.treatment_days,
            post_washout_days=config.post_washout_days,
            dt=step_dt,
            record_every=2 if step_dt <= 1.0 else 1,
        )
        for vp in cohort
    ]

    n = max(1, len(outcomes))
    mean_base = sum(o.baseline_health for o in outcomes) / n
    mean_end = sum(o.end_treatment_health for o in outcomes) / n
    mean_dur = sum(o.durable_health for o in outcomes) / n
    min_dur = min(o.durable_health for o in outcomes)
    mean_relapse = sum(o.relapse_drop for o in outcomes) / n
    rem_rate = sum(1 for o in outcomes if o.durable_remission) / n
    burden = protocol.burden_score()

    worst = min(outcomes, key=lambda o: o.durable_health)

    # Subgroup breakdown
    sg_groups: Dict[str, List[PatientProtocolOutcome]] = {}
    for o in outcomes:
        sg_groups.setdefault(o.subgroup, []).append(o)
    sg_dur = {
        sg: sum(x.durable_health for x in grp) / len(grp)
        for sg, grp in sg_groups.items()
    }
    sg_rem = {
        sg: sum(1 for x in grp if x.durable_remission) / len(grp)
        for sg, grp in sg_groups.items()
    }

    # Multi-objective scalar fitness:
    # Rewards durable post-washout health, remission rate, worst-case robustness,
    # and a small on-treatment shaping term to guide search across the separatrix;
    # penalizes post-stop relapse and excessive polypharmacy/dose burden.
    fitness = (
        0.50 * mean_dur
        + 0.25 * rem_rate
        + 0.15 * min_dur
        + 0.10 * mean_end
        - config.relapse_penalty_weight * mean_relapse
        - config.burden_penalty_weight * burden
    )

    return ProtocolEvaluation(
        protocol=protocol,
        fitness=fitness,
        mean_baseline_health=mean_base,
        mean_end_treatment_health=mean_end,
        mean_durable_health=mean_dur,
        min_durable_health=min_dur,
        mean_relapse_drop=mean_relapse,
        remission_rate=rem_rate,
        burden_score=burden,
        subgroup_durable_health=sg_dur,
        subgroup_remission_rate=sg_rem,
        worst_patient_id=worst.patient_id,
        outcomes=outcomes,
    )


def _random_step(rng: random.Random, treatment_days: float) -> InterventionStep:
    iv_id = rng.choice(list(INTERVENTION_CATALOG.keys()))
    start = round(rng.uniform(0.0, treatment_days * 0.55) / 5.0) * 5.0
    max_dur = max(20.0, treatment_days - start)
    dur = round(rng.uniform(25.0, max_dur) / 5.0) * 5.0
    dur = min(dur, treatment_days - start)
    intensity = round(rng.uniform(0.35, 1.0), 2)
    taper = round(rng.uniform(5.0, min(28.0, dur * 0.5)) / 2.0) * 2.0
    return InterventionStep(
        intervention_id=iv_id,
        start_day=start,
        duration_days=max(15.0, dur),
        intensity=intensity,
        taper_days=taper,
    )


def _deduplicate_steps(steps: List[InterventionStep], max_steps: int) -> List[InterventionStep]:
    """Keep at most one step per intervention_id and cap at max_steps."""
    seen: Dict[str, InterventionStep] = {}
    for s in steps:
        if s.intervention_id not in seen:
            seen[s.intervention_id] = s
    out = list(seen.values())
    if len(out) > max_steps:
        out = out[:max_steps]
    return out


def _random_protocol(rng: random.Random, config: EvolutionConfig, idx: int) -> Protocol:
    k = rng.randint(2, config.max_steps)
    steps = _deduplicate_steps(
        [_random_step(rng, config.treatment_days) for _ in range(k + 2)],
        config.max_steps,
    )
    return Protocol(name=f"Evolved-{idx}", steps=steps)


def _crossover(
    p1: Protocol,
    p2: Protocol,
    rng: random.Random,
    config: EvolutionConfig,
    name: str,
) -> Protocol:
    pool = list(p1.steps) + list(p2.steps)
    rng.shuffle(pool)
    target_k = rng.randint(1, config.max_steps)
    chosen = _deduplicate_steps(pool, target_k)
    if not chosen:
        chosen = [_random_step(rng, config.treatment_days)]
    return Protocol(name=name, steps=chosen)


def _mutate(
    proto: Protocol,
    rng: random.Random,
    config: EvolutionConfig,
    name: str,
) -> Protocol:
    steps = [
        InterventionStep(
            intervention_id=s.intervention_id,
            start_day=s.start_day,
            duration_days=s.duration_days,
            intensity=s.intensity,
            taper_days=s.taper_days,
        )
        for s in proto.steps
    ]

    op = rng.random()
    if op < 0.25 and len(steps) < config.max_steps:
        # Add a new pathway target
        existing = {s.intervention_id for s in steps}
        available = [k for k in INTERVENTION_CATALOG if k not in existing]
        if available:
            ns = _random_step(rng, config.treatment_days)
            ns.intervention_id = rng.choice(available)
            steps.append(ns)
    elif op < 0.45 and len(steps) > 1:
        # Prune a step (drives simplicity / Pareto improvement)
        steps.pop(rng.randrange(len(steps)))
    elif op < 0.65 and steps:
        # Swap a target for another pathway
        idx = rng.randrange(len(steps))
        existing = {s.intervention_id for s in steps}
        available = [k for k in INTERVENTION_CATALOG if k not in existing]
        if available:
            steps[idx].intervention_id = rng.choice(available)
    else:
        # Perturb timing, intensity, or taper of 1-2 steps
        for _ in range(rng.randint(1, min(2, max(1, len(steps))))):
            s = rng.choice(steps)
            s.start_day = max(0.0, min(config.treatment_days - 20.0, s.start_day + rng.choice([-15, -10, -5, 5, 10, 15])))
            max_dur = config.treatment_days - s.start_day
            s.duration_days = max(15.0, min(max_dur, s.duration_days + rng.choice([-20, -10, -5, 5, 10, 20])))
            s.intensity = round(max(0.20, min(1.0, s.intensity + rng.uniform(-0.20, 0.20))), 2)
            s.taper_days = max(0.0, min(s.duration_days * 0.5, s.taper_days + rng.choice([-6, -4, 4, 6])))

    return Protocol(name=name, steps=_deduplicate_steps(steps, config.max_steps))


def _compute_pareto_front(evals: List[ProtocolEvaluation]) -> List[ProtocolEvaluation]:
    """Return non-dominated protocols maximizing mean_durable_health and minimizing burden_score."""
    # Deduplicate by (steps signature)
    unique: Dict[Tuple[str, ...], ProtocolEvaluation] = {}
    for ev in evals:
        sig = tuple(sorted(f"{s.intervention_id}:{int(s.start_day)}:{int(s.duration_days)}" for s in ev.protocol.steps))
        if sig not in unique or ev.fitness > unique[sig].fitness:
            unique[sig] = ev

    candidates = list(unique.values())
    front: List[ProtocolEvaluation] = []
    for a in candidates:
        dominated = False
        for b in candidates:
            if b is a:
                continue
            if (
                b.mean_durable_health >= a.mean_durable_health - 1e-4
                and b.burden_score <= a.burden_score + 1e-4
                and (b.mean_durable_health > a.mean_durable_health + 1e-4 or b.burden_score < a.burden_score - 1e-4)
            ):
                dominated = True
                break
        if not dominated:
            front.append(a)

    front.sort(key=lambda e: e.burden_score)
    return front


class SelfEvolvingDiscoverer:
    """Orchestrates the self-evolving co-evolutionary discovery loop."""

    def __init__(self, config: Optional[EvolutionConfig] = None):
        self.config = config or EvolutionConfig()
        self.rng = random.Random(self.config.seed)

    def run(
        self,
        subgroups: Optional[List[str]] = None,
        seed_population: Optional[List[Protocol]] = None,
        extra_adversarial: Optional[List[VirtualPatient]] = None,
    ) -> EvolutionResult:
        cfg = self.config
        benchmark_cohort = build_cohort(
            n_per_subgroup=cfg.n_per_subgroup,
            seed=cfg.seed,
            subgroups=subgroups,
        )
        active_cohort = list(benchmark_cohort)
        if extra_adversarial:
            active_cohort.extend(extra_adversarial)

        # Initialize population from persisted elites + fresh explorers (maintains diversity across runs)
        population: List[Protocol] = []
        if seed_population:
            keep_n = min(len(seed_population), max(cfg.elite_count, int(cfg.population_size * 0.75)))
            population.extend(seed_population[:keep_n])
        while len(population) < cfg.population_size:
            population.append(_random_protocol(self.rng, cfg, len(population)))

        history: List[GenerationRecord] = []
        archive: List[ProtocolEvaluation] = []
        adversarial_count = len(extra_adversarial) if extra_adversarial else 0
        adversarial_added_total = 0

        for gen in range(1, cfg.generations + 1):
            evals = [
                evaluate_protocol_on_cohort(proto, active_cohort, cfg)
                for proto in population
            ]
            evals.sort(key=lambda e: e.fitness, reverse=True)
            best = evals[0]
            mean_fit = sum(e.fitness for e in evals) / len(evals)

            # Archive top elites for Pareto tracking
            archive.extend(evals[: min(6, len(evals))])

            # Co-evolutionary self-evolution: spawn harder stress-test patient around worst failure
            added_this_gen = 0
            if (
                cfg.coevolution_interval > 0
                and gen % cfg.coevolution_interval == 0
                and gen < cfg.generations
                and adversarial_added_total < cfg.max_adversarial_patients
            ):
                worst_outcome = min(best.outcomes, key=lambda o: o.durable_health)
                parent_vp = next(
                    (vp for vp in active_cohort if vp.patient_id == worst_outcome.patient_id),
                    active_cohort[0],
                )
                adversarial_count += 1
                adversarial_added_total += 1
                harder_vp = spawn_harder_variant(
                    parent=parent_vp,
                    new_id=f"ADV-{adversarial_count:03d}",
                    rng=self.rng,
                    severity_bump=0.07,
                )
                active_cohort.append(harder_vp)
                added_this_gen = 1

            history.append(
                GenerationRecord(
                    generation=gen,
                    best_fitness=best.fitness,
                    mean_fitness=mean_fit,
                    best_durable_health=best.mean_durable_health,
                    best_remission_rate=best.remission_rate,
                    best_burden=best.burden_score,
                    cohort_size=len(active_cohort),
                    adversarial_added=added_this_gen,
                )
            )

            # Breed next generation
            next_pop: List[Protocol] = [e.protocol for e in evals[: cfg.elite_count]]
            while len(next_pop) < cfg.population_size:
                p1 = max(self.rng.sample(evals, min(3, len(evals))), key=lambda e: e.fitness).protocol
                p2 = max(self.rng.sample(evals, min(3, len(evals))), key=lambda e: e.fitness).protocol
                child_name = f"Gen{gen:02d}-P{len(next_pop):02d}"
                if self.rng.random() < 0.65:
                    child = _crossover(p1, p2, self.rng, cfg, child_name)
                else:
                    child = p1
                if self.rng.random() < 0.85:
                    child = _mutate(child, self.rng, cfg, child_name)
                next_pop.append(child)
            population = next_pop

        # Final high-precision (dt=1.0) evaluation on the unbiased benchmark cohort
        top_candidates: List[Protocol] = []
        seen_names = set()
        for ev in sorted(archive, key=lambda e: e.fitness, reverse=True):
            sig = tuple(sorted(f"{s.intervention_id}:{int(s.start_day)}:{int(s.duration_days)}:{s.intensity}" for s in ev.protocol.steps))
            if sig not in seen_names:
                seen_names.add(sig)
                top_candidates.append(ev.protocol)
            if len(top_candidates) >= 18:
                break

        final_evals = [
            evaluate_protocol_on_cohort(proto, benchmark_cohort, cfg, dt=1.0)
            for proto in top_candidates
        ]
        final_evals.sort(key=lambda e: e.fitness, reverse=True)
        best_final = final_evals[0]
        best_final.protocol.name = "Best Evolved Protocol"

        pareto = _compute_pareto_front(final_evals)

        # Evaluate single-target monotherapies on the exact same benchmark cohort
        mono_evals = [
            evaluate_protocol_on_cohort(mono, benchmark_cohort, cfg, dt=1.0)
            for mono in baseline_monotherapies(duration_days=cfg.treatment_days)
        ]
        mono_evals.sort(key=lambda e: e.mean_durable_health, reverse=True)

        return EvolutionResult(
            config=cfg,
            benchmark_cohort=benchmark_cohort,
            active_cohort=active_cohort,
            history=history,
            best_evaluation=best_final,
            pareto_front=pareto,
            monotherapy_benchmarks=mono_evals,
            final_population=population,
        )
