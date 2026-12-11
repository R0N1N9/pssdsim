"""Parameter sensitivity and robustness analysis for the pssdsim ODE model.

The model's rates, gains and vulnerabilities are set by hand, not fitted to data
(see README, "Calibration status"). This module asks two questions that any
result from the model depends on:

1. **Lock-in robustness.** Over what share of plausible parameter space does a
   virtual patient stay stuck in the low-health state after the trigger drug is
   stopped, and which parameters decide that?
2. **Protocol robustness.** Does the current best evolved protocol still give a
   durable response when the parameters it was evolved under are perturbed?

Two methods, both dependency-free:

- **Morris elementary effects** (one-at-a-time screening along random
  trajectories): ``mu_star`` ranks how much each parameter moves an output,
  ``sigma`` flags non-linearity or interaction with other parameters.
- **Monte Carlo** over all parameters jointly, each multiplied by a log-uniform
  factor in ``[1/spread, spread]``.

Scope: only the per-patient parameters in ``PatientParameters`` are perturbed.
The fixed coupling coefficients and Hill thresholds inside
``mechanisms.derivatives`` are not yet covered; that is structural uncertainty
and needs a separate analysis.

Research tool only. Not medical advice.
"""

from __future__ import annotations

import json
import math
import random
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .cohorts import VirtualPatient, _subgroup_base_params, make_trigger_drug
from .interventions import Protocol, evaluate_protocol_on_patient
from .mechanisms import PatientParameters, health_index, simulate_trajectory
from .state import DEFAULT_STATE_PATH, deserialize_protocol, load_evolution_state

PARAM_NAMES: Tuple[str, ...] = tuple(f.name for f in fields(PatientParameters))

LOCK_THRESHOLD = 0.60          # health below this after a long untreated washout = "locked"
DURABLE_THRESHOLD = 0.85       # same threshold the evolution engine uses for a durable response


@dataclass
class SensitivitySettings:
    subgroup: str = "mixed_severe"
    trigger: str = "olanzapine"
    exposure_days: float = 90.0
    washout_days: float = 90.0          # washout before a protocol starts (matches cohorts)
    long_washout_days: float = 365.0    # untreated follow-up used to judge lock-in
    spread: float = 2.0                 # multipliers range over [1/spread, spread]
    morris_trajectories: int = 20
    morris_levels: int = 4
    monte_carlo_samples: int = 300
    seed: int = 7


def _apply_multipliers(base: PatientParameters, log_mults: Dict[str, float]) -> PatientParameters:
    return replace(base, **{k: getattr(base, k) * math.exp(v) for k, v in log_mults.items()})


def evaluate_parameters(
    params: PatientParameters,
    settings: SensitivitySettings,
    protocol: Optional[Protocol],
) -> Dict[str, float]:
    """Run exposure, washout and (optionally) the protocol for one parameter set."""
    exposure = make_trigger_drug(settings.trigger, start_day=0.0, end_day=settings.exposure_days)
    stop = settings.exposure_days
    sim = simulate_trajectory(
        params=params,
        exposure=exposure,
        t_end=stop + settings.long_washout_days,
        dt=1.0,
    )
    out: Dict[str, float] = {
        "untreated_health": sim.final_health,
        "locked": float(sim.final_health < LOCK_THRESHOLD),
    }
    if protocol is not None:
        start_state = sim.state_at(stop + settings.washout_days)
        vp = VirtualPatient(
            patient_id="sens",
            subgroup=settings.subgroup,
            trigger_key=settings.trigger,
            params=params,
            exposure=exposure,
            locked_state=start_state,
        )
        res = evaluate_protocol_on_patient(protocol, vp, record_every=10)
        out["protocol_durable_health"] = res.durable_health
        out["protocol_durable"] = float(res.durable_remission)
    return out


def _morris(
    base: PatientParameters,
    settings: SensitivitySettings,
    protocol: Optional[Protocol],
    rng: random.Random,
) -> Dict[str, Dict[str, Dict[str, float]]]:
    k = len(PARAM_NAMES)
    p = settings.morris_levels
    delta = p / (2.0 * (p - 1))
    half = math.log(settings.spread)
    grid = [i / (p - 1) for i in range(p)]
    lo_grid = [g for g in grid if g + delta <= 1.0 + 1e-9]

    def to_log(u: float) -> float:
        return -half + 2.0 * half * u

    effects: Dict[str, Dict[str, List[float]]] = {}
    for _ in range(settings.morris_trajectories):
        x = [rng.choice(lo_grid) for _ in range(k)]
        # Randomly start from the low or high end of each step
        signs = [1 if rng.random() < 0.5 else -1 for _ in range(k)]
        x = [xi + delta if s < 0 else xi for xi, s in zip(x, signs)]
        order = list(range(k))
        rng.shuffle(order)
        prev = evaluate_parameters(
            _apply_multipliers(base, {n: to_log(x[i]) for i, n in enumerate(PARAM_NAMES)}), settings, protocol
        )
        for i in order:
            x[i] += signs[i] * delta
            cur = evaluate_parameters(
                _apply_multipliers(base, {n: to_log(x[j]) for j, n in enumerate(PARAM_NAMES)}), settings, protocol
            )
            for out_key in ("untreated_health", "protocol_durable_health"):
                if out_key in cur:
                    ee = (cur[out_key] - prev[out_key]) / (signs[i] * delta)
                    effects.setdefault(out_key, {}).setdefault(PARAM_NAMES[i], []).append(ee)
            prev = cur

    summary: Dict[str, Dict[str, Dict[str, float]]] = {}
    for out_key, per_param in effects.items():
        summary[out_key] = {}
        for name, ees in per_param.items():
            n = len(ees)
            mu = sum(ees) / n
            mu_star = sum(abs(e) for e in ees) / n
            sigma = math.sqrt(sum((e - mu) ** 2 for e in ees) / max(1, n - 1))
            summary[out_key][name] = {"mu": mu, "mu_star": mu_star, "sigma": sigma}
    return summary


def _monte_carlo(
    base: PatientParameters,
    settings: SensitivitySettings,
    protocol: Optional[Protocol],
    rng: random.Random,
) -> Dict[str, Any]:
    half = math.log(settings.spread)
    n = settings.monte_carlo_samples
    locked = 0
    locked_and_durable = 0
    untreated: List[float] = []
    durable_h: List[float] = []
    for _ in range(n):
        lm = {name: rng.uniform(-half, half) for name in PARAM_NAMES}
        r = evaluate_parameters(_apply_multipliers(base, lm), settings, protocol)
        untreated.append(r["untreated_health"])
        if r["locked"]:
            locked += 1
            if protocol is not None:
                durable_h.append(r["protocol_durable_health"])
                locked_and_durable += int(r["protocol_durable"])
    out: Dict[str, Any] = {
        "samples": n,
        "share_locked": locked / n,
        "untreated_health_quantiles": _quantiles(untreated),
    }
    if protocol is not None:
        out["share_of_locked_with_durable_protocol_response"] = (
            locked_and_durable / locked if locked else None
        )
        out["protocol_durable_health_quantiles_among_locked"] = _quantiles(durable_h) if durable_h else None
    return out


def _quantiles(xs: Sequence[float]) -> Dict[str, float]:
    s = sorted(xs)
    if not s:
        return {}

    def q(p: float) -> float:
        idx = p * (len(s) - 1)
        lo, hi = int(math.floor(idx)), int(math.ceil(idx))
        return s[lo] + (s[hi] - s[lo]) * (idx - lo)

    return {"p05": round(q(0.05), 4), "p25": round(q(0.25), 4), "p50": round(q(0.5), 4),
            "p75": round(q(0.75), 4), "p95": round(q(0.95), 4)}


def load_best_protocol(path: Path = DEFAULT_STATE_PATH) -> Optional[Protocol]:
    state = load_evolution_state(path)
    if not state or not state.get("best_protocol"):
        return None
    return deserialize_protocol(state["best_protocol"])


def run_sensitivity(
    settings: Optional[SensitivitySettings] = None,
    protocol: Optional[Protocol] = None,
    use_best_protocol: bool = True,
) -> Dict[str, Any]:
    settings = settings or SensitivitySettings()
    if protocol is None and use_best_protocol:
        protocol = load_best_protocol()
    base = _subgroup_base_params(settings.subgroup)
    rng = random.Random(settings.seed)

    nominal = evaluate_parameters(base, settings, protocol)
    morris = _morris(base, settings, protocol, rng)
    mc = _monte_carlo(base, settings, protocol, rng)
    return {
        "settings": asdict(settings),
        "protocol": protocol.to_dict() if protocol is not None else None,
        "nominal": {k: round(v, 4) for k, v in nominal.items()},
        "morris": morris,
        "monte_carlo": mc,
        "scope_note": (
            "Only PatientParameters were perturbed. Fixed coupling coefficients and Hill "
            "thresholds in mechanisms.derivatives were held constant."
        ),
    }


def render_sensitivity_markdown(result: Dict[str, Any]) -> str:
    s = result["settings"]
    mc = result["monte_carlo"]
    lines = [
        "# pssdsim parameter sensitivity and robustness",
        "",
        "> The model is **uncalibrated**: its parameters are set by hand, not fitted to data. "
        "This analysis shows how much its results depend on those choices. It is not evidence "
        "about any treatment.",
        "",
        f"- Base subgroup: `{s['subgroup']}`, trigger drug: `{s['trigger']}`, "
        f"exposure {s['exposure_days']:.0f} days, untreated follow-up {s['long_washout_days']:.0f} days",
        f"- Every parameter in `PatientParameters` multiplied by a factor in "
        f"[1/{s['spread']:g}, {s['spread']:g}] (log-uniform)",
        f"- Morris screening: {s['morris_trajectories']} trajectories, {s['morris_levels']} levels; "
        f"Monte Carlo: {mc['samples']} joint samples; seed {s['seed']}",
        f"- {result['scope_note']}",
        "",
        "## Nominal parameters",
        "",
    ]
    for k, v in result["nominal"].items():
        lines.append(f"- `{k}`: {v}")
    lines += [
        "",
        "## Monte Carlo: how robust are the headline behaviours?",
        "",
        f"- Share of parameter samples that stay locked (health < {LOCK_THRESHOLD} after "
        f"{s['long_washout_days']:.0f} untreated days): **{mc['share_locked']:.0%}**",
        f"- Untreated health quantiles: `{mc['untreated_health_quantiles']}`",
    ]
    if "share_of_locked_with_durable_protocol_response" in mc:
        share = mc["share_of_locked_with_durable_protocol_response"]
        lines += [
            f"- Among locked samples, share where the current best evolved protocol still gives a "
            f"durable simulated response (health >= {DURABLE_THRESHOLD}, E <= 0.25, 90 days after stopping): "
            f"**{share:.0%}**" if share is not None else "- No locked samples",
            f"- Durable health quantiles among locked samples: "
            f"`{mc['protocol_durable_health_quantiles_among_locked']}`",
        ]
    for out_key, title in (
        ("untreated_health", "Which parameters decide lock-in (untreated health)"),
        ("protocol_durable_health", "Which parameters decide the protocol's durable health"),
    ):
        if out_key not in result["morris"]:
            continue
        rows = sorted(result["morris"][out_key].items(), key=lambda kv: -kv[1]["mu_star"])
        lines += [
            "",
            f"## Morris screening: {title}",
            "",
            "`mu*` is the mean absolute change in the output for a full-range move of the parameter; "
            "`mu` keeps the sign; a `sigma` comparable to `mu*` means the effect depends on other parameters.",
            "",
            "| Parameter | mu* | mu | sigma |",
            "|---|---|---|---|",
        ]
        for name, st in rows:
            lines.append(f"| `{name}` | {st['mu_star']:.3f} | {st['mu']:+.3f} | {st['sigma']:.3f} |")
    lines += [
        "",
        "## How to read this",
        "",
        "- If lock-in holds only in a narrow band of parameters, the model's central claim "
        "(persistence as a stable stuck state) rests on the parameter choices, not on data.",
        "- Parameters with the largest `mu*` are the ones calibration data must pin down first.",
        "- A protocol that fails across much of parameter space was tuned to the assumed "
        "parameters and should not be read as a robust prediction.",
        "",
    ]
    return "\n".join(lines)


def write_outputs(result: Dict[str, Any], out_dir: Path) -> Tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    jp = out_dir / "sensitivity.json"
    mp = out_dir / "sensitivity.md"
    jp.write_text(json.dumps(result, indent=2, default=float))
    mp.write_text(render_sensitivity_markdown(result))
    return jp, mp
