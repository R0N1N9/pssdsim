"""The three questions the dashboard answers, computed from the model.

1. ``fit_population`` / ``drug_risks``: how common would getting stuck be, per drug?
   One number is fitted (the population's typical feedback gain) to one published
   incidence estimate. Everything else follows from receptor binding.
2. ``reality_check``: does the model's drug ranking agree with FAERS, which the
   model never saw?
3. ``treatment_robustness``: which treatment combinations give lasting recovery,
   and in what share of plausible versions of the model? Every constant is
   perturbed, because none of them is measured.
"""

from __future__ import annotations

from dataclasses import replace
import itertools
import math
import random
from typing import Dict, List, Optional, Sequence, Tuple

from .atlas_sync import load_atlas_snapshot
from .cohorts import (
    DEFAULT_POPULATION,
    DRUG_CLASSES,
    SSRIS,
    Population,
    _tail,
    available_drugs,
    make_trigger_drug,
    receptor_engagement,
    sample_vulnerabilities,
    stuck_patients,
    tipping_gain,
)
from .interventions import TARGET_IDS, treat
from .mechanisms import DEFAULT_CONSTANTS, PERTURBABLE, Model

# Calibration target. Ben-Sheetrit et al., Ann Gen Psychiatry 2023, estimated about
# 1 in 216 (0.46%) for persistent erectile dysfunction after serotonergic
# antidepressants. It is one retrospective estimate for one symptom; the true
# incidence of PSSD is unknown.
INCIDENCE_TARGET = 0.0046
REFERENCE_DAYS = 180.0

# Scale of the drug push. Not identifiable from one incidence figure, so it is a
# stated assumption: chosen so that a standard dose sits on the rising part of the
# dose-response curve (doubling the dose still raises risk). reality_check reports
# how its conclusion changes across other values.
DRUG_SCALE = 0.35
DRUG_SCALE_RANGE: Tuple[float, ...] = (0.25, 0.30, 0.35, 0.45, 0.60)

PERTURB_SIGMA = 0.30  # each constant is multiplied by exp(N(0, 0.30)): roughly +/-35%
MARGIN_RANGE = (1.10, 1.80)  # how far past their tipping point the test patients sit


def base_model(drug_scale: float = DRUG_SCALE) -> Model:
    return Model({"drug_scale": drug_scale})


def tipping_table(
    drugs: Sequence[str], model: Model, days: float = REFERENCE_DAYS, dose: float = 1.0,
    n_people: int = 24, seed: int = 7,
) -> Dict[str, List[float]]:
    """For each drug, the tipping gain of each sampled person."""
    people = sample_vulnerabilities(n_people, seed)
    return {
        d: [tipping_gain(make_trigger_drug(d, end_day=days, dose_intensity=dose, model=model), v, model) for v in people]
        for d in drugs
    }


def _risk(gains: Sequence[float], pop: Population) -> float:
    return sum(_tail(g, pop) for g in gains) / len(gains)


def fit_population(model: Model, table: Optional[Dict[str, List[float]]] = None) -> Population:
    """Fit the population's median feedback gain so mean SSRI risk hits the target."""
    ssris = [d for d in SSRIS if d in available_drugs()]
    table = table or tipping_table(ssris, model)
    lo, hi = 0.02, 3.0
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        pop = replace(DEFAULT_POPULATION, gain_median=mid)
        mean_risk = sum(_risk(table[d], pop) for d in ssris) / len(ssris)
        if mean_risk > INCIDENCE_TARGET:
            hi = mid
        else:
            lo = mid
    return replace(DEFAULT_POPULATION, gain_median=round(math.sqrt(lo * hi), 4))


def drug_risks(model: Model, pop: Population, table: Optional[Dict[str, List[float]]] = None) -> List[Dict[str, object]]:
    """Predicted share of people left stuck after 180 days at a standard dose, per drug."""
    drugs = available_drugs()
    table = table or tipping_table(drugs, model)
    rows = [
        {
            "drug": d,
            "drug_class": DRUG_CLASSES.get(d, "Other"),
            "risk": _risk(table[d], pop),
            "engagement": {k: round(v, 3) for k, v in receptor_engagement(d).items()},
        }
        for d in drugs
    ]
    rows.sort(key=lambda r: -r["risk"])
    return rows


# ---------------------------------------------------------------------------
# Reality check against held-out FAERS
# ---------------------------------------------------------------------------
def _ranks(xs: Sequence[float]) -> List[float]:
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def spearman(xs: Sequence[float], ys: Sequence[float]) -> Optional[float]:
    if len(xs) < 3:
        return None
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    if sxx == 0 or syy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(rx, ry)) / math.sqrt(sxx * syy)


def faers_rows() -> List[Dict[str, object]]:
    """Held-out FAERS genital-numbness reporting signal per drug (primary-suspect ROR)."""
    snap = load_atlas_snapshot()
    with_binding = set(snap.get("chembl_binding", {}))
    out = []
    for r in snap.get("faers_stratified", []):
        ror = r.get("primary_suspect_ror")
        out.append({
            "drug": r["drug"],
            "group": r.get("group", ""),
            "cases": int(r.get("primary_suspect_a") or 0),
            "ror": float(ror) if ror else None,
            "ror_lo": r.get("primary_suspect_lo"),
            "ror_hi": r.get("primary_suspect_hi"),
            "signal": bool(r.get("primary_suspect_signal")),
            "has_binding": r["drug"] in with_binding,
        })
    return out


def reality_check(risks: List[Dict[str, object]]) -> Dict[str, object]:
    """Compare predicted risk with the FAERS signal the model never saw."""
    by_drug = {r["drug"]: r["risk"] for r in risks}
    rows = []
    for f in faers_rows():
        f = dict(f)
        f["predicted_risk"] = by_drug.get(f["drug"]) if f["has_binding"] else None
        rows.append(f)
    usable = [r for r in rows if r["predicted_risk"] is not None and r["ror"] is not None]
    rho = spearman([r["predicted_risk"] for r in usable], [r["ror"] for r in usable])

    # Does the answer depend on the assumed push scale?
    names = [r["drug"] for r in usable]
    by_scale = []
    for s in DRUG_SCALE_RANGE:
        m = base_model(s)
        table = tipping_table(sorted(set(names) | set(SSRIS) & set(available_drugs())), m)
        pop = fit_population(m, table)
        pred = [_risk(table[d], pop) for d in names]
        by_scale.append({"drug_scale": s, "rho": spearman(pred, [r["ror"] for r in usable])})

    return {
        "rows": rows,
        "n_compared": len(usable),
        "spearman_rho": rho,
        "by_drug_scale": by_scale,
        "faers_date": load_atlas_snapshot().get("faers_date"),
        "n_reports": load_atlas_snapshot().get("faers_n_clean_reports"),
    }


# ---------------------------------------------------------------------------
# Treatment robustness
# ---------------------------------------------------------------------------
def sample_variants(n: int, seed: int = 11, sigma: float = PERTURB_SIGMA) -> List[Dict[str, float]]:
    """n versions of the model. The first is the unperturbed default."""
    rng = random.Random(seed)
    out: List[Dict[str, float]] = [{"drug_scale": DRUG_SCALE, "_margin": 1.25}]
    while len(out) < n:
        mult = {name: round(math.exp(rng.gauss(0.0, sigma)), 4) for name in PERTURBABLE}
        mult["drug_scale"] = DRUG_SCALE
        mult["_margin"] = round(rng.uniform(*MARGIN_RANGE), 3)
        out.append(mult)
    return out[:n]


def all_strategies(max_size: int = len(TARGET_IDS)) -> List[Tuple[str, ...]]:
    out: List[Tuple[str, ...]] = []
    for k in range(1, max_size + 1):
        out.extend(itertools.combinations(TARGET_IDS, k))
    return out


def strategy_key(target_ids: Sequence[str]) -> str:
    """Bitmask over TARGET_IDS, as a decimal string."""
    return str(sum(1 << TARGET_IDS.index(t) for t in target_ids))


def treatment_robustness(n_variants: int = 100, seed: int = 11, max_size: int = len(TARGET_IDS)) -> Dict[str, object]:
    """Try every combination of targets on stuck patients in every model variant.

    Returns, per strategy, the share of (variant, patient) cases with lasting
    recovery, with relapse after improvement, and with no response.
    """
    variants = sample_variants(n_variants, seed)
    strategies = all_strategies(max_size)
    counts = {strategy_key(s): [0, 0, 0] for s in strategies}  # lasting, relapsed, none
    stagger_counts = [0, 0]  # lasting when all at once / staggered, full combination
    cases: List[Dict[str, object]] = []
    no_stuck_state = 0

    for vi, mult in enumerate(variants):
        model = Model({k: v for k, v in mult.items() if not k.startswith("_")})
        patients = stuck_patients(model, margin=mult["_margin"])
        if not patients:
            no_stuck_state += 1
            continue
        for p in patients:
            cases.append({
                "variant": vi,
                "archetype": p.patient_id,
                "params": [round(x, 4) for x in p.params.as_tuple()],
                "state": [round(x, 4) for x in p.stuck_state],
            })
            for s in strategies:
                o = treat(p.params, p.stuck_state, s, model=model)["outcome"]
                counts[strategy_key(s)][("lasting", "relapsed", "none").index(o)] += 1
            core = ("gut_ppara_butyrate", "neurosteroid_mod", "htr2c_antagonist", "plasticity_reset")
            stagger_counts[0] += treat(p.params, p.stuck_state, core, False, model)["outcome"] == "lasting"
            stagger_counts[1] += treat(p.params, p.stuck_state, core, True, model)["outcome"] == "lasting"

    n_cases = max(1, len(cases))
    strategies_out = {
        k: {"lasting": c[0] / n_cases, "relapsed": c[1] / n_cases, "none": c[2] / n_cases}
        for k, c in counts.items()
    }

    by_size = []
    for k in range(1, max_size + 1):
        group = [(strategies_out[strategy_key(s)]["lasting"], s) for s in strategies if len(s) == k]
        best = max(group)
        by_size.append({
            "size": k,
            "best": best[0],
            "best_targets": list(best[1]),
            "median": sorted(g[0] for g in group)[len(group) // 2],
            "worst": min(group)[0],
        })

    # How much does adding each target raise lasting recovery, averaged over all
    # combinations that do not already include it?
    contribution = {}
    for t in TARGET_IDS:
        bit = 1 << TARGET_IDS.index(t)
        gains = [
            strategies_out[str(int(k) | bit)]["lasting"] - v["lasting"]
            for k, v in strategies_out.items()
            if not int(k) & bit and str(int(k) | bit) in strategies_out
        ]
        contribution[t] = sum(gains) / len(gains) if gains else 0.0

    return {
        "n_variants": len(variants),
        "n_variants_without_stuck_state": no_stuck_state,
        "n_cases": len(cases),
        "perturb_sigma": PERTURB_SIGMA,
        "variants": variants,
        "cases": cases,
        "strategies": strategies_out,
        "by_size": by_size,
        "contribution": contribution,
        "stagger": {
            "targets": ["gut_ppara_butyrate", "neurosteroid_mod", "htr2c_antagonist", "plasticity_reset"],
            "together": stagger_counts[0] / n_cases,
            "staggered": stagger_counts[1] / n_cases,
        },
    }


def run_all(n_variants: int = 100, seed: int = 11) -> Dict[str, object]:
    """Everything the dashboard and report need."""
    model = base_model()
    table = tipping_table(available_drugs(), model)
    pop = fit_population(model, table)
    risks = drug_risks(model, pop, table)
    return {
        "population": {"gain_median": pop.gain_median, "gain_sigma": pop.gain_sigma,
                       "vulnerability_sigma": pop.vulnerability_sigma},
        "incidence_target": INCIDENCE_TARGET,
        "reference_days": REFERENCE_DAYS,
        "drug_scale": DRUG_SCALE,
        "drug_risks": risks,
        "reality_check": reality_check(risks),
        "robustness": treatment_robustness(n_variants, seed),
        "constants": dict(DEFAULT_CONSTANTS),
    }
