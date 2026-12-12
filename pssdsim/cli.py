"""Command-line interface for pssdsim."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

from .atlas_sync import DEFAULT_ATLAS_REPO, sync_from_github
from .cohorts import SUBGROUPS, TRIGGER_DRUGS, create_virtual_patient
from .evolution import EvolutionConfig, SelfEvolvingDiscoverer
from .mechanisms import health_index, simulate_trajectory
from .report import evolution_to_dict, render_html_dashboard, render_markdown_report
from .state import (
    deserialize_patient,
    deserialize_protocol,
    detect_novel_findings,
    load_evolution_state,
    render_novelty_markdown,
    save_evolution_state,
)
from .verifier import run_verification_pipeline


def _cmd_verify_workbench(args: argparse.Namespace) -> int:
    bundle = run_verification_pipeline(live_apis=not args.offline)
    sb = bundle["scoreboard"]
    print(f"OpenCure 4-Gate Verification complete ({sb['pipeline_latency_seconds']}s, RDKit {sb['rdkit_version']})")
    print(f"  Citation Gate       : {sb['citation_validity_passed']}/{sb['total_citations']} ({sb['citation_validity_pct']}%)")
    print(f"  Quote-Entailment    : {sb['quote_entailment_passed']}/{sb['total_citations']} ({sb['quote_entailment_pct']}%)")
    print(f"  RDKit Chemistry Gate: {sb['smiles_validity_passed']}/{sb['total_molecules']} ({sb['smiles_validity_pct']}%)")
    print(f"  Evidence-Tier Gate  : {sb['evidence_tier_passed']}/{sb['total_citations']} ({sb['evidence_tier_pct']}%)")
    print(f"  All Gates Green     : {sb['all_gates_green']}")
    return 0 if sb["all_gates_green"] or args.offline else 1


def _cmd_sync_atlas(args: argparse.Namespace) -> int:
    snap = sync_from_github(repo=args.repo)
    print(f"Synced {snap['source_repo']} @ {snap['source_commit_sha'][:10]}")
    print(f"  ChEMBL drugs              : {len(snap['chembl_binding'])}")
    print(f"  Open Targets genes        : {len(snap['open_targets'])}")
    print(f"  Clean FAERS drugs         : {len(snap['faers_clean'])} ({snap['faers_n_clean_reports']:,} clean reports)")
    print(f"  CellGemma neg-ctrl-free   : {len(snap['cellgemma_neg_control_free_hits'])} hits")
    print(f"  Persistence washout genes : {len(snap['persistence_genes'])}")
    return 0


def _cmd_evolve(args: argparse.Namespace) -> int:
    prev_state = None
    seed_pop = None
    extra_adv = None
    effective_seed = args.seed

    if args.state_file:
        state_path = Path(args.state_file)
        prev_state = load_evolution_state(state_path)
        if prev_state is not None:
            seed_pop = [deserialize_protocol(p) for p in prev_state.get("population", [])]
            extra_adv = [deserialize_patient(vp) for vp in prev_state.get("adversarial_patients", [])]
            # Advance RNG seed deterministically per run so every autonomous cycle explores fresh mutations
            effective_seed = args.seed + int(prev_state.get("run_count", 0)) * 97 + 13

    cfg = EvolutionConfig(
        generations=args.generations,
        population_size=args.population,
        n_per_subgroup=args.per_subgroup,
        seed=effective_seed,
    )
    subgroups = args.subgroups.split(",") if args.subgroups else None
    discoverer = SelfEvolvingDiscoverer(cfg)
    result = discoverer.run(
        subgroups=subgroups,
        seed_population=seed_pop,
        extra_adversarial=extra_adv,
    )

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    md_path = out_dir / "report.md"
    json_path = out_dir / "results.json"
    html_path = out_dir / "dashboard.html"

    md_path.write_text(render_markdown_report(result), encoding="utf-8")
    json_path.write_text(json.dumps(evolution_to_dict(result), indent=2), encoding="utf-8")
    html_path.write_text(render_html_dashboard(result), encoding="utf-8")

    if args.state_file:
        state_path = Path(args.state_file)
        novelty = detect_novel_findings(prev_state, result)
        new_state = save_evolution_state(state_path, prev_state, result, result.final_population)
        nov_json = out_dir / "novel_findings.json"
        nov_md = out_dir / "novel_findings.md"
        nov_json.write_text(json.dumps(novelty, indent=2), encoding="utf-8")
        if novelty["has_novel_findings"]:
            nov_md.write_text(render_novelty_markdown(novelty, result, new_state), encoding="utf-8")
        print(
            f"  Persistent state       : run #{new_state['run_count']}, "
            f"cumulative gen {new_state['total_generations']}, "
            f"novel_findings={len(novelty['findings'])}"
        )

    best = result.best_evaluation
    print(f"pssdsim evolutionary discovery complete ({cfg.generations} generations)")
    print(f"  Baseline locked health : {best.mean_baseline_health:.3f}")
    print(f"  Best monotherapy (+90d): {result.monotherapy_benchmarks[0].mean_durable_health:.3f} ({result.monotherapy_benchmarks[0].remission_rate:.0%} remission)")
    print(f"  Best evolved (+90d)    : {best.mean_durable_health:.3f} ({best.remission_rate:.0%} remission, burden={best.burden_score:.3f})")
    print(f"  Outputs written to     : {out_dir.resolve()}")
    return 0


def _cmd_simulate(args: argparse.Namespace) -> int:
    vp = create_virtual_patient(
        patient_id="SIM-01",
        subgroup=args.subgroup,
        trigger_key=args.drug,
        rng=None,
        jitter=0.0,
        exposure_days=args.exposure_days,
        washout_days=args.washout_days,
    )
    extra = simulate_trajectory(
        params=vp.params,
        exposure=None,
        initial_state=vp.locked_state,
        t_start=0.0,
        t_end=120.0,
        dt=1.0,
    )
    print(f"Virtual Patient Simulation: subgroup={args.subgroup}, drug={args.drug}")
    print(f"  Post-washout ({int(args.washout_days)}d) health : {health_index(vp.locked_state):.3f} | state={vp.locked_state.to_dict()}")
    print(f"  Untreated +120d health   : {extra.final_health:.3f} | state={extra.final_state.to_dict()}")
    return 0


def _cmd_sensitivity(args: argparse.Namespace) -> int:
    from .sensitivity import SensitivitySettings, run_sensitivity, write_outputs

    settings = SensitivitySettings(
        subgroup=args.subgroup,
        trigger=args.drug,
        spread=args.spread,
        morris_trajectories=args.trajectories,
        monte_carlo_samples=args.samples,
        seed=args.seed,
    )
    result = run_sensitivity(settings, use_best_protocol=not args.no_protocol)
    jp, mp = write_outputs(result, Path(args.out))
    mc = result["monte_carlo"]
    print(f"Share locked: {mc['share_locked']:.0%}")
    if mc.get("share_of_locked_with_durable_protocol_response") is not None:
        print(f"Share of locked with durable protocol response: {mc['share_of_locked_with_durable_protocol_response']:.0%}")
    print(f"Wrote {jp} and {mp}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pssdsim",
        description="In-silico systems-pharmacology simulator and self-evolving intervention discovery engine (grounded in R0N1N9/pssdatlas).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_sync = sub.add_parser("sync-atlas", help="Refresh empirical data snapshot from R0N1N9/pssdatlas via GitHub API.")
    p_sync.add_argument("--repo", type=str, default=DEFAULT_ATLAS_REPO, help="GitHub owner/repo (default: R0N1N9/pssdatlas)")
    p_sync.set_defaults(func=_cmd_sync_atlas)

    p_ver = sub.add_parser("verify-workbench", help="Run 4-Gate OpenCure verification (PubChem + RDKit + Europe PMC/PubMed).")
    p_ver.add_argument("--offline", action="store_true", help="Run RDKit chemistry gate offline without live PubChem/PubMed API queries")
    p_ver.set_defaults(func=_cmd_verify_workbench)

    p_evo = sub.add_parser("evolve", help="Run the self-evolving protocol discovery engine and export reports.")
    p_evo.add_argument("--generations", type=int, default=20, help="Number of evolutionary generations (default: 20)")
    p_evo.add_argument("--population", type=int, default=26, help="Population size per generation (default: 26)")
    p_evo.add_argument("--per-subgroup", type=int, default=3, help="Benchmark virtual patients per subgroup (default: 3)")
    p_evo.add_argument("--subgroups", type=str, default=None, help=f"Comma-separated subgroups (available: {','.join(SUBGROUPS)})")
    p_evo.add_argument("--seed", type=int, default=42, help="Base random seed (default: 42)")
    p_evo.add_argument("--state-file", type=str, default=None, help="Optional JSON path to persist/resume continuous evolution & detect novel findings")
    p_evo.add_argument("--out", type=str, default="outputs", help="Output directory for report.md, results.json, dashboard.html")
    p_evo.set_defaults(func=_cmd_evolve)

    p_sim = sub.add_parser("simulate", help="Simulate a single virtual patient through drug exposure and untreated washout.")
    p_sim.add_argument("--drug", type=str, default="ssri_paroxetine", choices=sorted(TRIGGER_DRUGS))
    p_sim.add_argument("--subgroup", type=str, default="mixed_severe", choices=sorted(list(SUBGROUPS) + ["resilient_control"]))
    p_sim.add_argument("--exposure-days", type=float, default=90.0)
    p_sim.add_argument("--washout-days", type=float, default=90.0)
    p_sim.set_defaults(func=_cmd_simulate)

    p_sens = sub.add_parser("sensitivity", help="Parameter sensitivity (Morris) and robustness (Monte Carlo) of lock-in and the best evolved protocol.")
    p_sens.add_argument("--drug", type=str, default="olanzapine", choices=sorted(TRIGGER_DRUGS))
    p_sens.add_argument("--subgroup", type=str, default="mixed_severe", choices=sorted(list(SUBGROUPS) + ["resilient_control"]))
    p_sens.add_argument("--spread", type=float, default=2.0, help="Multipliers range over [1/spread, spread] (default: 2)")
    p_sens.add_argument("--trajectories", type=int, default=20, help="Morris trajectories (default: 20)")
    p_sens.add_argument("--samples", type=int, default=300, help="Monte Carlo samples (default: 300)")
    p_sens.add_argument("--seed", type=int, default=7)
    p_sens.add_argument("--no-protocol", action="store_true", help="Skip evaluating the best evolved protocol")
    p_sens.add_argument("--out", type=str, default="docs/sensitivity", help="Output directory")
    p_sens.set_defaults(func=_cmd_sensitivity)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))
