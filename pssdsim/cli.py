"""Command-line interface for pssdsim."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List, Optional

from .analysis import base_model, fit_population, run_all
from .atlas_sync import DEFAULT_ATLAS_REPO, sync_from_github
from .cohorts import TRIGGER_DRUGS, make_trigger_drug, person, _tail
from .mechanisms import simulate_trajectory
from .report import page_data, render_html_dashboard, render_markdown_report, render_workbench_page
from .verifier import load_verified_workbench, run_verification_pipeline


def _cmd_sync_atlas(args: argparse.Namespace) -> int:
    snap = sync_from_github(repo=args.repo)
    print(f"Synced {snap['source_repo']} @ {snap['source_commit_sha'][:10]}")
    print(f"  ChEMBL drugs : {len(snap['chembl_binding'])}")
    print(f"  FAERS rows   : {len(snap['faers_stratified'])} ({snap['faers_n_clean_reports']:,} clean reports)")
    return 0


def _cmd_build(args: argparse.Namespace) -> int:
    results = run_all(n_variants=args.variants, seed=args.seed)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "index.html").write_text(render_html_dashboard(results), encoding="utf-8")
    (out / "report.md").write_text(render_markdown_report(results), encoding="utf-8")
    (out / "workbench.html").write_text(render_workbench_page(load_verified_workbench()), encoding="utf-8")
    if args.json:
        (out / "results.json").write_text(json.dumps(page_data(results), indent=1), encoding="utf-8")
    rc, rb = results["reality_check"], results["robustness"]
    rho = rc["spearman_rho"]
    print(f"Fitted population median gain : {results['population']['gain_median']}")
    print(f"FAERS rank correlation        : {rho:+.2f} over {rc['n_compared']} drugs" if rho is not None else "FAERS: too few drugs")
    for row in rb["by_size"][:4]:
        print(f"Best {row['size']}-target combination   : lasting recovery in {100 * row['best']:.0f}% of cases")
    print(f"Wrote {out / 'index.html'} and {out / 'report.md'}")
    return 0


def _cmd_verify_workbench(args: argparse.Namespace) -> int:
    """Re-check every paper and structure on the evidence page."""
    bundle = run_verification_pipeline(live_apis=not args.offline)
    sb = bundle["scoreboard"]
    print(f"Papers found           : {sb['citation_validity_passed']}/{sb['total_citations']}")
    print(f"Quotes found verbatim  : {sb['quote_entailment_passed']}/{sb['total_citations']}")
    print(f"Structures parsed      : {sb['smiles_validity_passed']}/{sb['total_molecules']} (RDKit {sb['rdkit_version']})")
    print(f"Evidence kind labelled : {sb['evidence_tier_passed']}/{sb['total_citations']}")
    return 0 if sb["all_gates_green"] or args.offline else 1


def _cmd_simulate(args: argparse.Namespace) -> int:
    model = base_model()
    pop = fit_population(model)
    exposure = make_trigger_drug(args.drug, end_day=args.days, dose_intensity=args.dose, model=model)
    sim = simulate_trajectory(person(args.gain), exposure, t_end=args.days + 180.0, model=model)
    share = 100 * (1 - _tail(args.gain, pop))
    print(f"{args.drug}, {args.days:.0f} days, dose x{args.dose}; feedback gain {args.gain} "
          f"(more susceptible than {share:.1f}% of the virtual population)")
    print(f"  health at end of drug : {sim.health_at(args.days):.2f}")
    print(f"  health 180 days later : {sim.final_health:.2f}  {sim.final_state.to_dict()}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pssdsim",
        description="Explorer for the 'stuck switch' hypothesis of persistent post-drug syndromes. Not medical advice.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_sync = sub.add_parser("sync-atlas", help="Refresh the data snapshot from R0N1N9/pssdatlas.")
    p_sync.add_argument("--repo", default=DEFAULT_ATLAS_REPO)
    p_sync.set_defaults(func=_cmd_sync_atlas)

    p_build = sub.add_parser("build", help="Run every analysis and write the dashboard and report.")
    p_build.add_argument("--variants", type=int, default=100, help="Perturbed model versions for robustness (default 100)")
    p_build.add_argument("--seed", type=int, default=11)
    p_build.add_argument("--out", default="docs")
    p_build.add_argument("--json", action="store_true", help="Also write results.json")
    p_build.set_defaults(func=_cmd_build)

    p_ver = sub.add_parser("verify-workbench", help="Re-check the evidence page's papers (Europe PMC) and structures (PubChem, RDKit).")
    p_ver.add_argument("--offline", action="store_true", help="Skip live PubChem / Europe PMC lookups")
    p_ver.set_defaults(func=_cmd_verify_workbench)

    p_sim = sub.add_parser("simulate", help="Simulate one virtual person through a drug and 180 days after.")
    p_sim.add_argument("--drug", default="paroxetine", choices=sorted(TRIGGER_DRUGS))
    p_sim.add_argument("--days", type=float, default=180.0)
    p_sim.add_argument("--dose", type=float, default=1.0)
    p_sim.add_argument("--gain", type=float, default=1.0, help="Feedback gain of the person (typical is about 0.42)")
    p_sim.set_defaults(func=_cmd_simulate)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))
