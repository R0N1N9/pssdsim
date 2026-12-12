"""Unit tests for pssdsim dynamical system, bistability, evolution, and reporting."""

import json
import tempfile
import unittest
from pathlib import Path

from pssdsim.atlas_sync import load_atlas_snapshot
from pssdsim.cli import main as cli_main
from pssdsim.cohorts import TRIGGER_DRUGS, create_virtual_patient, make_trigger_drug
from pssdsim.evolution import EvolutionConfig, SelfEvolvingDiscoverer
from pssdsim.interventions import open_targets_leads_for_intervention
from pssdsim.mechanisms import (
    PatientParameters,
    PatientState,
    derivatives,
    health_index,
    simulate_trajectory,
)
from pssdsim.report import evolution_to_dict, render_html_dashboard, render_markdown_report


class TestMechanismsAndBistability(unittest.TestCase):
    def test_atlas_snapshot_and_empirical_drug_profiles(self):
        snap = load_atlas_snapshot()
        self.assertGreaterEqual(len(snap.get("chembl_binding", {})), 20)
        self.assertGreaterEqual(len(snap.get("open_targets", {})), 35)
        self.assertGreaterEqual(len(snap.get("cellgemma_neg_control_free_hits", [])), 8)
        for key in TRIGGER_DRUGS:
            ex = make_trigger_drug(key)
            self.assertGreater(ex.suppress_N, 0.0)
            self.assertGreater(ex.withdrawal_C_spike, 0.0)
        ot = open_targets_leads_for_intervention("htr2c_antagonist")
        self.assertIn("HTR2C", ot["matched_open_targets_genes"])

    def test_healthy_fixed_point_is_exact(self):
        state = PatientState()
        params = PatientParameters(feedback_gain=1.25)
        d = derivatives(0.0, state.as_tuple(), params)
        for val in d:
            self.assertAlmostEqual(val, 0.0, places=9)
        self.assertAlmostEqual(health_index(state), 1.0, places=9)

    def test_resilient_patient_recovers_after_washout(self):
        vp = create_virtual_patient("R1", "resilient_control", "ssri_paroxetine", rng=None, jitter=0.0)
        self.assertGreater(health_index(vp.locked_state), 0.90)
        sim = simulate_trajectory(vp.params, initial_state=vp.locked_state, t_start=0.0, t_end=90.0)
        self.assertGreater(sim.final_health, 0.98)

    def test_susceptible_subgroups_lock_into_persistent_attractor(self):
        for sg, trig in [
            ("neurosteroid_gut", "finasteride"),
            ("peripheral_sensory", "ssri_sertraline"),
            ("autonomic_htr2c", "olanzapine"),
            ("mixed_severe", "ssri_paroxetine"),
        ]:
            vp = create_virtual_patient("S1", sg, trig, rng=None, jitter=0.0)
            h_lock = health_index(vp.locked_state)
            self.assertLess(h_lock, 0.45, f"{sg} should lock into pathological attractor")
            # Confirm stability 120 days later with zero drug
            sim = simulate_trajectory(vp.params, initial_state=vp.locked_state, t_start=0.0, t_end=120.0)
            self.assertLess(abs(sim.final_health - h_lock), 0.05)


class TestEvolutionAndReporting(unittest.TestCase):
    def test_self_evolving_discovery_outperforms_monotherapy(self):
        cfg = EvolutionConfig(
            generations=10,
            population_size=18,
            n_per_subgroup=1,
            coevolution_interval=5,
            max_adversarial_patients=2,
            seed=42,
        )
        res = SelfEvolvingDiscoverer(cfg).run()
        best = res.best_evaluation
        best_mono = res.monotherapy_benchmarks[0]

        # Co-evolutionary cohort grew with adversarial stress-test patients
        self.assertGreater(len(res.active_cohort), len(res.benchmark_cohort))
        # Evolved protocol achieves substantially higher durable health than any monotherapy
        self.assertGreater(best.mean_durable_health, best_mono.mean_durable_health + 0.30)
        self.assertGreaterEqual(best.remission_rate, 0.75)

        # Report renderers produce valid outputs
        md = render_markdown_report(res)
        self.assertIn("Best Evolved Multi-Phase Protocol", md)
        html = render_html_dashboard(res)
        self.assertIn("pssdsim — Self-Evolving Mechanistic Attractor Simulator", html)
        data = evolution_to_dict(res)
        self.assertEqual(len(data["history"]), cfg.generations)

    def test_cli_evolve_and_simulate(self):
        with tempfile.TemporaryDirectory() as tmp:
            rc1 = cli_main(["simulate", "--drug", "finasteride", "--subgroup", "neurosteroid_gut"])
            self.assertEqual(rc1, 0)
            state_file = str(Path(tmp) / "evolution_state.json")
            # Run 1: initializes persistent state
            rc2 = cli_main([
                "evolve",
                "--generations", "4",
                "--population", "10",
                "--per-subgroup", "1",
                "--state-file", state_file,
                "--out", tmp,
            ])
            self.assertEqual(rc2, 0)
            self.assertTrue((Path(tmp) / "report.md").exists())
            self.assertTrue((Path(tmp) / "dashboard.html").exists())
            self.assertTrue(Path(state_file).exists())
            st1 = json.loads(Path(state_file).read_text(encoding="utf-8"))
            self.assertEqual(st1["run_count"], 1)
            self.assertEqual(st1["total_generations"], 4)

            # Simulate a prior atlas SHA change to verify novelty detection triggers cleanly
            st1["atlas_commit_sha"] = "0000000000"
            Path(state_file).write_text(json.dumps(st1), encoding="utf-8")

            # Run 2: resumes from state_file and detects novel finding
            rc3 = cli_main([
                "evolve",
                "--generations", "3",
                "--population", "10",
                "--per-subgroup", "1",
                "--state-file", state_file,
                "--out", tmp,
            ])
            self.assertEqual(rc3, 0)
            st2 = json.loads(Path(state_file).read_text(encoding="utf-8"))
            self.assertEqual(st2["run_count"], 2)
            self.assertEqual(st2["total_generations"], 7)
            nov = json.loads((Path(tmp) / "novel_findings.json").read_text(encoding="utf-8"))
            self.assertTrue(nov["has_novel_findings"])
            self.assertTrue((Path(tmp) / "novel_findings.md").exists())

    def test_repurposing_and_synergy_modules(self):
        from pssdsim.cohorts import build_cohort
        from pssdsim.repurposing import all_translational_leads, SUBGROUP_BIOMARKERS
        from pssdsim.synergy import compute_pairwise_synergy_matrix, discover_subgroup_precision_protocols

        leads = all_translational_leads()
        self.assertEqual(len(leads), 8)
        self.assertEqual(len(SUBGROUP_BIOMARKERS), 4)

        cohort = build_cohort(n_per_subgroup=1, seed=42)
        syn = compute_pairwise_synergy_matrix(cohort)
        self.assertEqual(len(syn["intervention_ids"]), 8)
        self.assertGreaterEqual(len(syn["top_synergistic_pairs"]), 5)

        prec = discover_subgroup_precision_protocols(seed=42, generations=4, population_size=10)
        self.assertEqual(len(prec), 4)
        for sg, info in prec.items():
            self.assertGreater(len(info["stage_b_tests"]), 0)
            self.assertIn("protocol", info)

    def test_opencure_chemistry_and_4gate_verifier(self):
        from pssdsim.chemistry import HAS_RDKIT, verify_all_candidates
        from pssdsim.verifier import load_verified_workbench

        if HAS_RDKIT:
            mols = verify_all_candidates(live_pubchem=False)
            self.assertEqual(len(mols), 12)
            for m in mols:
                self.assertTrue(m["chemistry_gate_passed"])
                self.assertIn("<svg", m["svg_2d"])
                self.assertIn("$$$$", m["sdf_block"])
                self.assertGreaterEqual(m["cns_mpo"], 0.0)
                self.assertLessEqual(m["cns_mpo"], 6.0)

        wb = load_verified_workbench()
        self.assertTrue(wb["scoreboard"]["all_gates_green"])
        self.assertEqual(wb["scoreboard"]["smiles_validity_pct"], 100.0)
        self.assertEqual(wb["scoreboard"]["citation_validity_pct"], 100.0)
        self.assertEqual(wb["scoreboard"]["quote_entailment_pct"], 100.0)
        self.assertIn("@article{pmid", wb["bibtex"])
        self.assertIn("$$$$", wb["sdf"])


if __name__ == "__main__":
    unittest.main()
