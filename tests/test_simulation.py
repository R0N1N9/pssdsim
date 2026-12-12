"""Tests for the model, the population layer, the analyses and the page build."""

import json
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from pssdsim.analysis import (
    INCIDENCE_TARGET,
    base_model,
    drug_risks,
    fit_population,
    reality_check,
    spearman,
    tipping_table,
    treatment_robustness,
)
from pssdsim.cli import main as cli_main
from pssdsim.cohorts import (
    SSRIS,
    STUCK_HEALTH,
    make_trigger_drug,
    outcome_health,
    person,
    stuck_patients,
    tipping_gain,
)
from pssdsim.interventions import TARGET_IDS, treat
from pssdsim.mechanisms import (
    DEFAULT_CONSTANTS,
    HEALTHY,
    Model,
    PatientParameters,
    derivatives,
    health_of,
    simulate_final,
)
from pssdsim.report import page_data, render_html_dashboard, render_markdown_report

ROOT = Path(__file__).resolve().parent.parent
MODEL = base_model()


class TestModel(unittest.TestCase):
    def test_healthy_state_is_a_fixed_point(self):
        for d in derivatives(0.0, HEALTHY, PatientParameters(feedback_gain=2.0), model=MODEL):
            self.assertAlmostEqual(d, 0.0, places=12)
        self.assertAlmostEqual(health_of(HEALTHY), 1.0)

    def test_drug_with_no_mapped_binding_does_nothing(self):
        ex = make_trigger_drug("bupropion", end_day=365, model=MODEL)
        self.assertEqual(sum(ex.push_tuple()), 0.0)
        self.assertTrue(math.isinf(tipping_gain(ex, model=MODEL)))

    def test_typical_person_recovers_and_susceptible_person_sticks(self):
        ex = make_trigger_drug("paroxetine", end_day=180, model=MODEL)
        self.assertGreater(outcome_health(person(0.42), ex, MODEL), 0.95)
        self.assertLess(outcome_health(person(1.3), ex, MODEL), STUCK_HEALTH)

    def test_stuck_state_persists_without_the_drug(self):
        ex = make_trigger_drug("paroxetine", end_day=180, model=MODEL)
        p = person(1.3)
        y, _ = simulate_final(p, ex, None, HEALTHY, 360, 2.0, MODEL)
        later, _ = simulate_final(p, None, None, y, 720, 2.0, MODEL)
        self.assertLess(health_of(later), STUCK_HEALTH)

    def test_risk_rises_with_dose_and_duration(self):
        def g(days, dose):
            return tipping_gain(make_trigger_drug("paroxetine", end_day=days, dose_intensity=dose, model=MODEL), model=MODEL)
        self.assertGreater(g(14, 1.0), g(180, 1.0))   # shorter course: only more susceptible people tip
        self.assertGreater(g(180, 0.5), g(180, 1.0))  # lower dose: same

    def test_drugs_differ(self):
        gains = {d: tipping_gain(make_trigger_drug(d, end_day=180, model=MODEL), model=MODEL)
                 for d in ("paroxetine", "finasteride", "mirtazapine", "quetiapine")}
        self.assertGreater(len({round(v, 2) for v in gains.values()}), 2)


class TestAnalysis(unittest.TestCase):
    def test_population_fit_hits_incidence_target(self):
        table = tipping_table(list(SSRIS), MODEL, n_people=8)
        pop = fit_population(MODEL, table)
        from pssdsim.analysis import _risk
        mean = sum(_risk(table[d], pop) for d in SSRIS) / len(SSRIS)
        self.assertAlmostEqual(mean, INCIDENCE_TARGET, delta=INCIDENCE_TARGET * 0.05)

    def test_spearman(self):
        self.assertAlmostEqual(spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertAlmostEqual(spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)

    def test_faers_is_held_out(self):
        # No model constant or drug push may depend on FAERS.
        import inspect
        import pssdsim.cohorts as cohorts
        self.assertNotIn("faers", inspect.getsource(cohorts.make_trigger_drug).lower())
        self.assertNotIn("faers", inspect.getsource(cohorts.receptor_engagement).lower())

    def test_treatment_on_stuck_patients(self):
        patients = stuck_patients(MODEL)
        self.assertEqual(len(patients), 4)
        for p in patients:
            self.assertEqual(treat(p.params, p.stuck_state, (), model=MODEL)["outcome"], "none")
            self.assertEqual(treat(p.params, p.stuck_state, TARGET_IDS, model=MODEL)["outcome"], "lasting")

    def test_robustness_and_page_build(self):
        rb = treatment_robustness(n_variants=2, max_size=8)
        self.assertEqual(len(rb["strategies"]), 255)
        for v in rb["strategies"].values():
            self.assertAlmostEqual(v["lasting"] + v["relapsed"] + v["none"], 1.0, places=9)
        # treating every system is at least as good as the best single one
        self.assertGreaterEqual(rb["by_size"][-1]["best"], rb["by_size"][0]["best"])

        table = tipping_table(sorted(json.loads((ROOT / "pssdsim/data/atlas_snapshot.json").read_text())["chembl_binding"]), MODEL, n_people=4)
        pop = fit_population(MODEL, {d: table[d] for d in SSRIS})
        risks = drug_risks(MODEL, pop, table)
        results = {
            "population": {"gain_median": pop.gain_median, "gain_sigma": pop.gain_sigma, "vulnerability_sigma": pop.vulnerability_sigma},
            "incidence_target": INCIDENCE_TARGET, "reference_days": 180.0, "drug_scale": 0.35,
            "drug_risks": risks,
            "reality_check": {"rows": [], "n_compared": 0, "spearman_rho": None, "by_drug_scale": [], "faers_date": "", "n_reports": 0},
            "robustness": rb, "constants": dict(DEFAULT_CONSTANTS),
        }
        html = render_html_dashboard(results)
        self.assertIn("Why might symptoms stay", html)
        self.assertNotIn("__DATA_JSON__", html)
        self.assertNotIn("/*__MODEL_JS__*/", html)
        self.assertIn("pssdsim report", render_markdown_report(results))
        json.dumps(page_data(results))

    def test_cli_simulate(self):
        self.assertEqual(cli_main(["simulate", "--drug", "finasteride", "--gain", "1.1"]), 0)


class TestEvidencePage(unittest.TestCase):
    def test_cached_workbench_passes_its_checks_and_renders(self):
        from pssdsim.report import render_workbench_page, workbench_data
        from pssdsim.verifier import load_verified_workbench

        wb = load_verified_workbench()
        self.assertTrue(wb["scoreboard"]["all_gates_green"])
        data = workbench_data(wb)
        self.assertEqual(sum(len(i["molecules"]) for i in data["ideas"]), wb["scoreboard"]["total_molecules"])
        self.assertEqual(sum(len(i["citations"]) for i in data["ideas"]), wb["scoreboard"]["total_citations"])
        for idea in data["ideas"]:
            for m in idea["molecules"]:
                self.assertTrue(m["svg"].startswith("<svg"))
                self.assertNotIn("<script", m["svg"].lower())
        html = render_workbench_page(wb)
        self.assertIn("What does the published evidence say?", html)
        self.assertNotIn("__DATA_JSON__", html)

    def test_structures_recompute_when_rdkit_is_installed(self):
        from pssdsim.chemistry import HAS_RDKIT, verify_all_candidates

        if not HAS_RDKIT:
            self.skipTest("rdkit is not installed")
        mols = verify_all_candidates(live_pubchem=False)
        self.assertEqual(len(mols), 12)
        for m in mols:
            self.assertTrue(m["chemistry_gate_passed"])
            self.assertTrue(0.0 <= m["cns_mpo"] <= 6.0)


@unittest.skipUnless(shutil.which("node"), "node is not installed")
class TestBrowserModelMatchesPython(unittest.TestCase):
    """The page runs a JavaScript port of the model; it must agree with the reference."""

    def test_trajectories_and_treatment_agree(self):
        mult = {"drug_scale": 0.35, "N_I": 1.2, "k_clear_E": 0.8, "iv_neurosteroid_mod": 1.3, "d_C_sert": 0.9}
        model = Model(mult)
        vuln = (1.1, 0.9, 1.2, 1.0, 1.3, 0.8, 1.15)
        p = person(1.25, vuln)
        ex = make_trigger_drug("sertraline", end_day=120, dose_intensity=1.5, model=model)
        final, _ = simulate_final(p, ex, None, HEALTHY, 300, 2.0, model)
        targets = ("neurosteroid_mod", "plasticity_reset")
        t = treat(p, final, targets, model=model)
        gain = tipping_gain(ex, vuln, model)

        from pssdsim.cohorts import PUSH_TERMS, receptor_engagement
        from pssdsim.interventions import TARGETS
        script = """
        const M = require(process.argv[2]);
        const a = JSON.parse(process.argv[3]);
        const m = M.makeModel(a.constants, a.mult);
        const ex = M.makeExposure(a.engagement, a.push_terms, m, 120, 1.5, 0);
        const fin = M.simulate(a.p, ex, null, M.HEALTHY, 300, 2, m, false).final;
        const t = M.treat(a.p, fin, a.targets, m, null, false);
        console.log(JSON.stringify({final: fin, after: t.after, on: t.on, outcome: t.outcome,
          gain: M.tippingGain(ex, a.p.slice(1), m)}));
        """
        args = {
            "constants": DEFAULT_CONSTANTS, "mult": mult, "p": list(p.as_tuple()),
            "engagement": receptor_engagement("sertraline"),
            "push_terms": {k: [list(x) for x in v] for k, v in PUSH_TERMS.items()},
            "targets": [{"id": i, "effect": list(TARGETS[i].effect)} for i in targets],
        }
        with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as fh:
            fh.write(script)
        out = subprocess.run(
            ["node", fh.name, str(ROOT / "pssdsim/web/model.js"), json.dumps(args)],
            capture_output=True, text=True, check=True,
        )
        js = json.loads(out.stdout)
        for a, b in zip(final, js["final"]):
            self.assertAlmostEqual(a, b, places=9)
        self.assertAlmostEqual(t["after"], js["after"], places=9)
        self.assertAlmostEqual(t["on_treatment"], js["on"], places=9)
        self.assertEqual(t["outcome"], js["outcome"])
        self.assertAlmostEqual(gain, js["gain"], places=9)


if __name__ == "__main__":
    unittest.main()
