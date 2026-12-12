"""Turn analysis results into the dashboard (docs/index.html) and a text report."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import re
from pathlib import Path
from typing import Dict, List

from .analysis import DRUG_SCALE_RANGE, INCIDENCE_TARGET, PERTURB_SIGMA
from .atlas_sync import load_atlas_snapshot
from .cohorts import ARCHETYPES, PUSH_TERMS, sample_vulnerabilities
from .interventions import STAGGER_START, TARGET_IDS, TARGETS
from .mechanisms import AXES, AXIS_METADATA

WEB_DIR = Path(__file__).parent / "web"


def _covered(row: Dict[str, object]) -> bool:
    return any(v > 0 for v in row["engagement"].values())


def page_data(results: Dict[str, object]) -> Dict[str, object]:
    """Everything the page needs, as one JSON-serialisable dict."""
    snap = load_atlas_snapshot()
    rb = results["robustness"]
    return {
        "meta": {
            "generated": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
            "atlas_repo": snap.get("source_repo", "R0N1N9/pssdatlas"),
            "atlas_commit": str(snap.get("source_commit_sha", ""))[:10],
            "faers_date": snap.get("faers_date"),
            "faers_reports": snap.get("faers_n_clean_reports"),
            "n_binding_drugs": len(snap.get("chembl_binding", {})),
        },
        "constants": results["constants"],
        "drug_scale": results["drug_scale"],
        "population": results["population"],
        "incidence_target": results["incidence_target"],
        "reference_days": results["reference_days"],
        "axes": [{"id": a, "plain": AXIS_METADATA[a]["plain"], "name": AXIS_METADATA[a]["name"],
                  "good_high": AXIS_METADATA[a]["direction"] == "higher_better"} for a in AXES],
        "push_terms": {k: [list(t) for t in v] for k, v in PUSH_TERMS.items()},
        "people": [list(v) for v in sample_vulnerabilities(24)],
        "drugs": [
            {"id": r["drug"], "drug_class": r["drug_class"], "risk": r["risk"],
             "engagement": r["engagement"], "covered": _covered(r)}
            for r in results["drug_risks"]
        ],
        "targets": [
            {"id": t.id, "plain": t.plain, "name": t.name, "axis": t.axis, "genes": t.genes, "effect": list(t.effect)}
            for t in TARGETS.values()
        ],
        "stagger_start": STAGGER_START,
        "archetypes": [{"id": a[0], "label": a[1], "drug": a[2]} for a in ARCHETYPES],
        "reality": results["reality_check"],
        "robustness": {
            "n_variants": rb["n_variants"],
            "n_without_stuck_state": rb["n_variants_without_stuck_state"],
            "n_cases": rb["n_cases"],
            "perturb_sigma": rb["perturb_sigma"],
            # the page only replays the unperturbed model's example patients
            "cases": [c for c in rb["cases"] if c["variant"] == 0],
            "strategies": {k: [round(v["lasting"], 4), round(v["relapsed"], 4)] for k, v in rb["strategies"].items()},
            "by_size": rb["by_size"],
            "contribution": rb["contribution"],
            "stagger": rb["stagger"],
        },
    }


def render_html_dashboard(results: Dict[str, object]) -> str:
    template = (WEB_DIR / "template.html").read_text(encoding="utf-8")
    model_js = (WEB_DIR / "model.js").read_text(encoding="utf-8")
    data = json.dumps(page_data(results), separators=(",", ":")).replace("</", "<\\/")
    return template.replace("/*__MODEL_JS__*/", model_js).replace("__DATA_JSON__", data)


# Ideas shown on the evidence page, in order. Papers and compounds are grouped by axis.
_IDEA_ORDER = ("H1", "H2", "H3", "H4", "H5", "H6", "H6a", "Contrary")
_IDEA_FALLBACK = {
    "H6": ("Sleep and the stress response", "Autonomic hyperarousal and loss of sleep-related erections"),
    "H6a": ("Serotonin 2C receptor rebound", "Overactive 5-HT2C signalling after withdrawal"),
}
_IDEA_SHORT = {
    "H1": "Brain steroids", "H2": "Sensory nerves", "H3": "Reward circuits", "H4": "Blood flow and tissue",
    "H5": "Gut and inflammation", "H6": "Sleep and stress", "H6a": "Serotonin 2C", "Contrary": "Evidence against",
}


def _inline_svg(svg: str) -> str:
    """RDKit SVG without its XML header or background, safe to inline."""
    svg = svg[svg.index("<svg"):] if "<svg" in svg else ""
    svg = re.sub(r"<rect[^>]*>\s*</rect>", "", svg, count=1)
    svg = re.sub(r"\swidth='[^']*' height='[^']*'", "", svg, count=1)
    return re.sub(r"<!--.*?-->", "", svg, flags=re.S).replace("\n", " ")


def workbench_data(bundle: Dict[str, object]) -> Dict[str, object]:
    """Group verified papers and compounds by idea for the evidence page."""
    tester = {h["axis"]: h for h in bundle.get("hypothesis_stress_tester", [])}
    molecules = bundle.get("molecules", [])
    ideas = []
    for axis in _IDEA_ORDER:
        h = tester.get(axis)
        mols = [m for m in molecules if m.get("axis") == axis and m.get("chemistry_gate_passed")]
        if not h and not mols:
            continue
        title, subtitle = (h["title"], h["subtitle"]) if h else _IDEA_FALLBACK.get(axis, (axis, ""))
        ideas.append({
            "axis": axis,
            "short": _IDEA_SHORT.get(axis, axis),
            "title": title,
            "subtitle": subtitle,
            "strongest_tier": h["strongest_tier"] if h and h["citations"] else "",
            "citations": [c for c in h["citations"] if c.get("citation_gate_passed")] if h else [],
            "missing": h["missing_experiments"] if h else [],
            "molecules": [
                {**{k: v for k, v in m.items() if k not in ("svg_2d", "sdf_block", "cns_components")},
                 "svg": _inline_svg(m.get("svg_2d", ""))}
                for m in mols
            ],
        })
    return {
        "generated": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "scoreboard": bundle.get("scoreboard", {}),
        "ideas": ideas,
        "bibtex": bundle.get("bibtex", ""),
        "sdf": bundle.get("sdf", ""),
    }


def render_workbench_page(bundle: Dict[str, object]) -> str:
    template = (WEB_DIR / "workbench.html").read_text(encoding="utf-8")
    data = json.dumps(workbench_data(bundle), separators=(",", ":")).replace("</", "<\\/")
    return template.replace("__DATA_JSON__", data)


def _pct(x: float, digits: int = 0) -> str:
    return f"{100 * x:.{digits}f}%"


def _names(ids: List[str]) -> str:
    return " + ".join(TARGETS[i].plain for i in ids)


def render_markdown_report(results: Dict[str, object]) -> str:
    snap = load_atlas_snapshot()
    rc, rb = results["reality_check"], results["robustness"]
    pop = results["population"]
    lines: List[str] = []
    w = lines.append

    w("# pssdsim report")
    w("")
    w("> A model of one hypothesis about why symptoms can persist after a drug is stopped. "
      "It is not evidence about people and nothing here is treatment advice. "
      "No constant in the model is measured; results are reported across many perturbed versions of it.")
    w("")
    w(f"Data: [{snap.get('source_repo')}](https://github.com/{snap.get('source_repo')}) "
      f"@ `{str(snap.get('source_commit_sha', ''))[:10]}`. Generated {datetime.now(timezone.utc):%Y-%m-%d}.")
    w("")

    w("## 1. How common would getting stuck be?")
    w("")
    w(f"One number is fitted: the population's typical feedback gain (median `{pop['gain_median']}`), chosen so the "
      f"average SSRI leaves {_pct(INCIDENCE_TARGET, 2)} of virtual people stuck after {int(results['reference_days'])} days "
      "(Ben-Sheetrit et al. 2023; one retrospective estimate, true incidence unknown). "
      "Each drug's push comes only from its ChEMBL receptor binding.")
    w("")
    w("| Drug | Class | Predicted share stuck |")
    w("|---|---|---|")
    for r in results["drug_risks"]:
        risk = _pct(r["risk"], 2) if _covered(r) else "not covered (binds no mapped receptor)"
        w(f"| {r['drug']} | {r['drug_class']} | {risk} |")
    w("")

    w("## 2. Reality check against FAERS (held out)")
    w("")
    rho = rc["spearman_rho"]
    w(f"FAERS genital-numbness reporting ratios were not used to build the model. Across the {rc['n_compared']} drugs "
      f"with both receptor data and a FAERS ratio, the rank correlation between predicted risk and the FAERS ratio is "
      f"**{rho:+.2f}**." if rho is not None else "Too few drugs to compare.")
    w("")
    if rho is not None:
        verdict = ("The model's ranking broadly agrees with FAERS." if rho >= 0.6 else
                   "The model's ranking agrees only weakly with FAERS." if rho >= 0.3 else
                   "The model's drug ranking does not match FAERS. With so few drugs this cannot confirm a model, "
                   "but it can fail one, and here it does.")
        w(verdict)
        w("")
    w("| Drug | FAERS cases | FAERS ratio (ROR) | Predicted share stuck |")
    w("|---|---|---|---|")
    for r in rc["rows"]:
        ror = f"{r['ror']:.1f}" if r["ror"] else "-"
        pred = _pct(r["predicted_risk"], 3) if r["predicted_risk"] is not None else "no receptor data"
        w(f"| {r['drug']} | {r['cases']} | {ror} | {pred} |")
    w("")
    w("Rank correlation under other assumed drug-push scales: "
      + ", ".join(f"{s['drug_scale']}: {s['rho']:+.2f}" for s in rc["by_drug_scale"] if s["rho"] is not None) + ".")
    w("")

    w("## 3. What gets a stuck virtual patient unstuck?")
    w("")
    w(f"Every combination of the {len(TARGET_IDS)} targets was tried on {rb['n_cases']} stuck virtual patients across "
      f"{rb['n_variants']} versions of the model (every constant varied by about ±{int(100 * (2.718281828 ** PERTURB_SIGMA - 1))}%). "
      f"In {rb['n_variants_without_stuck_state']} versions no stuck state existed at all. "
      "Lasting recovery means still well 90 days after a 120-day treatment ends.")
    w("")
    w("| Targets at once | Best combination | Lasting recovery (best) | Typical | Worst |")
    w("|---|---|---|---|---|")
    for row in rb["by_size"]:
        w(f"| {row['size']} | {_names(row['best_targets'])} | {_pct(row['best'])} | {_pct(row['median'])} | {_pct(row['worst'])} |")
    w("")
    w("Average gain in lasting recovery from adding each target to a combination:")
    w("")
    for tid, gain in sorted(rb["contribution"].items(), key=lambda kv: -kv[1]):
        w(f"- {TARGETS[tid].plain} ({TARGETS[tid].name}): {100 * gain:+.0f} points")
    w("")
    st = rb["stagger"]
    w(f"Order of treatment: starting {_names(st['targets'])} all together gave lasting recovery in {_pct(st['together'])} "
      f"of cases; staggering them gave {_pct(st['staggered'])}.")
    w("")

    w("## What this does and does not show")
    w("")
    w("- These results describe the model. Whether the model describes people is untested.")
    w("- The treatment targets are abstract pushes on a model variable, not drugs or doses.")
    w("- In the model, where a person ends up depends on the person, not on which drug tipped them. "
      "If symptom profiles in real patients differ systematically by trigger drug, that counts against it.")
    w(f"- Assumed drug-push scales tested: {', '.join(str(s) for s in DRUG_SCALE_RANGE)}.")
    w("")
    return "\n".join(lines)
