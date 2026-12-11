"""Sync and load empirical datasets from R0N1N9/pssdatlas.

Pulls real, version-pinned data from R0N1N9/pssdatlas:
  - data/targets.json (ChEMBL pKi receptor binding + Open Targets druggability & GTEx TPM)
  - research/faers_sensitivity.json (co-prescription-cleaned FDA FAERS RORs)
  - research/cellgemma_summary.md (2026-12-11 CellGemma cross-class virtual perturbation hits)
  - research/alphagenome_results.md (HTR2C rs3813929 benchmark + SRD5A2 H3K27me3 chromatin poise)
  - analysis/results/persistence_genes.csv (Melcangi/Giatti rat washout persistence genes)

The snapshot is stored locally at pssdsim/data/atlas_snapshot.json so pssdsim works
offline with zero external dependencies, and can be refreshed anytime via `pssdsim sync-atlas`.
"""

from __future__ import annotations

import base64
import csv
import io
import json
import os
from pathlib import Path
import subprocess
from typing import Any, Dict, List, Optional
import urllib.request


SNAPSHOT_PATH = Path(__file__).resolve().parent / "data" / "atlas_snapshot.json"
DEFAULT_ATLAS_REPO = "R0N1N9/pssdatlas"


def _github_api_json(url: str) -> Any:
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "pssdsim-atlas-sync/0.1",
    }
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _gh_fetch_text(repo: str, path: str) -> str:
    try:
        data = _github_api_json(f"https://api.github.com/repos/{repo}/contents/{path}")
        return base64.b64decode(data["content"]).decode("utf-8")
    except Exception:
        raw = subprocess.check_output(
            ["gh", "api", f"repos/{repo}/contents/{path}", "--jq", ".content"],
            text=True,
        ).strip()
        return base64.b64decode(raw).decode("utf-8")


def _gh_head_sha(repo: str) -> str:
    try:
        data = _github_api_json(f"https://api.github.com/repos/{repo}/commits/main")
        return str(data["sha"]).strip()
    except Exception:
        return subprocess.check_output(
            ["gh", "api", f"repos/{repo}/commits/main", "--jq", ".sha"],
            text=True,
        ).strip()


def _parse_cellgemma_neg_control_free(md_text: str) -> List[Dict[str, Any]]:
    """Extract negative-control-free cross-class perturbation hits from cellgemma_summary.md."""
    hits: List[Dict[str, Any]] = []
    current_context = ""
    for line in md_text.splitlines():
        s = line.strip()
        if s.startswith("### Context:"):
            current_context = s.split("`")[1] if "`" in s else s
            continue
        if not s.startswith("|") or s.startswith("| Direction") or s.startswith("|---"):
            continue
        parts = [p.strip() for p in s.strip("|").split("|")]
        if len(parts) < 5:
            continue
        direction, gene_col, focus_col, ssri_col, neg_col = parts[:5]
        # Negative-control-free rows have em-dash "—" or "-"
        if neg_col not in ("—", "-", ""):
            continue
        gene = gene_col.strip("`")
        dir_clean = direction.strip("`")
        focus_drugs = [d.strip() for d in focus_col.split(",") if d.strip() and d.strip() != "—"]
        ssri_drugs = [d.strip() for d in ssri_col.split(",") if d.strip() and d.strip() != "—"]
        hits.append({
            "context": current_context,
            "direction": dir_clean,
            "gene": gene,
            "focus_non_ssri_drugs": focus_drugs,
            "ssri_drugs": ssri_drugs,
            "all_drugs": sorted(set(focus_drugs + ssri_drugs)),
            "n_drugs": len(set(focus_drugs + ssri_drugs)),
        })
    return hits


def sync_from_github(repo: str = DEFAULT_ATLAS_REPO, out_path: Path = SNAPSHOT_PATH) -> Dict[str, Any]:
    """Fetch latest empirical data from R0N1N9/pssdatlas via gh CLI and save snapshot."""
    head_sha = _gh_head_sha(repo)

    targets_raw = json.loads(_gh_fetch_text(repo, "data/targets.json"))
    faers_sens_raw = json.loads(_gh_fetch_text(repo, "research/faers_sensitivity.json"))
    cellgemma_md = _gh_fetch_text(repo, "research/cellgemma_summary.md")
    persistence_csv = _gh_fetch_text(repo, "analysis/results/persistence_genes.csv")

    # Optional unified pssdsim bundle (added in R0N1N9/pssdatlas commit 39038f4+)
    bundle_raw: Dict[str, Any] = {}
    try:
        bundle_raw = json.loads(_gh_fetch_text(repo, "research/pssdsim_data_bundle.json"))
    except Exception:
        bundle_raw = {}

    # 1. ChEMBL binding affinities (dict of drug -> {gene: pKi})
    chembl_binding: Dict[str, Dict[str, float]] = {}
    raw_binding = targets_raw.get("binding", {})
    binding_items = raw_binding.items() if isinstance(raw_binding, dict) else raw_binding
    for entry in binding_items:
        if isinstance(entry, (list, tuple)) and len(entry) == 2:
            drug_name, gene_map = entry
            if isinstance(gene_map, dict):
                chembl_binding[drug_name] = {
                    g: round(float(info["pki"]), 2)
                    for g, info in gene_map.items()
                    if isinstance(info, dict) and "pki" in info
                }

    # 2. Open Targets druggability summary (compact)
    open_targets: Dict[str, Dict[str, Any]] = {}
    for t in targets_raw.get("targets", []):
        sym = t.get("symbol") or t.get("gene")
        if not sym:
            continue
        marketed = t.get("marketed_drugs") or []
        open_targets[sym] = {
            "hypothesis": t.get("hypothesis", ""),
            "clinical_candidates": int(t.get("clinical_candidates", 0)),
            "n_marketed": len(marketed),
            "sample_marketed_drugs": marketed[:6],
            "expression_tpm": t.get("expression_tpm", {}),
        }

    # 3. Clean FAERS RORs per drug & reaction
    faers_clean: Dict[str, Dict[str, Dict[str, Any]]] = {}
    for row in faers_sens_raw.get("rows", []):
        drug = row["drug"]
        rxn = row["reaction"]
        faers_clean.setdefault(drug, {})[rxn] = {
            "drug_class": row.get("drug_class", ""),
            "clean_a": row.get("clean_a", 0),
            "clean_ror": round(float(row["clean_ror"]), 2) if row.get("clean_ror") is not None else None,
            "clean_signal": bool(row.get("clean_signal", False)),
            "full_ror": round(float(row["full_ror"]), 2) if row.get("full_ror") is not None else None,
        }

    # 4. CellGemma negative-control-free cross-class perturbation hits
    cellgemma_hits = _parse_cellgemma_neg_control_free(cellgemma_md)

    # 5. Persistence genes (nominally persistent in rat washout)
    persistence_genes: List[Dict[str, Any]] = []
    reader = csv.DictReader(io.StringIO(persistence_csv))
    for r in reader:
        if "persists" in (r.get("category") or "").lower():
            persistence_genes.append({
                "contrast_set": r.get("contrast_set", ""),
                "gene": r.get("gene", ""),
                "log2FC_T0": round(float(r["log2FC_T0"]), 3),
                "log2FC_T1": round(float(r["log2FC_T1"]), 3),
                "mod_p_T1": round(float(r["mod_p_T1"]), 5),
            })

    # 6. AlphaGenome curated benchmark priors (from research/alphagenome_results.md)
    alphagenome = {
        "htr2c_rs3813929": {
            "gene": "HTR2C",
            "variant": "rs3813929",
            "alt_allele": "T",
            "median_lfc": 0.0538,
            "rank_of_31": 2,
            "percentile": 96.7,
            "fold_over_median_control": 12.8,
        },
        "srd5a2_polycomb": {
            "gene": "SRD5A2",
            "locus_hg38": "chr2:31,580,000-31,581,500",
            "mark": "H3K27me3",
            "brain_mean_signal": 1906.0,
            "spinal_cord_mean_signal": 1694.0,
            "tibial_nerve_distal_dnase_bp": -22500,
        },
    }

    snapshot: Dict[str, Any] = {
        "source_repo": repo,
        "source_commit_sha": head_sha,
        "bundle_schema_version": bundle_raw.get("schema_version", ""),
        "bundle_generated": bundle_raw.get("generated", ""),
        "faers_date": faers_sens_raw.get("date", ""),
        "faers_n_clean_reports": faers_sens_raw.get("n_clean", 0),
        "chembl_binding": chembl_binding,
        "open_targets": open_targets,
        "faers_clean": faers_clean,
        "faers_stratified": bundle_raw.get("faers_stratified", []),
        "faers_temporal_split": bundle_raw.get("faers_temporal_split", []),
        "faers_case_audits": bundle_raw.get("faers_case_audits", []),
        "cellgemma_neg_control_free_hits": cellgemma_hits,
        "persistence_genes": persistence_genes,
        "alphagenome": alphagenome,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(snapshot, indent=2), encoding="utf-8")
    return snapshot


_CACHED_SNAPSHOT: Optional[Dict[str, Any]] = None


def load_atlas_snapshot(path: Path = SNAPSHOT_PATH) -> Dict[str, Any]:
    """Load the locally bundled empirical atlas snapshot (cached in memory)."""
    global _CACHED_SNAPSHOT
    if _CACHED_SNAPSHOT is not None and path == SNAPSHOT_PATH:
        return _CACHED_SNAPSHOT
    if not path.exists():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    if path == SNAPSHOT_PATH:
        _CACHED_SNAPSHOT = data
    return data
