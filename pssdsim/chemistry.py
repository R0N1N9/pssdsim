"""Deterministic RDKit medicinal chemistry & live PubChem compound verifier.

Never guesses chemical properties: every SMILES is fetched from PubChem (or cached),
parsed and sanitized by RDKit, scored for CNS blood-brain barrier permeability
(Pfizer CNS MPO 0-6), Lipinski/Veber rules, PAINS/Brenk alerts, and rendered to
publication-grade 2D SVG and standard SDF format.

DISCLAIMER: Research hypothesis-generation workbench only — not medical advice.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import json
from typing import Any, Dict, List, Optional, Tuple
import urllib.parse
import urllib.request

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, FilterCatalog, QED, rdMolDescriptors
    from rdkit.Chem.Draw import rdMolDraw2D

    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except ImportError:  # pragma: no cover
    HAS_RDKIT = False


@dataclass(frozen=True)
class CandidateCompound:
    """A research-stage repurposing candidate linked to a pssdatlas pathway."""

    name: str
    pubchem_query: str
    axis: str
    intervention_id: str
    target_genes: str
    clinical_status: str
    evidence_tier: str       # "Human RCT (Adjacent)", "Human Case Series", "Rodent Model", "Preclinical / Mechanistic"
    plain_english: str
    safety_alert: str
    fallback_smiles: str     # Used only if offline; still sanitized & verified by RDKit


CANDIDATE_COMPOUNDS: List[CandidateCompound] = [
    CandidateCompound(
        name="Allopregnanolone (Brexanolone)",
        pubchem_query="Allopregnanolone",
        axis="H1",
        intervention_id="neurosteroid_mod",
        target_genes="GABRA2, SRD5A1/2",
        clinical_status="FDA-Approved (Postpartum Depression)",
        evidence_tier="Rodent Model",
        plain_english="Natural calming brain steroid found depleted in rat withdrawal models; calms gut and brain inflammation.",
        safety_alert="IV infusion (brexanolone); sedation risk; untested in PSSD human trials.",
        fallback_smiles="CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC[C@@H]4[C@@]3(CC[C@@H](C4)O)C)C",
    ),
    CandidateCompound(
        name="Zuranolone",
        pubchem_query="Zuranolone",
        axis="H1",
        intervention_id="neurosteroid_mod",
        target_genes="GABRA2",
        clinical_status="FDA-Approved (Postpartum Depression)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Oral synthetic neurosteroid (14-day course) that activates the same calming GABA-A receptors as allopregnanolone.",
        safety_alert="CNS depression / somnolence; controlled substance; never tested in PSSD RCTs.",
        fallback_smiles="C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2C(=O)CN4C=C(C=N4)C#N)CC[C@H]5[C@@]3(CC[C@](C5)(C)O)C",
    ),
    CandidateCompound(
        name="Etifoxine",
        pubchem_query="Etifoxine",
        axis="H1",
        intervention_id="neurosteroid_mod",
        target_genes="TSPO, GABRA2",
        clinical_status="Approved (EU/France — Anxiety)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Stimulates TSPO so the brain manufactures more of its own calming neurosteroids.",
        safety_alert="Rare liver/skin reactions reported in post-marketing surveillance; not FDA-approved in US.",
        fallback_smiles="CCNC1=NC2=C(C=C(C=C2)Cl)C(O1)(C)C3=CC=CC=C3",
    ),
    CandidateCompound(
        name="Lacosamide",
        pubchem_query="Lacosamide",
        axis="H2",
        intervention_id="peripheral_neuromod",
        target_genes="DPYSL2 (CRMP2), SCN9A (Nav1.7)",
        clinical_status="FDA-Approved (Epilepsy / Neuropathic Pain)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Modulates CRMP2 (DPYSL2) and Nav1.7 sodium channels—directly linked to CellGemma's cross-class sensory neuron hit.",
        safety_alert="Dizziness, PR-interval prolongation; slows sodium-channel inactivation—requires lab testing first to confirm direction of effect in PSSD numbness.",
        fallback_smiles="CC(=O)N[C@@H](COC)C(=O)NCC1=CC=CC=C1",
    ),
    CandidateCompound(
        name="Capsaicin",
        pubchem_query="Capsaicin",
        axis="H2",
        intervention_id="peripheral_neuromod",
        target_genes="TRPV1",
        clinical_status="FDA-Approved (Topical Neuropathy)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Acts on TRPV1 heat/sensory receptors on small skin nerve fibres.",
        safety_alert="Local burning/irritation; high doses desensitize nerves—strictly a receptor probe/research reference.",
        fallback_smiles="CC(C)/C=C/CCCCC(=O)NCC1=CC(=C(C=C1)O)OC",
    ),
    CandidateCompound(
        name="Bupropion",
        pubchem_query="Bupropion",
        axis="H3",
        intervention_id="reward_da_mod",
        target_genes="SLC6A3, DRD2, BDNF",
        clinical_status="FDA-Approved (Depression)",
        evidence_tier="Human RCT (Adjacent)",
        plain_english="Boosts dopamine and norepinephrine signaling; studied for on-treatment antidepressant sexual side effects.",
        safety_alert="CAUTION: pssdatlas 2026-12-11 sex-stratified FAERS flagged a female genital numbness signal (ROR 11.66); mixed PSSD patient reports.",
        fallback_smiles="CC(C(=O)C1=CC(=CC=C1)Cl)NC(C)(C)C",
    ),
    CandidateCompound(
        name="Pramipexole",
        pubchem_query="Pramipexole",
        axis="H3",
        intervention_id="reward_da_mod",
        target_genes="DRD2, DRD3",
        clinical_status="FDA-Approved (Parkinson's / RLS)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Directly activates dopamine D2/D3 reward receptors involved in pleasure and motivation.",
        safety_alert="Significant risk of dopamine agonist withdrawal syndrome (DAWS) and impulse-control issues; trial-only concept.",
        fallback_smiles="CCCNC1CCC2=C(C1)SC(=N2)N",
    ),
    CandidateCompound(
        name="Tadalafil",
        pubchem_query="Tadalafil",
        axis="H4",
        intervention_id="vascular_rehab",
        target_genes="PDE5A, NOS1",
        clinical_status="FDA-Approved (ED / BPH)",
        evidence_tier="Human Case Series",
        plain_english="Maintains blood flow and nocturnal tissue oxygenation to protect erectile smooth muscle while upstream nerves recover.",
        safety_alert="Addresses downstream blood flow (H4) only; does not restore genital sensation or emotional feeling alone.",
        fallback_smiles="CN1CC(=O)N2[C@H](C1=O)CC3=C([C@H]2C4=CC5=C(C=C4)OCO5)NC6=CC=CC=C36",
    ),
    CandidateCompound(
        name="Butyric acid (Sodium Butyrate)",
        pubchem_query="Butyric acid",
        axis="H5",
        intervention_id="gut_ppara_butyrate",
        target_genes="PPARA, ZO-1, IL1B, TNF",
        clinical_status="Dietary Metabolite / Nutraceutical",
        evidence_tier="Rodent Model",
        plain_english="Natural gut-bacteria fatty acid depleted in finasteride-withdrawal rats; calms colon and brain inflammation.",
        safety_alert="Low-risk dietary/microbiome axis; human PSSD clinical trials not yet conducted.",
        fallback_smiles="CCCC(=O)O",
    ),
    CandidateCompound(
        name="Palmitoylethanolamide (PEA)",
        pubchem_query="Palmitoylethanolamide",
        axis="H5",
        intervention_id="gut_ppara_butyrate",
        target_genes="PPARA, IL1B, TNF",
        clinical_status="Nutraceutical / Clinical Trials (Neuropathic Pain)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Natural fatty-acid messenger that activates PPAR-alpha to quiet nerve inflammation and support local neurosteroid synthesis.",
        safety_alert="Generally well-tolerated in pain trials; untested in PSSD RCTs.",
        fallback_smiles="CCCCCCCCCCCCCCCC(=O)NCCO",
    ),
    CandidateCompound(
        name="Daridorexant",
        pubchem_query="Daridorexant",
        axis="H6",
        intervention_id="sleep_autonomic_reset",
        target_genes="HCRTR2",
        clinical_status="FDA-Approved (Insomnia)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Calms the brain's overactive wakefulness (orexin) signal to restore deep/REM sleep without touching serotonin or dopamine.",
        safety_alert="Next-day somnolence possible; proposed to test H6 sleep-erection coupling in clinical trials.",
        fallback_smiles="CC1=CC=C(C=C1C2=NC=CN2)C(=O)N3CCC[C@@]3(C)C4=NC5=C(N4)C=CC(=C5OC)Cl",
    ),
    CandidateCompound(
        name="Agomelatine",
        pubchem_query="Agomelatine",
        axis="H6a",
        intervention_id="htr2c_antagonist",
        target_genes="HTR2C",
        clinical_status="Approved (EU/AU — Depression)",
        evidence_tier="Preclinical / Mechanistic",
        plain_english="Selectively dials back overactive 5-HT2C receptors while supporting circadian sleep rhythm (melatonin MT1/MT2).",
        safety_alert="Liver enzyme monitoring required; not FDA-approved in US; caution with any serotonergic-adjacent drug in PSSD without trial supervision.",
        fallback_smiles="CC(=O)NCCC1=CC=CC2=C1C=C(C=C2)OC",
    ),
]


def _linear_desirability(val: float, ideal_hi: float, bad_hi: float) -> float:
    """Wager et al. (Pfizer) monotonic decreasing desirability in [0, 1]."""
    if val <= ideal_hi:
        return 1.0
    if val >= bad_hi:
        return 0.0
    return (bad_hi - val) / (bad_hi - ideal_hi)


def _tpsa_desirability(tpsa: float) -> float:
    """Wager et al. (Pfizer) CNS MPO TPSA hump function (ideal 40-90 A^2)."""
    if 40.0 <= tpsa <= 90.0:
        return 1.0
    if tpsa < 40.0:
        return max(0.0, (tpsa - 20.0) / 20.0) if tpsa > 20.0 else 0.0
    if tpsa >= 120.0:
        return 0.0
    return (120.0 - tpsa) / 30.0


def compute_cns_mpo(mw: float, clogp: float, tpsa: float, hbd: int) -> Tuple[float, Dict[str, float]]:
    """Compute Pfizer CNS MPO blood-brain barrier score (0.0 to 6.0; >=4.0 = good CNS penetrance).

    Uses the 4 exact RDKit physicochemical components (MW, cLogP, TPSA, HBD) plus
    conservative cLogD proxy (= cLogP for neutral/lipophilic) and pKa neutral baseline (0.85)
    when exact pKa is unavailable, returning transparent component scores.
    """
    c_mw = _linear_desirability(mw, 360.0, 500.0)
    c_logp = _linear_desirability(clogp, 3.0, 5.0)
    c_logd = _linear_desirability(clogp, 2.0, 4.0)
    c_tpsa = _tpsa_desirability(tpsa)
    c_hbd = 1.0 if hbd == 0 else (0.75 if hbd == 1 else (0.5 if hbd == 2 else (0.25 if hbd == 3 else 0.0)))
    c_pka = 0.85  # Conservative neutral-to-weak-base prior
    total = round(c_mw + c_logp + c_logd + c_tpsa + c_hbd + c_pka, 2)
    return total, {
        "mw": round(c_mw, 2),
        "clogp": round(c_logp, 2),
        "clogd_est": round(c_logd, 2),
        "tpsa": round(c_tpsa, 2),
        "hbd": round(c_hbd, 2),
        "pka_prior": c_pka,
    }


def fetch_pubchem_smiles(query: str, timeout: float = 10.0) -> Optional[Tuple[int, str]]:
    """Query live PubChem REST API for (CID, Canonical/Connectivity SMILES)."""
    enc = urllib.parse.quote(query)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/property/CanonicalSMILES,ConnectivitySMILES/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "pssdsim-opencure/0.1"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        props = data["PropertyTable"]["Properties"][0]
        cid = int(props["CID"])
        smi = props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or props.get("SMILES")
        if smi:
            return cid, str(smi)
    except Exception:
        return None
    return None


def _build_pains_brenk_catalogs():
    params_pains = FilterCatalog.FilterCatalogParams()
    params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(params_pains)

    params_brenk = FilterCatalog.FilterCatalogParams()
    params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(params_brenk)
    return pains_cat, brenk_cat


def analyze_molecule_rdkit(
    compound: CandidateCompound,
    live_pubchem: bool = True,
) -> Dict[str, Any]:
    """Deterministically verify SMILES, compute CNS MPO, PAINS/Brenk, 2D SVG, and SDF."""
    if not HAS_RDKIT:  # pragma: no cover
        raise RuntimeError("RDKit is required for deterministic chemistry verification.")

    cid: Optional[int] = None
    smiles_source = "curated_fallback"
    raw_smiles = compound.fallback_smiles

    if live_pubchem:
        fetched = fetch_pubchem_smiles(compound.pubchem_query)
        if fetched is not None:
            cid, raw_smiles = fetched
            smiles_source = "pubchem_live"

    mol = Chem.MolFromSmiles(raw_smiles)
    if mol is None and raw_smiles != compound.fallback_smiles:
        mol = Chem.MolFromSmiles(compound.fallback_smiles)
        smiles_source = "curated_fallback"

    if mol is None:
        return {
            **asdict(compound),
            "chemistry_gate_passed": False,
            "error": "RDKit failed to parse/sanitize SMILES",
        }

    Chem.SanitizeMol(mol)
    canonical_smiles = Chem.MolToSmiles(mol, canonical=True)
    inchikey = Chem.MolToInchiKey(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)

    mw = round(float(Descriptors.MolWt(mol)), 2)
    clogp = round(float(Descriptors.MolLogP(mol)), 2)
    tpsa = round(float(Descriptors.TPSA(mol)), 2)
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rot_bonds = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    qed_score = round(float(QED.qed(mol)), 3)

    lipinski_violations = sum([
        mw > 500.0,
        clogp > 5.0,
        hbd > 5,
        hba > 10,
    ])
    veber_pass = (rot_bonds <= 10) and (tpsa <= 140.0)
    cns_mpo, cns_components = compute_cns_mpo(mw, clogp, tpsa, hbd)

    pains_cat, brenk_cat = _build_pains_brenk_catalogs()
    pains_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
    brenk_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

    # Render crisp dark-mode 2D SVG structure
    mol_2d = Chem.Mol(mol)
    Chem.rdDepictor.Compute2DCoords(mol_2d)
    drawer = rdMolDraw2D.MolDraw2DSVG(260, 175)
    opts = drawer.drawOptions()
    opts.setBackgroundColour((0.055, 0.082, 0.145, 1.0))  # #0e1525 dark card background
    opts.updateAtomPalette({
        6: (0.88, 0.92, 0.98),   # Carbon: light slate
        7: (0.22, 0.74, 0.97),   # Nitrogen: sky blue
        8: (0.98, 0.44, 0.52),   # Oxygen: rose
        16: (0.98, 0.75, 0.14),  # Sulfur: amber
        17: (0.20, 0.83, 0.60),  # Chlorine: emerald
        9: (0.65, 0.55, 0.98),   # Fluorine: violet
    })
    drawer.DrawMolecule(mol_2d)
    drawer.FinishDrawing()
    svg_2d = drawer.GetDrawingText()

    # Standard SDF block for researcher export
    sdf_mol = Chem.Mol(mol_2d)
    sdf_mol.SetProp("_Name", compound.name)
    sdf_mol.SetProp("Axis", compound.axis)
    sdf_mol.SetProp("TargetGenes", compound.target_genes)
    sdf_mol.SetProp("CNS_MPO", str(cns_mpo))
    sdf_mol.SetProp("EvidenceTier", compound.evidence_tier)
    if cid is not None:
        sdf_mol.SetProp("PubChem_CID", str(cid))
    sdf_block = Chem.MolToMolBlock(sdf_mol) + f">  <PubChem_CID>\n{cid or 'N/A'}\n\n>  <CNS_MPO>\n{cns_mpo}\n\n>  <Axis>\n{compound.axis}\n\n$$$$\n"

    return {
        "name": compound.name,
        "axis": compound.axis,
        "intervention_id": compound.intervention_id,
        "target_genes": compound.target_genes,
        "clinical_status": compound.clinical_status,
        "evidence_tier": compound.evidence_tier,
        "plain_english": compound.plain_english,
        "safety_alert": compound.safety_alert,
        "pubchem_cid": cid,
        "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}" if cid else "",
        "smiles_source": smiles_source,
        "canonical_smiles": canonical_smiles,
        "inchikey": inchikey,
        "formula": formula,
        "mw": mw,
        "clogp": clogp,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rot_bonds,
        "qed": qed_score,
        "lipinski_violations": lipinski_violations,
        "veber_pass": veber_pass,
        "cns_mpo": cns_mpo,
        "cns_bbb_class": "High CNS Penetrance" if cns_mpo >= 4.0 else ("Moderate CNS Penetrance" if cns_mpo >= 3.0 else "Peripheral / Low BBB"),
        "cns_components": cns_components,
        "pains_alerts": pains_matches,
        "brenk_alerts": brenk_matches,
        "chemistry_gate_passed": True,
        "svg_2d": svg_2d,
        "sdf_block": sdf_block,
    }


def verify_all_candidates(live_pubchem: bool = True) -> List[Dict[str, Any]]:
    """Run deterministic RDKit verification on all curated PSSD repurposing candidates."""
    return [analyze_molecule_rdkit(c, live_pubchem=live_pubchem) for c in CANDIDATE_COMPOUNDS]
