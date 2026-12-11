"""Translational repurposing & biomarker mapping grounded in R0N1N9/pssdatlas.

Maps abstract mechanistic pathways (H1-H6 + Epigenetic Lock) to:
  1. Concrete research-stage candidate compounds, devices, and non-drug modalities
     (cross-referenced with Open Targets druggability & clinical readiness).
  2. Explicit safety/rebound caveats (e.g., flagging compounds with known PSSD/withdrawal risk).
  3. Subgroup-specific objective biomarker tests from pssdatlas Stage B proposal.

DISCLAIMER: Strictly for scientific hypothesis generation and clinical trial design.
NOT medical advice and NOT treatment recommendations.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Any, Dict, List

from .atlas_sync import load_atlas_snapshot
from .interventions import INTERVENTION_CATALOG, open_targets_leads_for_intervention


@dataclass(frozen=True)
class TranslationalLead:
    """A concrete research-stage candidate modality or drug class for a pathway."""

    name: str
    modality: str          # e.g., "Approved Drug (Repurposing)", "Device / Neuromodulation", "Dietary / Microbiota", "Investigational"
    target_genes: str
    readiness: str         # "Low-Risk / Non-Drug", "FDA-Approved (Other Indication)", "Clinical Trial Stage", "Preclinical"
    plain_english: str
    scientific_rationale: str
    safety_note: str


TRANSLATIONAL_LEADS: Dict[str, List[TranslationalLead]] = {
    "neurosteroid_mod": [
        TranslationalLead(
            name="Allopregnanolone / Zuranolone (GABA-A Neurosteroid Class)",
            modality="Approved Drug (Repurposing)",
            target_genes="GABRA2, SRD5A1/2, AKR1C2",
            readiness="FDA-Approved (Postpartum Depression)",
            plain_english="Directly replaces or mimics the calming brain steroid (allopregnanolone) found depleted in animal models of post-finasteride/SSRI withdrawal.",
            scientific_rationale="Melcangi/Giatti rat washout studies showed exogenous allopregnanolone partially rescued colonic/hypothalamic inflammation and behavioral deficits (PMID 36358917, 40723915).",
            safety_note="Sedation/dependence risk; short-course pulsed dosing (14d) only studied in PPD, never yet tested in a PSSD RCT.",
        ),
        TranslationalLead(
            name="TSPO Ligand Class (e.g., Etifoxine — Investigational Neurosteroidogenesis)",
            modality="Approved Outside US / Investigational",
            target_genes="TSPO, GABRA2",
            readiness="Clinical Trial Stage",
            plain_english="Stimulates the brain's own machinery to manufacture calming neurosteroids from cholesterol.",
            scientific_rationale="TSPO is highly expressed in spinal cord and hypothalamus (GTEx 21–65 TPM in pssdatlas) and is the rate-limiting step in endogenous neurosteroid synthesis.",
            safety_note="Rare hepatotoxicity/dermatologic reactions reported; requires physician/trial monitoring.",
        ),
    ],
    "peripheral_neuromod": [
        TranslationalLead(
            name="Pudendal TENS + Low-Level Laser / Shockwave Neuromodulation",
            modality="Device / Neuromodulation",
            target_genes="NTRK1, PIEZO2, SCN9A, TRPV1",
            readiness="Low-Risk / Non-Drug",
            plain_english="Gentle external electrical/light stimulation aimed at waking up numbed pelvic sensory nerves without systemic brain drugs.",
            scientific_rationale="Small post-drug case series showed mild sensitivity/erection gains (PMID 39934554); sham-controlled post-COVID ED RCT (n=93, PMID 41303228) improved IIEF-15 and genital hypoesthesia.",
            safety_note="Very low systemic risk; does not directly address central anhedonia or sleep without paired central support.",
        ),
        TranslationalLead(
            name="NGF / TrkA Small-Fibre Trophic Axis (e.g., Cenegermin-class / CRMP2-Nav1.7 Modulators)",
            modality="Investigational / Preclinical",
            target_genes="NTRK1, DPYSL2 (CRMP2), SCN9A",
            readiness="Preclinical",
            plain_english="Targets the growth signals and nerve-channel trafficking (CRMP2/Nav1.7) that keep small touch-sensing nerves healthy.",
            scientific_rationale="CellGemma 2026-12-11 screen flagged +DPYSL2 (CRMP2, Nav1.7 trafficking regulator) and -WDR1 across SSRIs & non-SSRIs with 0 negative-control hits.",
            safety_note="Systemic NGF modulation can cause neuropathic pain; strictly preclinical/biomarker-guided trial concept.",
        ),
    ],
    "reward_da_mod": [
        TranslationalLead(
            name="Melanocortin MC4R Agonist (Bremelanotide)",
            modality="Approved Drug (Repurposing)",
            target_genes="MC4R, DRD2",
            readiness="FDA-Approved (HSDD)",
            plain_english="Acts on brain desire circuits downstream of serotonin to activate sexual arousal signals.",
            scientific_rationale="Approved for hypoactive sexual desire disorder; acts on hypothalamic melanocortin receptors downstream of 5-HT2C/dopamine gating.",
            safety_note="Nausea, transient blood pressure elevation; on-demand effect may not reset upstream persistent loops alone.",
        ),
        TranslationalLead(
            name="Bupropion / Dopaminergic-Noradrenergic Modulators",
            modality="Approved Drug (Repurposing)",
            target_genes="SLC6A3, DRD2, BDNF",
            readiness="FDA-Approved (Depression)",
            plain_english="Boosts dopamine and norepinephrine signaling to counter emotional blunting and low motivation.",
            scientific_rationale="Widely used for on-treatment SSRI sexual dysfunction; however, pssdatlas 2026-12-11 sex-stratified FAERS showed a female genital numbness signal (ROR 11.66) requiring caution.",
            safety_note="CAUTION: Mixed patient reports in PSSD; FAERS female numbness signal (ROR 11.66). Requires controlled study, not self-experimentation.",
        ),
    ],
    "vascular_rehab": [
        TranslationalLead(
            name="Daily Low-Dose PDE5 Inhibitor (Tadalafil) + Nocturnal Oxygenation Rehab",
            modality="Approved Drug (Repurposing)",
            target_genes="PDE5A, NOS1, TGFB1",
            readiness="FDA-Approved (ED / BPH)",
            plain_english="Maintains blood flow and oxygen to erectile tissue to prevent secondary tissue stiffening/fibrosis while upstream nerves and brain circuits recover.",
            scientific_rationale="Standard urological penile rehabilitation post-prostatectomy (pssdatlas H4); counters hypoxic TGFB1 pro-fibrotic remodeling downstream of lost nocturnal erections.",
            safety_note="Treats downstream tissue health (H4) only; does not cure upstream numbness or anhedonia by itself.",
        ),
        TranslationalLead(
            name="Intranasal Oxytocin (Research Protocol)",
            modality="Approved Drug (Off-Label Research)",
            target_genes="OXTR",
            readiness="Clinical Trial Stage",
            plain_english="Explores the bonding/arousal hormone receptor linked to sexual response and emotional warmth.",
            scientific_rationale="OXTR is expressed in hypothalamus (6.2 TPM) and spinal cord (2.7 TPM) in pssdatlas Open Targets data.",
            safety_note="Short half-life; inconsistent human trial outcomes in sexual dysfunction.",
        ),
    ],
    "gut_ppara_butyrate": [
        TranslationalLead(
            name="Targeted Dietary Fiber / Sodium Butyrate + Microbiota Protocol",
            modality="Dietary / Microbiota",
            target_genes="PPARA, ZO-1, IL1B, TNF",
            readiness="Low-Risk / Non-Drug",
            plain_english="Feeds beneficial gut bacteria and supplies butyrate—a natural anti-inflammatory fatty acid that calms gut and brain inflammation.",
            scientific_rationale="Finasteride-withdrawal rat studies showed reduced butyrate, 4.3-fold colonic M1 macrophages, and hypothalamic neuroinflammation rescued via PPARa/ZO-1 (PMID 40723915).",
            safety_note="Low-risk baseline intervention; human PSSD gut trials are not yet completed.",
        ),
        TranslationalLead(
            name="Palmitoylethanolamide (PEA) / PPAR-alpha Agonist Class",
            modality="Nutraceutical / Repurposing",
            target_genes="PPARA, IL1B, TNF",
            readiness="Clinical Trial Stage",
            plain_english="A natural fatty-acid messenger that activates PPAR-alpha to quiet nerve inflammation and support local neurosteroid production.",
            scientific_rationale="PPARa activation directly couples H5 (anti-inflammation) to H1 (allopregnanolone synthesis) in Melcangi/Diviccaro models.",
            safety_note="Generally well-tolerated in neuropathic pain trials; untested specifically in PSSD RCTs.",
        ),
    ],
    "sleep_autonomic_reset": [
        TranslationalLead(
            name="Dual Orexin Receptor Antagonist (Daridorexant / Suvorexant) + CBT-I",
            modality="Approved Drug (Repurposing) + Behavioral",
            target_genes="HCRTR2, ADRA2A",
            readiness="FDA-Approved (Insomnia)",
            plain_english="Calms the 'wired/hyper-alert' wakefulness system to restore deep/REM sleep—when natural nocturnal erections and testosterone release happen.",
            scientific_rationale="pssdatlas H6 proposes sleep-erection coupling: restoring REM sleep and lowering sympathetic tone removes hypoxic stress on H4 and inflammatory load on H5 without hitting histamine H1 or serotonin 5-HT2.",
            safety_note="Next-day drowsiness possible; avoids serotonergic/antidopaminergic mechanisms.",
        ),
    ],
    "htr2c_antagonist": [
        TranslationalLead(
            name="Selective 5-HT2C Antagonist / Inverse-Agonist Class (Investigational / Agomelatine)",
            modality="Approved Outside US / Investigational",
            target_genes="HTR2C (rs3813929)",
            readiness="Clinical Trial Stage",
            plain_english="Gently dials back overactive 5-HT2C serotonin receptors that can suppress dopamine (pleasure), appetite, and deep sleep after stopping a drug.",
            scientific_rationale="AlphaGenome ranked HTR2C rs3813929 #2 of 31 promoter variants (96.7th pct, +0.0538 LFC). 5-HT2C blockade releases tonic inhibition on mesolimbic dopamine and deep sleep.",
            safety_note="CAUTION: Non-selective 5-HT2C blockers (like mirtazapine/olanzapine) are themselves implicated in PSSD/FAERS; only highly selective, clean-profile candidates should be studied in trials with careful tapering.",
        ),
    ],
    "plasticity_reset": [
        TranslationalLead(
            name="Aerobic Exercise + Metabolic/BDNF Plasticity Window (Non-Drug)",
            modality="Behavioral / Lifestyle",
            target_genes="BDNF, ARID4B, SRD5A2",
            readiness="Low-Risk / Non-Drug",
            plain_english="Structured aerobic exercise and sleep regularity naturally boost BDNF and gentle chromatin remodeling to help the brain 'unlearn' a stuck state.",
            scientific_rationale="CellGemma flagged -ARID4B (Sin3-HDAC co-repressor) and AlphaGenome found SRD5A2 poised with Polycomb H3K27me3; physiological plasticity windows support transcriptional reset without drug toxicity.",
            safety_note="Safe foundational pillar; slow acting on its own unless inflammatory/hyperarousal drivers are also calmed.",
        ),
        TranslationalLead(
            name="Targeted Chromatin / HDAC-Axis Modulators (Preclinical Biomarker Concept)",
            modality="Investigational / Preclinical",
            target_genes="ARID4B, SRD5A2, TENM4, RUNX1T1",
            readiness="Preclinical",
            plain_english="Future lab research concept: drugs that carefully unlock silenced gene switches (like SRD5A2) once inflammation is calmed.",
            scientific_rationale="Directly motivated by AlphaGenome SRD5A2 H3K27me3 brain/spinal poise (1906/1694) + CellGemma -ARID4B + Melcangi/Giatti washout persistence genes.",
            safety_note="Systemic HDAC inhibitors carry significant toxicity; strictly for preclinical animal/organoid testing first.",
        ),
    ],
}


SUBGROUP_BIOMARKERS: Dict[str, Dict[str, Any]] = {
    "neurosteroid_gut": {
        "plain_title": "Brain Steroids + Gut Inflammation Profile",
        "plain_symptoms": "Emotional flatness, fatigue, brain fog, low libido, sometimes paired with digestive changes or post-finasteride/SSRI onset.",
        "why_stuck_plain": "Low calming brain steroids (allopregnanolone) allow gut and brain inflammation to rise, and that inflammation further blocks steroid production—creating a self-locking loop.",
        "stage_b_tests": [
            "Morning hormone & neuroactive steroid panel (allopregnanolone, pregnenolone, DHT, testosterone)",
            "Stool 16S/shotgun microbiome + short-chain fatty acids (butyrate) + faecal calprotectin",
            "DNA banking for SRD5A2 regulatory & epigenetic methylation profiling",
        ],
    },
    "peripheral_sensory": {
        "plain_title": "Genital / Skin Nerve Numbness Profile",
        "plain_symptoms": "Pronounced genital anaesthesia/hypoesthesia, muted touch or temperature sensation, pleasureless orgasm.",
        "why_stuck_plain": "Small touch-sensing nerve fibres and their sodium-channel trafficking (Nav1.7 / CRMP2) are stressed by local inflammation and loss of trophic nerve support.",
        "stage_b_tests": [
            "Quantitative Sensory Testing (QST) of genital skin (warm/cold/vibration thresholds)",
            "Pudendal somatosensory evoked potentials (SSEP)",
            "Corneal confocal microscopy & skin biopsy for small-fibre nerve density",
        ],
    },
    "autonomic_htr2c": {
        "plain_title": "Wired / Insomnia + 5-HT2C Rebound Profile",
        "plain_symptoms": "Loss of sleepiness, loss of hunger/thirst cues, tense 'wired' state, loss of morning/nocturnal erections, anhedonia (often after olanzapine, quetiapine, mirtazapine, or SSRIs).",
        "why_stuck_plain": "Abrupt withdrawal leaves the nervous system stuck in 'fight-or-flight' with overactive 5-HT2C receptors blocking deep REM sleep, nocturnal erections, and dopamine pleasure signals.",
        "stage_b_tests": [
            "Overnight sleep study (polysomnography) with nocturnal erection monitoring",
            "Heart rate variability (HRV), resting heart rate, and morning cortisol/testosterone",
            "Genotyping for HTR2C promoter variant rs3813929 (-759 C/T)",
        ],
    },
    "mixed_severe": {
        "plain_title": "Mixed Multi-System Stuck Profile",
        "plain_symptoms": "Combination of genital numbness, emotional blunting/anhedonia, low libido, erectile dysfunction, and sleep/cognitive disruption.",
        "why_stuck_plain": "Multiple feedback loops (inflammation, hyperarousal, 5-HT2C rebound, low neurosteroids, and slow epigenetic 'memory') reinforce each other simultaneously, which is why single treatments usually wear off.",
        "stage_b_tests": [
            "Full pssdatlas Stage B single-visit panel: neurosteroids + QST/corneal confocal + overnight sleep/nocturnal erections + stool SCFA/microbiome + DNA sequencing",
        ],
    },
}


def get_translational_leads(iv_id: str) -> Dict[str, Any]:
    """Return concrete translational leads + real Open Targets druggability for an intervention axis."""
    spec = INTERVENTION_CATALOG[iv_id]
    ot = open_targets_leads_for_intervention(iv_id)
    leads = [asdict(lead) for lead in TRANSLATIONAL_LEADS.get(iv_id, [])]
    return {
        "intervention_id": iv_id,
        "name": spec.name,
        "axis": spec.axis,
        "atlas_targets": spec.atlas_targets,
        "open_targets": ot,
        "leads": leads,
    }


def all_translational_leads() -> Dict[str, Dict[str, Any]]:
    return {iv_id: get_translational_leads(iv_id) for iv_id in INTERVENTION_CATALOG}
