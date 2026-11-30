# Operational Sterility & the Predictive-Dominance Boundary of Cancer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24669250.svg)](https://doi.org/10.5281/zenodo.24669250)
[![License: CC0-1.0 / MIT](https://img.shields.io/badge/License-CC0_1.0_%2F_MIT-emerald.svg)](LICENSE)
[![Interactive Explorer](https://img.shields.io/badge/Interactive_Web_Explorer-Live_on_GitHub_Pages-22d3ee.svg)](https://r3l1c7.github.io/operational-sterility-oncology/)
[![UnsolvedScience PR #183](https://img.shields.io/badge/UnsolvedScience.org-PR_%23183_CI_Green-10b981.svg)](https://github.com/Okidoki9903/unsolved-science/pull/183)

> **Interactive Explorer (Zero Install):** https://r3l1c7.github.io/operational-sterility-oncology/
>
> **Zero Authorship Tax (CC0 Public Domain):** Take any of the 3 pre-validated wet-lab experiments below, run them in your lab, and keep first and last authorship. All code, verified data exports, figures, and manuscripts are completely open.

---

## 4 Clinical & Analytical Shockwaves in This Release

1. **Preclinical Screening Confounder (`DepMap 24Q4`):** Decoding `1,107 / 1,178` (`94.0%`) formulations proves **`99.46%` (`1,101 / 1,107`) use undialyzed FBS** (`0` dialyzed FBS). `RPMI vs DMEM` shifts solid-tumor `CRISPR_NAMPT` (`p = 0.0024`), and 2D division-rate adjustment attenuates baseline `SLC29A1`/`CDA` gemcitabine correlations—while **3 Tier-1/2 growth- and media-invariant collateral-sensitivity trapdoors** survive (`NNMT`, `KYNU`, `IDO1`, plus `NAPRT` dual shielding).
2. **The Two-Regime Dominance Boundary & "Zero-New-Driver" Metastases:** Across `n = 1,303` cell lines (`5` screens, zero-leakage `5 × 5` CV, symmetric dominance $\mathcal{D} = D_S - D_G$), somatic genotype dominates **`11/13` canonical oncogene-addiction controls** (`CRISPR_KRAS` $\mathcal{D} = -0.249$), whereas non-genetic cellular state dominates **`7/7` ferroptosis assays** and **`6/6` NAD⁺/NAMPT assays**. Across **`992` clonally verified longitudinal patient pairs** (`6` cBioPortal cohorts), **`49.3%–65.0%`** of solid-tumor metastases progress with **zero newly detected canonical lineage SNVs/indels or high-level focal CNAs**—while the identical pipeline cleanly recovers `EGFR T790M/C797S` (`16.1%`), `AR_AMP`, and `CDKN2A_HOMDEL`.
3. **Checkpoint Immunotherapy `ImP` & UniProt Trap #20:** Imidazole propionate (`ImP`) was clinically linked to cancer immunotherapy resistance across `1,714` patients (*Nature Medicine*, June 2026). Full-domain Smith–Waterman alignment proves **`15/24` (`62.5%`) *Fusobacterium* `"UrdA"` entries—and `7/7` (`100%`) oral *F. nucleatum* complex species (`Q8RH60`, `F7L3F6`)—encode fumarate-reductase `His373+Gly391` (`FrdA`)**, not catalytic `Tyr373`/`Met373` `UrdA`. Tumor `ImP` operates via a **distributed microbial `HAL × UrdA` consortium** (`CPTAC-GC n = 146`: `B3 β = +0.2931, p = 0.000634`, rank `p = 0.000128`) and requires CID30 `m/z 95/81` (`257×` inversion) to separate `ImP` from its exact-mass host isomer `1-MIAA`.
4. **22 Quarantined Clinical MS/MS & Omics Traps Across `12.99M` Spectra:** Raw-binary interrogation quarantines **7 positive-mode `MTBLS15258` CRC "metabolites" (including `"1-METHYLNICOTINAMIDE"` `138.0789`) that collapse into in-source fragments of intraoperative IV `Cefoxitin`**, proves **`25/37` (`67.6%`) naive bulk dual-phospho hits in `PDC000615` fail parent-protein consensus adjustment**, and derives the exact **3-Term Heterogeneous-Pool Cross-Ratio Covariance Identity** (`< 10⁻¹⁵` residual, eliminating up to `834.7%` Term-3 omission error).

---

## Steal These 3 Free CC0 Wet-Lab Experiments (Zero Strings Attached)

| # | 2-Week Turnkey Experiment | Why It Matters Right Now | Exact Computational Receipts |
|---|---|---|---|
| **1** | **Distributed `HAL × UrdA` → `ImP` Stable-Isotope Trace** | Co-culture `HAL+` *F. nucleatum* (`Q8RDU4`, `His352 FrdA`) + authentic `Tyr373 UrdA+` partner (*P. micra* `A0A0B4S278` or *F. varium* `A0ABN5JJN8`) with `[¹³C₆,¹⁵N₃]-L-histidine` vs single-species controls; measure labeled `ImP` via CID30 `m/z 95/81` (directly resolves *Nature Medicine* 2026 ICB `ImP` biogenesis). | `reproducibility_capsule/enzymology_exports/` (`urda_hal_verified_panel.fasta`, `fusobacterium_genus_urda_scan.tsv`, `crossfeeding_cptac_gc_summary.tsv`) |
| **2** | **HPLM Physiological-Medium 4-Way Collateral-Sensitivity Screen** | Test the 3 Tier-1/2 growth+media-invariant trapdoors in HPLM: `NNMT`-high (Gemcitabine-resistant ↔ **GPX4/ferroptosis hypersensitive**), `KYNU`-high (`NAMPTi`-resistant ↔ **DHODHi sensitive**), and `IDO1`-high (`NAMPTi`-resistant ↔ **Gemcitabine + GPX4 sensitive**). | `reproducibility_capsule/strike18_exports/strike18b_collateral_285_growth_media_audit.tsv` |
| **3** | **Eq 4 Washed-Passage Dilution Assay (5–10 Divisions)** | Measure foreign catalytic/antigenic persistence across 5–10 washed post-antibiotic divisions in *Mycoplasma*-exposed EGFR-TKI-resistant NSCLC (`H1975`/`PC9`) or post-eradication gastric lines against the exact passive dilution bound `2^(-n(1 + t_d/t_half))` (`3.125%` at `n=5`; `0.0977%` at `n=10`). | `manuscripts/Wave3_NatureGenetics_Microbial_Origins_and_Occult_Persistence.md` |

---

## Repository Contents

- **Interactive Web Explorer (`docs/`):** [`docs/index.html`](docs/index.html) + [`docs/data.js`](docs/data.js) (live at https://r3l1c7.github.io/operational-sterility-oncology/)
- **Manuscripts (`manuscripts/`):**
  - [Wave 1 — Spectral Forensics & 22 Traps (*Nature Methods* format)](manuscripts/Wave1_NatureMethods_Operational_Sterility_Spectral_Forensics.md)
  - [Wave 2 — Oncology Predictive-Dominance Boundary (*Cancer Discovery* format)](manuscripts/Wave2_CancerDiscovery_Oncology_Phase_Boundary.md)
  - [Wave 3 — Microbial Origins, Signature Mimicry & Occult Persistence (*Nature Genetics* format)](manuscripts/Wave3_NatureGenetics_Microbial_Origins_and_Occult_Persistence.md)
  - [Master Monograph v23.0 (54,955 words · 381 live-verified PMIDs)](manuscripts/Operational_Sterility_and_Cross_Kingdom_Oncology_v23.md)
- **Publication Figures (`figures/`):** 5 300-DPI PNG + SVG figures (`Figure_1` through `Figure_5`) + full provenance JSONs
- **Reproducibility Capsule (`reproducibility_capsule/`):**
  - `DATA_ACCESSIONS.tsv` (`48` public archives), `spectra_exports/` (`31` adjudicated MGF/USI spectra + RDKit-verified `.smi`), `enzymology_exports/` (`223`-species `CPTAC-GC` alignment + BioPython-verified `.fasta`), `strike18_exports/` (`44`-endpoint dominance, `285`-pair collateral sensitivity, `30`-case 3-term cross-ratio, `B=1,000` guild nulls).
- **Curation & Outreach Launch Kit (`outreach/`):** [`LAUNCH_KIT.md`](outreach/LAUNCH_KIT.md) — ready-to-submit UniProt Trap #20 ticket, PubPeer forensic notes, science media/Substack pitches, wet-lab briefs, and social thread copy.

---

## Quick Local Verification

```bash
pip install -r reproducibility_capsule/requirements.txt
python reproducibility_capsule/verify_capsule.py
```

## Disclaimer & Scope
All analyses derive exclusively from publicly deposited human and preclinical archives (NCI PDC, EBI MetaboLights, Metabolomics Workbench, Broad DepMap, Sanger GDSC2, CTRPv2, TCGA PanCanAtlas, cBioPortal, NCBI GEO, UniProt). Results represent computational and analytical forensics—not clinical or medical advice—and are released to accelerate independent prospective wet-lab and clinical replication.
