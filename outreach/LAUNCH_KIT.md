# Outreach & Scientific Amplification Launch Kit

> Permanent Zenodo DOI: `https://doi.org/10.5281/zenodo.24669250` (`https://zenodo.org/records/24669250`)
> Live interactive explorer: `https://r3l1c7.github.io/operational-sterility-oncology/`

---

## 1. UniProt / KEGG Curation Ticket (Trap #20 — Immediate Upstream Pipeline Fix)

**Submit via:** https://www.uniprot.org/help/submissions (Feedback / Sequence Annotation Correction)

**Subject:** Systematic misannotation of *Fusobacterium* fumarate-reductase (`His373+Gly391 FrdA`) paralogs as `"Urocanate reductase"` (`UrdA`) — `Q8RH60`, `F7L3F6`, and 13 additional genus entries

**Body:**
> Full-domain BLOSUM62 Smith–Waterman alignment of 24 *Fusobacterium* (`taxid:848`) entries currently annotated as `"Urocanate reductase"` against structurally characterized *Shewanella oneidensis* UrdA (`Q8CVD0`, `PDB 6T87`) demonstrates that **15/24 (`62.5%`) entries—including `7/7` (`100%`) oral *F. nucleatum* complex species (`Q8RH60` *F. nucleatum* subsp. *nucleatum*, `F7L3F6` *F. animalis*, plus *F. vincentii*, *F. hwasookii*, *F. pseudoperiodonticum*, *F. canifelinum*, *F. simiae*, *F. watanabei*)**—encode the canonical fumarate-reductase catalytic motif **`His352/His373` (`EIQTHP`) + `Gly391`**, rather than the catalytic **`Tyr373` (`YPT`/`YPI`) or `Met373`** required for urocanate reduction to imidazole propionate (`ImP`).
>
> Only 4 non-*nucleatum* *Fusobacterium* species in the genus carry authentic `Tyr373 UrdA`: *F. varium* (`A0ABN5JJN8`), *F. ulcerans* (`H1PQY0`), *F. hominis* (`A0A7G9GZ36`), and *F. mortiferum* (`A0ABN5JAE4`). Because clinical oncology and immunotherapy studies are actively attributing intratumoral `ImP` synthesis directly to *F. nucleatum* based on these TrEMBL labels, correcting `Q8RH60`, `F7L3F6`, and the remaining `His373 FrdA` entries to putative fumarate reductase / flavoprotein will prevent widespread pathway misattribution.
>
> Reproducible BioPython-verified FASTA panel and alignment table: `https://github.com/r3l1c7/operational-sterility-oncology/tree/main/reproducibility_capsule/enzymology_exports` (Zenodo DOI: `https://doi.org/10.5281/zenodo.24669250`).

---

## 2. PubPeer Forensic Notes (Concise, Constructive, 100% Reproducible)

### A. `MTBLS15258` (CRC / CRLM Untargeted Metabolomics — Trap #15 & Trap #14)
> Independent raw-binary `.mzXML` auditing of `MTBLS15258` (`440` unique files; `5,129,544` MS2 scans) identifies two analytical confounders in the deposited positive-mode Metabolite Assignment File (MAF):
> 1. **7-row intraoperative IV `Cefoxitin` collapse:** Seven positive-mode MAF rows—including `L880` (`171.0589`, annotated Propylthiouracil), `L504` (`321.0365`, Irilone), `L1426` (`346.0375`), `L561` (`139.0325`, Thioisonicotinamide), `L872` (`138.0789`, annotated `"1-METHYLNICOTINAMIDE"`, matching `171 − SH•`), `L1670` (`369.0374`), and `L1578` (`156.0115`)—co-vary at `r = +0.9837..+0.9978` and collapse into in-source fragments of prophylactic surgical antibiotic Cefoxitin (`450.0394 [M+Na]+`; `8` MS2 precursors in `SHARED_117_CRLM` yield `171+138`).
> 2. **Disjoint `FZTM_ID` injection blocks & `0/197` raw muramic acid:** `NoLM_CRC` (`FZTM250002190–2569`) and `LM_CRC`/`LM_L` (`FZTM250002683–3256`) sit in disjoint acquisition blocks with POS MS1 drift (`|ρ| = 0.45–0.49`), and `0/197` raw POS files contain muramic acid `234.0972` MS2 despite MAF calls.
> Full interactive explorer & reproducible MGF/USI catalog: `https://r3l1c7.github.io/operational-sterility-oncology/` (DOI: `https://doi.org/10.5281/zenodo.24669250`).

### B. `GSE275727` (*H. pylori* `WT` vs `ΔcagA` — Trap #17) & `GSE297831` (`M22`/`M23` Suspected Swap)
> Direct metadata and Euclidean $L_2$ trajectory auditing of two public GEO cohorts flags important sample-level caveats for downstream reusers:
> - **`GSE275727`:** The three `ΔcagA` replicates (`GSM8483544–546`) carry staggered `5h`, `6h`, and `7h` harvest labels whereas `WT` and uninfected controls are `5h`-only, confounding pooled `WT vs ΔcagA` contrasts.
> - **`GSE297831`:** Scale-preserving Euclidean $L_2$ distance screening flags a suspected Donor-3 time-point swap between `M22` (labeled `2 h`, sitting at `L2 = 9.95` to `1 h` vs `20.88` to `2 h`) and `M23` (labeled `1 h`, sitting at `L2 = 10.85` to `2 h` vs `21.04` to `1 h`).
> Verification scripts & interactive gallery: `https://r3l1c7.github.io/operational-sterility-oncology/` (DOI: `https://doi.org/10.5281/zenodo.24669250`).

### C. `PMC13453009` / `GSE314455` (*Mycoplasma hyorhinis* EGFR-TKI Resistance)
> Reanalysis of deposited `GSE314455` (`H1975 2v2` and `PC9 2v2` analyzed strictly separately; blocked `4v4` permutation floor `p_blk = 0.0556`) confirms concordant activation of `NFkB_Inflammatory`, `EMT_Signed`, `PI3K_AKT_mTOR_Glycolysis`, `Prolif_E2F_G2M`, and `BER_8oxoG_Repair` (`PARP1`, `APEX1` up). However, verbatim XML auditing identifies an internal eradication-status tension (`"100% eradication rates after 2 weeks"` in Methods vs residual intracellular persistence invoked for incomplete TKI resensitization) with zero post-antibiotic RNA-seq arm. We provide a 4-variable washed-passage dilution bound (`2^(-n(1 + t_d/t_half))`) to separate occult intracellular persistence from epigenetic autonomy directly (`https://doi.org/10.5281/zenodo.24669250`).

---

## 3. Science Media & High-Trust Substack Pitch Notes (1-Paragraph Story Tips)

### A. Derek Lowe (*In The Pipeline*, Science)
**Subject:** Story tip: 99.46% of DepMap 24Q4 lines use undialyzed FBS + 7 CRC "metabolites" collapse into surgical Cefoxitin (interactive explorer)
> Hi Derek — thought this might be right up your alley on preclinical assay artifacts and biomarker traps. We just released an open CC0 forensic audit and zero-install interactive explorer (`https://r3l1c7.github.io/operational-sterility-oncology/`, DOI: `https://doi.org/10.5281/zenodo.24669250`) across `12.99M` clinical MS2 spectra, `1,303` DepMap/GDSC2/CTRPv2 cell lines, and `992` paired longitudinal cancer patients. Three concrete receipts: (1) `1,101/1,107` (`99.46%`) decoded DepMap 24Q4 cell lines are grown in undialyzed FBS (`RPMI vs DMEM` shifts `CRISPR_NAMPT` `p = 0.0024`), and adjusting for 2D doubling time attenuates `SLC29A1`/`CDA` gemcitabine correlations while exposing 3 growth/media-invariant collateral-sensitivity trapdoors (`NNMT` → ferroptosis; `KYNU` → `DHODHi`; `IDO1` → `Gemcitabine`/`GPX4`); (2) in MetaboLights `MTBLS15258`, 7 positive-mode CRC "metabolites" (including `"1-METHYLNICOTINAMIDE"`) collapse into in-source fragments of prophylactic IV Cefoxitin; and (3) `15/24` *Fusobacterium* `"urocanate reductase"` entries in UniProt (`7/7` oral *F. nucleatum*) are actually `His373 FrdA`. Every table and script is runnable locally and CC0.

### B. *Decoding Bio* / *Owl Posting* / *Century of Biology* / *Plenary Session*
**Subject:** Interactive oncology explorer: Does tumor DNA predict cell death? (44 DepMap endpoints, 992 longitudinal patients, 22 MS/MS traps)
> We built a zero-install interactive web explorer (`https://r3l1c7.github.io/operational-sterility-oncology/`, DOI: `https://doi.org/10.5281/zenodo.24669250`) mapping exactly where somatic mutations govern cancer survival (`11/13` oncogene controls) versus where fixed-genome metabolic/redox state takes over (`7/7` ferroptosis, `6/6` NAD⁺/NAMPT, plus `49.3%–65.0%` of `992` paired metastases progressing with zero new canonical lineage drivers while still recovering `EGFR T790M/C797S` and `AR_AMP`). It also includes a live DepMap media/doubling-time lie detector (`99.46%` undialyzed FBS), 22 quarantined clinical MS/MS traps (including 7 CRC metabolites collapsing into surgical Cefoxitin and `7/7` oral *F. nucleatum* lacking catalytic `UrdA`), and 3 CC0 turnkey 2-week wet-lab experiments any lab can run and own.

---

## 4. Zero-Ego Wet-Lab Outreach Briefs ("Run It, Own First & Last Authorship")

### A. ImP Immunotherapy Resistance Groups (Suissa et al., *Nature Medicine* June 2026; CPTAC-GC Wang & Olsen 2026)
**Subject:** Free CC0 follow-up experiment on ImP & ICB resistance: why oral *F. nucleatum* lacks UrdA + distributed `HAL × UrdA` model
> Congratulations on the landmark *Nature Medicine* paper linking circulating imidazole propionate (`ImP`) to cancer immunotherapy resistance across 1,714 patients. In an open CC0 forensic audit of `CPTAC-GC` (`PDC000614`/`PDC000621`) and UniProt (`https://r3l1c7.github.io/operational-sterility-oncology/`, DOI: `https://doi.org/10.5281/zenodo.24669250`), we found two directly testable findings for your `ImP` program:
> 1. **`7/7` (`100%`) oral *F. nucleatum* complex species (`Q8RH60`, `F7L3F6`) do NOT encode catalytic `UrdA`**—they encode `His352/373 FrdA` misannotated in UniProt—whereas they encode Step-1 `HAL` (`Q8RDU4`). In `CPTAC-GC` (`n = 146`), intratumoral `ImP/His` tracks the **distributed `HAL × Tyr373/Met373-UrdA` interaction** (`B3 β = +0.2931, p = 0.000634`, rank `p = 0.000128`), and raw `PDC000621` Orbitrap IQ-X MS2 requires CID30 `m/z 95/81` (`257×` inversion) to separate `ImP` from its exact-mass host isomer `1-MIAA`.
> 2. **Turnkey 2-week experiment (zero authorship expected):** Co-culture `HAL+` *F. nucleatum* + a `Tyr373 UrdA+` partner (*P. micra* `A0A0B4S278` or *F. varium* `A0ABN5JJN8`) with `[¹³C₆,¹⁵N₃]-L-histidine` vs single-species controls. Every sequence, alignment, and MS2 spectrum is CC0—please take it and run it if useful to your lab.

### B. DepMap / HPLM / Ferroptosis / `SLFN11` Groups (Broad DepMap, Cantor, Stockwell, Conrad, Zou, Pommier Labs)
**Subject:** Open CC0 audit of DepMap 24Q4 media/doubling-time confounding + 3 invariant collateral-sensitivity trapdoors for HPLM testing
> We built an open CC0 audit and interactive explorer (`https://r3l1c7.github.io/operational-sterility-oncology/`, DOI: `https://doi.org/10.5281/zenodo.24669250`) across `1,303` DepMap 24Q4 / CTRPv2 / GDSC2 cell lines showing: (1) `1,101/1,107` (`99.46%`) decoded formulations use undialyzed FBS and `RPMI vs DMEM` shifts `CRISPR_NAMPT` (`p = 0.0024`); (2) `SLC29A1`/`CDA` 2D gemcitabine correlations attenuate under doubling-time adjustment while `SLFN11` ranks #1 across all 3 platforms; and (3) **three Tier-1/2 growth+media-invariant collateral-sensitivity trapdoors** survive across `285` pairs (`NNMT`: Gemcitabine-res ↔ ferroptosis-sens; `KYNU`: `NAMPTi`-res ↔ `DHODHi`-sens; `IDO1`: `NAMPTi`-res ↔ `Gemcitabine`/`GPX4`-sens). All data and scripts are CC0—zero authorship strings attached if anyone in your lab wants to test these 3 trapdoors in HPLM.

### C. Mutational-Signature & Epigenetic-Plasticity Groups (Alexandrov, Stratton, Clevers, Cavalli Labs)
**Subject:** Open CC0 audit: 100% intact OGG1/MUTYH in top-quartile SBS18 TCGA-COADREAD + hit-and-run GSE140929 ion-transport collapse
> Sharing a compact CC0 reanalysis (`https://r3l1c7.github.io/operational-sterility-oncology/`, DOI: `https://doi.org/10.5281/zenodo.24669250`) motivated directly by your work on colibactin `SBS88` timing and transient PRC1 epigenetic tumorigenesis: in live PanCanAtlas `TCGA-COADREAD MSS` (`n = 444`) and `TCGA-STAD MSS` (`n = 334`), **`111/111` (`100.0%`)** and **`83/85` (`97.65%`)** of top-quartile `SBS18`/oxidative `C>A` tumors carry completely intact `OGG1` and `MUTYH` (consistent with Eq 2 competing-rate signature mimicry), while strictly mouse/batch-blocked reanalysis of `GSE140929` identifies `Epithelial_Ion_Transport` (`−1.1251 log2CPM`, `3/3` mice, `p_blk = 0.0111`) as the #1 module collapse following hit-and-run `pks+` CIN. Everything is CC0 and runnable in seconds.

---

## 5. High-Signal Launch Threads (Show HN / `#OncTwitter` / Bluesky / `r/bioinformatics`)

### Show HN Title & Opener
**Title:** `Show HN: Interactive oncology audit of 12.99M MS2 spectra, 1,303 DepMap lines & 992 patients`
**URL:** `https://r3l1c7.github.io/operational-sterility-oncology/`
**First Comment:**
> We audited 48 public clinical cancer archives (`12.99M` live MS2 spectra, `1,303` DepMap/GDSC2/CTRPv2 cell lines, `992` paired longitudinal MSK/GLASS patients, and `223` tumor-associated bacterial genomes) and put the live results into a zero-install interactive web explorer (all CC0 / MIT, runnable locally via `python reproducibility_capsule/verify_capsule.py`).
>
> Four concrete findings you can click through in 10 seconds:
> 1. **99.46% (`1,101/1,107`) of DepMap 24Q4 cell lines use undialyzed FBS**—`RPMI vs DMEM` shifts `CRISPR_NAMPT` (`p = 0.0024`), and 2D doubling-time adjustment kills naive `SLC29A1`/`CDA` gemcitabine correlations while leaving 3 invariant collateral-sensitivity trapdoors (`NNMT` → ferroptosis; `KYNU` → `DHODHi`; `IDO1` → `Gemcitabine`/`GPX4`).
> 2. **49.3%–65.0% of solid metastases across 992 paired patients acquire ZERO new canonical lineage drivers**, while the exact same pipeline recovers `EGFR T790M/C797S` (`16.1%`) and `AR_AMP`.
> 3. **7 published CRC "metabolites" in `MTBLS15258` (including `"1-METHYLNICOTINAMIDE"`) are actually in-source fragments of prophylactic surgical antibiotic IV Cefoxitin** caused by a `+H+` radical-cation software bug.
> 4. **15/24 (`62.5%`) *Fusobacterium* `"urocanate reductase"` entries in UniProt (`7/7` oral *F. nucleatum*) are actually `His373 FrdA`**—directly relevant to the June 2026 *Nature Medicine* finding linking microbial `ImP` to cancer immunotherapy resistance.
>
> We also released **3 turnkey 2-week wet-lab experiments under CC0** (zero authorship tax) and opened 17 verified audits/graveyard entries on `unsolvedscience.org` (PR #183, CI green). Feedback and attempts to break any claim are very welcome.

### X (`#OncTwitter` / `#MedTwitter`) & Bluesky (`#Oncology` / `#AcademicSky`) 6-Post Visual Thread
1. **Post 1 (attach `Figure_1_Oncology_Phase_Map.png`):** We audited 12.99M clinical cancer MS2 spectra, 1,303 DepMap/GDSC2/CTRPv2 cell lines & 992 paired longitudinal patients—and built a free interactive explorer so any oncologist can test whether DNA or cellular state governs their target in 10 seconds: https://r3l1c7.github.io/operational-sterility-oncology/ (1/6)
2. **Post 2 (attach `Figure_3_Fixed_Genome_vs_Drivers_and_Longitudinal.png`):** Why do so many lethal metastases show ZERO new actionable mutations on MSK-IMPACT? Across 992 paired patients (6 cBioPortal cohorts), 49.3%–65.0% progress with 0 new canonical lineage SNVs/indels or high-level CNAs—even while our identical pipeline cleanly recovers EGFR T790M/C797S (16.1%) & AR_AMP. (2/6)
3. **Post 3 (attach `Figure_4_Operational_Sterility_and_Collateral_Sensitivity.png`):** Preclinical warning: 99.46% (1,101/1,107) of DepMap 24Q4 lines are grown in undialyzed FBS. RPMI vs DMEM flips CRISPR_NAMPT (p=0.0024). Adjusting for growth+media attenuates 2D SLC29A1/CDA gemcitabine hits—but 3 collateral-sensitivity trapdoors hold solid: NNMT→ferroptosis, KYNU→DHODHi, IDO1→GEM/GPX4. (3/6)
4. **Post 4:** Immunotherapy tie-in (@NatureMedicine June 2026 linked ImP to ICB resistance across 1,714 patients): 15/24 Fusobacterium "UrdA" entries in UniProt—and 7/7 oral F. nucleatum—are actually His373 FrdA! Intratumoral ImP tracks a distributed microbial HAL × Tyr373-UrdA consortium (CPTAC-GC p=0.000634) & requires CID30 MS2 to separate ImP from host 1-MIAA. (4/6)
5. **Post 5:** Clinical MS/MS forensics across 12.99M spectra quarantined 22 recurring traps: 7 CRC "metabolites" in MTBLS15258 (incl. "1-methylnicotinamide") collapse into intraoperative IV Cefoxitin; 67.6% (25/37) naive bulk dual-phospho hits in PDC000615 collapse under parent-protein leakage. (5/6)
6. **Post 6:** Zero authorship tax (CC0 Public Domain): we packaged 3 turnkey 2-week wet-lab experiments (ImP isotope trace, HPLM collateral-sensitivity screen, washed-passage dilution assay) + full reproducibility capsule + 5 300-DPI figures. Take them, run them, own first & last authorship: https://r3l1c7.github.io/operational-sterility-oncology/ (DOI: `https://doi.org/10.5281/zenodo.24669250`) (6/6)
