# Operational Sterility and Cross-Kingdom Oncology — Reproducibility Capsule (Version 23.0)

**Archival Release:** Zenodo / GitHub Self-Contained Verification Capsule (`v23.0`)  
**Companion Monographs & Manuscripts:**
- *Operational Sterility and Reverse Operational Sterility Across 12.99 Million Clinical Cancer Spectra* (Wave 1 Resource)
- *A Positive-Control-Calibrated Predictive Dominance Boundary Between Genetic and Cellular-State Control of Cancer Cell Death and Progression* (Wave 2 Research Article)
- *Operational Sterility and Cross-Kingdom Oncology* (`v23.0` Integrated Reference Monograph)

---

## 1. Purpose and Scientific Scope

This reproducibility capsule provides a self-contained archive of the primary spectral exports, Universal Spectrum Identifier (USI) records, active-site enzymology alignments, quantitative growth-rate/media/predictive-dominance audits, heterogeneous-pool cross-ratio decompositions, clinical cohort accession registries, and deterministic verification scripts supporting our audit of **12.99 million clinical cancer mass spectra**, **22 quarantined spectral and bioinformatic attribution traps**, **two-step microbial histidine-to-imidazolepropionate (`HAL+ × UrdA+`) cross-feeding & host-pathway non-identifiability**, **DepMap 24Q4 growth-rate/media/dominance calibration**, and **15 fixed-genome perturbation cohorts**.

Every exported clinical spectrum in `spectra_exports/adjudicated_clinical_spectra.mgf` is traceable to a public repository accession (`PDC000621`, `MTBLS15258`, `MassBank`, or `PubChem/MoNA`) via a HUPO-PSI Universal Spectrum Identifier (`mzspec:<collection>:<msRun>:scan:<scanNumber>`) and a canonical peak-list SHA-256 digest. All quantitative spectral and multivariate distance metrics rely on exact Euclidean $L_2$, Manhattan $L_1$, exact mass error (ppm), and spectral entropy similarity; magnitude-discarding cosine similarity is excluded throughout.

---

## 2. Capsule Structure

```text
reproducibility_capsule/
├── README.md                                                        # Archival documentation and verification guide
├── requirements.txt                                                 # Pinned Python 3.10.11 scientific stack
├── DATA_ACCESSIONS.tsv                                              # 48 public repository accessions
├── SHA256_MANIFEST.json                                             # Machine-readable SHA-256 manifest (capsule + parent workspace anchors)
├── SHA256_MANIFEST.csv                                              # Tabular SHA-256 manifest synced 1:1 with JSON
├── verify_capsule.py                                                # Self-contained executable verification suite (exits 0 on pass)
├── build_spectra_exports.py                                         # Reproducible builder for MGF + USI catalog
├── build_accessions_and_enzymology_exports.py                       # Reproducible builder for DATA_ACCESSIONS.tsv + enzymology TSVs
├── build_manifests.py                                               # Deterministic SHA-256 manifest generator
├── spectra_exports/
│   ├── adjudicated_clinical_spectra.mgf                             # 31 high-resolution clinical Orbitrap & reference MS2 spectra (MGF)
│   └── spectral_usi_catalog.tsv                                     # 1:1 HUPO-PSI USI catalog with precursor accuracy, MSI level, & verdicts
├── enzymology_exports/
│   ├── urda_tyr373_hal_alignment_catalog.tsv                        # 230 species (223 CPTAC-GC + 7 controls) BLOSUM62 active-site calls
│   ├── fusobacterium_genus_urda_scan.tsv                            # 22 summary rows covering all 24 genus-wide Fusobacterium (taxid:848) hits
│   ├── crossfeeding_cptac_gc_summary.tsv                            # 72 identical complete-case (n=146) HAL+ x UrdA(Y/M)+ models (B0-B5 + Host12)
│   └── pdc000621_n13_imp_crossfeeding_cases.tsv                     # 13 raw PDC000621 gastric tumor cases (Pk2 ImP vs Pk1 1-MIAA, incl. C3L-06774.T)
└── strike18_exports/
    ├── strike18a_five_outcome_decomposition.tsv                     # 30 exact native-log2 & rank 5-outcome decomposition rows (His/Uro/ImP/ImP:His/ImP:Uro)
    ├── strike18a_guild_nulls_B1000.tsv                              # 27 B=1,000 abundance/prevalence-matched random taxonomic guild null benchmarks
    ├── strike18b_dominance_and_growth_audit.tsv                     # 45 multi-screen symmetric predictive dominance (D = D_S - D_G), WT_Ridge, & G_expanded rows
    ├── strike18b_collateral_285_growth_media_audit.tsv              # 300 rows (285 collateral switch pairs + 15 SLFN11 comparators across T0-T2 growth/media)
    ├── strike18b_depmap24q4_media_and_growth.tsv                    # 2,105 decoded DepMap 24Q4 models (measured doubling times, basal media, NA/NAM, FBS)
    └── strike18c_heterogeneous_crossratio_decomposition.tsv         # 30 exact 3-term heterogeneous-pool cross-ratio rows (ST005089, ST002283, PDC000615 VCL)
```

---

## 3. Quick-Start Verification

### 3.1 Environment Setup
Verified on **Python 3.10.11** (Windows and Linux compatible):

```bash
pip install -r requirements.txt
```

*(Optional raw-binary extras for direct Thermo `.raw`, `.mzML`, and Excel workbook re-extraction: `fisher-py==2.0.2`, `pymzml==2.6.1`, `openpyxl==3.1.5`.)*

### 3.2 Run the Automated Verification Suite
```bash
python verify_capsule.py
```

`verify_capsule.py` verifies file integrity and quantitative provenance across **10 independent checks** and exits with code **`0`** only when every check passes:
1. **File Presence:** Confirms all `18` required capsule deliverables exist and are non-empty.
2. **File-Integrity Checksums:** Verifies `SHA256_MANIFEST.json` and `SHA256_MANIFEST.csv` agree 1:1 and re-hashes every capsule file (`19` capsule files) plus parent-workspace anchor artifacts (`25` anchors including `v23.md`, `Wave 1`, `Wave 2`, `Figures 1–4`, verified bibliography, master JSONs, and local Thermo `.raw` binaries) when run inside the full workspace. *(SHA-256 checksums verify file integrity and exact provenance rather than independent biological replication.)*
3. **MGF Spectral Physics & Format Audit:** Parses all `31` spectra in `spectra_exports/adjudicated_clinical_spectra.mgf`, checks exact `PEAKLIST_SHA256` digests, and recomputes Gate 1 (`ImP` HCD `1.89:1`, CID `19.30:1` [`262.6x` vs. `1-MIAA`]), Trap #19 (`Euclidean L2(NA,INA) = 0.2742 << L2(NA,PA) = 1.1483`), `3-IAA`, `Phenyl sulfate`, `Cefoxitin` Trap #15, and phosphocholine isobar Traps `#1/#2` directly from exported MGF peaks.
4. **USI Catalog Bijection:** Verifies valid HUPO-PSI `mzspec:` syntax and strict 1:1 correspondence between `spectral_usi_catalog.tsv` and `adjudicated_clinical_spectra.mgf`.
5. **Public Accession Registry:** Validates `DATA_ACCESSIONS.tsv` (`48` public archives, zero empty identifiers or URLs).
6. **Enzymology & Version 23.0 Quantitative Audit TSVs:** Validates exact row counts and zero ragged rows across all `4` `enzymology_exports/` tables (`230 / 22 [24 genus hits: 4 Tyr373, 15 His373] / 72 / 13` rows) and all `6` `strike18_exports/` tables (`30 / 27 / 45 / 300 / 2,105 / 30` rows).
7. **Metric Guardrail Compliance:** Confirms no cosine similarity function calls appear in executable capsule scripts.

---

## 4. Provenance and Licensing

- **Manifest Exclusions:** `SHA256_MANIFEST.json` and `SHA256_MANIFEST.csv` hash every deliverable file in `reproducibility_capsule/` except the two manifest files themselves (avoiding circular self-hashing).
- **License:** Analysis code is released under the **MIT License**; exported tabular summaries, spectral catalogs, and documentation are released under **CC-BY-4.0**. Underlying clinical raw files remain subject to their originating public repository terms (NCI PDC, EBI MetaboLights, Metabolomics Workbench, NCBI GEO, PRIDE, NGDC OMIX, Mendeley Data).
