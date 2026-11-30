"""
Generates archival-grade public accession registry (DATA_ACCESSIONS.tsv) and
tabular microbial enzymology exports (enzymology_exports/*.tsv) for the
Zenodo / GitHub Reproducibility Capsule from verified primary JSON outputs.

Pure deterministic tabular export with full provenance tracking.
"""
import csv
import json
from pathlib import Path

ROOT = Path(str(pathlib.Path(__file__).resolve().parent.parent))
CAP = ROOT / "reproducibility_capsule"
ENZ_DIR = CAP / "enzymology_exports"
ENZ_DIR.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------
# 1. COMPLETE PUBLIC ARCHIVE & COHORT REGISTRY (DATA_ACCESSIONS.tsv)
# ------------------------------------------------------------------
ACCESSIONS = [
    # Clinical Proteomics, Phosphoproteomics, Metabolomics & Spatial Imaging
    ("PDC000614", "NCI Proteomic Data Commons (PDC)", "TMTpro-18 Proteomics (Orbitrap Ascend)", "Gastric Adenocarcinoma (CPTAC-GC; Wang & Olsen 2026)", "Primary_Live_Audit", "13 plexes (325 files; 5 plexes / 125 files / 7,592,111 MS2 deep-searched; 159 T + 30 NAT)", "Tables 4, 5, 6, 12", "https://pdc.cancer.gov/pdc/study/PDC000614"),
    ("PDC000615", "NCI Proteomic Data Commons (PDC)", "TMTpro-18 Phosphoproteomics", "Gastric Adenocarcinoma (CPTAC-GC; Wang & Olsen 2026)", "Primary_Live_Audit", "149-157 tumors; 162 DDR phosphosites + global kinase/mTORC1/NFkB signaling + parent-protein cross-ratio control (VCL)", "Sections 3.3, 6.2, 6.5, 7.2", "https://pdc.cancer.gov/pdc/study/PDC000615"),
    ("PDC000621", "NCI Proteomic Data Commons (PDC)", "LC-MS/MS Metabolomics (Orbitrap IQ-X .raw)", "Gastric Adenocarcinoma (CPTAC-GC; Wang & Olsen 2026)", "Primary_Live_Audit", "920 deposited .raw files; 16 full-range ID_NIH + 48 patient/QC .raw runs audited (31,905 MS2 scans; n=13-20 tumors)", "Tables 4, 12, 13; Traps #5, #15, #19", "https://pdc.cancer.gov/pdc/study/PDC000621"),
    ("MTBLS15258", "EBI MetaboLights", "LC-MS/MS Untargeted Lipidomics/Metabolomics (.mzXML)", "Primary CRC + Matched CRLM (100% Treatment-Naive)", "Primary_Live_Audit", "440 unique .mzXML files (394 primary discovery: 4,592,075 MS2 + 46 paired Para: +537,469 MS2; 656 total deposited)", "Tables 4, 8, 9; Traps #10-#15", "https://www.ebi.ac.uk/metabolights/MTBLS15258"),
    ("MTBLS13095", "EBI MetaboLights", "LC-MS/MS Untargeted Lipidomics", "Primary Colorectal Carcinoma", "Primary_Live_Audit", "10 primary CRCs; 57,394 negative-mode MS2 scans (native Lipid 654 / GS653 recovery in Con-5)", "Table 4; Section 5.1", "https://www.ebi.ac.uk/metabolights/MTBLS13095"),
    ("MTBLS13729", "EBI MetaboLights", "LC-MS/MS Untargeted DDA Lipidomics", "Clinical Cancer Tissue Cohort (RP-neg)", "Primary_Live_Audit", "76,286 negative-mode MS2 scans in deduplicated 720,169 clinical DDA benchmark", "Table 4; Section 2", "https://www.ebi.ac.uk/metabolights/MTBLS13729"),
    ("MTBLS13119", "EBI MetaboLights", "LC-MS/MS Untargeted DDA Lipidomics", "Clinical Cancer Tissue Cohort", "Primary_Live_Audit", "Part of 720,169 deduplicated clinical DDA MS2 sampling-starvation audit", "Table 4; Section 2", "https://www.ebi.ac.uk/metabolights/MTBLS13119"),
    ("MTBLS15966", "EBI MetaboLights", "LC-MS/MS Metabolomics", "Lactobacillus sakei LZ217 Probiotic Cohort", "Primary_Live_Audit", "Reference probiotic nicotinate/NAD salvage metabolomics audit", "Table 11; Section 6.3", "https://www.ebi.ac.uk/metabolights/MTBLS15966"),
    ("MTBLS289", "EBI MetaboLights", "DESI-MSI Spatial Lipidomics", "Human Colorectal Carcinoma (Gerbig 2012 / Chen 2025)", "Primary_Live_Audit", "523,372 CRC spatial spectra; 522,891 negative-mode pixels across 46 sections", "Table 4; Traps #2, #7", "https://www.ebi.ac.uk/metabolights/MTBLS289"),
    ("MTBLS273", "EBI MetaboLights", "DESI-MSI Spatial Lipidomics", "Human Breast Carcinoma (Guenther 2015)", "Primary_Live_Audit", "554,390 breast spatial spectra across 111 sections (4 Tumour=1); Trap #1 PC+HCOO- identity", "Table 4; Trap #1", "https://www.ebi.ac.uk/metabolights/MTBLS273"),
    ("OMIX002397", "NGDC OMIX", "AFADESI-MSI Spatial Metabolomics + Visium ST", "Human Gastric Carcinoma (Sun et al. 2023)", "Primary_Live_Audit", "76,097 gastric spatial spectra (4 of 7 AFADESI-MSI cases with Visium ST)", "Table 4; Section 2", "https://ngdc.cncb.ac.cn/omix/release/OMIX002397"),
    ("ST005089", "Metabolomics Workbench", "MTBE Fusion Lumos DDA Lipidomics", "Human Brain Metastasis / Clinical Tissues", "Primary_Live_Audit", "387,791 hydrophobic MS2 scans + exact 0.45% Generalized Cross-Ratio calibration", "Table 4; Section 5.2", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST005089"),
    ("ST003705", "Metabolomics Workbench", "MTBE Scheduled MRM Lipidomics (mzML)", "Resected Human NTM-PD Lung (Kim et al. 2026)", "Primary_Live_Audit", "58 lung mzML files (23 tissues + 4 QCs + 2 blanks x 2 polarities; 22,448 tissue / 28,304 total SRM chromatograms)", "Table 4; Section 2", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST003705"),
    ("ST003606", "Metabolomics Workbench", "Q Exactive MS1-Only Metabolomics (RAW)", "Murine E. coli-Exposed BMDMs (Lesbats et al. 2025)", "Primary_Live_Audit", "76 samples (152 RAW files; 117,102 MS1 scans, 0 MS2 scans; Trap #8 cadaverine audit)", "Table 4; Trap #8", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST003606"),
    ("ST001641", "Metabolomics Workbench", "Multi-Platform CSH-QTOF ESI Lipidomics", "Human Hepatocellular Carcinoma (HCC)", "Primary_Live_Audit", "Clinical DDA sampling-starvation & mwtab metadata audit", "Table 4; Section 2", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST001641"),
    ("ST002283", "Metabolomics Workbench", "Folch + AcquireX Blank-Excluded DDA Lipidomics", "Postmortem Human Cortical Bone (Bonicelli et al. 2022)", "Positive_Benchmark", "962,544 MS2 scans (quarantined from 12.99M live denominator; Ornithine lipid 31:0 & Sulfobacin B positive recovery)", "Table 4; Section 2", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST002283"),
    ("ST003928", "Metabolomics Workbench", "Plasma/Tissue ImP Metabolomics (Mastrangelo 2025)", "Atherosclerosis / ImP Myeloid Signaling (Mastrangelo et al. 2025)", "Reference_Context", "Companion metabolomics archive (with ST003929, ST003932, ST003938) to GSE297831/GSE298392/PXD063955", "Section 6.5; Table 13", "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID=ST003928"),
    ("PXD063955", "PRIDE / ProteomeXchange", "Quantitative Phosphoproteomics", "ImP (10 uM) +/- AGN192403 in BMDMs/MEFs (Mastrangelo et al. 2025)", "Reference_Context", "43 raw files verifying NISCH/I1R -> mTORC1/p-S6 signaling axis", "Section 6.5; Table 13", "https://www.ebi.ac.uk/pride/archive/projects/PXD063955"),
    ("PXD078073", "PRIDE / ProteomeXchange (MSV000101738)", "Fe-IMAC Global Phosphoproteomics", "Primary HFFs: Vaccinia VGF vs Human EGF (Pant et al. 2026)", "Reference_Context", ">8,350 reproducibly quantified phosphosites paired with GSE330466", "Section 7.2; Table 3", "https://www.ebi.ac.uk/pride/archive/projects/PXD078073"),
    # 15 Live-Audited Fixed-Genome / Interventional / Myeloid GEO Cohorts
    ("GSE42125", "NCBI GEO", "Microarray Transcriptomics (GPL3921)", "HMT-3522 T4-2 3D lrECM Reversion +/- AIIB2 (Parikh et al. 2014)", "Live_GEO_Cohort_01", "n=3v3 fixed-genome ECM reversion calibrated against TCGA-BRCA", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42125"),
    ("GSE127887", "NCBI GEO", "Bulk RNA-seq", "SUM159 Hydrogel Stiffness 8.0 vs 0.5 kPa (Watson et al. 2021)", "Live_GEO_Cohort_02", "n=3v3 zero-drug pure mechanotransduction calibrated against TCGA-BRCA", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127887"),
    ("GSE201404", "NCBI GEO", "Bulk RNA-seq", "KYSE-30/70 ESCC Ivermectin vs DMSO (Liu et al. 2024)", "Live_GEO_Cohort_03", "Pooled n=4v6; reclassified to pharmacological ROS/ATF4/ER-stress perturbation", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201404"),
    ("GSE228690", "NCBI GEO", "Bulk RNA-seq (paired with GSE228691)", "NCI-N87 Gastric Carcinoma siPIEZO1 vs Yoda1 (Chen et al. 2023)", "Live_GEO_Cohort_04", "Descriptive n=1/arm bidirectional mechano-channel inversion", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228690"),
    ("GSE90944", "NCBI GEO", "Bulk RNA-seq", "HT-29 CRC Live F. nucleatum vs Ctrl (Yu et al. 2017)", "Live_GEO_Cohort_05", "n=3v3 time-matched bacterial perturbation + DDR replication-stress scoring", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90944"),
    ("GSE241656", "NCBI GEO", "Bulk RNA-seq", "DLD-1 CRC Cell-Free FnEV (OMVs) vs PBS (Zheng et al. 2024)", "Live_GEO_Cohort_06", "n=3v3 vesicle-mediated NFkB/YAP activation at fixed host genome", "Table 15; Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241656"),
    ("GSE245617", "NCBI GEO", "Bulk RNA-seq", "HCT116 CRC F. nucleatum WT vs Delta-radD (Zhang et al. 2024)", "Live_GEO_Cohort_07", "n=3v3 single-gene bacterial contrast; Trap #18 GSM template contamination audited", "Table 15; Trap #18", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245617"),
    ("GSE275727", "NCBI GEO", "Bulk RNA-seq", "AGS Gastric H. pylori WT vs Ctrl/Delta-cagA (Yu et al. 2026)", "Live_GEO_Cohort_08", "n=3v3 time-matched WT 5h vs Ctrl 5h; Trap #17 5h/6h/7h mismatch quarantined", "Table 15; Trap #17", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275727"),
    ("GSE162056", "NCBI GEO", "Bulk RNA-seq", "AGS Gastric H. pylori P12 WT vs Delta-cagA (Kontizas et al. 2020)", "Live_GEO_Cohort_09", "n=2v2 time-matched CagA NFkB/DDR replication-stress benchmark", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162056"),
    ("GSE132356", "NCBI GEO", "Bulk RNA-seq", "Bacteria-Free Pure CagA Expression (Kolinjivadi et al. 2022)", "Live_GEO_Cohort_10", "n=2v2 pure CagA HR-suppression / replication-stress benchmark", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132356"),
    ("GSE202165", "NCBI GEO", "Bulk RNA-seq", "MKN-28 Gastric H. pylori WT 6h vs Delta-htrA 6h / Ctrl 0h (Sharafutdinov et al. 2022)", "Live_GEO_Cohort_11", "n=4v4 polarized monolayer HR/NHEJ transcriptional tilt (0h baseline caveat disclosed)", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202165"),
    ("GSE270984", "NCBI GEO", "Bulk RNA-seq", "EBVaGC YCCEL1 & SNU-719 tet-MUC1shRNA (Ozawa et al. 2025)", "Live_GEO_Cohort_12", "n=3v3 per line; CDKN1A reactivation vs CDKN2A/KCNQ1 regulatory persistence", "Sections 1.4, 7.2; Table 2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270984"),
    ("GSE330466", "NCBI GEO", "Bulk RNA-seq", "Primary HFFs: Vaccinia VGF vs Human EGF (Pant et al. 2026)", "Live_GEO_Cohort_13", "n=18 (3v3 at 4h & 8h; 32,089 genes; 85.34%/64.48% relative L2 signaling divergence)", "Sections 1.6, 7.2; Table 3", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330466"),
    ("GSE297831", "NCBI GEO", "Bulk RNA-seq", "ImP (10 uM, 0h/1h/2h) in BMDMs, MEFs, MAECs (Mastrangelo et al. 2025)", "Live_GEO_Cohort_14", "n=27; BMDM Donor-3 M22/M23 label swap resolved via L2; locked myeloid ImP signatures", "Section 6.5; Table 13", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297831"),
    ("GSE298392", "NCBI GEO", "10x scRNA-seq", "Mouse Aorta ImP vs Ctrl (Mastrangelo et al. 2025)", "Live_GEO_Cohort_15", "11,880 QC cells across 8 pools; myeloid Nisch specificity (225.1 CPM) vs absent Mapk12/13 & Pdzk1", "Section 6.5; Table 13", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298392"),
    # Quarantined / Non-Carcinoma & Epigenetic Memory Reference GEO Cohorts
    ("GSE295296", "NCBI GEO", "Bulk RNA-seq", "HEK293T Mitochondrial Voltage Rescue IF1-KO + UCP4 (Mori et al. 2025)", "Quarantined_NonCarcinoma", "Non-carcinoma mitochondrial voltage perturbation quarantined outside Table 15", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295296"),
    ("GSE50444", "NCBI GEO", "Microarray (Pre-Row-Z-Scored Duplicate)", "HMT-3522 T4-2 Reversion (Matsubara & Bissell 2016)", "Excluded_Forensic_Audit", "Excluded as pre-row-z-scored duplicate of GSE42125", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50444"),
    ("GSE266891", "NCBI GEO", "Bulk RNA-seq", "Recombinant Host ANGPTL4 Treatment (Xie et al. 2024)", "Excluded_Forensic_Audit", "Excluded from bacterial perturbation set (recombinant host ligand, not live H. pylori)", "Section 7.2", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266891"),
    ("GSE37048", "NCBI GEO", "DNA Methylation / Transcriptomics", "Post-Clearance Epigenetic Memory Benchmark", "Reference_EpigeneticMemory", "Historical post-clearance epigenetic memory benchmark (with GSE107712, GSE108202, GSE230142)", "Section 1.4", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37048"),
    # Clinical Immunotherapy, Pan-Cancer Genomics & Functional Dependency Archives
    ("10.17632/fjp66dc7p4.1", "Mendeley Data (+ GitHub reviewed)", "Clinical ICI Metabolomics & Metagenomics", "ONCOBIOME / BIOBANKIO / PANDORE / AtezoTRIBE / PREVALUNG (Suissa et al., Nat Med 2026)", "Primary_Live_Audit", "21 Excel sheets (20 patient-level); BIOBANKIO Trans-urocanate/ImP 0.550x (p=0.0153); PRIMM controlled-access (0 public rows)", "Section 6.5; Table 13", "https://data.mendeley.com/datasets/fjp66dc7p4/1"),
    ("TCGA-GDC", "NCI Genomic Data Commons (GDC)", "WGS/WES, RNA-seq, 450K Methylation, Clinical", "COADREAD (n=532), STAD (n=409), BRCA (n=1,064), HNSC (n=487)", "Primary_Live_Audit", "2,492 primary carcinomas calibrating non-genetic variance, HPV 2x2 substitution, and TCGA-SD baseline", "Tables 2, 6, 15; Sections 3.3, 7.2", "https://portal.gdc.cancer.gov/"),
    ("DepMap-24Q4", "Broad Institute DepMap + CTRPv2 / GDSC2 / PRISM", "CRISPR Chronos & Drug Sensitivity Screens", "Pan-Cancer Human Cell Lines (>1,000 lines)", "Primary_Live_Audit", "11/13 oncogene dependencies vs 7/7 ferroptosis, 6/6 NAD+/NAMPT, and Gemcitabine SLC29A1/CDA wedge", "Tables 17, 18; Section 7.1, 7.4", "https://depmap.org/portal/"),
    ("egc_msk_2017", "cBioPortal", "Targeted Clinical Sequencing (SNV/Indel + CNA)", "Esophagogastric Primary -> Metastasis", "Primary_Live_Audit", "20 clonally verified pairs (65.0% zero new lineage drivers/CNAs)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=egc_msk_2017"),
    ("paired_bladder_2022", "cBioPortal", "Targeted/WES Clinical Sequencing", "Urothelial Primary -> Metastasis", "Primary_Live_Audit", "146 clonally verified pairs (60.3% zero new lineage drivers/CNAs)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=paired_bladder_2022"),
    ("crc_msk_2026", "cBioPortal", "Targeted Clinical Sequencing", "Colorectal Primary -> Metastasis/Recurrence", "Primary_Live_Audit", "208 clonally verified pairs (60.1% zero new lineage drivers/CNAs)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=crc_msk_2026"),
    ("msk_impact_2017", "cBioPortal", "MSK-IMPACT Pan-Cancer Sequencing", "Pan-Cancer Solid Primary -> Metastasis", "Primary_Live_Audit", "200 clonally verified pairs (51.5% zero new Core-45 drivers/CNAs; prostate AR pos ctrl)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=msk_impact_2017"),
    ("luad_mskcc_2023_met_organotropism", "cBioPortal", "Targeted Clinical Sequencing", "Lung Adenocarcinoma Primary -> Metastasis", "Primary_Live_Audit", "146 clonally verified pairs (140 CNA; 49.3% zero new drivers; EGFR T790M/C797S pos ctrl)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=luad_mskcc_2023_met_organotropism"),
    ("difg_glass", "cBioPortal / GLASS Consortium", "WES + CNA + Matched RNA-seq", "Diffuse Glioma Initial -> First Recurrence", "Primary_Live_Audit", "272 clonal DNA+CNA pairs + 123 triple-modality RNA pairs (48.1% fixed-driver >=1 SD shift)", "Table 16; Section 7.3", "https://www.cbioportal.org/study/summary?id=difg_glass"),
    # Structural Enzymology & Protein Sequence Databases
    ("UniProtKB-Q8CVD0", "UniProtKB / RCSB PDB (6T85, 6T86, 6T87, 6T88)", "Protein Sequences & X-Ray Crystal Structures", "Shewanella oneidensis UrdA + 223 CPTAC-GC Bacterial Species + Fusobacterium (taxid:848)", "Primary_Live_Audit", "Active-site Tyr373/Met373 vs His373 FrdA BLOSUM62 alignment + HAL (hutH) MIO triad census", "Trap #20; Tables 3, 11, 12; Section 6.2", "https://www.uniprot.org/uniprotkb/Q8CVD0"),
]

acc_path = CAP / "DATA_ACCESSIONS.tsv"
with open(acc_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["accession_id", "repository", "modality", "cancer_or_model", "cohort_role", "sample_or_scan_scope", "manuscript_anchor", "public_url"])
    for row in ACCESSIONS:
        w.writerow(row)
print(f"Wrote {acc_path.name}: {len(ACCESSIONS)} public accessions")

# ------------------------------------------------------------------
# 2. TABULAR MICROBIAL ENZYMOLOGY EXPORTS (FROM VERIFIED 16A JSON)
# ------------------------------------------------------------------
s16a = json.loads((ROOT / "strikes" / "strike16_v21_resolution" / "strike16a_urda_crossfeeding_3iaa.json").read_text(encoding="utf-8"))
p1 = s16a["part1_urda_tyr373_hal_alignment"]
p2 = s16a["part2_crossfeeding_models"]

# 2A. 223 CPTAC-GC bacterial species + 7 reference controls active-site table
cat_path = ENZ_DIR / "urda_tyr373_hal_alignment_catalog.tsv"
with open(cat_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow([
        "scope", "species", "cptac_n_pos", "cptac_mean_rpm", "urdA_status",
        "has_Tyr373_UrdA", "has_Met373_UrdA", "has_His373_FrdA",
        "best_acc", "aligned_res373", "aligned_pos373", "window_14aa",
        "aligned_res388", "pct_identity_Q8CVD0", "has_HAL_hutH", "hal_acc", "hal_MIO_triad", "has_HutU"
    ])
    for r in p1["reference_controls"]:
        bh = r.get("best_homolog") or {}
        hb = r.get("hal_best") or {}
        w.writerow([
            r.get("tag", "REF"), r["species"], "", "", r["urdA_status"],
            r["has_Tyr373_UrdA"], r["has_Met373_UrdA"], r["has_His373_FrdA"],
            bh.get("acc", ""), bh.get("res373", ""), bh.get("pos373", ""), bh.get("win373", ""),
            bh.get("res388", ""), bh.get("pct_id", ""), r["has_HAL_hutH"], hb.get("acc", ""), hb.get("mio_win", ""), r["has_HutU_urocanase"]
        ])
    for r in p1["cptac_gc_species"]:
        bh = r.get("best_homolog") or {}
        hb = r.get("hal_best") or {}
        w.writerow([
            "CPTAC_GC", r["species"], r.get("n_pos", ""), r.get("mean_rpm", ""), r["urdA_status"],
            r["has_Tyr373_UrdA"], r["has_Met373_UrdA"], r["has_His373_FrdA"],
            bh.get("acc", ""), bh.get("res373", ""), bh.get("pos373", ""), bh.get("win373", ""),
            bh.get("res388", ""), bh.get("pct_id", ""), r["has_HAL_hutH"], hb.get("acc", ""), hb.get("mio_win", ""), r["has_HutU_urocanase"]
        ])
print(f"Wrote {cat_path.name}: {len(p1['reference_controls']) + len(p1['cptac_gc_species'])} species rows")

# 2B. Genus-wide Fusobacterium (taxid:848) 24-entry Trap #20 verification table
fg_path = ENZ_DIR / "fusobacterium_genus_urda_scan.tsv"
fscan = p1["fusobacterium_genus_scan"]
with open(fg_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["category", "species_or_class", "count", "example_acc", "aligned_res373", "window_14aa", "pct_identity_Q8CVD0"])
    for cls, cnt in sorted(fscan["by_class"].items()):
        w.writerow(["GENUS_CLASS_TOTAL", cls, cnt, "", "", "", ""])
    for hit in fscan["tyr373_or_met373_hits"]:
        w.writerow(["AUTHENTIC_TYR373_HIT", hit["org"], 1, hit["acc"], f"{hit['res373']}{hit['pos373']}", hit["win373"], hit["pct_id"]])
    for sp, cnt in sorted(fscan["his373_species"].items()):
        w.writerow(["MISANNOTATED_HIS373_FRDA_SPECIES", sp, cnt, "", "H", "EIQTHP", ""])
print(f"Wrote {fg_path.name}: genus-wide Fusobacterium (taxid:848) Trap #20 table")

# 2C. CPTAC-GC (n=146) cross-feeding interactions + PDC000621 (n=13) case-level table
cf_path = ENZ_DIR / "crossfeeding_cptac_gc_summary.tsv"
with open(cf_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["endpoint", "interaction_pair", "baseline", "n", "beta_int", "se_hc3", "p_hc3", "beta_int_rank", "p_rank_hc3", "boot_ci_lo", "boot_ci_hi", "p_boot_2s", "subgroup_low_rho", "subgroup_high_rho"])
    for ep in ["ImP_over_His", "met_MIAA", "met_Nicotinate", "met_Phenol"]:
        for pair in ["HAL_all_x_UrdA_YM_all", "HAL_HutUneg_x_UrdA_YM_all", "Fuso_HAL_pos_x_UrdA_YM_nonFuso"]:
            for b in ["B0", "B1", "B3", "B4", "B5", "B3_Host12"]:
                v = p2["crossfeeding_interactions_cc146"][ep][pair][b]
                w.writerow([
                    ep, pair, b, v["n"], v["beta_int"], v["se_int_hc3"], v["p_int_hc3"],
                    v["beta_int_rank"], v["p_int_rank_hc3"], v["boot_95ci"][0], v["boot_95ci"][1], v["p_boot_2s"],
                    v["subgroup_x1_low"]["rho"], v["subgroup_x1_high"]["rho"]
                ])
print(f"Wrote {cf_path.name}: 72 cross-feeding interaction rows (identical complete-case n=146)")

pdc_path = ENZ_DIR / "pdc000621_n13_imp_crossfeeding_cases.tsv"
with open(pdc_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    cols = ["sid", "pk2_ImP", "pk1_MIAA", "pk2_over_pk1", "M_UrdA_YM_all", "M_UrdA_Tyr373", "M_UrdA_Met373", "M_HAL_all", "M_Fuso_HisFrdA4", "M_Fuso_HAL_pos", "M_Fuso_NecGoni2", "M_Selenomonas", "met_Urocanate"]
    w.writerow(cols)
    for row in sorted(p2["pdc000621_raw_n13"]["per_case_table"], key=lambda x: x["pk2_ImP"], reverse=True):
        w.writerow([row.get(c, "") for c in cols])
print(f"Wrote {pdc_path.name}: {len(p2['pdc000621_raw_n13']['per_case_table'])} raw PDC000621 tumor cases")
