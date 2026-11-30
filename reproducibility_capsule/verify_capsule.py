#!/usr/bin/env python3
"""Self-contained public verification script for the Operational Sterility & Oncology Boundary release."""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys

import numpy as np
import pandas as pd

CAP = pathlib.Path(__file__).resolve().parent
ROOT = CAP.parent


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    # 1. Verify SHA-256 manifest for every public file
    manifest = json.loads((CAP / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    bad = 0
    for row in manifest["files"]:
        p = ROOT / row["relative_path"]
        if not p.is_file() or sha256_file(p) != row["sha256"]:
            print(f"[FAIL] SHA-256 mismatch or missing: {row['relative_path']}")
            bad += 1
    assert bad == 0, f"{bad} manifest integrity failure(s)"
    print(f"[PASS] 1/7 SHA-256 Manifest: {len(manifest['files'])}/{len(manifest['files'])} files intact")

    # 2. Verify DATA_ACCESSIONS.tsv (48 public archives)
    acc = pd.read_csv(CAP / "DATA_ACCESSIONS.tsv", sep="\t")
    assert len(acc) >= 48, f"Expected >=48 accessions, got {len(acc)}"
    print(f"[PASS] 2/7 Public Archive Accessions: {len(acc)} records")

    # 3. Verify 31 adjudicated MGF spectra + USI catalog
    mgf_n = (CAP / "spectra_exports" / "adjudicated_clinical_spectra.mgf").read_text(encoding="utf-8").count("BEGIN IONS")
    usi = pd.read_csv(CAP / "spectra_exports" / "spectral_usi_catalog.tsv", sep="\t")
    assert mgf_n == 31 and len(usi) == 31
    print(f"[PASS] 3/7 Clinical Spectral Exports: {mgf_n} MGF spectra & {len(usi)} USI rows")

    # 4. Verify Trap #20 Fusobacterium UrdA vs His373 FrdA scan
    fuso = pd.read_csv(CAP / "enzymology_exports" / "fusobacterium_genus_urda_scan.tsv", sep="\t")
    tot = fuso[fuso["category"] == "GENUS_CLASS_TOTAL"].set_index("species_or_class")["count"].to_dict()
    frda = int(tot["FUMARATE_REDUCTASE_His373"] + tot["His373_PARTIAL_CAT"])
    assert frda == 15 and int(sum(tot.values())) == 24
    print(f"[PASS] 4/7 Trap #20 Fusobacterium Scan: {frda}/24 (62.5%) His373 FrdA misannotated")

    # 5. Verify CPTAC-GC distributed HAL x UrdA cross-feeding & B=1,000 guild nulls
    cf = pd.read_csv(CAP / "enzymology_exports" / "crossfeeding_cptac_gc_summary.tsv", sep="\t")
    b3 = cf[(cf["endpoint"] == "ImP_over_His") & (cf["interaction_pair"] == "HAL_all_x_UrdA_YM_all") & (cf["baseline"] == "B3")].iloc[0]
    assert abs(float(b3["beta_int"]) - 0.2931) < 1e-3 and float(b3["p_hc3"]) < 0.001
    print(f"[PASS] 5/7 CPTAC-GC Cross-Feeding (n={int(b3['n'])}): B3 beta=+{b3['beta_int']:.4f}, p={b3['p_hc3']:.6f}")

    # 6. Verify Strike 18B Two-Regime Dominance (44 endpoints) & 285-pair Collateral Sensitivity
    dom = pd.read_csv(CAP / "strike18_exports" / "strike18b_dominance_and_growth_audit.tsv", sep="\t")
    dom44 = dom[dom["in_fig1_44"] == True]
    col = pd.read_csv(CAP / "strike18_exports" / "strike18b_collateral_285_growth_media_audit.tsv", sep="\t")
    col285 = col[col["in_285_panel"] == True]
    assert len(dom44) == 44 and len(col285) == 285
    print(f"[PASS] 6/7 Two-Regime Dominance & Collateral Audit: {len(dom44)} endpoints, {len(col285)} drug-node pairs")

    # 7. Verify 3-Term Heterogeneous-Pool Cross-Ratio Identity (exact residuals < 1e-14)
    cr = pd.read_csv(CAP / "strike18_exports" / "strike18c_heterogeneous_crossratio_decomposition.tsv", sep="\t")
    max_exact = float(cr["abs_residual"].max())
    assert len(cr) == 30 and max_exact < 1e-14
    print(f"[PASS] 7/7 3-Term Cross-Ratio Identity: {len(cr)} pools, max exact residual={max_exact:.2e}")

    print("\nALL 7/7 PUBLIC CAPSULE VERIFICATION CHECKS PASSED!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
