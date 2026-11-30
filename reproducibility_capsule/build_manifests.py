"""
Generate deterministic SHA256_MANIFEST.json and SHA256_MANIFEST.csv for the
Operational Sterility and Cross-Kingdom Oncology reproducibility capsule (Version 23.0).

Hashes:
  1. Every file inside reproducibility_capsule/ (excluding SHA256_MANIFEST.json
     and SHA256_MANIFEST.csv themselves to avoid circular self-hashing).
  2. Certified parent-workspace anchor artifacts (Version 23.0/22.0/21.0/20.0 monographs,
     standalone Wave 1 & Wave 2 manuscripts, verified v23 bibliography, Figures 1-4
     PNG/SVG/PDF + provenance JSON, consolidated workstream JSONs including Strike 18A/B/C,
     and local PDC000621 Thermo .raw binaries). Cryptographic SHA-256 checksums verify
     file integrity and analytical provenance.
"""
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

CAP = Path(__file__).resolve().parent
ROOT = CAP.parent

SELF_EXCLUDED = {"SHA256_MANIFEST.json", "SHA256_MANIFEST.csv"}

WORKSPACE_ANCHORS = [
    ("monograph_current", "compiled/Operational_Sterility_and_Cross_Kingdom_Oncology_v23.md"),
    ("monograph_baseline", "compiled/Operational_Sterility_and_Cross_Kingdom_Oncology_v22.md"),
    ("monograph_baseline", "compiled/Operational_Sterility_and_Cross_Kingdom_Oncology_v21.md"),
    ("monograph_baseline", "compiled/Operational_Sterility_and_Cross_Kingdom_Oncology_v20.md"),
    ("standalone_manuscript", "publications/Wave1_NatureMethods_Operational_Sterility_Spectral_Forensics.md"),
    ("standalone_manuscript", "publications/Wave2_CancerDiscovery_Oncology_Phase_Boundary.md"),
    ("bibliography_verified", "data/redteam-verifier/v23_pubmed_verified.json"),
    ("bibliography_delta", "data/redteam-verifier/v23_new_pmids_verified.json"),
    ("figure_provenance", "figures/figure_data_provenance.json"),
    ("figure_png", "figures/Figure_1_Oncology_Phase_Map.png"),
    ("figure_png", "figures/Figure_2_Three_Axis_Hysteresis_Bifurcation.png"),
    ("figure_png", "figures/Figure_3_Fixed_Genome_vs_Drivers_and_Longitudinal.png"),
    ("figure_png", "figures/Figure_4_Operational_Sterility_and_Collateral_Sensitivity.png"),
    ("master_json", "strikes/strike18_v23_resolution/strike18a_trap22_bernardino_nulls.json"),
    ("master_json", "strikes/strike18_v23_resolution/strike18b_growth_dominance_rossiter.json"),
    ("master_json", "strikes/strike18_v23_resolution/strike18c_crossratio_prm_capsule.json"),
    ("master_json", "strikes/strike16_v21_resolution/strike16a_urda_crossfeeding_3iaa.json"),
    ("master_json", "strikes/strike16_v21_resolution/strike16b_nisch_locked_transfer.json"),
    ("master_json", "strikes/strike16_v21_resolution/strike16c_suissa2026_stats.json"),
    ("master_json", "strikes/strike14_v19_resolution/strike14c_phospho_trap19.json"),
    ("master_json", "strikes/strike13_v18_resolution/strike13a_null_histamine_res.json"),
    ("master_json", "strikes/strike12_final_unifiers/strike12c_crossratio_nad_stoich.json"),
    ("master_json", "strikes/strike10_breakthrough_links/strike10b_metabolome_cefoxitin_crossratio.json"),
    ("raw_binary", "strikes/strike2a_pdc000621_ms2/raw_files/ID_NIH_01_pos.raw"),
    ("raw_binary", "strikes/strike2a_pdc000621_ms2/raw_files/ID_NIH_01_100-800_pos.raw"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def classify_capsule_file(rel_posix: str) -> str:
    if rel_posix.startswith("spectra_exports/"):
        return "spectra_export"
    if rel_posix.startswith("enzymology_exports/"):
        return "enzymology_export"
    if rel_posix.startswith("strike18_exports/"):
        return "v23_audit_export"
    if rel_posix.endswith(".py"):
        return "verification_or_build_script"
    if rel_posix.endswith(".tsv"):
        return "accession_registry"
    if rel_posix == "requirements.txt":
        return "environment_spec"
    return "documentation"


def main():
    capsule_entries = []
    for p in sorted(CAP.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts:
            continue
        rel = p.relative_to(CAP).as_posix()
        if rel in SELF_EXCLUDED:
            continue
        capsule_entries.append({
            "scope": "capsule_file",
            "category": classify_capsule_file(rel),
            "relative_path": rel,
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })

    anchor_entries = []
    for cat, rel in WORKSPACE_ANCHORS:
        p = ROOT / rel
        if p.is_file():
            anchor_entries.append({
                "scope": "parent_workspace_anchor",
                "category": cat,
                "relative_path": rel,
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            })

    manifest = {
        "schema_version": "2.0",
        "release_tag": "v23.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "capsule_root": "reproducibility_capsule",
        "excluded_self_files": sorted(SELF_EXCLUDED),
        "counts": {
            "capsule_files": len(capsule_entries),
            "parent_workspace_anchors": len(anchor_entries),
            "total_entries": len(capsule_entries) + len(anchor_entries),
        },
        "capsule_files": capsule_entries,
        "parent_workspace_anchors": anchor_entries,
    }

    json_path = CAP / "SHA256_MANIFEST.json"
    json_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    csv_path = CAP / "SHA256_MANIFEST.csv"
    with open(csv_path, "w", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=["scope", "category", "relative_path", "bytes", "sha256"])
        w.writeheader()
        for row in capsule_entries + anchor_entries:
            w.writerow(row)

    print(
        f"Wrote {json_path.name} ({json_path.stat().st_size:,} B) and "
        f"{csv_path.name} ({csv_path.stat().st_size:,} B): "
        f"{len(capsule_entries)} capsule files + {len(anchor_entries)} workspace anchors."
    )


if __name__ == "__main__":
    main()
