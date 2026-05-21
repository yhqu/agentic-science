"""Per-paper experiment extraction from abstracts.

Parses each abstract using keyword dictionaries (cell lines, animal models,
assays, endpoints) and records what was found.

Inputs:
    --input PATH        preclinical_search_results.csv
    --output-dir DIR    where extraction CSV is written.

Outputs:
    <output_dir>/experiment_extraction.csv

Example:
    python extract_experiments.py --input out/preclinical_search_results.csv \
        --output-dir out/
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Any

try:
    import pandas as pd
except ImportError:
    sys.exit("Install pandas with: pip install pandas")


IN_VITRO_KEYWORDS = [
    "cell line", "cell lines", "cell culture", "in vitro", "cultured cells",
    "transfect", "transduct", "knockdown", "overexpress", "overexpression",
    "siRNA", "shRNA", "CRISPR", "sgRNA",
    "co-culture", "monolayer", "spheroid", "organoid",
]

CELL_LINE_NAMES = [
    "MCF-7", "MCF7", "MDA-MB-231", "MDA-MB-468", "T47D", "BT-474", "BT474",
    "BT-549", "BT549", "MDA-MB-453", "CAL-51", "HCC1937", "HCC1806",
    "SK-BR-3", "SKBR3", "ZR-75", "4T1", "EMT6",
    "HeLa", "HEK293", "HEK-293", "293T", "HEK293T",
    "A549", "H1299", "H460", "H1975", "PC9", "HCC827",
    "HCT116", "HT29", "SW480", "SW620", "LoVo", "Caco-2",
    "U87", "U251", "T98G", "LN229",
    "PC3", "PC-3", "LNCaP", "DU145", "22Rv1", "VCaP",
    "K562", "HL60", "HL-60", "Jurkat", "THP-1", "U937",
    "HepG2", "Hep3B", "Huh7", "SMMC-7721",
    "PANC-1", "MiaPaCa-2", "BxPC-3", "AsPC-1",
    "A375", "SK-MEL-28", "B16", "B16F10",
    "OVCAR3", "SKOV3", "A2780",
    "CHO", "NIH3T3", "3T3", "COS-7",
    "Raji", "Ramos", "Daudi",
    "SH-SY5Y", "Neuro-2a", "N2a",
    "RAW264.7", "RAW 264.7", "J774",
]

ASSAY_KEYWORDS: dict[str, list[str]] = {
    "viability": [
        "viability", "MTT", "CCK-8", "CCK8", "WST", "cell counting",
        "CellTiter", "MTS", "XTT", "alamarBlue", "resazurin",
        "cytotoxicity", "IC50", "EC50", "dose-response",
    ],
    "proliferation": [
        "proliferation", "colony formation", "clonogenic", "BrdU", "EdU",
        "Ki-67", "Ki67", "cell growth", "growth curve", "doubling time",
    ],
    "apoptosis": [
        "apoptosis", "annexin", "caspase", "TUNEL", "cell death",
        "sub-G1", "programmed cell death", "Bcl-2", "BAX",
        "cleaved PARP", "cytochrome c release",
    ],
    "migration_invasion": [
        "migration", "invasion", "wound healing", "transwell", "Boyden",
        "scratch assay", "chemotaxis", "Matrigel",
    ],
    "gene_expression": [
        "qPCR", "RT-PCR", "real-time PCR", "qRT-PCR",
        "mRNA expression", "RNA-seq", "RNAseq", "transcriptom",
        "gene expression", "Northern blot",
    ],
    "protein_analysis": [
        "Western blot", "immunoblot", "ELISA", "immunoprecipitation",
        "phosphorylation", "Co-IP", "pull-down", "mass spectrometry",
        "proteomics", "immunofluorescence",
    ],
    "flow_cytometry": [
        "flow cytometry", "FACS", "cell cycle", "cell sorting",
        "intracellular staining", "surface marker",
    ],
    "reporter": [
        "luciferase", "reporter assay", "GFP", "fluorescent reporter",
        "dual-luciferase", "beta-galactosidase",
    ],
    "cell_signaling": [
        "signaling assay", "signaling pathway analysis",
        "phospho-", "kinase activity", "kinase assay",
        "pathway activation assay", "phosphoproteomics",
    ],
}

IN_VIVO_KEYWORDS = [
    "in vivo", "mouse", "mice", "murine", "rat", "rats",
    "xenograft", "allograft", "PDX", "patient-derived xenograft",
    "orthotopic", "subcutaneous", "tumor-bearing",
    "nude mice", "BALB/c", "C57BL/6", "SCID", "NSG", "NOD",
    "transgenic", "knockout mice", "knock-in",
    "animal model", "animal experiment", "preclinical model",
]

ANIMAL_MODEL_KEYWORDS: dict[str, list[str]] = {
    "xenograft": [
        "xenograft", "subcutaneous tumor", "subcutaneous implant",
        "orthotopic implant", "orthotopic model",
        "human tumor", "nude mice xenograft",
    ],
    "pdx": [
        "PDX", "patient-derived xenograft", "patient-derived model",
    ],
    "syngeneic": [
        "syngeneic", "allograft", "immunocompetent",
        "4T1", "CT26", "B16", "MC38", "LLC", "EMT6",
    ],
    "transgenic": [
        "transgenic", "knockout", "knock-in", "conditional knockout",
        "Cre-lox", "GEMM", "genetically engineered",
    ],
    "metastasis": [
        "metastasis model", "tail vein injection", "intracardiac",
        "metastatic", "lung metastasis", "liver metastasis",
        "spontaneous metastasis",
    ],
}

ENDPOINT_KEYWORDS: dict[str, list[str]] = {
    "tumor_growth": [
        "tumor volume", "tumor growth", "tumor weight", "tumor size",
        "tumor regression", "tumor inhibition", "anti-tumor",
        "tumor growth inhibition", "TGI",
    ],
    "survival": [
        "survival", "overall survival", "Kaplan-Meier",
        "median survival", "survival rate", "lifespan",
    ],
    "biomarker": [
        "biomarker", "serum level", "plasma level", "circulating",
        "pharmacodynamic", "PD marker",
    ],
    "imaging": [
        "bioluminescence", "in vivo imaging", "PET", "MRI", "CT scan",
        "IVIS", "fluorescence imaging", "ultrasound",
    ],
    "histology": [
        "histology", "immunohistochemistry", "IHC", "H&E",
        "histopathology", "tissue staining", "TUNEL staining",
    ],
    "pharmacokinetics": [
        "pharmacokinetic", "PK", "half-life", "bioavailability",
        "AUC", "Cmax", "clearance", "distribution",
    ],
    "toxicity": [
        "toxicity", "body weight", "adverse", "tolerability",
        "maximum tolerated dose", "MTD", "safety", "organ toxicity",
    ],
}

FINDING_KEYWORDS = [
    "significantly", "inhibited", "reduced", "suppressed", "attenuated",
    "enhanced", "increased", "promoted", "induced", "abolished",
    "demonstrated", "showed", "revealed", "observed",
    "decreased", "elevated", "impaired", "restored", "abrogated",
    "potentiated", "synergistic", "additive", "antagonistic",
]


def _ci_contains(text: str, terms: list[str]) -> list[str]:
    """Return terms found in text (case-insensitive)."""
    low = text.lower()
    return [t for t in terms if t.lower() in low]


def _find_cell_lines(text: str) -> list[str]:
    """Find cell line names with word-boundary matching."""
    found: list[str] = []
    for name in CELL_LINE_NAMES:
        pattern = r"\b" + re.escape(name) + r"\b"
        if re.search(pattern, text, re.IGNORECASE):
            found.append(name)
    return sorted(set(found))


def _classify_categories(text: str, categories: dict[str, list[str]]) -> list[str]:
    found = []
    for cat, terms in categories.items():
        if _ci_contains(text, terms):
            found.append(cat)
    return found


def extract_one(paper: dict[str, Any]) -> dict[str, Any]:
    """Extract experiment metadata from a single paper dictionary."""
    text = " ".join([
        paper.get("title", "") or "",
        paper.get("abstract", "") or "",
        paper.get("takeaway", "") or "",
    ])

    in_vitro = bool(_ci_contains(text, IN_VITRO_KEYWORDS))
    in_vivo = bool(_ci_contains(text, IN_VIVO_KEYWORDS))

    if in_vitro and in_vivo:
        exp_type = "both"
    elif in_vitro:
        exp_type = "in_vitro"
    elif in_vivo:
        exp_type = "in_vivo"
    else:
        exp_type = "unclassified"

    cell_lines = _find_cell_lines(text)
    assays = _classify_categories(text, ASSAY_KEYWORDS)
    animal_models = _classify_categories(text, ANIMAL_MODEL_KEYWORDS)
    endpoints = _classify_categories(text, ENDPOINT_KEYWORDS)
    findings = _ci_contains(text, FINDING_KEYWORDS)

    return {
        "title": paper.get("title", ""),
        "doi": paper.get("doi", ""),
        "pmid": paper.get("pmid", ""),
        "url": paper.get("url", ""),
        "experiment_type": exp_type,
        "cell_lines": ";".join(cell_lines),
        "assay_categories": ";".join(assays),
        "animal_models": ";".join(animal_models),
        "endpoint_categories": ";".join(endpoints),
        "finding_keywords": ";".join(findings),
        "n_cell_lines": len(cell_lines),
        "n_assays": len(assays),
        "n_models": len(animal_models),
        "n_endpoints": len(endpoints),
    }


def extract_all_experiments(
    results: list[dict[str, Any]],
    output_dir: str | Path = "preclinical_results",
) -> list[dict[str, Any]]:
    """Run extraction on all papers and save CSV."""
    print(f"\nExtracting experiments from {len(results)} papers...")
    rows = [extract_one(p) for p in results]
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    csv_path = out / "experiment_extraction.csv"
    pd.DataFrame(rows).to_csv(csv_path, index=False, encoding="utf-8")
    n_both = sum(1 for r in rows if r["experiment_type"] == "both")
    n_vitro = sum(1 for r in rows if r["experiment_type"] == "in_vitro")
    n_vivo = sum(1 for r in rows if r["experiment_type"] == "in_vivo")
    print(f"✓ Experiment extraction completed: {len(rows)} rows "
          f"(both={n_both}, in_vitro={n_vitro}, in_vivo={n_vivo}) / {csv_path}")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract experiments from abstracts.")
    parser.add_argument("--input", required=True,
                        help="preclinical_search_results.csv")
    parser.add_argument("--output-dir", default="preclinical_results")
    args = parser.parse_args()

    df = pd.read_csv(args.input)
    papers = df.to_dict(orient="records")
    extract_all_experiments(papers, output_dir=args.output_dir)


if __name__ == "__main__":
    main()
