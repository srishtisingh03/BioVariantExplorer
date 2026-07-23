"""
parser.py
===========

BioVariantExplorer Pro

Handles:
- .vcf
- .vcf.gz
- Automatic variant classification
- Missing values
- Multi-sample VCFs

Author: Srishti Singh
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd


# -----------------------------------------------------
# Variant Classification
# -----------------------------------------------------

def classify_variant(ref: str, alt: str) -> str:
    """
    Classify variant type.
    """

    if "," in alt:
        return "Multi-Allelic"

    if len(ref) == 1 and len(alt) == 1:
        return "SNP"

    if len(ref) == len(alt):
        return "MNP"

    if len(ref) < len(alt):
        return "Insertion"

    if len(ref) > len(alt):
        return "Deletion"

    return "Complex"


# -----------------------------------------------------
# Open File
# -----------------------------------------------------

def open_vcf(uploaded_file):
    """
    Supports .vcf and .vcf.gz
    """

    name = uploaded_file.name.lower()

    if name.endswith(".gz"):
        return gzip.open(uploaded_file, "rt")

    return (
        line.decode("utf-8")
        if isinstance(line, bytes)
        else line
        for line in uploaded_file
    )


# -----------------------------------------------------
# Parse INFO field
# -----------------------------------------------------

def parse_info(info: str) -> dict:
    """
    Convert INFO field into dictionary.
    """

    info_dict = {}

    if info in [".", "", None]:
        return info_dict

    for item in info.split(";"):

        if "=" in item:

            key, value = item.split("=", 1)

            info_dict[key] = value

        else:

            info_dict[item] = True

    return info_dict


# -----------------------------------------------------
# Parse VCF
# -----------------------------------------------------

def parse_vcf(uploaded_file) -> pd.DataFrame:
    """
    Read uploaded VCF into DataFrame.
    """

    rows = []

    header = []

    file = open_vcf(uploaded_file)

    for line in file:

        line = line.strip()

        if not line:
            continue

        if line.startswith("##"):
            continue

        if line.startswith("#CHROM"):

            header = line.lstrip("#").split("\t")

            continue

        cols = line.split("\t")

        if len(cols) < 8:
            continue

        record = {
            "Chromosome": cols[0],
            "Position": int(cols[1]),
            "ID": cols[2],
            "Reference": cols[3],
            "Alternate": cols[4],
            "QUAL": None if cols[5] == "." else float(cols[5]),
            "FILTER": cols[6],
            "INFO": cols[7],
            "Variant Type": classify_variant(cols[3], cols[4]),
        }

        if len(cols) > 8:
            record["FORMAT"] = cols[8]
        else:
            record["FORMAT"] = ""

        if len(cols) > 9:
            record["SAMPLE"] = cols[9]
        else:
            record["SAMPLE"] = ""

        info_dict = parse_info(cols[7])

        record["DP"] = info_dict.get("DP")

        record["AF"] = info_dict.get("AF")

        record["AC"] = info_dict.get("AC")

        rows.append(record)

    df = pd.DataFrame(rows)

    if df.empty:
        raise ValueError("No variants found in uploaded VCF.")

    numeric_cols = ["Position", "QUAL"]

    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    return df


# -----------------------------------------------------
# Metadata
# -----------------------------------------------------

def get_metadata(df: pd.DataFrame) -> dict:
    """
    Dataset metadata.
    """

    return {
        "variants": len(df),
        "chromosomes": df["Chromosome"].nunique(),
        "samples": 1 if "SAMPLE" in df.columns else 0,
        "columns": len(df.columns),
    }