"""
utils.py
=========

Utility functions for BioVariantExplorer Pro

Author: Srishti Singh
"""

from __future__ import annotations

import pandas as pd


# ---------------------------------------------------------
# Summary Statistics
# ---------------------------------------------------------

def get_summary(df: pd.DataFrame) -> dict:
    """
    Generate overall dataset summary.
    """

    qual = df["QUAL"].dropna()

    summary = {
        "Total Variants": len(df),
        "Chromosomes": df["Chromosome"].nunique(),
        "PASS": (df["FILTER"] == "PASS").sum(),
        "Filtered": (df["FILTER"] != "PASS").sum(),
        "Average QUAL": round(qual.mean(), 2) if not qual.empty else 0,
        "Median QUAL": round(qual.median(), 2) if not qual.empty else 0,
        "Highest QUAL": qual.max() if not qual.empty else 0,
        "Lowest QUAL": qual.min() if not qual.empty else 0,
        "Missing QUAL": df["QUAL"].isna().sum(),
    }

    return summary


# ---------------------------------------------------------
# Variant Counts
# ---------------------------------------------------------

def variant_type_counts(df: pd.DataFrame) -> pd.DataFrame:
    """
    Count each variant type.
    """

    return (
        df["Variant Type"]
        .value_counts()
        .rename_axis("Variant Type")
        .reset_index(name="Count")
    )


# ---------------------------------------------------------
# Chromosome Counts
# ---------------------------------------------------------

def chromosome_counts(df: pd.DataFrame) -> pd.DataFrame:
    """
    Count variants per chromosome.
    """

    return (
        df.groupby("Chromosome")
        .size()
        .reset_index(name="Variants")
        .sort_values("Variants", ascending=False)
    )


# ---------------------------------------------------------
# FILTER Counts
# ---------------------------------------------------------

def filter_counts(df: pd.DataFrame) -> pd.DataFrame:
    """
    Count FILTER values.
    """

    return (
        df["FILTER"]
        .value_counts()
        .rename_axis("FILTER")
        .reset_index(name="Count")
    )


# ---------------------------------------------------------
# SNP / INDEL Ratio
# ---------------------------------------------------------

def snp_indel_ratio(df: pd.DataFrame):
    """
    Compute SNP to INDEL ratio.
    """

    snps = (df["Variant Type"] == "SNP").sum()

    indels = (
        (df["Variant Type"] == "Insertion").sum()
        +
        (df["Variant Type"] == "Deletion").sum()
    )

    if indels == 0:
        return None

    return round(snps / indels, 2)


# ---------------------------------------------------------
# Transition / Transversion Ratio
# ---------------------------------------------------------

def titv_ratio(df: pd.DataFrame):
    """
    Calculate Ti/Tv ratio.
    """

    transitions = {
        ("A", "G"),
        ("G", "A"),
        ("C", "T"),
        ("T", "C"),
    }

    tv = 0
    ti = 0

    snps = df[df["Variant Type"] == "SNP"]

    for _, row in snps.iterrows():

        pair = (
            row["Reference"],
            row["Alternate"]
        )

        if pair in transitions:
            ti += 1
        else:
            tv += 1

    if tv == 0:
        ratio = None
    else:
        ratio = round(ti / tv, 2)

    return {
        "Transitions": ti,
        "Transversions": tv,
        "Ti/Tv Ratio": ratio,
    }


# ---------------------------------------------------------
# QUAL Statistics
# ---------------------------------------------------------

def quality_statistics(df: pd.DataFrame):
    """
    QUAL summary.
    """

    qual = df["QUAL"].dropna()

    if qual.empty:

        return {}

    return {
        "Mean": round(qual.mean(), 2),
        "Median": round(qual.median(), 2),
        "Std Dev": round(qual.std(), 2),
        "Minimum": qual.min(),
        "Maximum": qual.max(),
    }


# ---------------------------------------------------------
# Variant Density
# ---------------------------------------------------------

def variant_density(df: pd.DataFrame):
    """
    Variants per chromosome.
    """

    density = (
        df.groupby("Chromosome")
        .size()
        .reset_index(name="Density")
    )

    return density


# ---------------------------------------------------------
# Advanced Filtering
# ---------------------------------------------------------

def filter_variants(
    df,
    chromosome="All",
    variant_type="All",
    filter_status="All",
    min_qual=0,
    max_qual=None,
):
    """
    Apply filters.
    """

    filtered = df.copy()

    if chromosome != "All":

        filtered = filtered[
            filtered["Chromosome"] == chromosome
        ]

    if variant_type != "All":

        filtered = filtered[
            filtered["Variant Type"] == variant_type
        ]

    if filter_status != "All":

        filtered = filtered[
            filtered["FILTER"] == filter_status
        ]

    if max_qual is None:

        max_qual = filtered["QUAL"].max()

    filtered = filtered[
        (filtered["QUAL"] >= min_qual)
        &
        (filtered["QUAL"] <= max_qual)
    ]

    return filtered


# ---------------------------------------------------------
# Position Search
# ---------------------------------------------------------

def search_variants(df, column, value):
    """
    Search any column.
    """

    if value == "":
        return df

    return df[
        df[column]
        .astype(str)
        .str.contains(
            str(value),
            case=False,
            na=False,
        )
    ]


# ---------------------------------------------------------
# CSV Export
# ---------------------------------------------------------

def export_csv(df):
    """
    Export DataFrame.
    """

    return df.to_csv(index=False).encode("utf-8")