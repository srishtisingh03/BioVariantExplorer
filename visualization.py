"""
visualization.py
================

Professional Plotly visualizations for
BioVariantExplorer Pro

Author: Srishti Singh
"""

from __future__ import annotations

import plotly.express as px
import plotly.graph_objects as go


# ---------------------------------------------------------
# Theme
# ---------------------------------------------------------

TEMPLATE = "plotly_white"


# ---------------------------------------------------------
# Chromosome Distribution
# ---------------------------------------------------------

def chromosome_bar_chart(df):

    counts = (
        df.groupby("Chromosome")
        .size()
        .reset_index(name="Variants")
    )

    fig = px.bar(
        counts,
        x="Chromosome",
        y="Variants",
        text="Variants",
        color="Variants",
        color_continuous_scale="Blues",
        title="Variants per Chromosome",
        template=TEMPLATE,
    )

    fig.update_layout(height=500)

    return fig


# ---------------------------------------------------------
# Variant Type Pie
# ---------------------------------------------------------

def variant_type_pie(df):

    counts = (
        df.groupby("Variant Type")
        .size()
        .reset_index(name="Count")
    )

    fig = px.pie(
        counts,
        names="Variant Type",
        values="Count",
        hole=0.45,
        template=TEMPLATE,
        title="Variant Type Distribution",
    )

    fig.update_traces(textposition="inside")

    return fig


# ---------------------------------------------------------
# QUAL Histogram
# ---------------------------------------------------------

def qual_histogram(df):

    qual = df.dropna(subset=["QUAL"])

    fig = px.histogram(
        qual,
        x="QUAL",
        nbins=30,
        template=TEMPLATE,
        title="QUAL Score Distribution",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# QUAL Boxplot
# ---------------------------------------------------------

def quality_boxplot(df):

    qual = df.dropna(subset=["QUAL"])

    fig = px.box(
        qual,
        y="QUAL",
        points="outliers",
        template=TEMPLATE,
        title="QUAL Boxplot",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# PASS vs FILTER
# ---------------------------------------------------------

def filter_bar_chart(df):

    counts = (
        df.groupby("FILTER")
        .size()
        .reset_index(name="Count")
    )

    fig = px.bar(
        counts,
        x="FILTER",
        y="Count",
        text="Count",
        color="FILTER",
        template=TEMPLATE,
        title="Filter Status",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# Top Chromosomes
# ---------------------------------------------------------

def top_chromosomes(df, top_n=10):

    counts = (
        df.groupby("Chromosome")
        .size()
        .reset_index(name="Variants")
        .sort_values(
            "Variants",
            ascending=False,
        )
        .head(top_n)
    )

    fig = px.bar(
        counts,
        x="Chromosome",
        y="Variants",
        text="Variants",
        color="Variants",
        color_continuous_scale="Viridis",
        template=TEMPLATE,
        title=f"Top {top_n} Chromosomes",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# Heatmap
# ---------------------------------------------------------

def variant_heatmap(df):

    heat = (
        df.groupby(
            [
                "Chromosome",
                "Variant Type",
            ]
        )
        .size()
        .reset_index(name="Count")
    )

    fig = px.density_heatmap(
        heat,
        x="Chromosome",
        y="Variant Type",
        z="Count",
        template=TEMPLATE,
        title="Chromosome vs Variant Type",
    )

    fig.update_layout(height=500)

    return fig


# ---------------------------------------------------------
# Position vs QUAL
# ---------------------------------------------------------

def scatter_quality(df):

    qual = df.dropna(subset=["QUAL"])

    fig = px.scatter(
        qual,
        x="Position",
        y="QUAL",
        color="Variant Type",
        hover_data=[
            "Chromosome",
            "Reference",
            "Alternate",
        ],
        template=TEMPLATE,
        title="Position vs QUAL",
    )

    fig.update_layout(height=500)

    return fig


# ---------------------------------------------------------
# Variant Density
# ---------------------------------------------------------

def density_plot(df):

    counts = (
        df.groupby("Chromosome")
        .size()
        .reset_index(name="Density")
    )

    fig = px.line(
        counts,
        x="Chromosome",
        y="Density",
        markers=True,
        template=TEMPLATE,
        title="Variant Density",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# Cumulative Variants
# ---------------------------------------------------------

def cumulative_variants(df):

    temp = (
        df.sort_values("Position")
        .reset_index(drop=True)
    )

    temp["Cumulative"] = temp.index + 1

    fig = px.line(
        temp,
        x="Position",
        y="Cumulative",
        template=TEMPLATE,
        title="Cumulative Variant Distribution",
    )

    fig.update_layout(height=450)

    return fig


# ---------------------------------------------------------
# SNP vs INDEL
# ---------------------------------------------------------

def snp_indel_chart(df):

    snps = (df["Variant Type"] == "SNP").sum()

    indels = (
        (df["Variant Type"] == "Insertion").sum()
        +
        (df["Variant Type"] == "Deletion").sum()
    )

    fig = go.Figure()

    fig.add_trace(
        go.Bar(
            x=["SNP", "INDEL"],
            y=[snps, indels],
        )
    )

    fig.update_layout(
        title="SNP vs INDEL",
        template=TEMPLATE,
        height=400,
    )

    return fig


# ---------------------------------------------------------
# QUAL Cumulative Curve
# ---------------------------------------------------------

def qual_cumulative(df):

    qual = (
        df.dropna(subset=["QUAL"])
        .sort_values("QUAL")
    )

    qual["Rank"] = range(
        1,
        len(qual) + 1,
    )

    fig = px.line(
        qual,
        x="Rank",
        y="QUAL",
        template=TEMPLATE,
        title="QUAL Cumulative Curve",
    )

    fig.update_layout(height=450)

    return fig