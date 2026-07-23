"""
BioVariantExplorer Pro
======================

Interactive Variant Explorer built with Streamlit

Author: Srishti Singh
"""

from __future__ import annotations

import streamlit as st
import pandas as pd

from parser import parse_vcf
from utils import (
    get_summary,
    chromosome_counts,
    variant_type_counts,
    filter_counts,
    snp_indel_ratio,
    titv_ratio,
)

from visualization import (
    chromosome_bar_chart,
    variant_type_pie,
    qual_histogram,
    quality_boxplot,
    filter_bar_chart,
    top_chromosomes,
    variant_heatmap,
    scatter_quality,
    density_plot,
    cumulative_variants,
    snp_indel_chart,
    qual_cumulative,
)

# --------------------------------------------------------
# Page Configuration
# --------------------------------------------------------

st.set_page_config(
    page_title="BioVariantExplorer Pro",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# --------------------------------------------------------
# Header
# --------------------------------------------------------

st.title("🧬 BioVariantExplorer Pro")

st.markdown(
    """
Explore, filter and visualize genomic variants from
VCF files using an interactive dashboard.

Upload a `.vcf` or `.vcf.gz` file from the sidebar to begin.
"""
)

st.divider()

# --------------------------------------------------------
# Sidebar
# --------------------------------------------------------

st.sidebar.title("📂 Upload Dataset")

uploaded_file = st.sidebar.file_uploader(
    "Choose a VCF file",
    type=["vcf", "gz"],
)

# --------------------------------------------------------
# No file uploaded
# --------------------------------------------------------

if uploaded_file is None:

    st.info("👈 Upload a VCF file from the sidebar to begin.")

    st.stop()

# --------------------------------------------------------
# Load Dataset
# --------------------------------------------------------

try:

    df = parse_vcf(uploaded_file)

except Exception as e:

    st.error(f"Error loading file:\n\n{e}")

    st.stop()

# --------------------------------------------------------
# Dataset Summary
# --------------------------------------------------------

summary = get_summary(df)

st.subheader("📊 Dataset Summary")

col1, col2, col3, col4 = st.columns(4)

with col1:
    st.metric(
        "Total Variants",
        summary["Total Variants"],
    )

with col2:
    st.metric(
        "Chromosomes",
        summary["Chromosomes"],
    )

with col3:
    st.metric(
        "PASS Variants",
        summary["PASS"],
    )

with col4:
    st.metric(
        "Filtered",
        summary["Filtered"],
    )

col5, col6, col7, col8 = st.columns(4)

with col5:
    st.metric(
        "Average QUAL",
        summary["Average QUAL"],
    )

with col6:
    st.metric(
        "Highest QUAL",
        summary["Highest QUAL"],
    )

with col7:
    st.metric(
        "Lowest QUAL",
        summary["Lowest QUAL"],
    )

with col8:
    st.metric(
        "Missing QUAL",
        summary["Missing QUAL"],
    )

st.divider()

# --------------------------------------------------------
# Variant Statistics
# --------------------------------------------------------

st.subheader("🧬 Variant Statistics")

ratio = snp_indel_ratio(df)

titv = titv_ratio(df)

left, right = st.columns(2)

with left:

    st.markdown("### SNP / INDEL Ratio")

    if ratio is None:
        st.info("No INDELs available.")
    else:
        st.metric(
            "Ratio",
            ratio,
        )

with right:

    st.markdown("### Transition / Transversion")

    st.metric(
        "Transitions",
        titv["Transitions"],
    )

    st.metric(
        "Transversions",
        titv["Transversions"],
    )

    st.metric(
        "Ti/Tv Ratio",
        titv["Ti/Tv Ratio"],
    )

st.divider()
# --------------------------------------------------------
# Sidebar Filters
# --------------------------------------------------------

st.sidebar.header("🎛️ Filters")

chromosomes = ["All"] + sorted(df["Chromosome"].astype(str).unique().tolist())

variant_types = ["All"] + sorted(df["Variant Type"].unique().tolist())

filter_values = ["All"] + sorted(df["FILTER"].unique().tolist())

selected_chromosome = st.sidebar.selectbox(
    "Chromosome",
    chromosomes,
)

selected_variant = st.sidebar.selectbox(
    "Variant Type",
    variant_types,
)

selected_filter = st.sidebar.selectbox(
    "FILTER Status",
    filter_values,
)

qual_values = df["QUAL"].dropna()

if len(qual_values) > 0:

    min_qual = float(qual_values.min())
    max_qual = float(qual_values.max())

else:

    min_qual = 0.0
    max_qual = 100.0

qual_range = st.sidebar.slider(
    "QUAL Score",
    min_value=min_qual,
    max_value=max_qual,
    value=(min_qual, max_qual),
)

# --------------------------------------------------------
# Apply Filters
# --------------------------------------------------------

filtered_df = df.copy()

if selected_chromosome != "All":

    filtered_df = filtered_df[
        filtered_df["Chromosome"].astype(str) == selected_chromosome
    ]

if selected_variant != "All":

    filtered_df = filtered_df[
        filtered_df["Variant Type"] == selected_variant
    ]

if selected_filter != "All":

    filtered_df = filtered_df[
        filtered_df["FILTER"] == selected_filter
    ]

filtered_df = filtered_df[
    filtered_df["QUAL"].fillna(0).between(
        qual_range[0],
        qual_range[1],
    )
]

st.success(f"Showing **{len(filtered_df)}** variants")

st.divider()

# --------------------------------------------------------
# Search Panel
# --------------------------------------------------------

st.subheader("🔍 Search Variants")

search_column = st.selectbox(
    "Search Column",
    [
        "Chromosome",
        "Position",
        "Reference",
        "Alternate",
        "FILTER",
        "Variant Type",
    ],
)

search_value = st.text_input(
    "Enter search value"
)

search_df = filtered_df.copy()

if search_value:

    search_df = filtered_df.copy()

if search_value:

    search_df = search_df[
        search_df[search_column]
        .astype(str)
        .str.contains(
            search_value,
            case=False,
            na=False,
        )
    ]

st.write(f"**Search Results:** {len(search_df)}")

if search_df.empty:
    st.warning("⚠️ No variants found for the selected search/filter.")
    st.stop()

st.divider()

# --------------------------------------------------------
# Summary Tables
# --------------------------------------------------------

st.subheader("📊 Summary Tables")

tab1, tab2, tab3 = st.tabs(
    [
        "Chromosomes",
        "Variant Types",
        "FILTER",
    ]
)

with tab1:

    st.dataframe(
        chromosome_counts(search_df),
        use_container_width=True,
    )

with tab2:

    st.dataframe(
        variant_type_counts(search_df),
        use_container_width=True,
    )

with tab3:

    st.dataframe(
        filter_counts(search_df),
        use_container_width=True,
    )

st.divider()

# --------------------------------------------------------
# Dataset Preview
# --------------------------------------------------------

st.subheader("📋 Dataset Preview")

show_rows = st.slider(
    "Rows to Display",
    min_value=5,
    max_value=100,
    value=20,
)

st.dataframe(
    search_df.head(show_rows),
    use_container_width=True,
)

st.write(f"Displaying **{min(show_rows, len(search_df))}** of **{len(search_df)}** variants.")

st.divider()
# --------------------------------------------------------
# Interactive Dashboard
# --------------------------------------------------------

st.header("📈 Interactive Dashboard")

dashboard_tabs = st.tabs(
    [
        "📊 Overview",
        "🧬 Quality",
        "📍 Distribution",
        "🔥 Advanced",
    ]
)

# ========================================================
# TAB 1 : OVERVIEW
# ========================================================

with dashboard_tabs[0]:

    left, right = st.columns(2)

    with left:
        st.plotly_chart(
            chromosome_bar_chart(search_df),
            use_container_width=True,
        )

    with right:
        st.plotly_chart(
            variant_type_pie(search_df),
            use_container_width=True,
        )

    st.plotly_chart(
        filter_bar_chart(search_df),
        use_container_width=True,
    )

# ========================================================
# TAB 2 : QUALITY
# ========================================================

with dashboard_tabs[1]:

    col1, col2 = st.columns(2)

    with col1:

        st.plotly_chart(
            qual_histogram(search_df),
            use_container_width=True,
        )

    with col2:

        st.plotly_chart(
            quality_boxplot(search_df),
            use_container_width=True,
        )

    st.plotly_chart(
        qual_cumulative(search_df),
        use_container_width=True,
    )

# ========================================================
# TAB 3 : DISTRIBUTION
# ========================================================

with dashboard_tabs[2]:

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            density_plot(search_df),
            use_container_width=True,
        )

    with right:

        st.plotly_chart(
            cumulative_variants(search_df),
            use_container_width=True,
        )

    st.plotly_chart(
        scatter_quality(search_df),
        use_container_width=True,
    )

# ========================================================
# TAB 4 : ADVANCED
# ========================================================

with dashboard_tabs[3]:

    col1, col2 = st.columns(2)

    with col1:

        st.plotly_chart(
            variant_heatmap(search_df),
            use_container_width=True,
        )

    with col2:

        st.plotly_chart(
            snp_indel_chart(search_df),
            use_container_width=True,
        )

    st.plotly_chart(
        top_chromosomes(search_df),
        use_container_width=True,
    )

st.divider()

# --------------------------------------------------------
# Quick Statistics
# --------------------------------------------------------

st.subheader("📊 Quick Statistics")

stats_col1, stats_col2, stats_col3 = st.columns(3)

with stats_col1:

    st.metric(
        "Unique Chromosomes",
        search_df["Chromosome"].nunique(),
    )

with stats_col2:

    st.metric(
        "Variant Types",
        search_df["Variant Type"].nunique(),
    )

with stats_col3:

    pass_count = (
        search_df["FILTER"] == "PASS"
    ).sum()

    st.metric(
        "PASS Variants",
        pass_count,
    )

st.divider()
# --------------------------------------------------------
# Download Center
# --------------------------------------------------------

st.header("📥 Download Center")

csv_data = search_df.to_csv(index=False).encode("utf-8")

st.download_button(
    label="⬇️ Download Filtered Dataset (CSV)",
    data=csv_data,
    file_name="filtered_variants.csv",
    mime="text/csv",
)

st.divider()

# --------------------------------------------------------
# Dataset Information
# --------------------------------------------------------

st.header("ℹ️ Dataset Information")

info_col1, info_col2 = st.columns(2)

with info_col1:

    st.markdown("### General Information")

    st.write(f"**Rows:** {len(search_df)}")

    st.write(f"**Columns:** {len(search_df.columns)}")

    st.write(
        f"**Memory Usage:** "
        f"{round(search_df.memory_usage(deep=True).sum()/1024,2)} KB"
    )

with info_col2:

    st.markdown("### Missing Values")

    missing = search_df.isnull().sum()

    st.dataframe(
        missing.rename("Missing Values"),
        use_container_width=True,
    )

st.divider()

# --------------------------------------------------------
# Column Information
# --------------------------------------------------------

st.subheader("📋 Column Information")

column_info = pd.DataFrame({
    "Column": search_df.columns,
    "Data Type": search_df.dtypes.astype(str)
})

st.dataframe(
    column_info,
    use_container_width=True,
)

st.divider()

# --------------------------------------------------------
# Numeric Summary
# --------------------------------------------------------

st.subheader("📊 Numeric Summary")

numeric_columns = search_df.select_dtypes(include="number")

if not numeric_columns.empty:

    st.dataframe(
        numeric_columns.describe(),
        use_container_width=True,
    )

else:

    st.info("No numeric columns available.")

st.divider()

# --------------------------------------------------------
# Data Quality Checks
# --------------------------------------------------------

st.header("✅ Data Quality")

quality1, quality2, quality3 = st.columns(3)

with quality1:

    st.metric(
        "Duplicate Variants",
        search_df.duplicated().sum(),
    )

with quality2:

    st.metric(
        "Missing QUAL",
        search_df["QUAL"].isna().sum(),
    )

with quality3:

    st.metric(
        "PASS %",
        round(
            (
                (search_df["FILTER"] == "PASS").sum()
                / len(search_df)
            ) * 100,
            2,
        )
        if len(search_df) > 0
        else 0,
    )

st.divider()

# --------------------------------------------------------
# Footer
# --------------------------------------------------------

st.markdown("---")

st.markdown(
    """
### 🧬 BioVariantExplorer Pro

Developed using:

- Streamlit
- Pandas
- Plotly
- Python

Designed for interactive exploration of Variant Call Format (VCF) files.

---
**Author:** Srishti Singh

Bioinformatics • Computational Biology • Genomics
"""
)