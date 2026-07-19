import streamlit as st
import pandas as pd
from collections import Counter

# --------------------------------------------------
# Title
# --------------------------------------------------
st.title("🧬 BioVariant Explorer")

st.write(
    "Upload a VCF file to count variants, explore chromosomes, filter variants, and download results."
)

# --------------------------------------------------
# Upload VCF File
# --------------------------------------------------
uploaded_file = st.file_uploader(
    "Choose a VCF file",
    type=["vcf"]
)

# --------------------------------------------------
# Process Uploaded File
# --------------------------------------------------
if uploaded_file is not None:

    st.success("✅ VCF file uploaded successfully!")

    count = 0
    variants = []
    chromosomes = []

    # Read VCF file line by line
    for line in uploaded_file:

        line = line.decode("utf-8")

        # Skip header lines
        if line.startswith("#"):
            continue

        count += 1

        columns = line.strip().split("\t")

        chromosome = columns[0]
        position = columns[1]
        reference = columns[3]
        alternate = columns[4]

        chromosomes.append(chromosome)

        variants.append({
            "Chromosome": chromosome,
            "Position": position,
            "Reference": reference,
            "Alternate": alternate
        })

    # Convert list to DataFrame
    df = pd.DataFrame(variants)

    # Count variants per chromosome
    chromosome_count = Counter(chromosomes)

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------
    st.header("📊 Summary")

    col1, col2, col3 = st.columns(3)

    col1.metric("Total Variants", count)
    col2.metric("Chromosomes", len(chromosome_count))
    col3.metric("Uploaded File", uploaded_file.name)

    # --------------------------------------------------
    # Chromosome Bar Chart
    # --------------------------------------------------
    st.subheader("📈 Variants per Chromosome")

    chart_df = pd.DataFrame.from_dict(
        chromosome_count,
        orient="index",
        columns=["Variants"]
    )

    st.bar_chart(chart_df)

    # --------------------------------------------------
    # Filter Variants
    # --------------------------------------------------
    st.subheader("🔍 Filter Variants")

    chromosome_options = sorted(df["Chromosome"].unique())

    selected_chr = st.selectbox(
        "Choose Chromosome",
        chromosome_options
    )

    filtered_df = df[df["Chromosome"] == selected_chr]

    # --------------------------------------------------
    # Variant Table
    # --------------------------------------------------
    st.subheader("🧬 Variant Details")

    st.dataframe(
        filtered_df,
        use_container_width=True
    )

    # --------------------------------------------------
    # Download CSV
    # --------------------------------------------------
    st.download_button(
        label="📥 Download Variant Table (CSV)",
        data=filtered_df.to_csv(index=False),
        file_name="variant_details.csv",
        mime="text/csv"
    )