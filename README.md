# 🧬 BioVariant Explorer

BioVariant Explorer is a Streamlit-based bioinformatics web application for exploring Variant Call Format (VCF) files. It allows users to upload a VCF file, count variants, visualize chromosome-wise distributions, filter variants, and download results.

---

## ✨ Features

- 📂 Upload VCF files
- 🧬 Count total variants
- 📊 Visualize variants per chromosome
- 🔍 Filter variants by chromosome
- 📋 Display variant details
- 📥 Download filtered variants as CSV

---

## 🛠️ Technologies Used

- Python
- Streamlit
- Pandas

---

## 📁 Project Structure

```
BioVariantExplorer/
│
├── app.py
├── requirements.txt
├── README.md
├── LICENSE
├── .gitignore
│
├── sample_data/
│   └── sample.vcf
│
└── screenshots/
    ├── dashboard.png
    ├── chart.png
    └── filter.png
```

---

## 🚀 Installation

Clone the repository:

```bash
git clone https://github.com/yourusername/BioVariantExplorer.git
```

Move into the project folder:

```bash
cd BioVariantExplorer
```

Install dependencies:

```bash
pip install -r requirements.txt
```

Run the application:

```bash
streamlit run app.py
```

---

## 📊 Application Workflow

1. Upload a VCF file.
2. Count total variants.
3. Display chromosome-wise variant distribution.
4. Filter variants by chromosome.
5. Download filtered results as CSV.

---

## 📸 Screenshots

Place screenshots inside the `screenshots/` folder.

---

## 🔮 Future Improvements

- Support compressed `.vcf.gz` files
- Search variants by genomic position
- Display QUAL, FILTER and INFO fields
- Interactive Plotly visualizations
- Support larger genomic datasets

---

## 👩‍💻 Author

**Srishti Singh**

B.Tech Biotechnology (Bioinformatics)

GitHub Portfolio Project
