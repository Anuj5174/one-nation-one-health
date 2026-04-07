# 🧬 OneHealth TCR Matcher

A specialized specificity predictor for T-Cell Receptors (TCR), designed to identify pathogen targets based on sequence similarity.

This repository provides a high-performance **Python engine** for immunological sequence analysis, optimized for cross-platform research.

---

## 🧠 Core Functionality

This tool identifies what an immune cell (T-Cell) targets by comparing its **CDR3β** sequence against a massive reference database of characterized immune responses.

It's a critical component for:
- Pathogen identification from patient samples.
- Vaccine efficacy research.
- Investigating One Health immune cross-reactivity.

## 🚀 Quick Start

### Requirements
- Python 3.8+ (No external dependencies)

### Usage
```bash
python tcrmatch.py -i <input_file> -t <num_threads> [-s <threshold>] [-d <database>]
```

**Parameters:**
- `-i`: Input file (Plain text, AIRR TSV, or TRUST4 format).
- `-t`: Parallel processing threads.
- `-s`: Similarity threshold (default: `0.97`).
- `-d`: Path to reference database (default: `database/main_db.tsv`).
- `-m`: Max RAM (GB).

---

## 📥 Supported Formats

| Format | Description |
| :--- | :--- |
| **Plain Text** | Newline-separated CDR3β sequences. |
| **AIRR TSV** | Standard immunology data format. |
| **TRUST4** | Reconstruction output files. |

## 📤 Output Columns

The analysis generates a TSV file with:
- `input_sequence`: Analyzed CDR3β.
- `match_sequence`: Matching reference sequence.
- `score`: Similarity metrics.
- `receptor_group`: Reference grouping ID.
- `epitope`: Target peptide.
- `antigen`: Targeted protein.
- `organism`: Pathogen origin (e.g., *Sars-CoV2*, *Influenza*).

---

## 🛠️ Setup

1.  **Clone the repository**:
    ```bash
    git clone https://github.com/Anuj5174/one-nation-one-health.git
    ```
2.  **Reference Data**:
    Place your TCR reference datasets in the `database/` directory. The default matcher uses `database/main_db.tsv`.
