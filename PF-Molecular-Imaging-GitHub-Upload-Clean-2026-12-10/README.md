# Public Reproducibility Package

This package accompanies the study “Can lexical cues identify what imaging papers report? An expert-adjudicated evaluation in a pulmonary fibrosis corpus.”

## Contents

- `Code/reproduce-analysis.py` regenerates the principal cue-frequency and rule-performance tables from the included data.
- `Data/PubMed-PMID-List.txt` records the 508 PubMed identifiers in the frozen retrieval.
- `Data/Frozen-Cue-Flags.csv` contains the precomputed, record-level lexical flags for the full retrieval. It contains no abstracts.
- `Data/Reference-Labels.csv` contains the final reference labels for the 99 retained records. Individual expert worksheets and discussion notes are not included.
- `Data/Rule-Patterns.csv` documents the lexical patterns used in the original matching procedure.
- `Data/Full-Text-Paired-Audit.csv` contains the 21 paired primary and full-text decisions from the targeted audit.
- `Results/Tables/` contains the analysis tables and summary outputs.
- `Results/Figures/` contains the three manuscript figures in SVG, PNG, and PDF formats.
- `Documentation/` contains the retrieval and data-use notes and draft availability statements.

## Reproduce the principal analyses

Python 3.10 or later is sufficient. The analysis script uses only the Python standard library.

```powershell
python Code/reproduce-analysis.py
```

The script writes derived tables to `Results/Tables/` and checks the principal denominators and counts reported in the manuscript.

The lexical flags are supplied as a frozen derived dataset. The original PubMed abstracts are not redistributed. The PMID list and retrieval description allow readers to identify the bibliographic records, while the included flags and labels reproduce the principal validation analyses without redistributing abstract text.

## Data and code availability

The repository URL in `Documentation/Data-Availability.md` and `Documentation/Code-Availability.md` is a placeholder until this package is uploaded and made public. Replace it with the permanent repository URL before citing it in a manuscript.

## Version

Package prepared on 2026-12-10 from the expert-adjudicated revision dated 2026-12-09. The PubMed search snapshot was retrieved on 2026-09-28 at 12:48 UTC.
