# Jurkat PM Isoforms (RNAseq)

Interactive web tool for exploring transcript isoform usage of plasma membrane (PM) proteins in Jurkat T-cells. Identifies whether the dominant transcript matches the canonical reference — critical for designing correct overexpression constructs.

## Live App

**[Open the app](https://YOUR_USERNAME.github.io/jurkat-pm-isoforms/)** (replace with your GitHub Pages URL after publishing)

## Why This Matters

When designing overexpression inserts, the canonical/reference transcript sequence is used by default. But in Jurkat cells, **48.5% of PM proteins express a different dominant isoform**. Using the wrong sequence means your construct may encode a different protein than what the cell naturally expresses.

### Key Findings (Control sample, HC_P40)

| Metric | Value |
|--------|-------|
| PM genes expressed in Jurkat | 1,517 / 2,886 |
| Dominant = Canonical | 781 (51.5%) |
| Dominant ≠ Canonical | 736 (48.5%) |
| Critical (canonical TPM < 1) | 36 |
| Multi-isoform (>1 tx TPM > 2) | 361 |

## Features

### Gene Explorer
Search by gene name, UniProt ID, or Ensembl ID. View isoform concordance verdict (Safe / Caution / Critical), transcript expression table with TPM bars, and external links.

### Data Table
Filterable, sortable table of all 1,517 PM genes. Filter by TPM range, canonical status, or multi-isoform. Export to CSV. Hover column headers for explanations.

### Protein Alignment
Search any PM protein to fetch live data from UniProt and Ensembl REST APIs:
- Protein topology map (signal peptide, extracellular, transmembrane, cytoplasmic domains)
- N-linked glycosylation and phosphorylation site annotations
- Sequence alignment between reference and Jurkat dominant isoform
- Impact assessment: which functional features are missing in the expressed isoform

## Data Sources

- **RNA-seq quantification**: Salmon (Ensembl GRCh38 release 110 transcriptome)
- **PM protein list**: 2,886 UniProt-reviewed plasma membrane proteins
- **Annotations**: Ensembl canonical/MANE Select transcripts, UniProt features (fetched live)

## How to Use

The app is a **single HTML file** with no dependencies. Just open `index.html` in any modern browser.

The Protein Alignment tab requires internet access (fetches from UniProt and Ensembl APIs). The Gene Explorer and Data Table tabs work fully offline.

## Files

```
index.html                          # The complete web app (single file, ~960 KB)
data/
  pm_isoform_analysis.tsv           # Raw results: 1,517 PM genes with isoform analysis
  run_isoform_analysis.py           # Reproducible Python script (standard library only)
```

## Reproducing the Analysis

```bash
# Requires: quant.sf (Salmon output), PM_proteins.csv, RNA_seq.csv,
# Ensembl canonical.tsv, and Ensembl entrez.tsv.gz
# See run_isoform_analysis.py for details
python3 data/run_isoform_analysis.py
```

## Citation

If you use this tool, please cite the RNA-seq dataset and tools used:
- Salmon: Patro et al., Nature Methods 2017
- Ensembl release 110 (GRCh38)
- UniProt (Swiss-Prot reviewed entries)

## License

MIT
