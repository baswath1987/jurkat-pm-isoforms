#!/usr/bin/env python3
"""
Jurkat PM Protein Isoform Analysis
===================================
Identifies the dominant transcript isoform for each plasma membrane (PM) protein
in Jurkat cells and checks whether it matches the Ensembl canonical transcript.

Purpose:
  When designing overexpression constructs, researchers typically use the "reference"
  (canonical) transcript sequence. But in Jurkat cells, the actually expressed dominant
  isoform may differ. This script identifies those discrepancies so you design inserts
  from the correct sequence.

Inputs (all in sibling folders):
  01_raw_inputs/PM_proteins.csv                          - UniProt IDs of PM proteins (one per line)
  01_raw_inputs/RNA_seq.csv                              - Gene-level data (ENSG -> UniProt, gene name, TPM)
  02_reference_annotations/Homo_sapiens.GRCh38.110.canonical.tsv   - Ensembl canonical transcripts
  02_reference_annotations/Homo_sapiens.GRCh38.110.entrez.tsv.gz   - Transcript->Gene mapping
  03_salmon_quant/HC_P40_control_quant.sf                - Salmon transcript quantification (control)

Outputs:
  05_results/pm_isoform_analysis.tsv  - Full results table
  
Usage:
  cd Jurkat_Transcriptome_Isoforms
  python3 04_analysis_scripts/run_isoform_analysis.py

Dependencies: Python 3.8+ (standard library only)
"""

import csv, gzip, json, os, sys
from collections import defaultdict
from pathlib import Path

# Resolve paths relative to script location
SCRIPT_DIR = Path(__file__).parent
PROJECT_DIR = SCRIPT_DIR.parent

RAW = PROJECT_DIR / "01_raw_inputs"
REF = PROJECT_DIR / "02_reference_annotations"
QUANT = PROJECT_DIR / "03_salmon_quant"
RESULTS = PROJECT_DIR / "05_results"

def main():
    print("=" * 60)
    print("  Jurkat PM Protein Isoform Analysis")
    print("=" * 60)

    # Step 1: transcript -> gene mapping from entrez
    print("\n[1/6] Building transcript -> gene mapping...")
    tx_to_gene = {}
    with gzip.open(REF / "Homo_sapiens.GRCh38.110.entrez.tsv.gz", "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            tx = row["transcript_stable_id"].split(".")[0]
            gene = row["gene_stable_id"].split(".")[0]
            tx_to_gene[tx] = gene
    print(f"  Transcripts mapped: {len(tx_to_gene)}")

    # Step 2: canonical transcripts
    print("\n[2/6] Loading canonical transcript annotations...")
    canonical_tx = {}
    all_canonical_txs = set()
    with open(REF / "Homo_sapiens.GRCh38.110.canonical.tsv") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            gene = row["gene_stable_id"].split(".")[0]
            tx = row["transcript_stable_id"].split(".")[0]
            attr = row["attribute_type_name"]
            if tx not in tx_to_gene:
                tx_to_gene[tx] = gene
            all_canonical_txs.add(tx)
            if attr == "MANE Select":
                canonical_tx[gene] = tx
            elif gene not in canonical_tx:
                canonical_tx[gene] = tx
    print(f"  Canonical transcripts: {len(all_canonical_txs)}")
    print(f"  Total tx->gene mappings: {len(tx_to_gene)}")

    # Step 3: gene -> UniProt from RNA_seq.csv
    print("\n[3/6] Loading gene annotations from RNA_seq.csv...")
    gene_to_uniprot, uniprot_to_gene, gene_to_name = {}, {}, {}
    with open(RAW / "RNA_seq.csv", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ensg = row["Name"]
            uniprot = row["Uniprot_ID"]
            gene_name = row["Gene_name"]
            if uniprot and uniprot != "None":
                gene_to_uniprot[ensg] = uniprot
                uniprot_to_gene[uniprot] = ensg
            if gene_name and gene_name != "None":
                gene_to_name[ensg] = gene_name
    print(f"  Genes with UniProt: {len(gene_to_uniprot)}")

    # Step 4: PM protein list
    print("\n[4/6] Loading PM protein list...")
    with open(RAW / "PM_proteins.csv", encoding="utf-8-sig") as f:
        pm_uniprots = set(line.strip() for line in f if line.strip())
    pm_genes = {uniprot_to_gene[u] for u in pm_uniprots if u in uniprot_to_gene}
    print(f"  PM UniProt IDs: {len(pm_uniprots)}")
    print(f"  PM genes mapped: {len(pm_genes)}")

    # Step 5: quant.sf
    print("\n[5/6] Loading Salmon quantification...")
    quant_file = QUANT / "HC_P40_control_quant.sf"
    gene_transcripts = defaultdict(list)
    unmapped = 0
    total_expressed = 0
    with open(quant_file) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            tpm = float(row["TPM"])
            if tpm == 0:
                continue
            total_expressed += 1
            tx_full = row["Name"]
            tx_base = tx_full.split(".")[0]
            gene = tx_to_gene.get(tx_base)
            if not gene:
                unmapped += 1
                continue
            gene_transcripts[gene].append({
                "tx": tx_full, "tx_base": tx_base, "tpm": tpm,
                "reads": float(row["NumReads"]), "length": int(row["Length"]),
                "is_canonical": tx_base in all_canonical_txs,
            })
    print(f"  Expressed transcripts: {total_expressed}")
    print(f"  Mapped to genes: {total_expressed - unmapped}")
    pm_expressed = {g for g in pm_genes if g in gene_transcripts}
    print(f"  PM genes with expression: {len(pm_expressed)}")

    # Step 6: analysis
    print("\n[6/6] Analyzing PM gene isoforms...")
    results = []
    for gene in sorted(pm_expressed):
        txs = sorted(gene_transcripts[gene], key=lambda x: x["tpm"], reverse=True)
        dominant = txs[0]
        total_tpm = sum(t["tpm"] for t in txs)
        multi_isoform = [t for t in txs if t["tpm"] >= 2]
        can = canonical_tx.get(gene, "")
        can_tpm = next((t["tpm"] for t in txs if t["tx_base"] == can), 0)
        results.append({
            "gene_id": gene,
            "gene_name": gene_to_name.get(gene, ""),
            "uniprot": gene_to_uniprot.get(gene, ""),
            "total_tpm": round(total_tpm, 2),
            "num_transcripts_expressed": len(txs),
            "num_isoforms_tpm_gt2": len(multi_isoform),
            "dominant_tx": dominant["tx"],
            "dominant_tpm": round(dominant["tpm"], 2),
            "dominant_pct": round(dominant["tpm"] / total_tpm * 100, 1) if total_tpm > 0 else 0,
            "dominant_is_canonical": "YES" if dominant["tx_base"] == can else "NO",
            "canonical_tx": can,
            "canonical_tpm": round(can_tpm, 2),
            "all_isoforms_tpm_gt2": "; ".join(f"{t['tx']}({t['tpm']:.1f})" for t in multi_isoform),
        })

    # Save
    RESULTS.mkdir(exist_ok=True)
    outfile = RESULTS / "pm_isoform_analysis.tsv"
    with open(outfile, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(results)

    # Print summary
    total = len(results)
    can_match = sum(1 for r in results if r["dominant_is_canonical"] == "YES")
    non_can = total - can_match
    critical = sum(1 for r in results if r["dominant_is_canonical"] == "NO" and r["canonical_tpm"] < 1 and r["dominant_tpm"] > 5)
    multi = sum(1 for r in results if r["num_isoforms_tpm_gt2"] > 1)

    print(f"\n{'=' * 60}")
    print(f"  RESULTS SUMMARY")
    print(f"{'=' * 60}")
    print(f"  PM genes analyzed:           {total}")
    print(f"  Dominant = Canonical:         {can_match} ({can_match/total*100:.1f}%)")
    print(f"  Dominant != Canonical:        {non_can} ({non_can/total*100:.1f}%)")
    print(f"  Critical (can TPM<1):         {critical}")
    print(f"  Multi-isoform (>1 tx TPM>2):  {multi}")
    print(f"\n  Results saved to: {outfile}")

if __name__ == "__main__":
    main()
