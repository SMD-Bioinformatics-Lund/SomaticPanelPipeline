#!/usr/bin/env python3

"""
2026-12-01
Description:
This script extracts informative SNPs from a posterior file based on LOH (Loss of Heterozygosity) regions provided 
in an input file (*_purecn_loh_filtered.csv).
All events having a minor allele copy number of 0 are considered for extraction.
These extracted SNPs are the ones used by PureCN for making LOH calls. 
For each LOH segment, a separate plot is generated showing the observed allele ratio (MAF, also called BAF) of the 
informative SNPs located within that segment. 
Each plot displays the corresponding genomic coordinates and highlights the LOH region.

The script also generates a tsv file for GENS import for these LOH calls and Coyote json.

Inputs:
1. --input_loh: A TSV file containing LOH calls with columns for chromosome, start, end, and LOH type.
2. --posterior_file: A TSV file containing SNP information with various attributes.

Outputs:
--out_snp: A CSV file containing SNPs that meet the filtering criteria and fall within the specified CN_LOH regions.
--out_gens (-o2) A TSV file for GENS visualization of the Copy Neutral LOH events (CN-LOH).
- Optional plot for each CN_LOH event showing the B-allele frequency (BAF) for the extracted SNPs 
({sample_id}_chr_{chromosome}_{seg_start}_{seg_end}_CNLOH_BAF.png)
--out_coyote (-o3) A JSON file for Coyote visualization of the Copy Neutral LOH events (CN-LOH).

Usage Example:
cnloh_visualization_and_extractSNP.py \
    --input_loh sampleID_purecn_loh_filtered.csv \
    --posterior_file sampleID_snv_posteriors.tsv \
    --out_snp sampleID_informative_cnloh_snp.tsv \
    --out_gens sampleID_purecn_cnloh_gens.tsv \
    --out_coyote sampleID_cnloh_coyote.json
"""

import argparse
import csv
import json
import os
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FuncFormatter

def parse_args():
    parser = argparse.ArgumentParser(
        description="Extraction informative SNPs for final LOH calls"
    )

    parser.add_argument(
        '-i',
        '--input_loh',
        help='<sample>_purecn_loh_filtered.csv is used to collect the chromosome and positions of the LOH calls',
        required=True
    )

    parser.add_argument(
        '-i2',
        '--posterior_file',
        help='<sample>_snv_posteriors.tsv is used to collect SNPs',
        required=True
    )

    parser.add_argument(
        '-o',
        '--out_snp',
        help='tsv file _informative_cnloh_snp.tsv containing the extracted informative SNPs used by PureCN for making LOH calls',
        required=True
    )

    parser.add_argument(
        '-o2',
        '--out_gens',
        help='tsv file _purecn_cnloh_gens.tsv for visualization of the Copy Neutral LOH events (CN-LOH)',
        required=True
    )

    parser.add_argument(
        '-o3',
        '--out_coyote',
        help='json file _cnloh_coyote.json for visualization of the Copy Neutral LOH events (CN-LOH) in Coyote',
        required=True
    )

    return parser.parse_args()

def main():
    args = parse_args()

    # dictionary to collect LOH calls
    cnloh_regions = {}
    
# ------------------------------------------------------------
# Generate the gens_tsv file with the CN-LOH segment
# for GENS visualization (violet segment)
# -----------------------------------------------------------
    coyote_json = []

    with open(args.input_loh, "r", newline="") as loh_call, \
        open(args.out_gens, "w", newline="") as gens_tsv:

        reader = csv.DictReader(loh_call)
        # write GENS header
        gens_tsv.write(
            "chromosome\tstart\tend\tname\tcolor\tcomments\n"
            )
        
        for row in reader:
            # Read values from the PureCN CSV
            chrom = row["chr"].strip()
            start = float(row["start"])
            end = float(row["end"])
            size = end - start + 1
            arm = row["arm"].strip()
            major_allele = row["C"].strip()
            minor_allele = row["M"].strip()
            loh_type = row["type"].strip()

            snp = int(row["num.snps"])
            delta_maf = row["delta_maf"].strip()
            delta_maf = "NA" if delta_maf in ("", "NA", "NaN", "nan") else float(delta_maf)

            snp_per_mb = row["snp_per_mb"].strip()
            snp_per_mb = "NA" if snp_per_mb in ("", "NA", "NaN", "nan") else float(snp_per_mb)

            # Modelling par PureCN received TRUE if the model fitting failed, otherwise FALSE
            failed_modelling = row["failed_modelling"].strip()
            
            # contamination is numeric (percentage) if not (".")
            contamination = row["perc_contamination"]
            if contamination != ".":
                contamination = float(contamination)
            
            # Ploidy is numeric if not (".")
            ploidy = row["ploidy_purecn"]
            if ploidy != ".":
                ploidy = float(ploidy)
            
            # Purity is numeric if not (".")
            purity = row["purity_purecn"]
            if purity != ".":
                purity = float(purity)

            # Purity warning is either "." or "unreliable"
            purity_warning = row["purity_warning"].strip()

            # PureCN comments if the modelling failed or if not failed, gives warnings:
            purecn_flag = row["purecn_flag"].strip()
            
            # Keep LOH when Minor allele is 0
            if minor_allele != "0":
                continue

            # Keep information for CN-LOH calls
            if "COPY-NEUTRAL LOH" in loh_type:
                cnloh_regions.setdefault(chrom, []).append((start, end))
                loh_type = "CN-LOH"

            if "WHOLE ARM LOH" in loh_type:
                cnloh_regions.setdefault(chrom, []).append((start, end))
                loh_type = "LOH"

            # Information displayed by GENS
            comments = (
                f"PurecN warning: {purecn_flag};"
                f"Failed modelling: {failed_modelling};"
                f"Contamination detected: {contamination};"
                f"Ploidy: {ploidy};"
                f"Purity: {purity};"
                f"Purity accuracy warning: {purity_warning};"
                f"major allele CN: {major_allele};"
                f"minor allele CN: {minor_allele};"
                f"Size of CN-LOH: {size};"
                f"Chromosome arm: {arm};"
                f"BAF modelled - BAF observed: {delta_maf};"
                f"Nb of supporting SNP: {snp};"
                f"SNPs per Mb: {snp_per_mb};"
                f"GOF(Goodness of Fit for PureCN modelling) < 80% gets a warning."
                f"Delta BAF should pay attention if > 0.05-0.06"
                
            )

            # Assign a different color to each LOH type (purple for CN-LOH, mustard yellow for LOH)
            color = "rgb(127,0,255)" if loh_type == "CN-LOH" else "rgb(204,153,0)"

            # Write GENS TSV
            gens_tsv.write(
                f"{chrom}\t"
                f"{start}\t"
                f"{end}\t"
                f"{loh_type}\t"
                f"{color}\t"
                f"{comments}\n"
                )
                
            # Add entry for the Coyote Json
            coyote_json.append({
            "chromosome": int(chrom) if chrom.isdigit() else chrom,
            "start": int(start),
            "end": int(end),
            "name": loh_type
            }
            )
    # Write JSON file
    with open(args.out_coyote, "w") as json_file:
        json.dump(coyote_json, json_file, indent=2)

    # -----------------------------------------------------------
    # Generate the file containing all informative SNPs for the CN-LOH calls used by PureCN
    # -----------------------------------------------------------
    with open(args.posterior_file, "r") as posterior, \
        open(args.out_snp, "w") as snps:

        for line in posterior:

            # Keep header
            if line.startswith("chr"):
                snps.write(line)
                continue

            field = line.split("\t")
            
            chrom = field[0].strip()
            position = int(field[1].strip())

            # Skip chromosomes without CN-LOH regions
            if chrom not in cnloh_regions:
                continue

            ml_somatic = field[25].strip()
            germline_contlow = float(field[23].strip())
            germline_conthigh = float(field[22].strip())
            germline_homozygous = float(field[24].strip())

            # --------------------------------------------------------------------------
            # Check SNP criteria
            # Likely germline, Likely heterozygous, Likely not cross-sample contamination
            # ---------------------------------------------------------------------------

            # remove somatic SNP (PureCN model's maximum-likelihood classification)
            if ml_somatic.lower() != "false":
                continue
            
            # probability that this variant is better explained by cross-sample contamination rather than a true germline genotype
                # CONTLOW for a contaminant peak at low VAF (we use 0.5 threshold as in PureCN own code in callLOH.R)
            if germline_contlow >= 0.5:
                continue
                # CONTHIGH for a contaminant peak at high VAF
            if germline_conthigh >= 0.5:
                continue
            
            # posterior probability of the SNP being germline homozygous
            if germline_homozygous >= 0.5:
                continue
            
            # -----------------------------------------------------------
            # Check whether SNP position is inside an LOH interval
            # -----------------------------------------------------------
            position_in_loh = any(
                start <= position <= end
                for start, end in cnloh_regions[chrom]
                )

            if not position_in_loh:
                continue

            # SNP passes all filters: full original row is kept for that SNP
            snps.write(line)

    # -----------------------------------------------------------
    # MAKING THE PLOTs for BAF for the final CN LOH calls (one plot per chromosome)
    # -----------------------------------------------------------
    informative_snps = pd.read_csv(args.out_snp, sep="\t")

    # Get sample ID from output filename to use it for the plots
    sample_id = os.path.basename(args.out_snp).replace("_informative_cnloh_snp.tsv", "")

    # Make one plot for each chromosome
    for chromosome, chr_data in informative_snps.groupby("chr"):

        # cnloh_regions keys are strings, pandas may have parsed chr as int
        segs = cnloh_regions.get(str(chromosome), [])
        if not segs:
            continue
        print(
            "PURECN analysis - plotting BAF for CN-LOH events\n"
            "GENERATING PLOTS FOR FOLLOWING EVENT(S):\n"
            "CHROMOSOME:", chromosome, " - SEGMENTS:", segs, flush=True)

        for event_number, (seg_start, seg_end) in enumerate(segs, start=1):

            # Keep only SNPs within the current CN-LOH event
            event_data = chr_data[
                (chr_data["start"] >= seg_start) &
                (chr_data["start"] <= seg_end)
            ]

            fig, ax = plt.subplots(figsize=(14, 6))

            # Set X-axis limits to the current CN-LOH event / 5% margin around CN_LOH event
            pad = (seg_end - seg_start) * 0.03
            ax.set_xlim(seg_start - pad, seg_end + pad)

            # Shade each CN-LOH segment
            ax.axvspan(
                seg_start, seg_end,
                facecolor="turquoise",
                alpha=0.30,
                edgecolor="teal",
                linewidth=1.0,
                zorder=0.5,
                label="CN-LOH segment"
            )
            ax.axvline(
                seg_start, color="purple", linestyle=":", linewidth=1.5, zorder=2)
            ax.axvline(
                seg_end, color="purple", linestyle=":", linewidth=1.5, zorder=2
            )

            # plot BAF
            ax.scatter(
                event_data["start"], 
                event_data["AR"], 
                facecolors="hotpink", 
                label="BAF",
                zorder=3
                )
            
            # plot BAF adjusted for mapping bias
            ax.scatter(
                event_data["start"], 
                event_data["AR.ADJUSTED"], 
                facecolors="darkgreen", 
                label="BAF(mapping-bias adjusted)",
                zorder=3
                )

            # add a horizontal line at 0.5
            ax.axhline(
                0.5, 
                linestyle="--",
                zorder=2
                )

            # Add vertical margins to avoid clipping dots
            ax.set_ylim(-0.05, 1.05)

            # Labels
            ax.set_xlabel("Genomic position", fontsize=14)
            ax.set_ylabel("B-allele frequency", fontsize=14)

            # Figure-level title, with reserved space so it is not clipped
            fig.suptitle(
                f"{sample_id} — CN-LOH — Chromosome {chromosome} "
                f"({seg_start/1e6:.1f}–{seg_end/1e6:.1f} Mb)",
                fontsize=16,
                y=0.99
            )

            # X-axis: major ticks every 5 Mb, minor ticks every 1 Mb
            ax.xaxis.set_major_locator(MultipleLocator(5e6))
            ax.xaxis.set_minor_locator(MultipleLocator(1e6))

            ax.xaxis.set_major_formatter(
                FuncFormatter(lambda x, pos: f"{x/1e6:.0f} Mb")
            )
            ax.tick_params(axis="x", which="major", length=7)
            ax.tick_params(axis="x", which="minor", length=4)

            # Y-axis
            ax.yaxis.set_major_locator(MultipleLocator(0.2))
            ax.yaxis.set_minor_locator(MultipleLocator(0.1))
            ax.tick_params(axis="y", which="major", length=7)
            ax.tick_params(axis="y", which="minor", length=4)

            # Grid and legend
            ax.grid(True, alpha=0.3)
            ax.legend()

            # Reserve space for the title
            fig.tight_layout(rect=[0, 0, 1, 0.94])

            # Save the plot
            output_png = (
                f"{sample_id}_chr_{chromosome}_event{event_number}_"
                f"{int(seg_start)}_{int(seg_end)}_CNLOH_BAF.png"
            )

            fig.savefig(
                output_png,
                dpi=300,
                bbox_inches="tight"
            )
            plt.close(fig)

if __name__ == "__main__": 
    main() 