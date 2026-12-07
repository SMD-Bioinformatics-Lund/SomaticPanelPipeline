# Alignment comparison

Run this standalone workflow on the same samples to decide whether UMI consensus earns its place in the panel. Every arm starts with the same coordinate-sorted, UMI-tagged alignment. FASTQ samples use one initial BWA pass with duplex extraction `3M2S+T,3M2S+T`.

| Output directory | Read preparation |
| --- | --- |
| `coordinate_markdup` | Sentieon coordinate-based duplicate marking. |
| `umi_markdup` | Sentieon duplicate marking using `XR` and alignment positions. Retains the original pairs and flags duplicate copies. |
| `driver_consensus` | Sentieon `LocusCollector --consensus --umi_tag XR` and `Dedup`. For Manta, the workflow repairs mate fields and caps base qualities on a derived copy. |
| `standalone_consensus` | Sentieon `umi consensus` from the tagged BAM, followed by BWA realignment and `--umi_post_process`. For Manta, the workflow uses a quality-capped copy. |

The standalone arm uses the same consensus algorithm as the production alignment and starts from the shared sorted BAM. TNscope settings are held constant across arms, including the absence of an extra BQSR pass. Use the existing production pipeline outputs as an additional baseline if you need to measure the effect of replacing the entire production workflow.

## Run

Use Nextflow 25.04 or later and export the Sentieon license setting used on your cluster. The CSV requires `id,group,type,read1,read2`. Use a unique sample ID and either a tumor-only group, a matched tumor/normal group, or a normal-only group for coverage. Use `T` and `N` for sample type. `read1` and `read2` can contain paired adapter-trimmed FASTQs with inline UMIs, or a pre-consensus BAM and its BAI. For BAM input, supply the original read pairs with compatible `XR` tags, no prior deduplication, and an `SM` value matching the CSV sample ID. Provide paths visible to the compute jobs and containers.

```bash
nextflow run alignment_comparison.nf \
    -c configs/alignment_comparison.config \
    -with-apptainer \
    --container_dir /path/to/containers \
    --csv /path/to/samples.csv \
    --genome_file /path/to/reference.fa \
    --regions_bed /path/to/targets.bed \
    --bedgz /path/to/manta-targets.bed.gz \
    --outdir /path/to/comparison
```

The reference needs its usual BWA and FASTA indexes. Manta needs the `bedgz` companion `.tbi`. Use `--compare_tnscope false` or `--compare_manta false` to skip a caller. Set `--compare_umi_ecc_dist 0` for a second run with exact barcode matching in the two driver-based UMI arms. Use a separate output directory for that run. Use the same calling thresholds for all arms, and set `--tnscope_var_freq_cutoff_p` and `--tnscope_var_freq_cutoff_up` if your analysis uses different paired and tumor-only thresholds.

## Read the results

The workflow saves BAMs, duplicate metrics, and SAMtools flag and per-target coverage summaries by method and sample, plus TNscope and Manta VCFs by method and case. The target coverage file ends with a sum of aligned read depth in each BED interval after excluding duplicate, unmapped, secondary, supplementary, and QC-failed records. It counts reads and can count both mates in an overlap. The `XZ` histogram counts alignment records with each reported tag value. Use the standalone consensus log for family and duplex summaries where the installed Sentieon version reports them.

- Compare TNscope calls against the same truth set and negatives. Measure sensitivity and false positives near the assay limit of detection for SNVs and indels.
- Compare Manta calls against known breakpoints. Inspect paired and split-read support (`PR` and `SR`) alongside call recovery.
- Compare coverage by target. For optional CNVkit segmentation, supply `compare_cnvkit_references` in a Nextflow params YAML or JSON file. Map each of the four output-directory names to its matching pooled `.cnn` reference and pass the file using `-params-file`. For GATK count comparisons, set `--compare_gatk_intervals` for read counts and `--compare_gatk_snps` for allelic counts. These counts can be used to build or evaluate method-matched GATK models separately.
