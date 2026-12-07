#!/usr/bin/env nextflow

include { BWA_UMI } from '../../modules/local/sentieon/main'
include { LOCUS_COLLECTOR } from '../../modules/local/sentieon/main'
include { MARKDUP } from '../../modules/local/sentieon/main'
include { BQSR_UMI } from '../../modules/local/sentieon/main'
include { CAP_PHRED_UMI_BAM } from '../../modules/local/filters/main'

workflow ALIGN_SENTIEON {
    take:
        fastq_input         // [group, meta, r1, r2]
        alt_bam_path        // [group, meta, bam, bai]
        meta                // [group, meta]

    main:
        def bamStage = params.bam_input_stage
        if (!(bamStage in ['ready', 'tagged'])) {
            error "bam_input_stage must be 'ready' or 'tagged'"
        }

        BWA_UMI(fastq_input)
        def aligned = BWA_UMI.out.bam_umi
        if (bamStage == 'tagged') {
            aligned = aligned.mix(alt_bam_path)
        }

        LOCUS_COLLECTOR(aligned)
        MARKDUP(LOCUS_COLLECTOR.out.score)

        def marked = MARKDUP.out.dedup_bam
        def metrics = MARKDUP.out.metrics
        if (bamStage == 'ready') {
            marked = marked.mix(alt_bam_path)
            // The input BAM has no Sentieon duplicate metrics file to pass to QC.
            metrics = metrics.mix(alt_bam_path.map { group, sample_meta, bam, bai ->
                tuple(group, sample_meta, file("${projectDir}/resources/imported_bam/dedup_metrics.txt"))
            })
        }

        BQSR_UMI(marked)
        CAP_PHRED_UMI_BAM(marked)

        ch_versions = BWA_UMI.out.versions.mix(
            LOCUS_COLLECTOR.out.versions,
            MARKDUP.out.versions,
            BQSR_UMI.out.versions,
            CAP_PHRED_UMI_BAM.out.versions
        )

    emit:
        bam_dedup     = marked
        bam_manta     = CAP_PHRED_UMI_BAM.out.umi_capped
        bam_umi       = BQSR_UMI.out.bam_bqsr
        dedup_metrics = metrics
        versions      = ch_versions
}
