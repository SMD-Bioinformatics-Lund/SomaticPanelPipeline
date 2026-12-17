#!/usr/bin/env nextflow

include { MSISENSOR_MSI               } from '../../modules/local/msisensor/main'
include { MSISENSOR_PRO               } from '../../modules/local/msisensor/main'
include { CNVKIT2SCARHRD              } from '../../modules/local/hrdsw/main'
include { SCARHRD                     } from '../../modules/local/hrdsw/main'
include { BIOMARKERS_TO_JSON          } from '../../modules/local/filters/main'
include { TMB_EXTRACT_VARIANTS        } from '../../modules/local/tmb/main'
include { TMB_FILTER_REGIONS          } from '../../modules/local/tmb/main'
include { TMB_FILTER_VARIANTS         } from '../../modules/local/tmb/main'
include { TMB_CONVERT_VCF             } from '../../modules/local/tmb/main'
include { TMB_CONVERT_CNVKIT_SEGMENTS } from '../../modules/local/tmb/main'
include { TMB_CALCULATION             } from '../../modules/local/tmb/main'

workflow BIOMARKERS {
    take:
        // meta                   // channel: [mandatory] [ [sample_id, group, sex, phenotype, paternal_id, maternal_id, case_id] ]
        cnvkitsegments         // channel: [mandatory] [ val(group), val(meta), val(part(backbone)), file("${group}.${meta.id}.${part}.call*.cns") ] for HRD
        cnvkit_full            // [group, meta, part, cns] for TMB
        bam_umi                // channel: [mandatory] [ val(group), val(meta), file(umi_bam), file(umi_bai), file(bqsr) ]
        bam_dedup              // channel: [mandatory] [ val(group), val(meta), file(marked_bam), file(marked_bai), file(bqsr) ]
        finished_vcf           // channel: [mandatory] [ val(group), val(meta), file(final.vcf) ]
    main:
        ch_versions = Channel.empty()

        // HRD //
        CNVKIT2SCARHRD ( cnvkitsegments.filter { group, meta, part, cns -> SampleGroups.isTumor(meta) })
        ch_versions = ch_versions.mix(CNVKIT2SCARHRD.out.versions)

        SCARHRD ( CNVKIT2SCARHRD.out.scarHRD_segments)
        ch_versions = ch_versions.mix(SCARHRD.out.versions)

        // MSI //
        ch_msi_groups = bam_umi.groupTuple()
            .map { record -> SampleGroups.validate(record) }
            .filter { group, metas, bams, bais, bqsr -> SampleGroups.hasTumor(metas) }
        MSISENSOR_MSI (ch_msi_groups.filter { group, metas, bams, bais, bqsr -> metas.size() == 2 })
        ch_versions = ch_versions.mix(MSISENSOR_MSI.out.versions)

        MSISENSOR_PRO (ch_msi_groups)
        ch_versions = ch_versions.mix(MSISENSOR_PRO.out.versions)

        // TMB //
        ch_tmb_cns = cnvkit_full
            .filter { group, meta, part, cns -> meta.type == "T" || meta.type == "tumor" }
            .map    { group, meta, part, cns -> tuple(group, meta, cns) }
        
        TMB_CONVERT_CNVKIT_SEGMENTS ( ch_tmb_cns )
        ch_versions = ch_versions.mix(TMB_CONVERT_CNVKIT_SEGMENTS.out.versions)

        TMB_EXTRACT_VARIANTS ( finished_vcf )
        TMB_FILTER_REGIONS   ( TMB_EXTRACT_VARIANTS.out.vcf_extracted_variants )
        TMB_FILTER_VARIANTS  ( TMB_FILTER_REGIONS.out.vcf_coding_regions )
        TMB_CONVERT_VCF      ( TMB_FILTER_VARIANTS.out.vcf_coding_regions_filt )
        ch_versions = ch_versions.mix(
            TMB_EXTRACT_VARIANTS.out.versions,
            TMB_FILTER_REGIONS.out.versions,
            TMB_FILTER_VARIANTS.out.versions,
            TMB_CONVERT_VCF.out.versions)

        ch_tmb_mut = TMB_CONVERT_VCF.out.mutations_for_tmb
            .map { group, meta_v, f -> tuple(group, f) }
        ch_tmb_seg = TMB_CONVERT_CNVKIT_SEGMENTS.out.cnvkit_segments_for_tmb
            .map { group, meta_s, f -> tuple(group, f) }

        TMB_CALCULATION (
            TMB_CONVERT_VCF.out.mutations_for_tmb
                .join(TMB_CONVERT_CNVKIT_SEGMENTS.out.cnvkit_segments_for_tmb, by: 0)
                .map { group, meta, mut, meta_s, seg -> tuple(group, meta, mut, seg) }
        )
        ch_versions = ch_versions.mix(TMB_CALCULATION.out.versions)

        ch_tmb_json = TMB_CALCULATION.out.tmb_results
            .map { group, meta, sgz, full, tmb -> tuple(group, tmb) }

        // combine biomarkers //
        BIOMARKERS_TO_JSON( 
            SCARHRD.out.scarHRD_score
                .mix(MSISENSOR_PRO.out.msi_score,
                    MSISENSOR_MSI.out.msi_score_paired,
                    ch_tmb_json).groupTuple()
        )
        ch_versions = ch_versions.mix(BIOMARKERS_TO_JSON.out.versions)

        output = Channel.empty().mix(BIOMARKERS_TO_JSON.out.biomarkers_json)

    emit:
        biomarkers  =   output          // channel: [ val(group), file(bio.json) ]
        versions    =   ch_versions     // channel: [ file(versions) ]

}
