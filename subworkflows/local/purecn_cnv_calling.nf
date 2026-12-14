#!/usr/bin/env nextflow

include { PURECN_FORMAT_VCF                         } from '../../modules/local/purecn/main'
include { PURECN_COVERAGE                           } from '../../modules/local/purecn/main'
include { PURECN_CALL                               } from '../../modules/local/purecn/main'
include { PURECN_LOH_EXTRACT                        } from '../../modules/local/purecn/main'
include { BEDTOOLS_INTERSECT as LOH_INTERSECT       } from '../../modules/local/bedtools/main'
include { PURECN_TO_GENS                            } from '../../modules/local/purecn/main'

workflow PURECN {
    take:
        vcf_marked_germlines           // channel: [mandatory] [ val(group), val(meta), file(agg.pon.vep.markgerm.vcf) ]
        bam_umi                      // channel: [mandatory] [ val(group), val(meta), file(umi_bam), file(umi_bai), file(bqsr.table) ]

    main:
        ch_versions = Channel.empty()
        ch_loh_json_panel = Channel.empty()
        // ch_purecn_cnloh_snp = Channel.empty()
        // ch_purecn_cnloh_gens = Channel.empty()
        // ch_purecn_cnloh_baf_plot = Channel.empty()

        if (params.purecn) {
            PURECN_FORMAT_VCF ( vcf_marked_germlines )
            ch_versions = ch_versions.mix(PURECN_FORMAT_VCF.out.versions)

            tumor_bam_umi = bam_umi
                .filter { it[1].type == "T" }
                .map { group, meta, bam, bai, bqsr ->
                    tuple(group, meta, bam, bai)}

            PURECN_COVERAGE ( tumor_bam_umi )
            ch_versions = ch_versions.mix(PURECN_COVERAGE.out.versions)

            ch_call_input = PURECN_FORMAT_VCF.out.vcf_purecn
                .map { group, meta, vcf, tbi -> tuple(group, vcf, tbi) }
                .join(PURECN_COVERAGE.out.tumor_cov)
                // -> [group, vcf, tbi, meta_tumor, cov]

            PURECN_CALL ( ch_call_input)
            ch_versions = ch_versions.mix(PURECN_CALL.out.versions)

            ch_loh_extract_input = PURECN_CALL.out.purecn_log
                .join(PURECN_CALL.out.purecn_purity, by:[0,1])
                .join(PURECN_CALL.out.purecn_loh_raw_calls, by:[0,1])
                // -> [group, meta, log, csv, loh_raw]

            PURECN_LOH_EXTRACT ( ch_loh_extract_input )
            ch_versions = ch_versions.mix(PURECN_LOH_EXTRACT.out.versions)

            PURECN_TO_GENS ( PURECN_LOH_EXTRACT.out.purecn_loh_tsv )
            ch_versions = ch_versions.mix(PURECN_TO_GENS.out.versions)
            


        }

    
    emit:
        
        versions                   = ch_versions

}