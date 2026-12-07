#!/usr/bin/env nextflow

include { BWA_UMI as ALIGN_TAGGED; MARKDUP as COMPARE_DEDUP; TNSCOPE as COMPARE_TNSCOPE } from './modules/local/sentieon/main'
include { CHECK_TAGGED_BAM; STANDALONE_CONSENSUS; REPAIR_MATES; ALIGNMENT_METRICS } from './modules/local/alignment_comparison/main'
include { CAP_PHRED_UMI_BAM as CAP_MANTA_QUALITIES } from './modules/local/filters/main'
include { MANTA as COMPARE_MANTA } from './modules/local/manta/main'
include { CNVKIT_BATCH as COMPARE_CNVKIT } from './modules/local/cnvkit/main'
include { GATK_COLLECT_READ_COUNTS as COMPARE_GATK_COUNTS; GATKCOV_BAF as COMPARE_GATK_BAF } from './modules/local/GATK/main'

workflow {
    def methods = ['coordinate_markdup', 'umi_markdup', 'driver_consensus', 'standalone_consensus']
    if (!params.csv || !params.genome_file || !params.regions_bed) {
        error 'Specify --csv, --genome_file and --regions_bed with configs/alignment_comparison.config.'
    }
    if (params.compare_manta && !params.bedgz) {
        error 'Manta requires --bedgz with a bgzipped and indexed call-regions BED.'
    }

    def cnvkitReferences = params.compare_cnvkit_references ?: [:]
    if (cnvkitReferences && cnvkitReferences.keySet() != methods.toSet()) {
        error "compare_cnvkit_references must provide a reference for each method: ${methods.join(', ')}"
    }
    cnvkitReferences = cnvkitReferences.collectEntries { method, reference ->
        [(method): file(reference, checkIfExists: true).toAbsolutePath().toString()]
    }

    if (!(params.compare_umi_ecc_dist.toString() ==~ /default|[0-9]+/)) {
        error 'compare_umi_ecc_dist must be a nonnegative integer or default.'
    }
    file(params.genome_file, checkIfExists: true)
    [params.compare_gatk_intervals, params.compare_gatk_snps].findAll().each {
        file(it, checkIfExists: true)
    }

    def targetBed = Channel.value(file(params.regions_bed, checkIfExists: true))
    def samples = Channel.fromPath(params.csv, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .toList()
        .flatMap { rows ->
            if (!rows || rows.any { row ->
                !(row.id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) ||
                !(row.group ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) ||
                !(row.type in ['T', 'N', 'tumor', 'normal'])
            }) {
                error 'Use a nonempty CSV with id,group,type,read1,read2. IDs and groups must contain only letters, numbers, dots, underscores or hyphens and start with a letter or number.'
            }
            if (rows*.id.toSet().size() != rows.size()) {
                error 'Each sample ID must be unique in the comparison CSV.'
            }
            rows.groupBy { it.group }.each { group, members ->
                if (!SampleGroups.validateMetadata(group, members)) {
                    error "Invalid comparison sample group: ${group}"
                }
            }
            rows.collect { row ->
                def meta = [id: row.id, group: row.group, type: row.type in ['T', 'tumor'] ? 'T' : 'N', sub: false]
                def read1 = row.read1 ?: ''
                def read2 = row.read2 ?: ''
                def isFastq = [read1, read2].every { it.endsWith('.fastq.gz') || it.endsWith('.fq.gz') }
                def bamName = read1.tokenize('/').with { it ? it.last() : '' }
                def baiName = read2.tokenize('/').with { it ? it.last() : '' }
                def isBam = bamName.endsWith('.bam') &&
                    baiName in ["${bamName}.bai".toString(), bamName.replaceFirst(/\.bam$/, '.bai')]
                if (!isFastq && !isBam) {
                    error "Sample ${meta.id} must provide paired gzipped FASTQs or a pre-consensus XR-tagged BAM and BAI."
                }
                tuple(row.group, meta, file(read1, checkIfExists: true), file(read2, checkIfExists: true))
            }
        }
        .branch { group, meta, first, second ->
            fastq: first.name.endsWith('.gz')
            bam: true
        }

    ALIGN_TAGGED(samples.fastq)
    CHECK_TAGGED_BAM(samples.bam)
    def tagged = ALIGN_TAGGED.out.bam_umi.mix(CHECK_TAGGED_BAM.out.bam)
    COMPARE_DEDUP(tagged.flatMap { group, meta, bam, bai ->
        methods.findAll { it != 'standalone_consensus' }.collect { method ->
            tuple(group, meta + [method: method], bam, bai)
        }
    })
    STANDALONE_CONSENSUS(tagged.map { group, meta, bam, bai ->
        tuple(group, meta + [method: 'standalone_consensus'], bam, bai)
    })

    def bams = COMPARE_DEDUP.out.bam_dedup.mix(STANDALONE_CONSENSUS.out.bam)
    ALIGNMENT_METRICS(bams, targetBed)

    if (params.compare_tnscope) {
        COMPARE_TNSCOPE(groupComparisonBams(bams), targetBed)
    }
    if (params.compare_manta) {
        REPAIR_MATES(bams.filter { group, meta, bam, bai -> meta.method == 'driver_consensus' })
        CAP_MANTA_QUALITIES(REPAIR_MATES.out.bam.mix(STANDALONE_CONSENSUS.out.bam))
        def mantaBams = bams.filter { group, meta, bam, bai -> meta.method.endsWith('_markdup') }
            .mix(CAP_MANTA_QUALITIES.out.umi_capped)
        def mantaRegions = file(params.bedgz, checkIfExists: true).toAbsolutePath().toString()
        file("${mantaRegions}.tbi", checkIfExists: true)
        COMPARE_MANTA(groupComparisonBams(mantaBams), mantaRegions, 'CNV')
    }
    if (cnvkitReferences) {
        COMPARE_CNVKIT(bams, cnvkitReferences, 'full')
    }
    if (params.compare_gatk_intervals) {
        COMPARE_GATK_COUNTS(bams)
    }
    if (params.compare_gatk_snps) {
        COMPARE_GATK_BAF(bams)
    }
}

def groupComparisonBams(bams) {
    bams.map { group, meta, bam, bai -> tuple(group, meta.method, meta, bam, bai) }
        .groupTuple(by: [0, 1])
        .map { group, method, members, files, indexes ->
            SampleGroups.validate([group, members, files, indexes])
        }
        .filter { group, members, files, indexes -> SampleGroups.hasTumor(members) }
}
