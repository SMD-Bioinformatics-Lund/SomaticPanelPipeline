process PURECN_FORMAT_VCF {
    label "process_single"
    tag "${group}"
    
    input:
        tuple val(group), val(meta), path(vcf) // from process MARK_GERMLINES in SNV_ANNOTATE subworkflow
    
    output:
        tuple val(group), val(meta), path("*.agg.pon.vep.markgerm.purecn.vcf.gz"), path("*.agg.pon.vep.markgerm.purecn.vcf.gz.tbi"),    emit: vcf_purecn
        path "versions.yml",                                                                                                           emit: versions

    when:
        task.ext.when == null || task.ext.when
    
    script:
        def prefix = task.ext.prefix ?: "${group}"
            if (meta.id.size() >= 2) {
                prefix = "${prefix}p"
                }
        // old name of the script: 5b_format_vcf_for_purecn_AD_POPAF.py.
        """
        format_vcf_for_purecn.py \\
            --input ${vcf} \\
            --output ${prefix}.agg.pon.vep.markgerm.ad_popaf.vcf
        
        bgzip -c ${prefix}.agg.pon.vep.markgerm.ad_popaf.vcf > ${prefix}.agg.pon.vep.markgerm.ad_popaf.vcf.gz
        
        bcftools index -t ${prefix}.agg.pon.vep.markgerm.ad_popaf.vcf.gz
        
        bcftools annotate \\
            --annotation ${params.annot_dbsnp} \\
            --columns ID \\
            --output ${prefix}.agg.pon.vep.markgerm.purecn.vcf.gz \\
            --output-type z \\
            ${prefix}.agg.pon.vep.markgerm.ad_popaf.vcf.gz
        
        bcftools index \\
            -t ${prefix}.agg.pon.vep.markgerm.purecn.vcf.gz
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version | sed -e 's/Python //g')
            bgzip: \$(bgzip --version | grep 'bgzip' | sed 's/.* //g')
            bcftools: \$(bcftools --version | head -n1 | sed -e 's/bcftools //')
        END_VERSIONS

        """


    stub:
        def prefix = task.ext.prefix ?: "${group}"
                if (meta.id.size() >= 2) {
                    prefix = "${prefix}p"
                    }
    
        """
        touch ${prefix}.agg.pon.vep.markgerm.purecn.vcf.gz
        touch ${prefix}.agg.pon.vep.markgerm.purecn.vcf.gz.tbi

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version | sed -e 's/Python //g')
            bgzip: \$(bgzip --version | grep 'bgzip' | sed 's/.* //g')
            bcftools: \$(bcftools --version | head -n1 | sed -e 's/bcftools //')
        END_VERSIONS
        """
        
}


process PURECN_COVERAGE {
    label "process_single"
    tag "${meta.id}"
    
    input:
        tuple val(group), val(meta), path(tumor_bam), path(tumor_bai)
    
    output:
        tuple val(group), val(meta), path("${meta.id}.*${cov_suffix}.txt.gz"),        emit: tumor_cov
        path "versions.yml",                                                          emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        cov_suffix     = params.purecn_skip_gc_norm ? '_coverage' : '_coverage_loess'
        def gc_norm_option = params.purecn_skip_gc_norm ? '--skip-gc-norm' : ''
    
        """
        Rscript /usr/local/lib/R/site-library/PureCN/extdata/Coverage.R \\
            --bam ${tumor_bam} \\
            --intervals ${params.purecn_intervals} ${gc_norm_option} \\
            --out-dir .
        
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            purecn: \$(Rscript -e 'cat(as.character(packageVersion("PureCN")))')
        END_VERSIONS
        """

    stub:
        cov_suffix = params.purecn_skip_gc_norm ? '_coverage' : '_coverage_loess'
        """
        touch ${meta.id}.T.bwa.umi.sort${cov_suffix}.txt.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            purecn: \$(Rscript -e 'cat(as.character(packageVersion("PureCN")))')
        END_VERSIONS
        """

}


process PURECN_CALL {
    label "process_medium"
    tag "${meta.id}"
    
    input:
        tuple val(group), path(purecn_vcf), path(purecn_tbi), val(meta), path(tumor_cov)
    
    output:
        tuple val(group), val(meta), path("${meta.id}.csv"),                                emit: purecn_purity
        tuple val(group), val(meta), path("${meta.id}_loh.csv"),                            emit: purecn_loh_raw_calls
        tuple val(group), val(meta), path("${meta.id}_purecn_snv_posteriors.tsv"),          emit: purecn_snv_posteriors
        tuple val(group), val(meta), path("${meta.id}.log"),                                emit: purecn_log
        path "versions.yml",                                                                emit: versions
    
    when:
        task.ext.when == null || task.ext.when

    script:
        def args = task.ext.args ?: ''

        """
        # --no-home in runOptions config means ~ doesn't exist; R.cache (needed by package PSCBS) must write somewhere:
        export HOME="\$PWD"
        export R_CACHE_ROOTPATH="\$PWD/.Rcache"
        mkdir -p "\$R_CACHE_ROOTPATH"

        Rscript /usr/local/lib/R/site-library/PureCN/extdata/PureCN.R \\
            --out . \\
            --tumor ${tumor_cov} \\
            --vcf ${purecn_vcf} \\
            --sampleid ${meta.id} \\
            --intervals ${params.purecn_intervals} \\
            --normaldb ${params.purecn_normaldb} \\
            --mapping-bias-file ${params.purecn_mapping_bias} \\
            $args
        
        purecn_posteriors.R ${meta.id}.rds ${meta.id}_purecn_snv_posteriors.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            purecn: \$(Rscript -e 'cat(as.character(packageVersion("PureCN")))')
        END_VERSIONS
        """

    stub:
        """
        touch ${meta.id}.csv
        touch ${meta.id}_loh.csv
        touch ${meta.id}_purecn_snv_posteriors.tsv
        touch ${meta.id}.log
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            purecn: \$(Rscript -e 'cat(as.character(packageVersion("PureCN")))')
        END_VERSIONS
        """

}
 
process PURECN_LOH_EXTRACT {
    label "process_single"
    tag "${meta.id}"
    
    input:
        tuple val(group), val(meta), path(purecn_log), path(purecn_purity), path(purecn_loh_raw_calls)
    
    output:
        tuple val(group), val(meta), file("*_purecn_loh_filtered.tsv"),            emit: purecn_loh_tsv
        path "versions.yml",                                                       emit: versions
    
    when:
        task.ext.when == null || task.ext.when

    script:
        def snp_threshold = meta.id.size() >= 2 ? 10 : 10
        """
        filter_purecn_loh_output.py \\
            --log_file ${purecn_log} \\
            --purity_file ${purecn_purity} \\
            --loh_file ${purecn_loh_raw_calls} \\
            --snp_threshold ${snp_threshold} \\
            --output_loh ${meta.id}_purecn_loh_filtered.tsv

        cat <<-END_VERSIONS > versions.yml
            "${task.process}":
            python: \$(python --version | sed -e 's/Python //g')
        END_VERSIONS
        """

    stub:
        """
        printf "header\\nline\\n" > ${meta.id}_purecn_loh_filtered.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python --version | sed -e 's/Python //g')
        END_VERSIONS
        """
}

process PURECN_TO_GENS {
    label "process_single"
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), path(purecn_loh_filtered)

    output:
        tuple val(group), val(meta), path("${meta.id}.gens_track.loh.tsv"),  emit: gens_loh_track
        path "versions.yml",                                                 emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        """
        make_gens_loh_track.py \\
            --loh_tsv ${purecn_loh_filtered} \\
            --out ${meta.id}.gens_track.loh.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """

    stub:
        """
        touch ${meta.id}.gens_track.loh.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """
}	

    
    
    


