process TMB_EXTRACT_VARIANTS {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), path(vcf)

    output:
        tuple val(group), val(meta), file("*.final.filtered_${params.tmb_caller}.vcf"),   emit: vcf_extracted_variants
        path "versions.yml",                                                                   emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${group}"
        """
        awk -v pattern="${params.tmb_caller}" '/^#/ || $8 ~ "variant_callers=([^|;]*\\|)?" pattern "(\\|[^|;]*)?;"' "${vcf}" \
            > "${prefix}.final.filtered_${params.tmb_caller}.vcf"
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            awk -W version
        END_VERSIONS
        """
    
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${prefix}.final.filtered_${params.tmb_caller}.vcf

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            awk -W version
        END_VERSIONS
        """
}

process TMB_FILTER_REGIONS {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(vcf_extracted_variants)

    output:
        tuple val(group), val(meta), file("*.final.filtered_${params.tmb_caller}_coding.vcf"),   emit: vcf_coding_regions
        path "versions.yml",                                                                     emit: versions
    
    script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${group}"
        """
        bedtools intersect -header -u -a ${vcf_extracted_variants} -b ${params.tmb_regions} > ${prefix}.final.filtered_${params.tmb_caller}_coding.vcf
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
        END_VERSIONS
        """
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${prefix}.final.filtered_${params.tmb_caller}_coding.vcf

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
        END_VERSIONS
        """

}

process TMB_FILTER_VARIANTS {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(vcf_coding_regions)

    output:
        tuple val(group), val(meta), file("*.final.filtered_${params.tmb_caller}_coding_filt.vcf"),   emit: vcf_coding_regions_filt
        path "versions.yml",                                                                          emit: versions
    
    script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${group}"
        """
        filter_VCF_preTMB.py \\
            --vcf ${vcf_extracted_variants_pool1} \\
            $args \\
            "${params.tmb_filters}" \\
            --out ${prefix}.final.filtered_${params.tmb_caller}_coding_filt.vcf
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${prefix}.final.filtered_${params.tmb_caller}_coding_filt.vcf

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """

}

process TMB_CONVERT_VCF {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(vcf_coding_regions_filt)

    output:
        tuple val(group), val(meta), file("*_mut_aggr.full.txt"),   emit: mutations_for_tmb
        path "versions.yml",                                        emit: versions
    
    script:
        def args      = task.ext.args ?: ''
        def tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        def tumor_id  = meta.id[tumor_idx]
        def prefix    = task.ext.prefix ?: "${tumor_id}"
        """
        vcf_to_mutations.py \\
            --vcf ${vcf_extracted_variants_pool1_filt} \\
            $args \\
            --sample ${tumor_id} \\
            --out ${prefix}_mut_aggr.full.txt
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """
    stub:
        def tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        def prefix    = task.ext.prefix ?: "${meta.id[tumor_idx]}"
        """
        touch ${prefix}_mut_aggr.full.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """

}

process TMB_CONVERT_CNVKIT_SEGMENTS {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(cnvkit_segments), file(mutations_for_tmb)

    output:
        tuple val(group), val(meta), file("*.cnvkit.cna.call.txt"),   emit: cnvkit_segments_for_tmb
        path "versions.yml",                                          emit: versions
    
    script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${group}"
        """
        cnvkit_to_cna_model.py \\
            ${cnvkit_segments} \\
            ${prefix}.cnvkit.cna.call.txt \\
            --purity ${params.tmb_purity_default}
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${prefix}.cnvkit.cna.call.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """

}

process TMB_CALCULATION {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(mutations_for_tmb), file(cnvkit_segments_for_tmb)

    output:
        tuple val(group), val(meta), file("*.fmi.sgz.txt"), file("*.fmi.sgz.full.txt"), file("*.tmb.txt")  emit: tmb_results
        path "versions.yml",                                                                               emit: versions
    
    script:
        def args = task.ext.args ?: ''
        def prefix = task.ext.prefix ?: "${group}"
        """
        fmiSGZ_v2.py \\
            ${mutations_for_tmb} \\
            ${converted_cnvkit_segments} \\
            $args \\
            --out ${prefix}.tmb.txt
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${prefix}.tmb.txt
        touch ${prefix}.fmi.sgz.txt
        touch ${prefix}.fmi.sgz.full.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version | sed -e "s/Python //g")
        END_VERSIONS
        """
}