process TMB_EXTRACT_VARIANTS {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), path(vcf)

    output:
        tuple val(group), val(meta), file("*.final.filtered_${params.tmb_caller}.vcf"),   emit: vcf_extracted_variants
        path "versions.yml",                                                              emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        """
        awk -F'\t' -v OFS='\t' -v caller="${params.tmb_caller}" '
            /^#/ { print; next }
            {
                n = split($8, info, ";")
                for (i = 1; i <= n; i++) {
                if (info[i] ~ /^variant_callers=/) {
                    split(info[i], kv, "=")
                    m = split(kv[2], callers, "|")
                    for (j = 1; j <= m; j++) {
                    if (callers[j] == caller) { print; break }
                    }
                    break
                }
                }
            }' "${vcf}" > "${group}.final.filtered_${params.tmb_caller}.vcf"

        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            awk: \$(awk -W version 2>&1 | head -n1)
        END_VERSIONS
        """
    
    stub:
        """
        touch ${group}.final.filtered_${params.tmb_caller}.vcf

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            awk: \$(awk -W version 2>&1 | head -n1)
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
        """
        bedtools intersect -header -u -a ${vcf_extracted_variants} -b ${params.tmb_regions} \
            > ${group}.final.filtered_${params.tmb_caller}_coding.vcf
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
        END_VERSIONS
        """
    stub:
        def prefix = task.ext.prefix ?: "${group}"
        """
        touch ${group}.final.filtered_${params.tmb_caller}_coding.vcf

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
            --vcf ${vcf_coding_regions} \\
            $args \\
            --filters "${params.tmb_filters}" \\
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
            --vcf ${vcf_coding_regions_filt} \\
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
        tuple val(group), val(meta), file(cnvkit_segments)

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
            ${cnvkit_segments_for_tmb} \\
            $args \\
            -o ${prefix}.tmb.txt
        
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