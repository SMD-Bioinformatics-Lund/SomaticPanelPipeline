process CHECK_TAGGED_BAM {
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), path(input_bam), path(input_bai)

    output:
        tuple val(group), val(meta), path(input_bam), path(input_bai), emit: bam

    script:
        """
        samtools quickcheck -v "${input_bam}"
        samtools view -h -F 0x904 "${input_bam}" |
            awk -F '\t' -v expected='${meta.id}' '
                /^@RG\t/ {
                    read_groups++
                    for (i=2; i<=NF; i++) if (\$i == "SM:" expected) matching_groups++
                }
                !/^@/ {
                    if (int(\$2 / 1024) % 2) duplicates++
                    for (i=12; i<=NF; i++) if (\$i ~ /^XR:Z:.+/) { tagged++; break }
                }
                END {
                    if (!read_groups || matching_groups != read_groups || !tagged || duplicates) {
                        print "Expected aligned, pre-consensus reads with XR tags, matching SM fields and no duplicate flags" > "/dev/stderr"
                        exit 1
                    }
                }
            '
        """

    stub:
        """
        true
        """
}

process STANDALONE_CONSENSUS {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), path(input_bam), path(input_bai)

    output:
        tuple val(group), val(meta), path("${meta.id}.standalone.sort.bam"), path("${meta.id}.standalone.sort.bam.bai"), emit: bam
        path "${meta.id}.consensus.log"
        path 'versions.yml'

    script:
        def prefix = "${meta.id}.standalone.sort"
        def rg = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tLB:${meta.id}\\tPL:illumina"
        """
        set -o pipefail
        skip_coord_end=true sentieon umi consensus --input_format BAM -i "${input_bam}" --copy_tags XR,RX,MI,XZ \\
            -o consensus.fastq.gz 2> "${meta.id}.consensus.log"
        sentieon bwa mem -t ${task.cpus} -p -C -R '${rg}' "${params.genome_file}" consensus.fastq.gz \\
            | sentieon util sort -t ${task.cpus} --sam2bam --umi_post_process -i - -o "${prefix}.bam"
        printf 'sentieon: %s\\n' "\$(sentieon driver --version 2>&1)" > versions.yml
        """

    stub:
        """
        touch "${meta.id}.standalone.sort.bam" "${meta.id}.standalone.sort.bam.bai"
        touch "${meta.id}.consensus.log" versions.yml
        """
}

process REPAIR_MATES {
    label 'process_medium'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), path(input_bam), path(input_bai)

    output:
        tuple val(group), val(meta), path("${meta.id}.fixmate.bam"), path("${meta.id}.fixmate.bam.bai"), emit: bam

    script:
        """
        set -o pipefail
        samtools collate -Ou "${input_bam}" \\
            | samtools fixmate -u - - \\
            | samtools sort -o "${meta.id}.fixmate.bam" -
        samtools index "${meta.id}.fixmate.bam"
        """

    stub:
        """
        touch "${meta.id}.fixmate.bam" "${meta.id}.fixmate.bam.bai"
        """
}

process ALIGNMENT_METRICS {
    label 'process_medium'
    label 'scratch'
    label 'stage'
    tag "${meta.id}:${meta.method}"

    input:
        tuple val(group), val(meta), path(bam), path(bai)
        path(targets)

    output:
        path "${meta.id}.flagstat.tsv"
        path "${meta.id}.target-coverage.tsv"
        path "${meta.id}.xz-record-counts.tsv"
        path 'versions.yml'

    script:
        """
        set -o pipefail
        samtools flagstat -O tsv "${bam}" > "${meta.id}.flagstat.tsv"
        samtools bedcov -j -G 0xF04 "${targets}" "${bam}" > "${meta.id}.target-coverage.tsv"
        samtools view -F 0xF04 "${bam}" |
            awk 'BEGIN { OFS="\t"; print "XZ_tag", "records" }
                 { for (i=12; i<=NF; i++) if (\$i ~ /^XZ:/) { counts[\$i]++; break } }
                 END { for (tag in counts) print tag, counts[tag] }' \
            > "${meta.id}.xz-record-counts.tsv"
        printf 'samtools: %s\\n' "\$(samtools --version | sed -n '1p')" > versions.yml
        """

    stub:
        """
        touch "${meta.id}.flagstat.tsv" "${meta.id}.target-coverage.tsv" "${meta.id}.xz-record-counts.tsv" versions.yml
        """
}
