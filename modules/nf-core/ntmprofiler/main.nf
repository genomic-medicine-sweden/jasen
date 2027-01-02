process ntmprofiler {
    tag "${sample_id}"
    scratch params.scratch

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path(output)     , emit: json
    tuple val(sample_id), path(vcf_output) , emit: vcf, optional: true
    tuple val(sample_id), path(bam_output) , emit: bam, optional: true
    tuple val(sample_id), path(bai_output) , emit: bai, optional: true
    tuple val("${task.process}"), val('ntm-profiler'), eval("ntm-profiler --version 2>&1 | sed 's/^.*version // ; s/ .*//'"), topic: versions, emit: versions_ntm_profiler

    when:
    task.ext.when

    script:
    def args = task.ext.args ?: ''
    def input_reads_arg = reads.size() == 2 ? "-1 ${reads[0]} -2 ${reads[1]}" : "-1 ${reads[0]}"
    output = "${sample_id}_ntmprofiler.json"
    vcf_output = "${sample_id}_ntmprofiler.vcf.gz"
    bam_output = "${sample_id}_ntmprofiler.bam"
    bai_output = "${bam_output}.bai"
    """
    ntm-profiler profile \\
      ${args} \\
      ${input_reads_arg} \\
      --threads ${task.cpus} \\
      --prefix ${sample_id}

    mv ${sample_id}.results.json ${output}
    for ext in vcf.gz bam bam.bai; do
        if [ -f ${sample_id}.\${ext} ]; then
            mv ${sample_id}.\${ext} ${sample_id}_ntmprofiler.\${ext}
        fi
    done
    """

    stub:
    output = "${sample_id}_ntmprofiler.json"
    vcf_output = "${sample_id}_ntmprofiler.vcf.gz"
    bam_output = "${sample_id}_ntmprofiler.bam"
    bai_output = "${bam_output}.bai"
    """
    touch ${output}
    touch ${vcf_output}
    touch ${bam_output}
    touch ${bai_output}
    """
}
