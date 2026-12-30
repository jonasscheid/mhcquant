process EPICORE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/epicore:1.0.1--pyhdfd78af_0' :
        'biocontainers/epicore:1.0.1--pyhdfd78af_0' }"

    input:
        tuple val(meta), path(result_tsv), path(general_stats), path(fasta)

    output:
        path "*_general_stats.csv",                 emit: stats
        path "${result_tsv}",                       emit: final_epicore_tsv
        path "epicore_length_distribution.html",    emit: length_dist
        path "epicore_intensity_histogram.html",    emit: intensity_hist
        tuple val("${task.process}"), val('epicore'), eval("epicore --version 2>&1 | grep -oE -m1 '[0-9]+\\.[0-9.]+'"), topic: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """

    # Epicore requires a sample and a condition column
    awk -v OFS='\t' -v id="${meta.id}" 'NR==1 {print \$0, "epicore_sample", "epicore_condition"; next} {print \$0, id, id}' $result_tsv > evidence.tsv

    epicore --reference_proteome $fasta --out_dir . generate-epicore-csv $args --sample_column epicore_sample --condition_column epicore_condition --evidence_file evidence.tsv --html

    # Drop the helper columns again
    awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if (\$i !~ /^epicore_(sample|condition)\$/) keep[++n]=i} {for (i=1; i<=n; i++) printf "%s%s", \$(keep[i]), (i<n ? FS : RS)}' pep_cores_mapping.tsv > mapping.tmp
    mv mapping.tmp ${prefix}.tsv
    mv length_distributions.html epicore_length_distribution.html
    mv epitope_intensity_hist.html epicore_intensity_histogram.html

    # Add epicore statistics to MultiQC general stats table
    wc -l < epitopes.csv | awk '{print \$1 - 1}' > epicores.txt
    awk 'NR==1 {print \$0 ",# Epicores"; next} NR==2 {getline extra < "epicores.txt"; print \$0 "," extra}' $general_stats > _modified_$general_stats
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_general_stats.csv
    touch ${prefix}.tsv
    touch epicore_length_distribution.html
    touch epicore_intensity_hist.html
    """
}
