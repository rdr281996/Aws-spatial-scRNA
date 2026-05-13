process SCRNA_QC {

    tag "scRNA_QC"

    publishDir "${params.outdir}/scrna/qc",
        mode: 'copy'

    cpus 4
    memory '16 GB'
    time '12h'

    conda "${projectDir}/envs/scrna.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path input_h5

    output:

    path(
        "scrna_qc.h5ad",
        emit: h5ad
    )

    path(
        "qc_violin_before.png",
        emit: qc_before
    )

    path(
        "qc_violin_after.png",
        emit: qc_after
    )

    script:
    """
    python ${projectDir}/bin/scrna_qc.py \
        --input ${input_h5} \
        --output scrna_qc.h5ad \
        --before_plot qc_violin_before.png \
        --after_plot qc_violin_after.png
    """
}