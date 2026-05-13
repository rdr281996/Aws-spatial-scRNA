process MUCL1_VALIDATION {

    tag "MUCL1"

    publishDir "${params.outdir}/integration/mucl1",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/integration.yml"

    errorStrategy 'retry'
    maxRetries 2

    input:
    path spatial
    path image
    path markers

    output:

    path(
        "MUCL1_alignment_check.png",
        emit: alignment_png
    )

    path(
        "MUCL1_alignment_check.tif",
        emit: alignment_tif
    )

    path(
        "epithelial_marker_genes.csv",
        emit: marker_csv
    )

    script:
    """
    python ${projectDir}/bin/mucl1_validation.py \
        --input ${spatial} \
        --image ${image} \
        --markers ${markers} \
        --output_dir .
    """
}