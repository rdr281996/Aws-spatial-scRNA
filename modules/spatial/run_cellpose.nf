process RUN_CELLPOSE {

    tag "Cellpose"

    publishDir "${params.outdir}/spatial/cellpose",
        mode: 'copy'

    cpus 16
    memory '64 GB'
    time '48h'

    accelerator 1, type: 'gpu'

    conda "${projectDir}/envs/spatial.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path img

    output:

    path(
        "masks.npy",
        emit: mask_file
    )

    script:
    """
    python ${projectDir}/bin/run_cellpose.py \
        --input ${img} \
        --output masks.npy
    """
}