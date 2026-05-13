process TIFF_PREPROCESS {

    tag "TIFF_Preprocess"

    publishDir "${params.outdir}/spatial/preprocess",
        mode: 'copy'

    cpus 4
    memory '32 GB'
    time '12h'

    conda "${projectDir}/envs/spatial.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path tif

    output:

    path(
        "img_fidelity_clean.npy",
        emit: cleaned_image
    )

    script:
    """
    python ${projectDir}/bin/tiff_preprocess.py \
        --input ${tif} \
        --output img_fidelity_clean.npy
    """
}