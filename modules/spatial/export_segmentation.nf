process EXPORT_SEGMENTATION {

    tag "ExportSegmentation"

    publishDir "${params.outdir}/spatial/segmentation",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/spatial.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path img
    path masks

    output:

    path(
        "segmentation_result.png",
        emit: segmentation_png
    )

    path(
        "segmentation_thesis_figure.png",
        emit: thesis_png
    )

    path(
        "cell_labels.tif",
        emit: labels_tif
    )

    path(
        "cell_boundaries.tif",
        emit: boundaries_tif
    )

    path(
        "spatial_image.tif",
        emit: spatial_image
    )

    path(
        "overlay_qc.tif",
        emit: overlay_tif
    )

    script:
    """
    python ${projectDir}/bin/export_segmentation.py \
        --image ${img} \
        --masks ${masks} \
        --output_dir .
    """
}