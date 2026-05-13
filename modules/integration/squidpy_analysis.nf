process SQUIDPY_ANALYSIS {

    tag "Squidpy"

    publishDir "${params.outdir}/integration/squidpy",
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

    output:

    path(
        "squidpy_thesis_plot.png",
        emit: squidpy_png
    )

    path(
        "squidpy_thesis_plot.tif",
        emit: squidpy_tif
    )

    path(
        "spatial_with_image.h5ad",
        emit: spatial_h5ad
    )

    script:
    """
    python ${projectDir}/bin/squidpy_analysis.py \
        --input ${spatial} \
        --image ${image} \
        --output_dir .

    # Ensure downstream compatibility
    if [ -f spatial_mapped.h5ad ]; then
        cp spatial_mapped.h5ad spatial_with_image.h5ad
    elif [ -f spatial_preprocessed.h5ad ]; then
        cp spatial_preprocessed.h5ad spatial_with_image.h5ad
    else
        cp ${spatial} spatial_with_image.h5ad
    fi
    """
}