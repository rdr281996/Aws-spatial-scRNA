process MORANS_ANALYSIS {

    tag "Morans"

    publishDir "${params.outdir}/integration/morans",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/integration.yml"

    input:
    path spatial

    output:
    path(
        "final_spatial_analysis_complete.h5ad",
        emit: final_h5ad
    )

    path(
        "neighborhood_enrichment_caption.png",
        emit: enrichment_png
    )

    path(
        "neighborhood_enrichment_caption.tif",
        emit: enrichment_tif
    )

    script:
    """
    python ${projectDir}/bin/morans_analysis.py \
        --input ${spatial} \
        --output final_spatial_analysis_complete.h5ad \
        --output_dir .
    """
}