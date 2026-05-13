process BUILD_SPATIAL {

    tag "BuildSpatial"

    publishDir "${params.outdir}/spatial/build",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    input:
    path expression
    path coordinates

    output:
    path "spatial_raw.h5ad"

    script:
    """
    python ${projectDir}/bin/build_spatial.py \
        --expression ${expression} \
        --coordinates ${coordinates} \
        --output spatial_raw.h5ad
    """
}process BUILD_SPATIAL {

    tag "BuildSpatial"

    publishDir "${params.outdir}/spatial/build",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/spatial.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path expression
    path coordinates

    output:

    path(
        "spatial_raw.h5ad",
        emit: spatial_h5ad
    )

    script:
    """
    python ${projectDir}/bin/build_spatial.py \
        --expression ${expression} \
        --coordinates ${coordinates} \
        --output spatial_raw.h5ad
    """
}