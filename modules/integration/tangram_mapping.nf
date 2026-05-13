process TANGRAM_MAPPING {

    tag "Tangram"

    publishDir "${params.outdir}/integration/tangram",
        mode: 'copy'

    cpus 16
    memory '64 GB'
    time '48h'

    accelerator 1, type: 'gpu'

    conda "${projectDir}/envs/integration.yml"

    errorStrategy 'retry'
    maxRetries 2

    input:
    path spatial
    path scrna

    output:

    path(
        "tangram_map.h5ad",
        emit: tangram_map
    )

    path(
        "spatial_mapped.h5ad",
        emit: spatial_h5ad
    )

    script:
    """
    python ${projectDir}/bin/tangram_mapping.py \
        --spatial ${spatial} \
        --scrna ${scrna} \
        --output_map tangram_map.h5ad \
        --output_spatial spatial_mapped.h5ad
    """
}