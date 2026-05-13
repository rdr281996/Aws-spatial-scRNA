process SCRNA_CLUSTERING {

    tag "scRNA_Cluster"

    publishDir "${params.outdir}/scrna/clustering",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/scrna.yml"

    errorStrategy 'retry'
    maxRetries 2

    stageInMode 'copy'

    input:
    path adata

    output:

    path(
        "scrna_clustered.h5ad",
        emit: h5ad
    )

    path(
        "umap_leiden.png",
        emit: umap_png
    )

    script:
    """
    python ${projectDir}/bin/scrna_cluster.py \
        --input ${adata} \
        --output scrna_clustered.h5ad \
        --plot umap_leiden.png
    """
}