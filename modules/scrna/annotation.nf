process CELLTYPIST_ANNOTATION {

    tag "CellTypist"

    publishDir "${params.outdir}/scrna/annotation",
        mode: 'copy'

    cpus 8
    memory '32 GB'
    time '24h'

    conda "${projectDir}/envs/scrna.yml"

    errorStrategy 'retry'
    maxRetries 2

    input:
    path adata

    output:

    path(
        "scrna_reference_final.h5ad",
        emit: annotated_h5ad
    )

    path(
        "celltypist_umap.png",
        emit: celltypist_png
    )

    path(
        "umap_cell_type.png",
        emit: celltype_png
    )

    script:
    """
    python ${projectDir}/bin/celltypist_annotation.py \
        --input ${adata} \
        --output scrna_reference_final.h5ad \
        --plot1 celltypist_umap.png \
        --plot2 umap_cell_type.png
    """
}