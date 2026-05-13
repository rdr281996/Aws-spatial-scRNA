nextflow.enable.dsl=2

// =====================================================
// IMPORT MODULES
// =====================================================

include { SCRNA_QC }              from './modules/scrna/qc'
include { SCRNA_CLUSTERING }      from './modules/scrna/clustering'
include { CELLTYPIST_ANNOTATION } from './modules/scrna/annotation'

include { TIFF_PREPROCESS }       from './modules/spatial/preprocess_tiff'
include { RUN_CELLPOSE }          from './modules/spatial/run_cellpose'
include { EXPORT_SEGMENTATION }   from './modules/spatial/export_segmentation'
include { BUILD_SPATIAL }         from './modules/spatial/build_spatial'

include { TANGRAM_MAPPING }       from './modules/integration/tangram_mapping'
include { SQUIDPY_ANALYSIS }      from './modules/integration/squidpy_analysis'
include { MORANS_ANALYSIS }       from './modules/integration/morans_analysis'
include { MUCL1_VALIDATION }      from './modules/integration/mucl1_validation'

// =====================================================
// WORKFLOW
// =====================================================

workflow {

    // =================================================
    // INPUTS
    // =================================================

    scrna_input = Channel.fromPath(params.scrna_h5)

    tif_input = Channel.fromPath(params.tissue_image)

    expression_input = Channel.fromPath(params.expression_matrix)

    coord_input = Channel.fromPath(params.spatial_coordinates)

    markers_input = Channel.fromPath(params.marker_csv)

    // =================================================
    // scRNA PIPELINE
    // =================================================

    qc_out = SCRNA_QC(scrna_input)

    cluster_out = SCRNA_CLUSTERING(
        qc_out.out.h5ad
    )

    annotation_out = CELLTYPIST_ANNOTATION(
        cluster_out.out.h5ad
    )

    // =================================================
    // TIFF PIPELINE
    // =================================================

    clean_img = TIFF_PREPROCESS(
        tif_input
    )

    masks = RUN_CELLPOSE(
        clean_img.out.cleaned_image
    )

    segmentation_out = EXPORT_SEGMENTATION(
        clean_img.out.cleaned_image,
        masks.out.mask_file
    )

    // =================================================
    // BUILD SPATIAL OBJECT
    // =================================================

    spatial_obj = BUILD_SPATIAL(
        expression_input,
        coord_input
    )

    // =================================================
    // TANGRAM INTEGRATION
    // =================================================

    tangram_out = TANGRAM_MAPPING(
        spatial_obj.out.spatial_h5ad,
        annotation_out.out.annotated_h5ad
    )

    // =================================================
    // SQUIDPY ANALYSIS
    // =================================================

    squidpy_out = SQUIDPY_ANALYSIS(
        tangram_out.out.spatial_h5ad,
        segmentation_out.out.spatial_image
    )

    // =================================================
    // MORANS ANALYSIS
    // =================================================

    morans_out = MORANS_ANALYSIS(
        squidpy_out.out.spatial_h5ad
    )

    // =================================================
    // MUCL1 VALIDATION
    // =================================================

    mucl1_out = MUCL1_VALIDATION(
        morans_out.out.final_h5ad,
        segmentation_out.out.spatial_image,
        markers_input
    )
}