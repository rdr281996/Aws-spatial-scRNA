# Seqera Platform Execution

## Launch

1. Create a new pipeline
2. Connect GitHub repository
3. Main script:
   main.nf

## Compute Environment

Recommended:
- AWS Batch
- GPU enabled queue

## Parameters

Upload:
params.json

## Work Directory

Example:

s3://spatial-new/work/

## Results Directory

Example:

s3://spatial-new/results/

## GPU Requirements

Required for:
- Cellpose
- Tangram

Recommended:
g5.xlarge or g5.2xlarge