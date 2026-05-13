run:
	nextflow run main.nf -params-file params.json

aws:
	nextflow run main.nf \
	-profile awsbatch \
	-params-file params.json

seqera:
	nextflow run main.nf \
	-profile seqera \
	-params-file params.json

dag:
	nextflow run main.nf -with-dag dag.png

report:
	nextflow run main.nf \
	-with-report report.html \
	-with-trace trace.txt \
	-with-timeline timeline.html