#!/usr/bin/env bash
# Align the environmental assemblies to the versioned nucleotide and protein references.
set -euo pipefail
assemblies=${1:?Usage: align_environmental_references.sh ASSEMBLY_DIR REFERENCE_DIR OUTPUT_DIR}
references=${2:?Reference FASTAs must use accession.version.fasta filenames}
output=${3:?Specify an output directory}
mkdir -p "$output"
format='6 qseqid qlen sseqid slen pident length nident mismatch gaps qstart qend sstart send evalue bitscore qframe qseq sseq'
for comparison in 'Bulk KY487799.1' 'Eremophila MH939450.1'; do
    read -r group accession <<< "$comparison"
    blastn -task blastn -query "$assemblies/$group.fasta" -subject "$references/$accession.fasta" \
        -evalue 1e-5 -outfmt "$format" -out "$output/$accession.tsv"
done
blastx -query "$assemblies/Eremophila.fasta" -subject "$references/AUM61932.1.fasta" \
    -evalue 1e-5 -outfmt "$format" -out "$output/AUM61932.1.tsv"
