# Characterizing Rhizosphere Viromes in Semi-Arid Agriculture

Analysis code and figure-source tables for the study by Dinusha C. Maheepala and Judith K. Brown. Raw paired reads are available through NCBI BioProject PRJNA1513137. The six unspiked soil groups form the environmental analysis. The separate post-enrichment DNA-virus control was used to compare assemblers.

## Reproduce the revised figures

From the repository root, using Python 3.12:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-figures.txt
python scripts/publication_figures.py --output figures
python scripts/supplementary_networks.py --output figures/networks
```

The first command after installation draws the family-by-soil comparison and reference-comparison figure from the tables in `data/`. The second redraws all 12 environmental networks using the original coordinates and verified edge pairs. New layouts are unnecessary. Edges, color assignments, isolated nodes and group counts are traceable in the tabular data. `scripts/report_recovery/` contains the separate, tested Puma reporting entry point for the checksum-verified collector archive. Its README identifies the input and execution directory. The historical Slurm workflow in `scripts/01*` through `04*` describes the original two-assembler comparison. The original and PenguiN workflows use different catalogs.

## Data and interpretation

- Tables S3–S9 describe the capture panel, control comparison, assembly yield, read mapping and cluster membership.
- Table S10 describes the 48 exact representatives screened for RNA-virus evidence. Table S11 gives all 16,600 exact representatives, classified and unresolved.
- Table S12 gives aggregate control breadth and the reference accessions for the original environmental BLAST matches. S12b contains the numeric alignment records; S12c lists the union of reference positions paired with query bases for each contig and threshold. The environmental web alignments were not archived. Protein matches are distinguished from nucleotide matches.
- Exact and near-identity catalogs overlap. Counts from different classifiers also overlap. Library read breadth measures the fraction of the assembled contig covered by mapped reads. Control reference breadth measures the fraction of the control reference covered by aligned query bases.
- The complementary SPAdes networks appear in Figures S12–S18. The historical four short reverse-transcribing-family records are described in `docs/RNA_CANDIDATE_AUDIT.md`. They are excluded from the 29 PenguiN Tombusviridae candidates.

The contig-characteristics table can be regenerated from the environmental classifier report and the library-specific read-breadth measurements:

```sh
python scripts/catalog_characteristics.py Soil_PenguiN_Taxonomy_25026436_Recovered.zip data/Table_S8_Read_Support_by_Contig_and_Library.tsv Table_S11.tsv
```

## Verify the control intervals

The numeric results can be redrawn directly from Tables S12b–c. If the original tabular alignment export is available, interval summaries can also be recreated with the following command:

```sh
python scripts/summarize_control_alignments.py blastn_hsps.tsv --benchmark data/Table_S4_Geminivirus_Reference_Breadth.tsv --output control_check
```

The headerless input columns are query ID, reference ID, percent identity, alignment length, query start and end, subject start and end, aligned query and aligned subject. Coordinates are one-based and inclusive. Positions opposite a gap in either sequence are excluded. The resulting counts are checked against every assembler and identity threshold in Table S4.

## Versions and scope

For the environmental reanalysis, PenguiN 5.cf8933-MPI, CD-HIT-EST 4.8.1, Bowtie 2.5.3, SAMtools 1.19.2, vConTACT3 3.2.4 (database 232, pyrodigal-gv 0.3.2), geNomad 1.11.2 (database 1.9) and CheckV 1.1.1 (database v1.5) were used. The environmental exact catalog was derived from 16,601 contigs. Near-identity clusters required at least 99% local identity and 95% coverage of both sequences. Both vConTACT3 domain searches were used. Each displayed edge was supported by at least three shared genes. The complete exact-catalog and sensitivity counts are included in the tables. The historical raw-read scripts require tool installations and the corresponding external databases; the figure scripts run directly on the included processed data. Assembled FASTAs and external databases are not included in this release.
