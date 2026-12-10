# Characterizing Rhizosphere Viromes in Semi-Arid Agriculture

Analysis code and figure-source tables for the study by Dinusha C. Maheepala and Judith K. Brown. Raw paired reads are available through NCBI BioProject PRJNA1513137. The six unspiked soil groups form the environmental analysis. The separate post-enrichment DNA-virus control was used to compare assemblers.

## Reproduce the publication figures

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
- Table S12 gives aggregate control breadth and per-contig environmental breadth. Tables S12b–c give control alignments and distinct reference intervals. Tables S12d–e give all 29 environmental alignments and their nonredundant intervals. The four highest-scoring environmental contigs, including a tie, are designated in Table S12 and plotted in Figure 3c. Nucleotide and translated-protein measurements use their respective reference lengths.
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

## Regenerate the environmental reference comparisons

The merged SPAdes assemblies contained 6,384 bulk-soil and 17,115 Eremophila sequences. Three versioned accessions from the June 2026 database searches were compared directly with the corresponding soil assembly using BLAST+ 2.16.0. The E values are those of the individual-reference searches. No contemporary database-wide ranking was assessed. The FASTAs used in these local comparisons are identified in `docs/REFERENCE_INPUTS.tsv`.

With the two assembly FASTAs in one directory and the three accession-named reference FASTAs in another, the following commands recreate the tables. The reference files are available from NCBI Nucleotide or NCBI Protein.

```sh
bash scripts/align_environmental_references.sh /path/to/merged_contigs /path/to/references local_alignments
python scripts/environmental_reference_tables.py local_alignments --benchmark data/Table_S4_Geminivirus_Reference_Breadth.tsv --output reproduced_tables
```

The highest local bit score per assembly–reference comparison was used to select contigs for Figure 3c, with tied scores retained. Percent identity is local to an individual alignment. Reference breadth is the union of distinct reference positions opposite query residues from all retained local alignments (E ≤ 10⁻⁵). A translated-protein alignment can cover residues in a reference protein and does not measure nucleotide-genome coverage.

## Recreate the candidate-level supplementary table

The two Puma archives contain sample-level taxonomic assignments, catalog membership and mapped-read coverage by library. To recreate Table S10 from those archives:

```sh
python scripts/rna_candidate_table.py Soil_PenguiN_Assignment_Tables_25025975.zip Soil_PenguiN_Near_Repair_25020637.zip Table_S10_RNA_candidates.tsv
```

## Reproduce assembly and read support on Puma

The six completed PenguiN assembly commands were checked against their individual Puma receipts. The group, paired-read count, input and product checksums, and job ID are in `scripts/penguin_environmental/assembly_receipts.tsv`. The assembly wrapper uses the recorded PenguiN parameters. Supply the group-specific pooled intact R1 and R2 reads to the assembly command. The group catalogs and mapped-read support use the individual library pairs and the six original assembly products. Paths relative to the input root and their checksums appear in the adjacent `assemblies.tsv` and `libraries.tsv` manifests.

```sh
bash scripts/penguin_environmental/assemble.sh groups/Bulk/R1.fastq.gz groups/Bulk/R2.fastq.gz inputs/assemblies/Bulk
python scripts/penguin_environmental/catalog.py Bulk catalog_output inputs
```

Use the corresponding soil-group name and files for each remaining group. The catalog script uses the completed exact, near-identity and read-mapping implementations from the Puma analysis. CD-HIT-EST 4.8.1, Bowtie 2.5.3 and SAMtools 1.19.2 are required on the executable path.

For the two environmental catalogs, vConTACT3 was run independently against each DB232 domain with pyrodigal-gv and the family and genus target ranks. The active 3.2.4 export formats were checked before including the optional profiles export. The three-shared-gene edge criterion was applied to the returned network evidence. Whole-contig assignments for the exact catalog were obtained with geNomad end-to-end. CheckV end_to_end was applied to whole-contig geNomad calls of at least 5,000 nt. Source genomes from the classifier databases were excluded from sample counts.
