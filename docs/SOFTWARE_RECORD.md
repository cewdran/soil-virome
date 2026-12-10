# Software and parameter provenance

This record describes the complementary SPAdes analysis. Environmental PenguiN software versions are listed in the main README.

| Component | Version/database | Status | Recorded use |
| --- | --- | --- | --- |
| BBDuk / BBTools | 39.81 | Explicit in environment path | Adapter and read filtering |
| FastQC | 0.11.9 | Confirmed from analysis record | Post-trimming read-quality reports |
| SPAdes | 4.3.0 | Explicit in download and executable paths | metaSPAdes and metaviralSPAdes co-assembly |
| SeqKit | 2.10.1 | Confirmed from analysis record | Unique contig identifiers with `seqkit rename` |
| vConTACT3 | Exact release/commit not recorded | Requires recovery | Virus taxonomy and network/profile exports |
| vConTACT3 database | Release 232; retrieved June 2026 | Explicit command-line parameter plus retrieval record | Separate eukaryotic and prokaryotic domains |
| pyrodigal_gv | 0.3.2 | Confirmed from analysis record | Gene prediction through `--pyrodigal-gv` |
| Cytoscape | 3.10.4 | Confirmed from analysis record | Network visualization and filtering of `.cyjs` exports |
| NCBI BLAST web engine | 2.17.0; searches run June 2026 | Confirmed from NCBI web record | BLASTN default MegaBLAST and Discontiguous MegaBLAST; BLASTX default settings |

The local environmental reference comparisons used BLAST+ 2.16.0. SHA-256 hashes for the corresponding FASTA files are provided in REFERENCE_INPUTS.tsv.

## Recorded BBDuk parameters

```text
ktrim=r k=23 mink=8 hdist=1 tpe tbo barcodefilter chastityfilter minlen=100 ftm=5
```

## Recorded assembly parameters

```text
SPAdes 4.3.0
metaviralSPAdes and metaSPAdes
threads: 80
memory limit: 400 GB
```

## Recorded vConTACT3 parameters

```text
--force-overwrite
--max-iterations 50
--pyrodigal-gv
--force
--db-version 232
--exports cytoscape ani profiles
-r family genus
--db-domain eukaryotes OR prokaryotes
-t 40
```

## Recorded Cytoscape filtering

```text
1. Import prokaryotic and eukaryotic vConTACT3 networks separately.
2. Exclude rows labeled "default" in the "realm predicted" column.
3. Retain rows labeled "false" in the "Reference" column.
4. Combine the equivalently filtered prokaryotic and eukaryotic networks.
```

## Public-script corrections

- SPAdes replicate inputs are represented in generated dataset YAML files so paired files remain ordered and all intended libraries are passed unambiguously.
- The Calliandra assembly-directory typo in the working script is corrected.
- JSON sanitation is implemented in Python rather than with platform-specific `sed` syntax.
- Slurm resources are expressed as CPUs for one multithreaded task.
- Personal cluster paths, account names, email addresses, and historical job identifiers are not included.
