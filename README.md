# Soil virome CaptureSeq pilot workflow

This repository contains the computational workflow used for the proof-of-concept study **Characterizing Rhizosphere Viromes in Semi-Arid Agriculture**. The workflow processes paired-end Illumina CaptureSeq reads, co-assembles reads within each sample group with metaSPAdes and metaviralSPAdes, and performs family- and genus-level virus classification with separate prokaryotic and eukaryotic vConTACT3 database domains.

Repository: <https://github.com/cewdran/soil-virome>

## Scope

The repository contains reusable Slurm scripts and sample metadata inferred directly from the analysis scripts used for the pilot study. It does not contain raw reads, capture-probe sequences, laboratory protocols, vConTACT3 databases, BLAST results, or final Cytoscape layouts.

The computational groups represented in the supplied scripts are:

| Group | Source represented in the study | Libraries |
| --- | --- | ---: |
| `Bulk` | Unplanted bulk soil | 2 |
| `Calliandra` | *Calliandra eriophylla* root-associated soil | 4 |
| `Eremophila` | *Eremophila maculata* root-associated soil | 4 |
| `Hesperaloe` | *Hesperaloe parviflora* root-associated soil | 4 |
| `PageSprings` | Grapevine root-associated soil | 3 |
| `PositiveControl` | Virus-spiked bulk soil | 4 |
| `Whipstone` | Blackberry root-associated soil | 3 |

These counts describe the FASTQ libraries included in the computational scripts. They should not be interpreted as confirmed biological-replicate counts without reference to the sample-collection records.

## Repository layout

```text
soil-virome/
├── CITATION.cff
├── environment.yml
├── config/
│   └── samples.tsv
├── docs/
│   ├── METHODS.md
│   ├── RNA_CANDIDATE_AUDIT.md
│   └── SOFTWARE_RECORD.md
└── scripts/
    ├── 01_trim_and_qc.slurm
    ├── 02_coassemble.slurm
    ├── 03_vcontact3.slurm
    ├── 04_sanitize_cyjs.py
    ├── make_spades_dataset.py
    └── submit_workflow.sh
```

## Software

The analysis used BBDuk/BBTools 39.81, FastQC 0.11.9, SPAdes 4.3.0, SeqKit 2.10.1, pyrodigal_gv 0.3.2, Cytoscape 3.10.4, and vConTACT3 with database release 232 retrieved in June 2026. The exact vConTACT3 software release or commit remains to be recovered from the original environment. Selected contigs were checked through the NCBI web interface in June 2026 with BLAST engine 2.17.0 using default MegaBLAST, Discontiguous MegaBLAST when greater divergence sensitivity was needed, and default BLASTX searches. See [`docs/SOFTWARE_RECORD.md`](docs/SOFTWARE_RECORD.md) for the complete provenance record.

An environment scaffold is provided in [`environment.yml`](environment.yml). Before an archival release, unrecorded versions should be recovered from the original Conda environments or cluster job logs and pinned.

## Input naming

The trimming script expects paired FASTQ files named:

```text
<sample_stem>_1.fastq.gz
<sample_stem>_2.fastq.gz
```

Sample stems and group membership are listed in [`config/samples.tsv`](config/samples.tsv).

## Running the workflow

Create and activate the software environment, then provide paths to the raw reads, BBTools adapter reference, vConTACT3 database, and an output directory:

```bash
mamba env create -f environment.yml
mamba activate soilviromes

bash scripts/submit_workflow.sh \
  /path/to/raw_data \
  /path/to/bbmap/resources/adapters.fa \
  /path/to/vcontact3/database \
  /path/to/results
```

The submission helper creates Slurm `afterok` dependencies so assembly starts after trimming succeeds and vConTACT3 starts after assembly succeeds. Site-specific Slurm account, partition, memory, and notification settings can be supplied through local cluster configuration or added to the headers.

After vConTACT3 completes, Cytoscape JSON files can be normalized by replacing non-finite JSON constants with `null`:

```bash
python scripts/04_sanitize_cyjs.py /path/to/results/vcontact3
```

## Analysis parameters recorded in the original scripts

- BBDuk: right-end adapter trimming; `k=23`, `mink=8`, `hdist=1`, `tpe`, `tbo`, barcode filtering, chastity filtering, minimum length 100 nt, and `ftm=5`.
- Assembly: separate metaSPAdes and metaviralSPAdes co-assemblies with SPAdes 4.3.0, 80 threads, and a 400-GB memory limit.
- Contig preparation: concatenation of metaSPAdes and metaviralSPAdes contigs within each group, followed by `seqkit rename` to make duplicate sequence identifiers unique.
- vConTACT3: separate eukaryotic and prokaryotic database-domain runs; database version 232; Pyrodigal-gv gene prediction; maximum 50 iterations; 40 threads; family- and genus-level assignments; Cytoscape, ANI, and profile exports.

## Cytoscape filtering and network combination

Prokaryotic and eukaryotic vConTACT3 outputs were imported into Cytoscape 3.10.4 separately. In each node table, rows labeled `default` in the `realm predicted` column were removed, and reference nodes were excluded by retaining rows marked `false` in the `Reference` column. The equivalently filtered prokaryotic and eukaryotic networks were then combined for each sample group and for the cross-sample summaries.

## RNA-virus-family candidate audit

Four short contigs received reverse-transcribing RNA-virus-family assignments: one Metaviridae contig in the Eremophila network and three contigs in the Hesperaloe network (two Metaviridae and one Retroviridae). No named RNA-virus-family assignment occurred in the Calliandra, Bulk, PageSprings, Whipstone, or separately plotted PositiveControl network. The PositiveControl unknown/novel category cannot be classified as DNA or RNA from the network label alone. The candidates are documented in [`docs/RNA_CANDIDATE_AUDIT.md`](docs/RNA_CANDIDATE_AUDIT.md). These short assignments require read-level and domain-level validation and do not by themselves demonstrate active RNA virions.

## Reproducibility corrections in this public package

The reusable scripts preserve the intended analysis while correcting three execution issues in the working cluster scripts:

1. Replicate FASTQ pairs are supplied to SPAdes through a generated dataset YAML file rather than repeated `--pe1-1` and `--pe1-2` options.
2. The inconsistent `Calliandra_viral1`/`Calliandra_meta1` paths are standardized to `Calliandra_viral`/`Calliandra_meta`.
3. The platform-specific `sed -i ''` command is replaced by a portable Python JSON sanitizer.

The public Slurm headers also use one multithreaded task with the appropriate number of CPUs per task, rather than requesting many independent tasks for a threaded program.

## Citation

Citation metadata are provided in [`CITATION.cff`](CITATION.cff). The manuscript citation should be added after publication.

Peer-reviewed software references used by the workflow:

- Nurk, S.; Meleshko, D.; Korobeynikov, A.; Pevzner, P.A. metaSPAdes: A new versatile metagenomic assembler. *Genome Research* **2017**, *27*, 824-834. <https://doi.org/10.1101/gr.213959.116>
- Antipov, D.; Raiko, M.; Lapidus, A.; Pevzner, P.A. metaviralSPAdes: Assembly of viruses from metagenomic data. *Bioinformatics* **2020**, *36*, 4126-4129. <https://doi.org/10.1093/bioinformatics/btaa490>
- Shen, W.; Le, S.; Li, Y.; Hu, F. SeqKit: A cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLoS ONE* **2016**, *11*, e0163962. <https://doi.org/10.1371/journal.pone.0163962>
- Bolduc, B.; Zablocki, O.; Turner, D.; et al. Machine learning enables scalable and systematic hierarchical virus taxonomy. *Nature Biotechnology* **2025**. <https://doi.org/10.1038/s41587-025-02946-9>

## License

No software license is assigned in this working package. A license should be selected by the authors before public release.
