# PenguiN soil taxonomy report, recovered from Puma collector 25026436

The source job completed taxonomy aggregation and the edge audit, then exited during the Graphviz layout of the Whipstone exact catalog. This report uses the returned assignments, CheckV assessments, verified edges and library counts. Its completion status refers to the recovered report. The original Slurm status and traceback are in `source_v4/`.

## Reading the report

The exact catalog is the main analysis. Near-identity representatives provide a sensitivity comparison. Counts from the two catalogs overlap. Each group has one PDF and one PNG network per catalog. Nodes require a named viral realm in at least one domain search. Edges meet the collector's three-shared-gene criterion. The plots show connected representatives above and isolates below, ordered by contig ID in the isolate panel. The seeded, unweighted force-directed layout is computed per connected component using NumPy. Separate components are packed for display. Coordinates and their panel are in `layout.tsv`. Positions have no geographic or phylogenetic units. `network_summary.tsv` records the exact node and edge denominators.

Use `named_viral_families_genomad` and `named_viral_families_vcontact` for the named-family panels, with their corresponding TSVs. `group_exact`, `group_near` and `libraries_exact` include unresolved categories. The DNA and RNA capture-panel charts describe the design references and probes. `family_legend_1` and `taxon_colors.tsv` identify the shared colors. All figures were rendered together from the returned data. Assignment, edge, coverage-count and CheckV tables at the top level are preserved from Puma. The original v4 provenance, logs and diagnostics are archived separately.

## Reproduce on Puma

Place the original `Soil_PenguiN_Final_Taxonomy_25026436.zip` in `/xdisk/dinusha1/dinusha1`. From the directory containing `recover.py`, run `sbatch RUN_ON_PUMA.sh`. The result and SHA-256 sidecar will be written to the same project base. The script consumes the ZIP directly and submits no upstream jobs. For a different location, pass absolute input and output paths to the batch script. A machine with Python 3, NumPy and Matplotlib can also run `python3 recover.py INPUT.zip OUTPUT.zip`.
