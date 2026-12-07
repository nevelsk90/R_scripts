# code base for general purpose

* annotation_data - folder with files necessary for functional annotation of genes:
  * pathDB.rds - collection of Reactome, Kegg and MySigDB 50 Hallmark pathways
  * gomatrix.31.08.23.rds - GO-gene binary matrix: entrez IDs in rows, GO terms in columns
  * go2gName.rds - a list of GO terms, each element contains gene symdols of all unique genes AND genes of child terms
  * go2ensemble.rds - a list of GO terms, each element contains ensemble IDs of all unique genes AND genes of child terms
* func_analysis.R - a collection of functions for functional annotation of a gene/protein set
* usefulRfunc.r - a collection of useful R functions for data analysis and visualisation, collected over time
* justGO_ROBERT.R - GO enrichment test function that allows to adress redunduncy of GO terms by clustering and choosing the most representative among them, modified from https://github.com/robertsehlke/SETHRO

## Single-cell / spatial helpers
* Read10X_STAR.r - load STARsolo / 10X count matrices (modified Seurat `Read10X`)
* Create_10X_H5_starSolo.r - write STARsolo output as a 10X-style HDF5 file (modified from Seurat, GPL-3)
* stacked_vlnPlot_seurat.R - stacked violin plots for Seurat objects
* split_viol_func.r - split violin geom for ggplot2 (from a StackOverflow answer, link in the file)
* scVar.R - identify biological variability in scRNA-seq data (author: Huiwen Zheng)
* crop_seurat_v1.R, SeuratCropper.R - crop tissue areas / FOVs of spatial Seurat objects
* TFA.estimate_functions.r - transcription factor activity from expression and a TF-target prior (generalised inverse)

## Pathways, networks, statistics
* SPIA_analysis.r - signalling pathway impact analysis (SPIA via graphite)
* Helper_chordPlot.R, chord_plot.r - circular chord plots of genes and pathways
* layout_modular.r - igraph layout that groups nodes by community (modified from StackOverflow)
* extendGenes.coord_script.r - extend gene coordinates (GRanges)
* rbo_tim.R - rank-biased overlap between ranked lists (author: Fabian Schmich, gespeR)
* stabpath_diffPenalty.R - stability paths with different penalties per predictor
* induction_repression_functions.R - induction / repression time points in time series
* example_module.R - minimal Shiny module example

## Mapping (bulk RNA-seq): the current lab protocol
All settings live in `mapping/mapping.conf`: STAR binary and version, index per species, threads, BAM sort
memory, strand rule. Projects never hardcode an index or a STAR path; they call the script with a species key.

    bash /cellfile/datapublic/tpadvits/PROJECTS/utility.SCRIPTS/mapping/star_bulk_rnaseq.sh samples.tsv mouse star_out

* `mapping/star_bulk_rnaseq.sh` - STAR (`--twopassMode Basic --quantMode GeneCounts`), strand detected from
  the data (column 3/4 if it holds > 80 % of stranded counts, else 2), `gene_counts.tsv` matrix,
  `strand_check.tsv`, `mapping_provenance.txt` (R_scripts commit, STAR version, index, genome, GTF, strand,
  command). A rerun skips samples already mapped. `star_bulk_rnaseq.sh` in the root forwards to it.
* `mapping/read_star_counts.R` - `read_star_counts(dir, symbols = TRUE)`: counts into R, symbols from the
  index's `geneInfo.tab`; also reads older output (ReadsPerGene tables only).
* Sample sheet: tab-separated `sample  r1  r2` with header; `r2` = NA for single-end.

Changing a setting: edit `mapping.conf`, commit, push, then update the WS23 checkout
(`/cellfile/datapublic/tpadvits/PROJECTS/utility.SCRIPTS`, `git merge --ff-only`). Old results keep their
`mapping_provenance.txt`.

Index build (once per genome + annotation; STAR version of mapping.conf), e.g. mouse GRCm39, Ensembl 107:

    STAR --runMode genomeGenerate --runThreadN 12 \
      --genomeDir $ANNOT/mus_musculus/STAR_index/Mus_musculus.GRCm39 \
      --genomeFastaFiles $ANNOT/mus_musculus/Mus_musculus.GRCm39.dna.toplevel.fa \
      --sjdbGTFfile $ANNOT/mus_musculus/Mus_musculus.GRCm39.107.gtf --sjdbOverhang 149

Human GRCh38.107: genome `/cellfile/genome_assemblies/Homo_sapiens.GRCh38.dna.primary_assembly.fa`, GTF
`$ANNOT/homo_sapiens/Homo_sapiens.GRCh38.107.gtf`. A new index goes into mapping.conf as `INDEX_<species>=`.

## Shell / pipelines
* QuantSalmon_script.sh - Salmon quantification from a docker image
* Genrich_script.sh - ChIP/ATAC peak calling with Genrich
* get_SRR_data.sh - download SRA runs listed in SRR_Acc_List.txt
* nfcore_pipelines/ - SLURM scripts for nf-core/fetchngs and nf-core/rnaseq
* Pipelines/ - BWA mapping + QC for ChIP-seq (SLURM and plain shell)
* uni_script.sh - collection of command-line snippets (SRA, QC, MACS2, bowtie, ...); facility password via `$SEQ_PASSWORD`
