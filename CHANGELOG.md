# genomic-medicine-sweden/jasen: Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

### Fixed

### Changed

- Upgraded TB-Profiler to 7.0.1 and moved the *M. tuberculosis* catalogue to WHO v3 (tbdb `52745ee`), replacing the converged WHO v2 + FoHM + tbdb database. Drug calls now carry high and low resistance levels, and the 23 FoHM-only variants (all Uncertain significance, mostly pncA) are no longer reported (#533)
- The TB-Profiler database is now a directory, so `tbdb` points at `assets/tbdb/who_v3` and `tbdb_bed` at `who_v3/genes.bed.gz` instead of the old `converged_who_fohm_tbdb.*` files (#533)
- `download_tbdb` now makes a shallow git checkout of tbdb instead of unpacking a release tarball, so `create_db` records the catalogue commit and date in every result; its own `--db_commit` and `--db_date` flags are accepted but never read (#533)

## [1.5.0]

### Added

- Added samplesheet validation with the `nf-schema` plugin (#441)
- Added the optional `group`, `species` and `assay` samplesheet columns, which the pipeline ignores (#538)

### Fixed

- Pinned the CI runner to `ubuntu-24.04`, as Apptainer 1.3.6 can't be installed on `ubuntu-latest` (26.04)
- Removed the duplicate prodigal training files left in `assets/prodigal_training_files` after cgMLST schema prep; copies from earlier installs can be deleted (#279)
- Duplicate sample ids and ids with characters other than letters, digits, `.`, `_` and `-`, or outside 3-100 characters, now stop the run at startup (#59)
- Missing read files and rows with the wrong number of fields now stop the run at startup (#161, #441)
- Fixed duplicate reads always being reported as 0 for non-TB Illumina samples (#534)
- Fixed the RRDR, gyrA, ethA and gid coordinates in `tb_grading_rules.bed` (#536)

### Changed

- Stopped passing the tbdb grading rules and tbdb BED files to `create_yaml` (reference data, not sample IGV tracks) and removed the `tb_grading_rules_bed` param
- Removed the `saureus_download_prodigal_training_file`, `ecoli_generate_prodigal_training_file` and `spyogenes_generate_prodigal_training_file` make targets; schema prep now creates the training file it needs (#279)
- Switched module version reporting from `versions.yml` heredocs to `eval()` outputs on a `versions` topic channel (#516)
- Changed versions output to one `versions/<sample_id>_versions.yml` per sample, passed to `create_yaml` (#516)
- Removed `concatenate_files` and the per-process `*_versions.yml` outputs (#516)
- Raised the minimum Nextflow version to 24.10.0 (#516, #441)

## [1.4.1]

### Added

### Fixed

- Fixed read counts for profiles without a reference genome (e.g. `streptococcus`) being passed to `create_yaml` as samtools stats instead of postalignqc
- Fixed the `count_reads` jasentool version picking up stderr warnings (e.g. `mkdir`) in read-only containers

### Changed

## [1.4.0]

### Added

- Added `plasmidfinder` (v2.1.6) for plasmid detection, on by default except for *M. tuberculosis* (#281)
- Added `download_plasmidfinder_db` Makefile target and `plasmidfinder_db` parameter
- Added `--plasmidfinder`, `--plasmidfinder-genome-hits`, `--plasmidfinder-plasmid-seqs` and `--database-info` inputs to `create_yaml`
- Added optional `trimmomatic` (v0.40) trimming for Illumina reads, off by default (#280)
- Added `use_trimmomatic` and `trimmomatic_args` parameters
- Added `shigatyper` (v2.0.5) for *Shigella* typing on the *E. coli* workflow (#505)
- Added `--shigatyper` input to `create_yaml`
- Added `samtools_stats` and `samtools_bedcov` processes (#499)
- Added `concatenate_files` to `CALL_POSTPROCESSING` to merge each subworkflow's `versions.yml` (#499)
- Added `reference_genome_accession` parameter and `--reference-genome-accession` input to `create_yaml`, so uploaded samples resolve a reference genome in Bonsai
- Added `publishDir` to `kraken` and `kraken_batch` so kraken output and report files are published to `kraken/`
- Added `ASSETS_DIR` and `CONTAINERS_DIR` make variables for installing databases and containers outside the repository
- Added the `assets_dir` parameter, which every database path is derived from
- Added the `cron_dir` parameter, which the cron publish paths are derived from and which enables them when set

### Fixed

- The pipeline now fails when an input sample produces no result JSON (#466)
- Changed `check_chewbbaca` to check the supported `cgmlst/klebsiella/alleles_rereffed` schema instead of the optional *K. pneumoniae* one
- Clarified the failed `check_blastdb` and `check_chewbbaca` messages to point at the manual database targets
- Fixed `resfinder` `versions.yml` terminator leak and DB version reads (#512)
- Switched the `make download_tbdb` sentinel to `assets/tbdb/variables.json` (#514)
- Removed the redundant `tb-profiler load_library` step from the TBDB Makefile target (#514)
- Fixed malformed `versions.yml` across all modules from `<<-END_VERSIONS` terminator leaks (#499)
- Fixed `versions.yml` version extraction so `concatenate_files` can parse every file (#499)
- Populated missing software versions so `prp parse jasen` validation passes for every tool
- Pinned `plasmidfinder` `2.1.6`, `serotypefinder` `2.0.2`, and `bracken` `2.8`, which can't report their own version
- Fixed `gambitcore`, `nanoplot`, and `tbprofiler` version strings so `prp parse jasen` can parse them
- Fixed the `skesa` container in `conf/modules.config`, which pinned 2.4.0 while `containers/Makefile` pinned 2.5.1
- Fixed the `apptainer` and `singularity` profiles replacing a site's `runOptions`, which dropped its bind paths
- Fixed `nanoplot` version extraction picking up a Plotly warning, which broke `concatenate_files`

### Changed

- Bumped `jasentool` to `1.3.0`
- Bumped `chewbbaca` to v3.5.4
- Removed `shigapass`, replaced by `shigatyper`
- Removed `jasentool post-align-qc`, replaced by `samtools_stats` + `samtools_bedcov` (#499)
- Changed `virulencefinder` output to the standardized `--out_json` format
- Changed the `diagnostic` profile `release_life_cycle` to `production` to match bonsai-prp
- Removed the optional *K. pneumoniae* cgMLST schema and prodigal training file Makefile targets; the BIGSdb Pasteur schema is the supported *Klebsiella* schema
- Changed `format_cdm` to run `jasentool format-cdm`, replacing `prp parse format-cdm`
- Changed `save_analysis_metadata` to run on the `jasentool` container; the `bonsai-prp` container is no longer used
- Removed the `format_jasen` process and its `analysis_result/*_result.json` output; Bonsai upload consumes the manifest YAML directly
- Removed `modules/local/prp/main.nf`; JASEN no longer invokes the `prp` CLI
- Updated the per-species software tables in the docs to match the current container pins
- Changed `create_yaml` to record the kraken report (`--kraken`) and bracken output (`--bracken`) as separate manifest entries
- Removed the `copy_to_cron` parameter, replaced by setting `cron_dir`

## [1.3.0]

### Added

- Added `free-disk-space` to CI GA workflow
- Added `jasentool` container (`clinicalgenomicslund/jasentool:1.0.0`) for read counting, QC, YAML creation, and NCBI downloads
- Added `count_reads` process to general workflows to report read counts
- Added `concatenate_files` process config for version tracking
- Added per-species MLST database `make` targets (`setup_<species>_mlstdb_token`, `update_<species>_mlstdb`) for S. aureus, E. coli, Klebsiella, and S. pyogenes
- Added `download_klebsiella_pasteur_cgmlstdb` Makefile target for downloading Klebsiella Pasteur cgMLST scheme
- Added `log_file_dir` parameter and `workflow.onComplete` handler writing pipeline completion logs to a configurable directory
- Added `log_file_dir` to cluster profiles in `cmd.config`
- Added `kraken_batch` process to run Kraken2 over all samples in a single job by loading the database into shared memory (`/dev/shm`) once, avoiding repeated DB loading overhead
- Added `use_kraken_batch` parameter (default: `false`) to enable batch Kraken2 classification
- Added `update_emmtyper_db` target to `Makefile`
- Added flowchart of the pipeline to the first page
- Added details to results section of the docs
- Added `clair3` (v2.0.0, `docker://hkubal/clair3:v2.0.0`) as the nanopore variant caller in `subworkflows/variant_calling.nf`, replacing freebayes for the nanopore platform; default model `r1041_e82_400bps_sup_v430_bacteria_finetuned`
- Added `clair3_assembly` process to `subworkflows/typing.nf` for nanopore assembly-based variant calling when `use_masking` is enabled
- Added `params.reference_genome_fai` to all species profiles in `nextflow.config` for explicit FAI path configuration
- Added `samtools_faidx` process support for per-sample assembly FAI generation

### Fixed

- Fixed legend in the flowchart (swapped ONT and Ion Torrent)
- Fixed `reads*.toRealPath()` spread operator in `kraken_batch` `collectFile` closure — previously called `toRealPath()` directly on a list, causing a `MissingMethodException` at runtime
- Fixed `parmas.ci` typo in `mlst` `ext.when` condition in `modules.config`
- Fixed `count_reads` output channel binding (`json` emit) in `quality_control.nf` to resolve `join` error on profiles without a reference genome (e.g. `streptococcus`)
- Fixed `error_corr_assembly.pl` to handle gzipped VCF input (`.vcf.gz`) via `gzip -dc` pipe, enabling compatibility with clair3 output

### Changed

- Renamed `clair3` import to `clair3_ref` and `freebayes` import to `freebayes_ref` in `subworkflows/variant_calling.nf` to distinguish reference-based variant calling
- Renamed `freebayes` import to `freebayes_assembly` in `subworkflows/typing.nf` to distinguish assembly-based variant calling
- Updated `bacterial_general.nf` to load `reference_genome_faidx` from `params.reference_genome_fai` instead of deriving it from the genome path
- Changed `skesa`, `spades_illumina`, `spades_iontorrent`, `flye`, and `medaka` to publish to a unified `fasta/` output directory
- Updated chewBBACA to v3.5.3 to enable use of unrestricted length of sample names
- Updated resources in processes that read bam files
- Removed unnecessary scripts from `bin/`
- Moved `create_yaml` process from `modules/local/yaml/main.nf` to `modules/local/jasentool/main.nf`
- Moved `post_align_qc` process from `modules/local/prp/main.nf` to `modules/local/jasentool/main.nf`
- Updated `post_align_qc` signature to remove `reference_genome` argument
- Updated `create_yaml`, `post_align_qc`, and NCBI genome download commands to use `jasentool` container instead of `bonsai-prp`
- Replaced `assets/mlstdb/update_mlstdb.sh` with per-species `Makefile` targets for MLST database updates
- Removed dead `add_igv_track` process from `modules/local/prp/main.nf` and its config block
- Changed cgmlst.org schema to `schema_id` as `name_id` (`Saur48`) changes often
- Updated AMRFinderPlus to v4.2.7 
- Updated kraken2 container to mulled image (kraken2=2.17.1 + coreutils=9.5) to provide GNU dd with iflag=nocache support
- Updated bonsai-prp to v1.6.1
- Reverted TBProfiler to v6.3.0
- Updated emmtyper `ext.args` flag from `--db` to `--blast_db`
- Updated `count_reads` publishDir from `read_counts` to `postalignqc`
- Replaced `curl` with `wget` for emmtyper database download to avoid SSL issues
- Updated Nextflow version in CI
- Changed kraken2 singularity image to fetch `kraken2` + `coreutils` container from `multi-package-containers`
- Moved variant calling for masking polymorphisms before cgmlst typing to `subworkflows/typing.nf`
- Updated flowchart with variant calling step

## [1.2.0]

### Added

- Added `kleborate` pipeline for K. pneumoniae and E. coli analysis
- Added `--nanopore` option to VirulenceFinder for analysing ONT data
- Added pulling of `.tar.gz` db files to `Makefile`
- Added `NanoStats.txt` file to output from NanoPlot for easier parsing in prp
- Added `bactopia-py` for updating mlstdb
- Added genome size used by Flye as a parameter `reference_size` to profiles of all the species
- Added option to turn off masking of the assembly before cgMLST analysis (default: true, if `nanopore` profile is used, default is false)
- Added information about ONT workflow, input and output files to documentation
- Added ONT test data with 10k reads for _S. aureus_
- Added `filtlong` to long-read workflows 

### Fixed

- Updated wgmlst schema name for E. coli due to change in species ID for chewie-NS
- Updated names of cgmlst schemas for all organisms to match changes at www.cgmlst.org
- Fixed general profile `reference_size` in config
- Fixed channel and spelling errors and mlstdb paths in `cmd.config`
- Fixed reporting of qc stats for ONT data in final json file
- Fixed documentation describing sample sheet format
- Fixed pipeline if `platform = iontorrent` is set
- Fixed medaka input channel
- Fixed config calling specific versions of bonsai-prp when running offline

### Changed

- Updated Chewbbaca to v3.4.0 because of problems with _E. coli_ schema preparation
- Updated bonsai-prp to v1.5.0
- Removed finder, ShigaPass & tbdb submodules
- Neatened up mlst db updating scripts
- Updated documentation regarding updating mlstdb
- Changed `mlst_db` dir to `mlstdb` to match `bactopia-py` output
- Removed blast db creation from `Makefile` as `bactopia-py` does it
- Removed deprecated scripts for downloading mlst db
- Removed `_bonsai` from yaml filename
- Updated `mlst` to run if not CI run
- Removed tb profiler instructions that are not longer relevant from docs
- Removed the execution of `update_mlstdb` & `update_blast_db` from `update_databases`
- Changed mapping settings in minimap2 from `-x map-ont` to `-x lr:hq` as quality of the data has improved
- Updated Flye 2.9.3 to version 2.9.6
- Updated minimap2 2.28 to version 2.30
- Updated Medaka 2.0.1 to version 2.2.0
- Updated NanoPlot 1.43.0 to 1.46.2
- Changed container for Medaka, it includes the models, so they don't need to be downloaded while running analysis
- Changed preset for masking of the assembly before cgMLST analysis for ONT data (default: false, as it is not tested and optimised for ONT data)
- Changed `ch_empty` to `ch_sample_id`
- Changed Klebsiella pneumoniae workflow to general Klebsiella workflow
- Change Kpneumoniae cgmlst.org schema to Pasteur scgMLST629_S Klebsiella schema
- Changed mask process to run with perl container
- Changed flowchart in documentation to include recent updates
- Changed hostile to explicitly call aligner to avoid ambiguity errors

## [1.1.2]

### Added

### Fixed

### Changed

- Updated bonsai-prp to v1.3.3
- Changed config variables for `staphylococcus`
- Updated methods for `staphylococcus`
- Updated VirulenceFinder to v3.2.0
- Changed pulling of submodules in CI to `recursive`

## [1.1.1]

### Added

### Fixed

- Fixed chewbbaca arg bug

### Changed

- Changed computational resources for hostile

## [1.1.0]

### Added

- Added missing tools to S. aureus subworkflow tool list
- Added spyogenes bed file representing cgmlst targets
- Added `prodigal` image download to container `Makefile`
- Added module for mapping long reads with Minimap2
- Added Minimap2 refence index `referenceGenomeMmi` for all species
- Added `samtools_coverage` to get stats from mapping long reads to the reference and assembly
- Added `minimap2_align_assembly`
- Added `minimap2_index` for assembly indexing
- Added `when` operator to `samtools` for `nanopore`
- Added `assay` to yaml output
- Added `staphylococcus_nrl` profile
- Added `release_life_cycle` via profiles
- Added `create_prp_yaml.py` to bin
- Added `spatyper` and `sccmec` to yaml
- Added `gambitcore` as a module
- Added `apptainer` and `singularity` profiles

### Fixed

- Fixed stub-run for S.aureus ONT workflow
- Fixed typing error in Makefile
- Fixed checking out pipeline code with submodules
- Fixed genome downloading via `bin/download_ncbi.py` with timed retries
- Fixed dirty submodules in `.gitmodules`
- Fixed dubious ownership bug where finder dbs retrieve commit ID

### Changed

- Changed spyogenes genome from `GCF_000006785.2` to `GCF_005164585.1`
- Updated `check_taxon` method to include spyogenes
- Changed ptf downloading to generation of ptf via prodigal for `ecoli` & `spyogenes`
- Renamed index created by BWA from `referenceGenomeIdx` to `referenceGenomeFai`
- Renamed `bwa_mem_dedup` to `bwa_mem_assembly`
- Split `samtools_sort` into two modules
- Removed `abritamr` as it's not used
- Changed dirname `container` to `containers`
- Changed dirname `configs` to `conf`
- Changed dirname `nextflow-modules` to `modules`
- Changed importing of `spades`
- Updated `Makefile` re dir name changes
- Updated subworkflows
- Grouped most workflows into one (`bacterial_general.nf`) to remove duplicate code
- Changed to have only one main config `nexflow.config`
- Changed `cmd` module name to `cdm`
- Updated bonsai-prp to v1.3.1
- Changed indentation structure
- Moved `platform` to config via `params.platform` 
- Changed `hostile` io
- Updated docs regarding restructuring
- Changed `prp` sub commands
- Updated CI GA workflow re `container_dir`
- Removed `check-and-reinit-git-submodules` from CI GA workflow
- Removed `kma` submodule
- Updated finder submodules (`virulencefinder_db`, `resfinder_db`, `pointfinder_db`, `serotypefinder_db`)
- Updated `resfinder` version
- Changed memory allowance for hostile
- Updated docs regarding updating finder dbs

## [1.0.0]

### Added

- Light installation doc updates
- Updated NGP config file
- Added ska2 module process (`ska_build`)
- Added ska2 to `bacterial_base.nf`
- Added emmtyper module process (`emmtyper`)
- Added emmtyper to `Makefile`
- Added downloading of Streptococcus & Streptococcus pyogenes files to `makefile`
- Added `get_taxon` to methods
- Added `streptococcus` and `streptococcus_pyogenes` workflows and profiles to configs
- Added ska filepath to yaml
- Added optional read downsampling using seqtk
- Added `tbGradingRulesBed` to IGV track
- Added module `nanoplot` to check quality of raw reads from ONT
- Added module `fastq` to check qc of strep samples
- Added module `hostile` to remove human reads
- Added module `sccmec` for typing of SCCmec cassettes in assemblies of Staphylococcus species
- Added `when` operators to all modules that aren't in `bacterial_base.nf`
- Added additional arguments for Resfinder when analysing Nanopore data
- Added downloading of hostile index to `Makefile`
- Added sw docs for `kpneumonia`, `spyogenes`, & `streptococcus`
- Added module `spatyper` for typing of Spa gene in Staphylococcus aureus

### Fixed

- Interrupted installation now hard resets E.Coli. to avoid fragmented installation
- Installation target file for streptococcus changed, to resolve interrupted installation
- Included htslib image to natively support tabix and bgzip
- Fixed a bug that prevented pipeline from correctly guessing misspelled profiles
- Fixed tbprofiler related installation rules in `Makefile`
- All modules can be called in one workflow -> profile determines whether they are actually executed using `when` statement
- Empty channels fixed
- Chewbbaca collection of input fixed
- Fixed resfinder `--species` arg
- Fixed `nextflow.hopper.config` `symlinkDir`
- Removed serotypefinder from saureus workflow
- Fixed jasen running only on the first row/sample in csv
- Fixed channel problem by changing `Channel.of([])` to `Channel.value([])`
- Fixed medaka by changing `--threads` to `-t` in all the configs
- Fixed `nextflow.hopper.config` re singularity image path
- Fixed sccmec version file
- Fixed handling of ONT samples re fastqc & postalignqc
- Fixed io of spatyper and turned on postalignqc for ONT
- Fixed io of resfinder for all workflows but saureus
- Fixed input array for postalignqc

### Changed

- Removed sudo requirement from apptainer container creation (only required for older versions of apptainer) to streamline installation
- Updated tbdb submodule
- Moved taxon related methods to methods directory
- Changed spyogenes genome from GCF_900475035.1 to GCF_000006785.2
- Changed `containerDir` filepath for Lund configs
- Update `configs/nextflow.dev.config` root fpath
- Changed the freebayes output directory
- Remove `copy_to_cron` module
- Updated from Singularity v3.8.7 to Apptainer v1.3.6 in the CI pipeline
- Updated PRP to version 0.11.4
- Changed SerotypeFinder input from reads to assembly
- Changed variable formatting of modules
- Changed ska & sourmash filepath to symlink dir in `nextflow.hopper.config` & `nextflow.dev.config`
- Updated Kraken db filepath in `nextflow.hopper.config` & `nextflow.dev.config`
- Changed `staphylococcus_aureus_all` to `saureus_all` in `Makefile`
- Moved all `when` commands to configs
- Updated `fastqc` & `sccmec` mem settings
- Changed model that is used in `medaka_consensus` to bacterial model (using `--bacteria` argument) 

## [0.9.0]

### Added

- Added long-read test data (S. aureus)
- Added `samplelist_nanopore.csv` for running long-read test data
- Added location of documentation to `README` 
- Added `cdmDir` to config
- Added NanoPlot module
- Added process for adding IGV annotation tracks with PRP.
- Updated how `mycobacterium_tuberculosis` workflow adds IGV annotation tracks.

### Fixed

- Fixed `--qc` argument filepath to be full filepath to output
- Fixed tbprofiler url in container Makefile
- Fixed TB installation steps in main Makefile

### Changed

- Updated TbProfiler to version 6.3
- Updated PRP to version 0.10.0
- Removed delly annotation
- Updated vcf args in prp module

## [0.8.0]

### Added

- Added ShigaPass
- Added mlstBlastDb to mlst
- Added full path for bam and vcf filepaths 
- Added bam and bai to bonsai input for `staphylococcus_aureus`, `escherichia_coli` & `klebsiella_pneumoniae`
- Added `bamDir` and `vcfDir` to config params
- Added run `bwa_mem` from only when profile is not `mycobacterium_tuberculosis`
- Added `sample_name` to `get_seqrun_meta`
- Automatically publish the pipeline documentation to read the docs.

### Fixed

- ShigaPass URL fixed
- Fixed qc channel regarding `mycobacterium_tuberculosis`
- Fixed bwa output file bug and stub
- Fixed README re jasentool cmds
- Fixed `get_seqrun_meta` if statements
- Fixed getting some software versions
- Fixed tb workflow bug

### Changed

- Fixed output format for tbprofiler
- Removed `samtools_sort_ref` from configs
- Changed `--symlink_dir` arg for prp
- Changed sampleName to sampleID
- Updated `flye`, `freebayes`, `mask`, `medaka`, `post_align_qc`, `skesa` & `spades`  output filenames
- Updated bonsai-prp to v0.9.3
- Updated the pipeline documentation.
- Removed sudo from make (deprecated)
- Updated NGP config for new hardware
- Updated tbprofiler memory allocation

## [0.7.0]

### Added

- Added two modules for assembly of long-read Nanopore data: Flye and Medaka
- Added `referenceGenome` to `prp create-bonsai-input`
- created `.fai` files from all genomes in `Makefile`
- Added `samtools_sort_ref` to tb workflow with 4GB memory (may need more)
- Added more cpus to tbprofiler

### Fixed

- Added nanopore to all workflows
- Sort and index tbprofiler bam output

### Changed

- Updated saureus genome from `NC_002951.2` to `GCF_000012045.1`
- Updated ecoli genome from `NC_000913.3` to `GCF_000005845.2`
- Updated mtuberculosis genome from `NC_000962.3` to `GCF_000195955.2`
- Updated kpneumoniae genome from `NC_016845.1` to `GCF_000240185.1`
- Updated tbprofiler to v6.2.0
- Updated `download_ncbi.py` to include `.gff` files
- Updated bonsai-prp to v0.8.3
- Removed FoHM variant duplicates

## [0.6.0]

### Added

- Added converged_who_fohm_tbdb.csv
- Added guide to create tbdb
- Added `sequencing_run` and `lims_id` to output
- Added `devMode` flag
- Added `lims_id` & `sequencing_run` to `meta` module
- Added `annotate_delly` module
- Added prp versions
- Added how-to guide on how to create bed file, bgzipped format and index for `annotate_delly` input
- Prepare general `Makefile` for incorporation of tbprofiler v6.1.0 to auto create above files and create new tbdb
- Add `create_yaml` module for upload to bonsai

### Fixed

- Args for cdm

### Changed

- Run with converged/merged db
- Publish bam & bai from tbprofiler
- cronCopy set true in hopper config
- bonsai-prp version upgraded from v0.5.0 to v0.6.0
- Renamed `nextflow.hopper.config` to `nextflow.dev.config` for hopper development
- bonsai-prp version upgraded from v0.6.0 to v0.7.0
- bonsai-prp version upgraded from v0.7.0 to v0.7.1
- Changed blastDb to pubMlstDb re mlst

## [0.5.0]

### Added

- Added a GitHub workflow to run a basic CI pipeline.
- Build prp as singularity image from dockerhub in Makefile
- Chewbacca and virulencefinder sif fetched from galaxyproject
- Added species to amrfinderplus
- Added getSpeciesTaxonName to amrfinderplus
- Add serotypefinder to Makefiles, workflows, modules & configs

### Fixed

- Fixed config not pointing to the new lowercase repo name: jasen (instead of JASEN)

### Changed

- Changed to use full file paths in include statements for better navigation in text editors.
- Upgraded the Skesa (container) to v2.5.1 to fix ownership issue with /tmp folder
- Changed pythonScripts.sif filename to bonsai-prp.sif
- Postalignqc added to prp and move to prp module
- Makefile converts bonsai-prp from docker image to singularity
- Makefile pulls all containers from online respositories
- Configs can also pull images from galaxy project or dockerhub
- Move post_align_qc to prp module

## [0.4.0]

### Added

- Added [tbdb](https://github.com/jodyphelan/tbdb) as a submodule.
- Downloaded new catalogue from WHO and convert to csv required for tbdb creation using [jasentool](https://github.com/ryanjameskennedy/jasentool).
- DB creation included using `Makefile`.
- Updated configs.
- Updated `workflows/mycobacterium_tuberculosis.nf`.
- Update TBProfiler version to v5.0.1.
- Publish delly output when running tbprofiler.
- Remove Tbprofiler run using WHO database until TBProfiler issue #313 resolved.

### Fixed


### Changed

- Updated PRP to verion 0.3.0

## [0.3.0](https://github.com/genomic-medicine-sweden/JASEN/tag/v0.3.0)

### Added

- _E.coli_ STX typing using Virulencefinder

### Changed

- Moved PRP to seperate repo
- Updated PRP to v0.2.0

## [0.2.0](https://github.com/genomic-medicine-sweden/JASEN/tag/0.2.0-rc)

### Added

- The pipeline now supports IonTorrent input data
- Both Single-End and Paired-End input is now supported
- Test suite is entirely containerised within Singularity
- Versions of all used software is conveniently written into a single file
- Assemblies are automatically cleaned up
- AMRFinder has replaced ARIBA
- SKESA de novo assembly added
- Readme contains simple usage instructions and more detailed breakdown of components
- External nextflow-modules are now fully integrated

### Changed

- Extensive Nextflow code refactoring
- Memory and CPU usage defaults optimised for all modules
- Optimisation of module invocations to reduce overhead
- PRP identifiers updated
- Updated all utilised databases to latest version
- Various publishDir updates

### Fixed

- Resolved multiple BLAST database referencing errors
- Singularity images are now umasked properly
- Minimum recommended RAM expanded to avoid runtime crashes
- Fixed 'failed to publish file' error
- MLST PRP input issues fixed
- Metadata is now properly saved

### Removed

- Removed legacy modules (notably ARIBA)
- Reduction to only two software requirements; Singularity and Nextflow

## [0.1.0](https://github.com/genomic-medicine-sweden/JASEN/tag/0.1.0-beta)
