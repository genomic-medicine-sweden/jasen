# ==============================================================================
# Brief explanation of Makefile syntax
# ==============================================================================
# Since Makefiles are a bit special, and there are not a lot of easy to read
# tutorials out there, here follows a very brief introduction to the syntax in
# Makefiles.
#
# Basics
# ------------------------------------------------------------------------------
#
# Makefiles are in many ways similar to bash-scripts, but unlike bash-scripts
# they are not written in a linear sequential fashion, but rather divided into
# so called rules, that are typically tightly connected to specific output file
# paths or file path pattern.
#
# Firstly, Makefiles should be named `Makefile` and be put inside a folder
# where one wants to run the make command.
#
# The rule syntax
# ------------------------------------------------------------------------------
#
# The syntax of a rule is at its core very simple:
#
# output file(s)/target(s) : any dependent input files
#     commands to produce the output files from input files
#     possibly more commands
#
# So, the significant part of the rule syntax is the ':'-character, as well as
# the indentation of the rows following the head of the rule, to indicate the
# "recipe" or the commands to produce the outputs of the rule.
#
# A rule can also have just a name, and no concrete output file. That is, it
# would have the form:
#
# name_of_the_rule : any dependent input files
#     one commands
#     more commands
#
# Now, there is one big caveat here, related to our scripts: Make will rebuild
# a target as soon as any of its inputs are updated, or have a newer timestamp
# than the target. This is typically not desired for us, since we might have
# files unpacked with zip with all kinds of different dates, and for a one-run
# installation, we are mostly interested in wheter an output file already
# exists or not, not so much about timestamps.
#
# To change so that Make only cares about whether files exist, and not timestamps,
# one can add a | character before those input files, like so:
#
# name_of_the_rule : input files where timestamp matters | input files where only existence matters
#     one commands
#     more commands
#
# Of course, one can have everything on the right side of the | character, so:
#
# name_of_the_rule : | input files where only existence matters
#     one commands
#     more commands
#
# Running Makefiles
# ------------------------------------------------------------------------------
#
# To run a named rule, you would then do:
#
# $ make name_of_the_rule
#
# For normal rules, you would hit:
#
# $ make <outputfile>
#
# Tip: Type "make" and hit tab twice in the shell, to show available targets to
# run in the current makefile.
#
# Special variables and more
# ------------------------------------------------------------------------------
#
# Inside the commands of the rules, one can write pretty much bash, especially
# if setting `SHELL := /bin/bash` in the beginning of the Makefile which we have
# done below.
#
# There are a some differences though:
#
# 1. Variable syntax using only a single $-character refer to MAKE-variables.
#    Thus, to use variables set in bash, you have to use double-$.
#    So:
#    echo $(this-is-a-make-variable) and $$(this-is-a-bash-variable)
#
#    This also goes for command substitution, so rather than:
#
#    	echo "Lines in file:" $(wc -l somefile.txt)
#
#    ... you would write:
#
#    	echo "Lines in file:" $$(wc -l somefile.txt)
#
# 2. Makefiles also use some special variables with special meaning, to access
#    things like the output and input files:
#
#    $@   The output target (In case of multiple targets, the same command will
#         be run once for every output file, feeding this variable with only a
#         single one at a time)
#
#    $<   The first input file or dependency
#
#    $^   ALL input files / dependencies.
#
# 3. Another speciality is that adding a '@' character before any command, will
#    stop this command from being printed out when it is executed (only its output
#    will be printed).
#
# That's all for now. For the official docs, see:
# https://www.gnu.org/software/make/manual/make.html
#
# Some more caveats
# ------------------------------------------------------------------------------
#  Here are some things that might not be obvious at first:
#
#  To create a rule with a single output but many dependencies, you can add
#  these dependencies on multiple lines by using the continuation character \
#  like so:
#
#  name_of_rule: dependency1 \
#  		dependency2 \
#  		dependency3 \
#  		dependency4 \

# ==============================================================================
# Various definitions
# ==============================================================================
# Make sure bash is used as shell, for consistency and to make some more
# advanced scripting possible than with /bin/sh
SHELL := /bin/bash

# Define path variables
#
# ASSETS_DIR and CONTAINERS_DIR can be set independently, from the command line
# or the environment, to install outside the repository:
#
#   make install ASSETS_DIR=/data/jasen/assets CONTAINERS_DIR=/fast/containers
#
# Run `make print_paths` first to see where things will be written. The same
# locations must be set as assets_dir and containers_dir in nextflow.config.
SCRIPT_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
ASSETS_DIR ?= $(SCRIPT_DIR)/assets
CONTAINERS_DIR ?= $(SCRIPT_DIR)/containers
# abspath, unlike realpath, does not require the directory to exist, so a new
# location cannot collapse to an empty path. override keeps the normalisation
# when the variable is set on the command line.
override ASSETS_DIR := $(abspath $(ASSETS_DIR))
override CONTAINERS_DIR := $(abspath $(CONTAINERS_DIR))
# Assets shipped in the repository are seeded from here when ASSETS_DIR differs.
REPO_ASSETS_DIR := $(SCRIPT_DIR)/assets
# The containers Makefile always lives in the repository, its output need not.
CONTAINERS_SRC_DIR := $(SCRIPT_DIR)/containers
PRODIGAL_TRAINING_DIR := $(ASSETS_DIR)/prodigal_training_files
# PrepExternalSchema copies each training file into its schema, so make deletes these
# after use.
# Note: .INTERMEDIATE is a GNU Make built-in special target that marks files
# as intermediate, allowing Make to delete them after they are no longer needed.
.INTERMEDIATE: $(PRODIGAL_TRAINING_DIR)/Staphylococcus_aureus.trn \
	$(PRODIGAL_TRAINING_DIR)/Escherichia_coli.trn \
	$(PRODIGAL_TRAINING_DIR)/Streptococcus_pyogenes.trn
# The top-level directories to mount into the containers below: the repository,
# the assets and the containers, which may live on separate filesystems.
mnt_root = /$(word 1,$(subst /, ,$(1)))
MNT_ROOT := $(call mnt_root,$(SCRIPT_DIR))
BIND_ROOTS := $(sort $(MNT_ROOT) $(call mnt_root,$(ASSETS_DIR)) $(call mnt_root,$(CONTAINERS_DIR)))
BIND_ARGS := $(foreach root,$(BIND_ROOTS),--bind $(root))
INSTALL_LOG := "$(SCRIPT_DIR)/.install.log"

define log_message
	@echo "--------------------------------------------------------------------------------" | tee -a $(INSTALL_LOG);
	@echo "$$(date "+%Y-%m-%d %H:%M:%S"): $1" | tee -a $(INSTALL_LOG);
	@echo "--------------------------------------------------------------------------------" | tee -a $(INSTALL_LOG);
endef

# ==============================================================================
# Main rules
# ==============================================================================

print_paths:
	@echo "SCRIPT_DIR:" $(SCRIPT_DIR)
	@echo "ASSETS_DIR:" $(ASSETS_DIR)
	@echo "CONTAINERS_DIR:" $(CONTAINERS_DIR)
	@echo "BIND_ROOTS:" $(BIND_ROOTS)
	@echo "MNT_ROOT:" $(MNT_ROOT)

install: seed_assets \
	download_or_build_containers \
	download_databases \
	update_databases \
	update_organisms

update_databases: update_amrfinderplus \
	update_finder_dbs \
	update_hostile_db \
	update_gambit_db \
	update_emmtyper_db

update_organisms: saureus_all \
	ecoli_all \
	klebsiella_all \
	mtuberculosis_all \
	ntm_all \
	spyogenes_all \
	streptococcus_all

check: check_chewbbaca \
	check_bwa \
	check_blastdb

# ==============================================================================
# Seed assets shipped with the repository
# ==============================================================================
# The cgMLST/wgMLST bed files, the TB info tables and the BIGSdb credentials
# template are version controlled, and are read both by the rules below and by
# the pipeline. Copy them over when assets are installed outside the repository.

seed_assets:
ifneq ($(ASSETS_DIR),$(abspath $(REPO_ASSETS_DIR)))
	$(call log_message,"Seeding version controlled assets into $(ASSETS_DIR) ...")
	@cd $(REPO_ASSETS_DIR) \
	&& find cgmlst wgmlst tb_info -type f \( -name '*.bed' -o -name '*.csv' \) -print0 \
	| while IFS= read -r -d '' asset; do \
		mkdir -p "$(ASSETS_DIR)/$$(dirname "$$asset")" \
		&& cp -p "$$asset" "$(ASSETS_DIR)/$$asset"; \
	done \
	&& mkdir -p $(TOKEN_DIR) \
	&& cp -n .bigsdb_tokens/client_credentials.template $(TOKEN_DIR)/ |& tee -a $(INSTALL_LOG)

# Rules below take version controlled assets as prerequisites, so they are also
# copied on demand rather than only by seed_assets.
$(ASSETS_DIR)/%: $(REPO_ASSETS_DIR)/%
	@mkdir -p $(dir $@) && cp -p $< $@
endif

# ==============================================================================
# Build containers
# ==============================================================================

download_or_build_containers:
	$(call log_message,"Checking if any containers need to be built ...")
	@$(MAKE) -C $(CONTAINERS_SRC_DIR) CONTAINERS_DIR=$(CONTAINERS_DIR) all

# ==============================================================================
# Download database repositories as .tar.gz archives (using version tags)
# ==============================================================================

# Version numbers (from VERSION files and git tags)
RESFINDER_VERSION := 2.6.0
POINTFINDER_VERSION := 4.1.1
VIRULENCEFINDER_VERSION := 2.0.1
SEROTYPEFINDER_VERSION := 1.1.0
PLASMIDFINDER_DB_VERSION := 2.2.0
# Must match the tb-profiler container version in containers/Makefile (618cf0ff requires tb-profiler 6.7.0; 4907915 pairs with 6.3.0)
TBDB_COMMIT := 4907915526b52ac2f20f1324613f5d4dc951e0bd

download_databases: download_resfinder_db \
	download_pointfinder_db \
	download_virulencefinder_db \
	download_serotypefinder_db \
	download_plasmidfinder_db \
	download_tbdb

# Download and extract ResFinder database
download_resfinder_db: $(ASSETS_DIR)/resfinder_db/INSTALL.py

$(ASSETS_DIR)/resfinder_db/INSTALL.py:
	$(call log_message,"Downloading ResFinder database v$(RESFINDER_VERSION)...")
	mkdir -p $(ASSETS_DIR) \
	&& git clone --depth 1 --branch $(RESFINDER_VERSION) \
		https://bitbucket.org/genomicepidemiology/resfinder_db.git \
		$(ASSETS_DIR)/resfinder_db \
	&& rm -rf $(ASSETS_DIR)/resfinder_db/.git |& tee -a $(INSTALL_LOG)

# Download and extract PointFinder database
download_pointfinder_db: $(ASSETS_DIR)/pointfinder_db/INSTALL.py

$(ASSETS_DIR)/pointfinder_db/INSTALL.py:
	$(call log_message,"Downloading PointFinder database v$(POINTFINDER_VERSION)...")
	mkdir -p $(ASSETS_DIR) \
	&& git clone --depth 1 --branch $(POINTFINDER_VERSION) \
		https://bitbucket.org/genomicepidemiology/pointfinder_db.git \
		$(ASSETS_DIR)/pointfinder_db \
	&& rm -rf $(ASSETS_DIR)/pointfinder_db/.git |& tee -a $(INSTALL_LOG)

# Download and extract VirulenceFinder database
download_virulencefinder_db: $(ASSETS_DIR)/virulencefinder_db/INSTALL.py

$(ASSETS_DIR)/virulencefinder_db/INSTALL.py:
	$(call log_message,"Downloading VirulenceFinder database v$(VIRULENCEFINDER_VERSION)...")
	mkdir -p $(ASSETS_DIR) \
	&& git clone --depth 1 --branch $(VIRULENCEFINDER_VERSION) \
		https://bitbucket.org/genomicepidemiology/virulencefinder_db.git \
		$(ASSETS_DIR)/virulencefinder_db \
	&& rm -rf $(ASSETS_DIR)/virulencefinder_db/.git |& tee -a $(INSTALL_LOG)

# Download and extract SerotypeFinder database
download_serotypefinder_db: $(ASSETS_DIR)/serotypefinder_db/INSTALL.py

$(ASSETS_DIR)/serotypefinder_db/INSTALL.py:
	$(call log_message,"Downloading SerotypeFinder database v$(SEROTYPEFINDER_VERSION)...")
	mkdir -p $(ASSETS_DIR) \
	&& git clone --depth 1 --branch $(SEROTYPEFINDER_VERSION) \
		https://bitbucket.org/genomicepidemiology/serotypefinder_db.git \
		$(ASSETS_DIR)/serotypefinder_db \
	&& rm -rf $(ASSETS_DIR)/serotypefinder_db/.git |& tee -a $(INSTALL_LOG)

# Download and extract PlasmidFinder database
download_plasmidfinder_db: $(ASSETS_DIR)/plasmidfinder_db/VERSION

$(ASSETS_DIR)/plasmidfinder_db/VERSION:
	$(call log_message,"Downloading PlasmidFinder database $(PLASMIDFINDER_DB_VERSION)...")
	mkdir -p $(ASSETS_DIR) \
	&& git clone --depth 1 --branch $(PLASMIDFINDER_DB_VERSION) \
		https://bitbucket.org/genomicepidemiology/plasmidfinder_db.git \
		$(ASSETS_DIR)/plasmidfinder_db \
	&& git -C $(ASSETS_DIR)/plasmidfinder_db rev-parse --short HEAD > $(ASSETS_DIR)/plasmidfinder_db/VERSION \
	&& rm -rf $(ASSETS_DIR)/plasmidfinder_db/.git |& tee -a $(INSTALL_LOG)

# Download and extract TBDB
download_tbdb: $(ASSETS_DIR)/tbdb/variables.json

$(ASSETS_DIR)/tbdb/variables.json:
	$(call log_message,"Downloading TBDB commit $(TBDB_COMMIT)...")
	mkdir -p $(ASSETS_DIR) \
	&& cd $(ASSETS_DIR) \
	&& wget https://github.com/jodyphelan/tbdb/archive/$(TBDB_COMMIT).tar.gz \
		-O tbdb.tar.gz \
		--no-verbose \
		--no-check-certificate \
	&& tar -xzf tbdb.tar.gz \
	&& mv tbdb-$(TBDB_COMMIT) tbdb \
	&& rm tbdb.tar.gz |& tee -a $(INSTALL_LOG)

# ==============================================================================
# Update databases
# ==============================================================================

# -----------------------------
# Download Hostile human index
# -----------------------------

update_gambit_db: download_gambit_gdb \
	download_gambit_gs

GAMBIT_DIR := $(ASSETS_DIR)/gambit_db
download_gambit_gs: $(GAMBIT_DIR)/gambit-refseq-curated-1.0.gs

$(GAMBIT_DIR)/gambit-refseq-curated-1.0.gs:
	$(call log_message,"Starting download of Hostile human index")
	mkdir -p $(GAMBIT_DIR) \
	&& cd $(GAMBIT_DIR) \
	&& wget https://storage.googleapis.com/jlumpe-gambit/public/databases/refseq-curated/1.0/gambit-refseq-curated-1.0.gs \
		-O $@ \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)

download_gambit_gdb: $(GAMBIT_DIR)/gambit-refseq-curated-1.0.gdb

$(GAMBIT_DIR)/gambit-refseq-curated-1.0.gdb:
	$(call log_message,"Starting download of Hostile human index")
	mkdir -p $(GAMBIT_DIR) \
	&& cd $(GAMBIT_DIR) \
	&& wget https://storage.googleapis.com/jlumpe-gambit/public/databases/refseq-curated/1.0/gambit-refseq-curated-1.0.gdb \
		-O $@ \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)

update_hostile_db: download_minimap2_index_genome \
	download_bowtie2_genome_index

HOSTILE_DIR := $(ASSETS_DIR)/hostile_db
download_minimap2_index_genome: $(HOSTILE_DIR)/human-t2t-hla.fa.gz

$(HOSTILE_DIR)/human-t2t-hla.fa.gz:
	$(call log_message,"Starting download of Hostile human index")
	mkdir -p $(HOSTILE_DIR) \
	&& cd $(HOSTILE_DIR) \
	&& wget https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/human-t2t-hla.fa.gz \
		-O $@ \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)

download_bowtie2_genome_index: $(HOSTILE_DIR)/human-t2t-hla.1.bt2

$(HOSTILE_DIR)/human-t2t-hla.1.bt2:
	$(call log_message,"Starting download of Hostile human index")
	mkdir -p $(HOSTILE_DIR) \
	&& cd $(HOSTILE_DIR) \
	&& wget https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/human-t2t-hla.tar \
		-O human-t2t-hla.tar \
		--no-verbose \
		--no-check-certificate \
	&& tar -xvf human-t2t-hla.tar \
	&& rm human-t2t-hla.tar |& tee -a $(INSTALL_LOG)

# -----------------------------
# Update emmtyper database
# -----------------------------
update_emmtyper_db: download_emmtyper_fasta \
	clean_emmtyper_fasta_headers \
	build_emmtyper_blast_db

EMMTYPER_DB_DIR := $(ASSETS_DIR)/emmtyper_db

download_emmtyper_fasta:
	$(call log_message,"downloading unprocessed emmtyper database ...")
	mkdir -p $(EMMTYPER_DB_DIR) \
	&& cd $(EMMTYPER_DB_DIR) \
	&& wget --no-check-certificate -O $(EMMTYPER_DB_DIR)/alltrimmed.fasta \
		https://ftp.cdc.gov/pub/infectious_diseases/biotech/tsemm/alltrimmed.tfa |& tee -a $(INSTALL_LOG)

clean_emmtyper_fasta_headers:
	$(call log_message,"Cleaning emmtyper db headers ...")
	cd $(EMMTYPER_DB_DIR) \
	&& awk '/^>/{print $1; next} {print}' $(EMMTYPER_DB_DIR)/alltrimmed.fasta > $(EMMTYPER_DB_DIR)/clean_headers_alltrimmed.fasta |& tee -a $(INSTALL_LOG)

build_emmtyper_blast_db:
	$(call log_message,"Building emmtyper blast db ...")
	cd $(EMMTYPER_DB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/blast.sif \
		makeblastdb \
		-dbtype nucl \
		-in $(EMMTYPER_DB_DIR)/clean_headers_alltrimmed.fasta \
		-title emmtyper_db \
		-out $(EMMTYPER_DB_DIR)/blast |& tee -a $(INSTALL_LOG)

# -----------------------------
# Update AMRFinderPlus database
# -----------------------------
# For more info, see:
# https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder/
AMRFINDERDB_DIR := $(ASSETS_DIR)/amrfinder_db

update_amrfinderplus: $(AMRFINDERDB_DIR)/latest

$(AMRFINDERDB_DIR)/latest:
	$(call log_message,"Starting update of AMRFinderPlus database ...")
	apptainer exec \
		$(BIND_ARGS) \
		$(CONTAINERS_DIR)/ncbi-amrfinderplus.sif \
		amrfinder_update \
		--database $(AMRFINDERDB_DIR) |& tee -a $(INSTALL_LOG)

# -----------------------------
# Update MLST database (PubMLST + BLAST)
# Run manually - requires PUBMLST_CLIENT_ID and PUBMLST_CLIENT_SECRET for PubMLST and PASTEUR_CLIENT_ID and PASTEUR_CLIENT_SECRET for PasterMLST.
# NOT part of make install.
# -----------------------------
TOKEN_DIR := $(ASSETS_DIR)/.bigsdb_tokens

PUBMLST_SCHEMA_SAUREUS       := pubmlst_saureus_seqdef
PUBMLST_SCHEMA_ECOLI_ACHTMAN := pubmlst_ecoli_achtman_seqdef
PUBMLST_SCHEMA_ECOLI_PASTEUR := pubmlst_ecoli_seqdef
PUBMLST_SCHEMA_KLEBSIELLA    := pubmlst_klebsiella_seqdef
PUBMLST_SCHEMA_SPYOGENES     := pubmlst_spyogenes_seqdef

setup_saureus_mlstdb_token:
	$(call log_message,"Setting up PubMLST token for $(PUBMLST_SCHEMA_SAUREUS)...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-setup \
		--force \
		--client-id $(PUBMLST_CLIENT_ID) \
		--client-secret $(PUBMLST_CLIENT_SECRET) \
		-d $(PUBMLST_SCHEMA_SAUREUS) \
		-sd $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)

update_saureus_mlstdb:
	$(call log_message,"Building PubMLST MLST database for S. aureus...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-build \
		--force \
		-d saureus \
		-t $(TOKEN_DIR) \
		-o $(ASSETS_DIR) |& tee -a $(INSTALL_LOG)

setup_ecoli_achtman_mlstdb_token:
	$(call log_message,"Setting up PubMLST token for $(PUBMLST_SCHEMA_ECOLI_ACHTMAN)...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-setup \
		--force \
		--client-id $(PUBMLST_CLIENT_ID) \
		--client-secret $(PUBMLST_CLIENT_SECRET) \
		-d $(PUBMLST_SCHEMA_ECOLI_ACHTMAN) \
		-sd $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)

update_ecoli_achtman_mlstdb:
	$(call log_message,"Building PubMLST MLST database for E. coli...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-build \
		--force \
		-d escherichia \
		-s pubmlst \
		-t $(TOKEN_DIR) \
		-o $(ASSETS_DIR) |& tee -a $(INSTALL_LOG)

setup_ecoli_pasteur_mlstdb_token:
	$(call log_message,"Setting up PubMLST token for $(PUBMLST_SCHEMA_ECOLI_PASTEUR)...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-setup \
		--force \
		-s pasteur \
		--client-id $(PASTEUR_CLIENT_ID) \
		--client-secret $(PASTEUR_CLIENT_SECRET) \
		-d $(PUBMLST_SCHEMA_ECOLI_PASTEUR) \
		-sd $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)

update_ecoli_pasteur_mlstdb:
	$(call log_message,"Building PubMLST MLST database for E. coli...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-build \
		--force \
		-d ecoli \
		-s pasteur \
		-t $(TOKEN_DIR) \
		-o $(ASSETS_DIR) |& tee -a $(INSTALL_LOG)

setup_klebsiella_mlstdb_token:
	$(call log_message,"Setting up PubMLST token for $(PUBMLST_SCHEMA_KLEBSIELLA)...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-setup \
		--force \
		-s pasteur \
		--client-id $(PASTEUR_CLIENT_ID) \
		--client-secret $(PASTEUR_CLIENT_SECRET) \
		-d $(PUBMLST_SCHEMA_KLEBSIELLA) \
		-sd $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)

update_klebsiella_mlstdb:
	$(call log_message,"Building PubMLST MLST database for Klebsiella...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-build \
		--force \
		-d klebsiella \
		-s pasteur \
		-t $(TOKEN_DIR) \
		-o $(ASSETS_DIR) |& tee -a $(INSTALL_LOG)

setup_spyogenes_mlstdb_token:
	$(call log_message,"Setting up PubMLST token for $(PUBMLST_SCHEMA_SPYOGENES)...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-setup \
		--force \
		--client-id $(PUBMLST_CLIENT_ID) \
		--client-secret $(PUBMLST_CLIENT_SECRET) \
		-d $(PUBMLST_SCHEMA_SPYOGENES) \
		-sd $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)

update_spyogenes_mlstdb:
	$(call log_message,"Building PubMLST MLST database for S. pyogenes...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bactopia-py.sif \
		bactopia-pubmlst-build \
		--force \
		-d spyogenes \
		-t $(TOKEN_DIR) \
		-o $(ASSETS_DIR) |& tee -a $(INSTALL_LOG)

# -----------------------------
# Update Finder databases
# -----------------------------

update_finder_dbs: update_virulencefinder_db \
	update_resfinder_db \
	update_pointfinder_db \
	update_serotypefinder_db \
	update_plasmidfinder_db

VIRULENCEFINDERDB_DIR := $(ASSETS_DIR)/virulencefinder_db
RESFINDERDB_DIR := $(ASSETS_DIR)/resfinder_db
POINTFINDERDB_DIR := $(ASSETS_DIR)/pointfinder_db
SEROTYPEDFINDERDB_DIR := $(ASSETS_DIR)/serotypefinder_db
PLASMIDFINDERDB_DIR := $(ASSETS_DIR)/plasmidfinder_db


update_virulencefinder_db: download_virulencefinder_db $(VIRULENCEFINDERDB_DIR)/s.aureus_hostimm.length.b $(VIRULENCEFINDERDB_DIR)/VERSION

$(VIRULENCEFINDERDB_DIR)/s.aureus_hostimm.length.b:
	$(call log_message,"Starting update of VirulenceFinder database")
	cd $(VIRULENCEFINDERDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/virulencefinder.sif \
		python3 INSTALL.py \
		kma_index |& tee -a $(INSTALL_LOG)

$(VIRULENCEFINDERDB_DIR)/VERSION:
	$(call log_message,"Create VirulenceFinder database VERSION")
	cd $(VIRULENCEFINDERDB_DIR) \
	&& if [ -f VERSION ]; then \
			DB_VERSION=$$(grep -oE '[0-9]+\.[0-9]+\.[0-9]+' VERSION); \
		else \
			DB_VERSION=$$(git rev-parse HEAD); \
		fi; \
		echo "$$DB_VERSION" > VERSION |& tee -a $(INSTALL_LOG)


update_resfinder_db: download_resfinder_db $(RESFINDERDB_DIR)/all.length.b

$(RESFINDERDB_DIR)/all.length.b:
	$(call log_message,"Starting update of ResFinder database")
	cd $(RESFINDERDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/virulencefinder.sif \
		python3 INSTALL.py \
		kma_index |& tee -a $(INSTALL_LOG)


update_pointfinder_db: download_pointfinder_db $(POINTFINDERDB_DIR)/staphylococcus_aureus.length.b

$(POINTFINDERDB_DIR)/staphylococcus_aureus.length.b:
	$(call log_message,"Starting update of PointFinder database")
	cd $(POINTFINDERDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/virulencefinder.sif \
		python3 INSTALL.py \
		kma_index |& tee -a $(INSTALL_LOG)

update_serotypefinder_db: download_serotypefinder_db $(SEROTYPEDFINDERDB_DIR)/H_type.length.b $(SEROTYPEDFINDERDB_DIR)/VERSION

$(SEROTYPEDFINDERDB_DIR)/H_type.length.b:
	$(call log_message,"Starting update of SerotypeFinder database")
	cd $(SEROTYPEDFINDERDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/virulencefinder.sif \
		python3 INSTALL.py \
		kma_index |& tee -a $(INSTALL_LOG)

$(SEROTYPEDFINDERDB_DIR)/VERSION:
	$(call log_message,"Create SerotypeFinder database VERSION file containing commit ID")
	cd $(SEROTYPEDFINDERDB_DIR) \
	&& echo "$$(git rev-parse HEAD)" > VERSION |& tee -a $(INSTALL_LOG)


update_plasmidfinder_db: download_plasmidfinder_db $(PLASMIDFINDERDB_DIR)/Inc18.length.b

$(PLASMIDFINDERDB_DIR)/Inc18.length.b:
	$(call log_message,"Starting update of PlasmidFinder database")
	cd $(PLASMIDFINDERDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/virulencefinder.sif \
		python3 INSTALL.py \
		kma_index |& tee -a $(INSTALL_LOG)


# ==============================================================================
# Download, index and prep reference genomes for organisms
# ==============================================================================

# -----------------------------
# S. aureus
# -----------------------------
saureus_all: saureus_download_reference \
	saureus_faidx_reference \
	saureus_bwaidx_reference \
	saureus_minimap2idx_reference \
	saureus_download_cgmlst_schema \
	saureus_unpack_cgmlst_schema \
	saureus_prep_cgmlst_schema

SAUR_GENOMES_DIR := $(ASSETS_DIR)/genomes/staphylococcus_aureus
SAUR_CGMLST_DIR := $(ASSETS_DIR)/cgmlst/staphylococcus_aureus
SAUR_REFSEQ_ACC := GCF_000012045.1


saureus_download_reference: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta

$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta:
	$(call log_message,"Downloading S. aureus reference genome ...")
	mkdir -p $(SAUR_GENOMES_DIR) \
	&& cd $(SCRIPT_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-ncbi \
		-i $(SAUR_REFSEQ_ACC) \
		-o $(SAUR_GENOMES_DIR) |& tee -a $(INSTALL_LOG) \


saureus_faidx_reference: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta.fai

$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta.fai: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. aureus reference genome using samtools...")
	cd $(SAUR_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/samtools.sif \
		samtools faidx $$(basename $<) |& tee -a $(INSTALL_LOG)


saureus_bwaidx_reference: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta.bwt

$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta.bwt: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. aureus reference genome using bwa...")
	cd $(SAUR_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bwakit.sif \
		bwa index $$(basename $<) |& tee -a $(INSTALL_LOG)

saureus_minimap2idx_reference: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).mmi

$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).mmi: $(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. aureus reference genome using minimap2...")
	cd $(SAUR_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/minimap2.sif \
		minimap2 -d $@ $< |& tee -a $(INSTALL_LOG)

$(PRODIGAL_TRAINING_DIR)/Staphylococcus_aureus.trn:
	$(call log_message,"Downloading S. aureus prodigal training file ...")
	mkdir -p $(PRODIGAL_TRAINING_DIR) \
	&& cd $(PRODIGAL_TRAINING_DIR) \
	&& wget https://raw.githubusercontent.com/B-UMMI/chewBBACA/master/CHEWBBACA/prodigal_training_files/Staphylococcus_aureus.trn \
		-O $@ \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)


saureus_download_cgmlst_schema: $(SAUR_CGMLST_DIR)/alleles/cgmlst_schema_Saureus_141106.zip

$(SAUR_CGMLST_DIR)/alleles/cgmlst_schema_Saureus_141106.zip:
	$(call log_message,"Downloading S. aureus cgMLST schema ...")
	mkdir -p $(SAUR_CGMLST_DIR)/alleles &> /dev/null \
	&& cd $(SAUR_CGMLST_DIR)/alleles \
	&& wget https://www.cgmlst.org/ncs/schema/141106/alleles \
		-O $@ \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)


saureus_unpack_cgmlst_schema: $(SAUR_CGMLST_DIR)/alleles/unpacking.done

$(SAUR_CGMLST_DIR)/alleles/unpacking.done: $(SAUR_CGMLST_DIR)/alleles/cgmlst_schema_Saureus_141106.zip
	$(call log_message,"Unpacking S. aureus cgMLST schema ...")
	cd $$(dirname $<) \
	&& unzip -DDq $$(basename $<) |& tee -a $(INSTALL_LOG) \
	&& echo $$(date "+%Y%m%d %H:%M:%S")": Done unpacking zip file: " $< > $@

saureus_prep_cgmlst_schema: | $(SAUR_CGMLST_DIR)/alleles_rereffed/Staphylococcus_aureus.trn

$(SAUR_CGMLST_DIR)/alleles_rereffed/Staphylococcus_aureus.trn: $(SAUR_CGMLST_DIR)/alleles_rereffed

$(SAUR_CGMLST_DIR)/alleles_rereffed: $(PRODIGAL_TRAINING_DIR)/Staphylococcus_aureus.trn | $(SAUR_CGMLST_DIR)/alleles/unpacking.done
	$(call log_message,"Prepping S. aureus cgMLST schema ...")
	cd $(SAUR_CGMLST_DIR) \
	&& echo "WARNING! Prepping cgMLST schema. This takes a looong time. Put on some coffee" \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie PrepExternalSchema \
		-g $(SAUR_CGMLST_DIR)/alleles \
		-o $(SAUR_CGMLST_DIR)/alleles_rereffed \
		--cpu 2 \
		--ptf $< \
	&& find $(SAUR_CGMLST_DIR)/alleles -type f ! -name 'unpacking.done' -delete |& tee -a $(INSTALL_LOG)

# -----------------------------
# E. coli
# -----------------------------

ecoli_all: ecoli_download_reference \
	ecoli_faidx_reference \
	ecoli_bwaidx_reference \
	ecoli_minimap2idx_reference \
	ecoli_download_cgmlst_schema \
	ecoli_download_wgmlst_schema \
	ecoli_prep_cgmlst_schema

ECOLI_GENOMES_DIR := $(ASSETS_DIR)/genomes/escherichia_coli
ECOLI_WGMLST_DIR := $(ASSETS_DIR)/wgmlst/escherichia_coli
ECOLI_CGMLST_DIR := $(ASSETS_DIR)/cgmlst/escherichia_coli
ECOLI_REFSEQ_ACC := GCF_000005845.2


ecoli_download_reference: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta

$(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta:
	$(call log_message,"Downloading E. coli genome ...")
	cd $(SCRIPT_DIR) \
	&& mkdir -p $(ECOLI_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-ncbi \
		-i $(ECOLI_REFSEQ_ACC) \
		-o $(ECOLI_GENOMES_DIR) |& tee -a $(INSTALL_LOG)


ecoli_faidx_reference: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta.fai

$(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta.fai: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta
	$(call log_message,"Indexing E. coli genome using samtools...")
	cd $(ECOLI_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/samtools.sif \
		samtools faidx $$(basename $<) |& tee -a $(INSTALL_LOG)


ecoli_bwaidx_reference: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta.bwt

$(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta.bwt: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta
	$(call log_message,"Indexing E. coli genome using bwa...")
	cd $(ECOLI_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bwakit.sif \
		bwa index $$(basename $<) |& tee -a $(INSTALL_LOG)


ecoli_minimap2idx_reference: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).mmi

$(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).mmi: $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta
	$(call log_message,"Indexing E. coli genome using minimap2...")
	cd $(ECOLI_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/minimap2.sif \
		minimap2 -d $@ $< |& tee -a $(INSTALL_LOG)


$(PRODIGAL_TRAINING_DIR)/Escherichia_coli.trn: | $(ECOLI_GENOMES_DIR)/$(ECOLI_REFSEQ_ACC).fasta
	$(call log_message,"Generating E. coli prodigal training file ...")
	mkdir -p $(PRODIGAL_TRAINING_DIR) \
	&& cd $(PRODIGAL_TRAINING_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/prodigal.sif \
		prodigal -i $| -t $@ -p single |& tee -a $(INSTALL_LOG)


# Download Ecoli wgmlst INNUENDO schema
ecoli_download_wgmlst_schema: $(ECOLI_WGMLST_DIR)/alleles/ecoli_INNUENDO_wgMLST/Escherichia_coli.trn

$(ECOLI_WGMLST_DIR)/alleles/ecoli_INNUENDO_wgMLST/Escherichia_coli.trn:
	$(call log_message,"Downloading E. coli wgMLST schema ...")
	rm -rf $(ECOLI_WGMLST_DIR)/alleles &> /dev/null \
	&& mkdir -p $(ECOLI_WGMLST_DIR)/alleles &> /dev/null \
	&& cd $(ECOLI_WGMLST_DIR)/alleles \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie DownloadSchema \
		-sp 10 \
		-sc 1 \
		-o $(ECOLI_WGMLST_DIR)/alleles \
		--latest |& tee -a $(INSTALL_LOG)


# Download Ecoli cgmlst cgmlst.org schema
ecoli_download_cgmlst_schema: $(ECOLI_CGMLST_DIR)/alleles/cgmlst_schema_Ecoli_5064703.zip

$(ECOLI_CGMLST_DIR)/alleles/cgmlst_schema_Ecoli_5064703.zip:
	$(call log_message,"Downloading E. coli cgMLST schema ...")
	mkdir -p $(ECOLI_CGMLST_DIR)/alleles &> /dev/null \
	&& cd $(ECOLI_CGMLST_DIR)/alleles \
	&& wget https://www.cgmlst.org/ncs/schema/5064703/alleles \
		-O $$(basename $@) \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)


# Unpack Ecoli cgmlst schema
ecoli_unpack_cgmlst_schema: $(ECOLI_CGMLST_DIR)/alleles/unpacking.done

$(ECOLI_CGMLST_DIR)/alleles/unpacking.done: $(ECOLI_CGMLST_DIR)/alleles/cgmlst_schema_Ecoli_5064703.zip
	$(call log_message,"Unpacking E. coli cgMLST schema ...")
	cd $(ECOLI_CGMLST_DIR)/alleles \
	&& unzip -DDq $$(basename $<) |& tee -a $(INSTALL_LOG) \
	&& echo $$(date +"%Y%m%d %H:%M:%S")": Done unpacking zip file: " $< > $@


# Prepping Ecoli cgmlst cgmlst.org schema
ecoli_prep_cgmlst_schema: $(ECOLI_CGMLST_DIR)/alleles_rereffed/Escherichia_coli.trn

$(ECOLI_CGMLST_DIR)/alleles_rereffed/Escherichia_coli.trn: $(ECOLI_CGMLST_DIR)/alleles_rereffed

$(ECOLI_CGMLST_DIR)/alleles_rereffed: $(PRODIGAL_TRAINING_DIR)/Escherichia_coli.trn | $(ECOLI_CGMLST_DIR)/alleles/unpacking.done
	$(call log_message,"Prepping E. coli cgMLST schema ... WARNING: This takes a looong time. Put on some coffee")
	cd $(ECOLI_CGMLST_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie PrepExternalSchema \
		-g $(ECOLI_CGMLST_DIR)/alleles \
		-o $(ECOLI_CGMLST_DIR)/alleles_rereffed \
		--cpu 2 \
		--ptf $< \
	&& find $(ECOLI_CGMLST_DIR)/alleles -type f ! -name 'unpacking.done' -delete |& tee -a $(INSTALL_LOG)


# -----------------------------
# Klebsiella
# -----------------------------

klebsiella_all: kpneumoniae_download_reference \
	kpneumoniae_faidx_reference \
	kpneumoniae_bwaidx_reference \
	kpneumoniae_minimap2idx_reference


KPNEU_GENOMES_DIR := $(ASSETS_DIR)/genomes/klebsiella_pneumoniae
KLEB_CGMLST_DIR := $(ASSETS_DIR)/cgmlst/klebsiella
KPNEU_REFSEQ_ACC := GCF_000240185.1


kpneumoniae_download_reference: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta

$(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta:
	$(call log_message,"Downloading K. pneumoniae genome ...")
	cd $(SCRIPT_DIR) \
	&& mkdir -p $(KPNEU_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-ncbi \
		-i $(KPNEU_REFSEQ_ACC) \
		-o $(KPNEU_GENOMES_DIR) |& tee -a $(INSTALL_LOG)


kpneumoniae_faidx_reference: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta.fai

$(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta.fai: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta
	$(call log_message,"Indexing K. pneumoniae genome using samtools...")
	cd $(KPNEU_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/samtools.sif \
		samtools faidx $$(basename $<) |& tee -a $(INSTALL_LOG)


kpneumoniae_bwaidx_reference: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta.bwt

$(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta.bwt: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta
	$(call log_message,"Indexing K. pneumoniae genome using bwa...")
	cd $(KPNEU_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bwakit.sif \
		bwa index $$(basename $<) |& tee -a $(INSTALL_LOG)

kpneumoniae_minimap2idx_reference: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).mmi

$(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).mmi: $(KPNEU_GENOMES_DIR)/$(KPNEU_REFSEQ_ACC).fasta
	$(call log_message,"Indexing K. pneumoniae genome using minimap2...")
	cd $(KPNEU_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/minimap2.sif \
		minimap2 -d $@ $< |& tee -a $(INSTALL_LOG)


# Set up BIGSdb Pasteur access token (interactive, one-time only)
setup_klebsiella_cgmlst_token:
	$(call log_message,"Setting up BIGSdb Pasteur access token for Klebsiella cgMLST...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-bigsdb \
		--setup \
		--key-name Pasteur \
		--site Pasteur \
		--db pubmlst_klebsiella_seqdef \
		--token-dir $(TOKEN_DIR) |& tee -a $(INSTALL_LOG)


# Download Klebsiella cgmlst schema from BIGSdb Pasteur
klebsiella_download_cgmlst_schema: | $(KLEB_CGMLST_DIR)/alleles/downloading.done

$(KLEB_CGMLST_DIR)/alleles/downloading.done:
	$(call log_message,"Downloading Klebsiella cgMLST schema from BIGSdb Pasteur ...")
	apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-bigsdb \
		--download-scheme \
		--key-name Pasteur \
		--site Pasteur \
		--token-dir $(TOKEN_DIR) \
		--url https://bigsdb.pasteur.fr/api/db/pubmlst_klebsiella_seqdef/schemes/18 \
		--output-dir $(KLEB_CGMLST_DIR)/alleles |& tee -a $(INSTALL_LOG) \
	&& echo $$(date "+%Y%m%d %H:%M:%S")": Done downloading cgMLST schema from BIGSdb Pasteur" > $@ |& tee -a $(INSTALL_LOG)


klebsiella_prep_cgmlst_schema: | $(KLEB_CGMLST_DIR)/alleles_rereffed_summary_stats.tsv

$(KLEB_CGMLST_DIR)/alleles_rereffed_summary_stats.tsv: | $(KLEB_CGMLST_DIR)/alleles_rereffed

$(KLEB_CGMLST_DIR)/alleles_rereffed: | $(KLEB_CGMLST_DIR)/alleles/downloading.done
	$(call log_message,"Prepping Klebsiella cgMLST schema ... Warning: This takes a looong time. Put on some coffee!")
	cd $(KLEB_CGMLST_DIR) \
	&& echo "WARNING! Prepping cgMLST schema. This takes a looong time. Put on some coffee" \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie PrepExternalSchema \
		-g $(KLEB_CGMLST_DIR)/alleles \
		-o $(KLEB_CGMLST_DIR)/alleles_rereffed \
		--cpu 2 \
	&& find $(KLEB_CGMLST_DIR)/alleles -type f ! -name 'downloading.done' -delete |& tee -a $(INSTALL_LOG)


# -----------------------------
# Streptococcus pyogenes
# -----------------------------

spyogenes_all: spyogenes_download_reference \
	spyogenes_faidx_reference \
	spyogenes_bwaidx_reference \
	spyogenes_minimap2idx_reference \
	spyogenes_download_cgmlst_schema \
	spyogenes_unpack_cgmlst_schema \
	spyogenes_prep_cgmlst_schema


SPYO_GENOMES_DIR := $(ASSETS_DIR)/genomes/streptococcus_pyogenes
SPYO_CGMLST_DIR := $(ASSETS_DIR)/cgmlst/streptococcus_pyogenes
SPYO_REFSEQ_ACC := GCF_005164585.1


spyogenes_download_reference: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta

$(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta:
	$(call log_message,"Downloading S. pyogenes genome ...")
	cd $(SCRIPT_DIR) \
	&& mkdir -p $(SPYO_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-ncbi \
		-i $(SPYO_REFSEQ_ACC) \
		-o $(SPYO_GENOMES_DIR) |& tee -a $(INSTALL_LOG)


spyogenes_faidx_reference: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta.fai

$(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta.fai: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. pyogenes genome using samtools...")
	cd $(SPYO_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/samtools.sif \
		samtools faidx $$(basename $<) |& tee -a $(INSTALL_LOG)


spyogenes_bwaidx_reference: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta.bwt

$(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta.bwt: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. pyogenes genome using bwa...")
	cd $(SPYO_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bwakit.sif \
		bwa index $$(basename $<) |& tee -a $(INSTALL_LOG)


spyogenes_minimap2idx_reference: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).mmi

$(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).mmi: $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta
	$(call log_message,"Indexing S. pyogenes genome using minimap2...")
	cd $(SPYO_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/minimap2.sif \
		minimap2 -d $@ $< |& tee -a $(INSTALL_LOG)


$(PRODIGAL_TRAINING_DIR)/Streptococcus_pyogenes.trn: | $(SPYO_GENOMES_DIR)/$(SPYO_REFSEQ_ACC).fasta
	$(call log_message,"Generating S. pyogenes prodigal training file ...")
	mkdir -p $(PRODIGAL_TRAINING_DIR) \
	&& cd $(PRODIGAL_TRAINING_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/prodigal.sif \
		prodigal -i $| -t $@ -p single |& tee -a $(INSTALL_LOG)


# Download Streptococcus pyogenes cgmlst cgmlst.org schema
spyogenes_download_cgmlst_schema: $(SPYO_CGMLST_DIR)/alleles/cgmlst_schema_Spyogenes_30585223.zip

$(SPYO_CGMLST_DIR)/alleles/cgmlst_schema_Spyogenes_30585223.zip:
	$(call log_message,"Downloading S. pyogenes cgMLST schema ...")
	mkdir -p $(SPYO_CGMLST_DIR)/alleles \
	&& cd $(SPYO_CGMLST_DIR)/alleles \
	&& wget https://www.cgmlst.org/ncs/schema/30585223/alleles \
		-O $$(basename $@) \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)


spyogenes_unpack_cgmlst_schema: $(SPYO_CGMLST_DIR)/alleles/unpacking.done

$(SPYO_CGMLST_DIR)/alleles/unpacking.done: $(SPYO_CGMLST_DIR)/alleles/cgmlst_schema_Spyogenes_30585223.zip
	$(call log_message,"Unpacking S. pyogenes cgMLST schema ...")
	cd $(SPYO_CGMLST_DIR)/alleles \
	&& unzip -DDq $$(basename $<) |& tee -a $(INSTALL_LOG) \
	&& echo $$(date "+%Y%m%d %H:%M:%S")": Done unpacking zip file: " $< > $@


# Prep Streptococcus cgmlst cgmlst.org schema
spyogenes_prep_cgmlst_schema: | $(SPYO_CGMLST_DIR)/alleles_rereffed/Streptococcus_pyogenes.trn

$(SPYO_CGMLST_DIR)/alleles_rereffed/Streptococcus_pyogenes.trn: $(SPYO_CGMLST_DIR)/alleles_rereffed

$(SPYO_CGMLST_DIR)/alleles_rereffed: $(PRODIGAL_TRAINING_DIR)/Streptococcus_pyogenes.trn | $(SPYO_CGMLST_DIR)/alleles/unpacking.done
	$(call log_message,"Prepping S. pyogenes cgMLST schema ... Warning: This takes a looong time. Put on some coffee!")
	cd $(SPYO_CGMLST_DIR) \
	&& echo "WARNING! Prepping cgMLST schema. This takes a looong time. Put on some coffee" \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie PrepExternalSchema \
		-g $(SPYO_CGMLST_DIR)/alleles \
		-o $(SPYO_CGMLST_DIR)/alleles_rereffed \
		--cpu 2 \
		--ptf $< \
	&& find $(SPYO_CGMLST_DIR)/alleles -type f ! -name 'unpacking.done' -delete |& tee -a $(INSTALL_LOG)
	

# -----------------------------
# Streptococcus
# -----------------------------

streptococcus_all: streptococcus_download_cgmlst_schema \
	streptococcus_unpack_cgmlst_schema \
	streptococcus_prep_cgmlst_schema


STREP_CGMLST_DIR := $(ASSETS_DIR)/cgmlst/streptococcus

# Download Streptococcus cgmlst cgmlst.org schema
streptococcus_download_cgmlst_schema: $(STREP_CGMLST_DIR)/alleles/index.html

$(STREP_CGMLST_DIR)/alleles/index.html:
	$(call log_message,"Downloading Streptococcus cgMLST schema ...")
	mkdir -p $(STREP_CGMLST_DIR)/alleles \
	&& cd $(STREP_CGMLST_DIR)/alleles \
	&& wget -r https://enterobase.warwick.ac.uk/schemes/Streptococcus.cgMLSTv1/ \
		-np \
		-nH \
		--cut-dirs 2 \
		--no-verbose \
		--no-check-certificate |& tee -a $(INSTALL_LOG)

streptococcus_unpack_cgmlst_schema: $(STREP_CGMLST_DIR)/alleles/unpacking.done

$(STREP_CGMLST_DIR)/alleles/unpacking.done: $(STREP_CGMLST_DIR)/alleles/index.html
	$(call log_message,"Unpacking Streptococcus cgMLST schema ...")
	cd $(STREP_CGMLST_DIR)/alleles \
	&& gunzip *.gz |& tee -a $(INSTALL_LOG) \
	&& echo $$(date "+%Y%m%d %H:%M:%S")": Done unpacking gz files: " $< > $@

# Prep Streptococcus cgmlst enterobase schema
streptococcus_prep_cgmlst_schema: $(STREP_CGMLST_DIR)/alleles_rereffed_summary_stats.tsv

$(STREP_CGMLST_DIR)/alleles_rereffed_summary_stats.tsv: $(STREP_CGMLST_DIR)/alleles_rereffed

$(STREP_CGMLST_DIR)/alleles_rereffed: | $(STREP_CGMLST_DIR)/alleles/index.html
	$(call log_message,"Prepping Streptococcus cgMLST schema ... Warning: This takes a looong time. Put on some coffee!")
	cd $(STREP_CGMLST_DIR) \
	&& echo "WARNING! Prepping cgMLST schema. This takes a looong time. Put on some coffee" \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/chewbbaca.sif \
		chewie PrepExternalSchema \
		-g $(STREP_CGMLST_DIR)/alleles \
		-o $(STREP_CGMLST_DIR)/alleles_rereffed \
		--cpu 2 \
	&& find $(STREP_CGMLST_DIR)/alleles -type f ! -name 'unpacking.done' -delete |& tee -a $(INSTALL_LOG)


# -----------------------------
# M. tuberculosis
# -----------------------------

MTUBE_GENOMES_DIR := $(ASSETS_DIR)/genomes/mycobacterium_tuberculosis
MTUBE_TBDB_DIR := $(ASSETS_DIR)/tbdb
MTUBE_TB_INFO_DIR := $(ASSETS_DIR)/tb_info
MTUBE_REFSEQ_ACC := GCF_000195955.2

mtuberculosis_all: mtuberculosis_download_reference \
	mtuberculosis_faidx_reference \
	mtuberculosis_bwaidx_reference \
	mtuberculosis_minimap2idx_reference \
	mtuberculosis_converged_who_fohm_tbdb \
	mtuberculosis_bgzip_bed \
	mtuberculosis_index_bed

mtuberculosis_download_reference: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta

$(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta:
	$(call log_message,"Downloading M. tuberculosis genome ...")
	mkdir -p $(MTUBE_GENOMES_DIR) \
	&& cd $(SCRIPT_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/jasentool.sif \
		jasentool download-ncbi \
		-i $(MTUBE_REFSEQ_ACC) \
		-o $(MTUBE_GENOMES_DIR) |& tee -a $(INSTALL_LOG)

mtuberculosis_faidx_reference: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta.fai

$(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta.fai: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta
	$(call log_message,"Indexing M. tuberculosis genome using samtools...")
	cd $(MTUBE_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/samtools.sif \
		samtools faidx $$(basename $<) |& tee -a $(INSTALL_LOG)

mtuberculosis_bwaidx_reference: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta.bwt

$(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta.bwt: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta
	$(call log_message,"Indexing M. tuberculosis genome using bwa...")
	cd $(MTUBE_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/bwakit.sif \
		bwa index $$(basename $<) |& tee -a $(INSTALL_LOG)

mtuberculosis_minimap2idx_reference: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).mmi

$(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).mmi: $(MTUBE_GENOMES_DIR)/$(MTUBE_REFSEQ_ACC).fasta
	$(call log_message,"Indexing M. tuberculosis genome using minimap2...")
	cd $(MTUBE_GENOMES_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/minimap2.sif \
		minimap2 -d $@ $< |& tee -a $(INSTALL_LOG)


mtuberculosis_converged_who_fohm_tbdb: $(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.variables.json

$(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.variables.json: download_tbdb $(MTUBE_TB_INFO_DIR)/csv/converged_who_fohm_tbdb.csv
	$(call log_message,"Creating WHO FoHM TBDB ...")
	cd $(MTUBE_TBDB_DIR) \
	&& cp $(MTUBE_TB_INFO_DIR)/csv/converged_who_fohm_tbdb.csv $(MTUBE_TBDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/tb-profiler.sif \
		tb-profiler create_db --prefix converged_who_fohm_tbdb --dir $(MTUBE_TBDB_DIR) \
		--match_ref $(MTUBE_GENOMES_DIR)/GCF_000195955.2.fasta --csv converged_who_fohm_tbdb.csv |& tee -a $(INSTALL_LOG)

mtuberculosis_bgzip_bed: $(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed.gz

$(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed.gz: $(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed
	$(call log_message,"Bgzipping converged WHO + FoHM + TBDB bed file ...")
	cd $(MTUBE_TBDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/htslib.sif bgzip $$(basename $<) -o converged_who_fohm_tbdb.bed.gz |& tee -a $(INSTALL_LOG)

mtuberculosis_index_bed: $(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed.gz.tbi

$(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed.gz.tbi: $(MTUBE_TBDB_DIR)/converged_who_fohm_tbdb.bed.gz
	$(call log_message,"Indexing converged WHO + FoHM + TBDB bgzipped bed file ...")
	cd $(MTUBE_TBDB_DIR) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/htslib.sif tabix -p bed $$(basename $<) |& tee -a $(INSTALL_LOG)

# -----------------------------
# Nontuberculous mycobacteria
# -----------------------------

NTM_DB_DIR := $(ASSETS_DIR)/ntm_db
NTM_DB_COMMIT := 9ea183c820dd5cdcd49e23ca2f14b9630dfb02fb

ntm_all: ntm_build_db

ntm_build_db: $(NTM_DB_DIR)/build.done

$(NTM_DB_DIR)/build.done:
	$(call log_message,"Building NTM-Profiler database from ntm-db commit $(NTM_DB_COMMIT) ...")
	mkdir -p $(ASSETS_DIR) \
	&& cd $(ASSETS_DIR) \
	&& rm -rf ntm-db \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/ntm-profiler.sif \
		ntm-profiler update_db --db_dir $(NTM_DB_DIR) --commit $(NTM_DB_COMMIT) \
	&& apptainer exec $(BIND_ARGS) $(CONTAINERS_DIR)/ntm-profiler.sif \
		bash -c 'set -e; for ref in $(NTM_DB_DIR)/*/genome.fasta; do samtools faidx $$ref; bwa index $$ref; done' \
	&& rm -rf ntm-db \
	&& echo $$(date "+%Y%m%d %H:%M:%S")": Done building NTM-Profiler database" > $@

# ==============================================================================
# Perform checks
# ==============================================================================
# TODO: Integrate with main installation rules?

# -----------------------------
# Check chewBBACA
# -----------------------------
check_chewbbaca:
	@cd $(SCRIPT_DIR) \
	&& saureus=$(SAUR_CGMLST_DIR)/alleles_rereffed \
	&& ecoli=$(ECOLI_CGMLST_DIR)/alleles_rereffed \
	&& klebsiella=$(KLEB_CGMLST_DIR)/alleles_rereffed \
	&& spyogenes=$(SPYO_CGMLST_DIR)/alleles_rereffed \
	&& streptococcus=$(STREP_CGMLST_DIR)/alleles_rereffed \
	&& if [[ -d "$$saureus" && -d "$$ecoli" && -d "$$klebsiella" && -d "$$spyogenes" && -d "$$streptococcus" ]]; then \
		echo "[✓] PASSED check for chewBBACA: Directories exist:" |& tee -a $(INSTALL_LOG) \
		&& echo "- $$saureus" |& tee -a $(INSTALL_LOG) \
		&& echo "- $$ecoli" |& tee -a $(INSTALL_LOG) \
		&& echo "- $$klebsiella" |& tee -a $(INSTALL_LOG) \
		&& echo "- $$spyogenes" |& tee -a $(INSTALL_LOG) \
		&& echo "- $$streptococcus" |& tee -a $(INSTALL_LOG); \
	else \
		echo "[!] FAILED check for chewBBACA: Some directories do not exist:"; \
		if [[ ! -d $$saureus ]]; then \
			echo "    Missing directory: $$saureus" |& tee -a $(INSTALL_LOG);  \
		fi; \
		if [[ ! -d $$ecoli ]]; then \
			echo "    Missing directory: $$ecoli" |& tee -a $(INSTALL_LOG);  \
		fi; \
		if [[ ! -d $$klebsiella ]]; then \
			echo "    Missing directory: $$klebsiella" |& tee -a $(INSTALL_LOG);  \
			echo "    The Klebsiella cgMLST schema is not part of make install. Run the klebsiella_download_cgmlst_schema and klebsiella_prep_cgmlst_schema targets manually with BIGSdb Pasteur credentials (see docs/source/install.md)" |& tee -a $(INSTALL_LOG);  \
		fi; \
		if [[ ! -d $$spyogenes ]]; then \
			echo "    Missing directory: $$spyogenes" |& tee -a $(INSTALL_LOG);  \
		fi; \
		if [[ ! -d $$streptococcus ]]; then \
			echo "    Missing directory: $$streptococcus" |& tee -a $(INSTALL_LOG);  \
		fi; \
		echo "    Please report this in an issue on the JASEN repo: https://github.com/genomic-medicine-sweden/JASEN/issues" |& tee -a $(INSTALL_LOG); \
	fi

# -----------------------------
# Check BWA
# -----------------------------
check_bwa:
	@cd $(SCRIPT_DIR) \
	&& ref=$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta; \
		refamb=$${ref}.amb; \
		refann=$${ref}.ann; \
		refbwt=$${ref}.bwt; \
		refpac=$${ref}.pac; \
		refsa=$${ref}.sa \
	&& if [[ -f $$ref \
		&& -f $${refamb} \
		&& -f $${refann} \
		&& -f $${refbwt} \
		&& -f $${refpac} \
		&& -f $${refsa} \
	]]; then \
		echo "[✓] PASSED check for bwa: Indexes exist in $(SAUR_GENOMES_DIR)" |& tee -a $(INSTALL_LOG); \
	else \
		echo "[!] FAILED check for bwa: Indexes do not exist in $(SAUR_GENOMES_DIR)" |& tee -a $(INSTALL_LOG); \
	fi

check_minimap2:
	@cd $(SCRIPT_DIR) \
	&& ref=$(SAUR_GENOMES_DIR)/$(SAUR_REFSEQ_ACC).fasta; \
		refmmi=$${ref}.mmi \
	&& if [[ -f $$ref \
		&& -f $${refmmi} \
	]]; then \
		echo "[✓] PASSED check for minimap2: Indexes exist in $(SAUR_GENOMES_DIR)" |& tee -a $(INSTALL_LOG); \
	else \
		echo "[!] FAILED check for minimap2: Indexes do not exist in $(SAUR_GENOMES_DIR)" |& tee -a $(INSTALL_LOG); \
	fi

# -----------------------------
# Check BlastDB
# -----------------------------
MLST_BLAST_DIR := $(ASSETS_DIR)/mlstdb/blast
check_blastdb:
	@cd $(SCRIPT_DIR) \
	&& mlst=$(MLST_BLAST_DIR)/mlst.fa; \
	 mlstndb=$${mlst}.ndb; \
	 mlstnhd=$${mlst}.nhd; \
	 mlstnhi=$${mlst}.nhi; \
	 mlstnhr=$${mlst}.nhr; \
	 mlstnin=$${mlst}.nin; \
	 mlstnog=$${mlst}.nog; \
	 mlstnos=$${mlst}.nos; \
	 mlstnot=$${mlst}.not; \
	 mlstnsq=$${mlst}.nsq; \
	 mlstntf=$${mlst}.ntf; \
	 mlstnto=$${mlst}.nto \
	&& if [[ -f $${mlst} \
		&& -f $${mlstndb} \
		&& -f $${mlstnhd} \
		&& -f $${mlstnhi} \
		&& -f $${mlstnhr} \
		&& -f $${mlstnin} \
		&& -f $${mlstnog} \
		&& -f $${mlstnos} \
		&& -f $${mlstnot} \
		&& -f $${mlstnsq} \
		&& -f $${mlstntf} \
		&& -f $${mlstnto} \
	]]; then \
		echo "[✓] PASSED check for blast: Indexes exist in $(MLST_BLAST_DIR)" |& tee -a $(INSTALL_LOG); \
	else \
		echo "[!] FAILED check for blast: Indexes do not exist in $(MLST_BLAST_DIR)" |& tee -a $(INSTALL_LOG); \
		echo "    The MLST database is not part of make install. Run the setup_*_mlstdb_token and update_*_mlstdb targets manually with PubMLST/Pasteur credentials (see docs/source/install.md)" |& tee -a $(INSTALL_LOG); \
	fi
