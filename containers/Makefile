# N.B: See the Makefile in the main JASEN directory for a brief explanation of
# the Makefile syntax(!)
# ==============================================================================
# Various definitions
# ==============================================================================
# Make sure bash is used as shell, for consistency and to make some more
# advanced scripting possible than with /bin/sh
SHELL := /bin/bash

# Where the .sif symlinks and their .img files are written. Defaults to this
# directory, so running make from here behaves as before. Override with:
#
#   make all CONTAINERS_DIR=/fast/containers
SRC_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
CONTAINERS_DIR ?= $(SRC_DIR)
override CONTAINERS_DIR := $(abspath $(CONTAINERS_DIR))
INSTALL_LOG := $(CONTAINERS_DIR)/.install.log

all: \
	build_local_containers \
	download_remote_containers

# These are containers that will be built locally using the definition files in
# the current folder
local_containers := clair3.sif \
					gambitcore.sif \
					jasentool.sif \
					medaka.sif

# These containers will be downloaded remotely
remote_containers := ncbi-amrfinderplus.sif \
					bactopia-py.sif \
					blast.sif \
					bracken.sif \
					bwakit.sif \
					chewbbaca.sif \
					emmtyper.sif \
					fastqc.sif \
					filtlong.sif \
					flye.sif \
					freebayes.sif \
					hostile.sif \
					htslib.sif \
					kleborate.sif \
					kraken2.sif \
					minimap2.sif \
					mlst.sif \
					mykrobe.sif \
					nanoplot.sif \
					ntm-profiler.sif \
					perl-json.sif \
					plasmidfinder.sif \
					prodigal.sif \
					quast.sif \
					resfinder.sif \
					samtools.sif \
					sccmec.sif \
					seqtk.sif \
					serotypefinder.sif \
					shigatyper.sif \
					ska2.sif \
					skesa.sif \
					snippy.sif \
					sourmash.sif \
					spades.sif \
					spatyper.sif \
					tb-profiler.sif \
					trimmomatic.sif \
					virulencefinder.sif

# The same containers as absolute paths, which is what the rules below build.
local_container_sifs := $(addprefix $(CONTAINERS_DIR)/,$(local_containers))
remote_container_sifs := $(addprefix $(CONTAINERS_DIR)/,$(remote_containers))

# URLs to Docker containers
DOCKER_clair3 := docker://hkubal/clair3:v2.0.0
DOCKER_gambitcore := docker://clinicalgenomicslund/gambitcore:0.0.2
DOCKER_jasentool := docker://clinicalgenomicslund/jasentool:1.3.0
DOCKER_medaka := docker://ontresearch/medaka:shacf8338462607b17b1d68dbce212cb93daea50bad
# URLs to remote containers
URL_ncbi-amrfinderplus := https://depot.galaxyproject.org/singularity/ncbi-amrfinderplus:4.2.7--hf69ffd2_0
URL_bactopia-py := https://depot.galaxyproject.org/singularity/bactopia-py:1.6.1--pyhdfd78af_0
URL_blast := https://depot.galaxyproject.org/singularity/blast:2.14.0--hf3cf87c_0
URL_bracken := https://depot.galaxyproject.org/singularity/bracken:2.8--py39hc16433a_0
URL_bwakit := https://depot.galaxyproject.org/singularity/bwakit:0.7.17.dev1--hdfd78af_1
URL_chewbbaca := https://depot.galaxyproject.org/singularity/chewbbaca:3.5.4--pyh106432d_0
URL_emmtyper := https://depot.galaxyproject.org/singularity/emmtyper:0.2.0--py_0
URL_fastqc := https://depot.galaxyproject.org/singularity/fastqc:0.12.1--hdfd78af_0
URL_filtlong := https://depot.galaxyproject.org/singularity/filtlong:0.3.1--h077b44d_0
URL_flye := https://depot.galaxyproject.org/singularity/flye:2.9.6--py39h475c85d_0
URL_freebayes := https://depot.galaxyproject.org/singularity/freebayes:1.3.6--hbfe0e7f_2
URL_hostile := https://depot.galaxyproject.org/singularity/hostile:2.0.0--pyhdfd78af_0
URL_htslib := https://depot.galaxyproject.org/singularity/htslib:1.21--h566b1c6_1
URL_kleborate := https://depot.galaxyproject.org/singularity/kleborate:3.2.4--pyhdfd78af_0
URL_kraken2 := https://depot.galaxyproject.org/singularity/mulled-v2-f8c4015c836dd3ce5c118cfed97ec8259bab9e9d:41404a18634d1ec6fe2a8a0dc54df6925d57fdbf-0
URL_minimap2 := https://depot.galaxyproject.org/singularity/minimap2:2.30--h577a1d6_0
URL_mlst := https://depot.galaxyproject.org/singularity/mlst:2.23.0--hdfd78af_1
URL_mykrobe := https://depot.galaxyproject.org/singularity/mykrobe:0.12.2--py39h70e0db4_0
URL_nanoplot := https://depot.galaxyproject.org/singularity/nanoplot:1.46.2--pyhdfd78af_0
URL_ntm-profiler := https://depot.galaxyproject.org/singularity/ntm-profiler:0.8.2--pyhdfd78af_0
URL_perl-json := https://depot.galaxyproject.org/singularity/perl-json:4.10--pl5321hdfd78af_0
URL_plasmidfinder := https://depot.galaxyproject.org/singularity/plasmidfinder:2.1.6--py314hdfd78af_2
URL_prodigal := https://depot.galaxyproject.org/singularity/prodigal:2.6.3--h7b50bb2_10
URL_quast := https://depot.galaxyproject.org/singularity/quast:5.2.0--py310pl5321hc8f18ef_2
URL_resfinder := https://depot.galaxyproject.org/singularity/resfinder:4.7.2--pyhdfd78af_0
URL_samtools := https://depot.galaxyproject.org/singularity/samtools:1.17--h00cdaf9_0
URL_sccmec := https://depot.galaxyproject.org/singularity/sccmec:1.2.0--hdfd78af_0
URL_seqtk := https://depot.galaxyproject.org/singularity/seqtk:1.4--he4a0461_2
URL_serotypefinder := https://depot.galaxyproject.org/singularity/serotypefinder:2.0.2--py312hdfd78af_1
URL_shigatyper := https://depot.galaxyproject.org/singularity/shigatyper:2.0.5--pyhdfd78af_0
URL_ska2 := https://depot.galaxyproject.org/singularity/ska2:0.3.10--h4349ce8_0
URL_skesa := https://depot.galaxyproject.org/singularity/skesa:2.5.1--hdcf5f25_0
URL_snippy := https://depot.galaxyproject.org/singularity/snippy:4.6.0--hdfd78af_2
URL_sourmash := https://depot.galaxyproject.org/singularity/sourmash:4.8.2--hdfd78af_0
URL_spades := https://depot.galaxyproject.org/singularity/spades:3.15.5--h95f258a_1
URL_spatyper := https://depot.galaxyproject.org/singularity/spatyper:0.3.3--pyhdfd78af_3
URL_tb-profiler := https://depot.galaxyproject.org/singularity/tb-profiler:6.3.0--pyhdfd78af_0
URL_trimmomatic := https://depot.galaxyproject.org/singularity/trimmomatic:0.40--hdfd78af_0
URL_virulencefinder := https://depot.galaxyproject.org/singularity/virulencefinder:3.2.0--pyhdfd78af_0

define log_message
	@echo "--------------------------------------------------------------------------------" | tee -a $(INSTALL_LOG);
	@echo "$$(date "+%Y-%m-%d %H:%M:%S"): $1" | tee -a $(INSTALL_LOG);
	@echo "--------------------------------------------------------------------------------" | tee -a $(INSTALL_LOG);
endef

# ==============================================================================
# Main rules
# ==============================================================================

print_local_containers:
	@for def in $(local_containers); do echo $$def; done

print_remote_containers:
	@for cont in $(remote_containers); do echo $$cont; done


# ----------------------------------------------------------------
# Download containers stored remotely
# ----------------------------------------------------------------
download_remote_containers: $(remote_container_sifs)

$(remote_container_sifs):
	$(call log_message,"Downloading remote container $(notdir $@) ...")
	$(eval tool := $(basename $(notdir $@)))
	$(eval container_url := ${URL_${tool}})
	$(eval sanitized_url := $(shell echo ${container_url} | sed -e 's/%3A/:/g'))
	@mkdir -p $(CONTAINERS_DIR) \
	&& cd $(CONTAINERS_DIR) \
	&& output_file=$$(echo ${sanitized_url} | sed -e 's#https://##' -e 's#/#-#g' -e 's#:#-#g').img \
	&& wget -O $${output_file} ${sanitized_url} --no-check-certificate \
	&& ln -sf $${output_file} $(notdir $@)


# ----------------------------------------------------------------
# Build some containers locally (which are not available remotely)
# ----------------------------------------------------------------
build_local_containers: $(local_container_sifs)

$(local_container_sifs): | $(INSTALL_LOG)
	$(call log_message,"Building local container $(notdir $@) ...")
	$(eval tool := $(basename $(notdir $@)))
	$(eval container_url := ${DOCKER_${tool}})
	@chmod o+w $(INSTALL_LOG) \
	&& cd $(CONTAINERS_DIR) \
	&& output_file=$$(echo ${container_url} | sed -e 's#docker://##' -e 's#/#-#g' -e 's#:#-#g').img \
	&& apptainer build --force $${output_file} ${container_url} \
	&& ln -sf $${output_file} $(notdir $@)

# chmod above runs before log_message has necessarily created the log, so that
# a later unprivileged make can still append to a log written under sudo.
$(INSTALL_LOG):
	@mkdir -p $(dir $@) && touch $@
