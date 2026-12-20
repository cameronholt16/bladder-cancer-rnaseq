#download and index a reference genome

include scripts/cams_first_toolbox/reference_paths.mk

#What to download from NCBI.
REFERENCE_INCLUDE = gff3,genome

usage:
	@echo "reference_genome.mk: Download, subset, and index a reference genome."
	@echo "#"
	@echo "arguments:"
	@echo "REFERENCE_GENOME_READABLE_NAME: Reference name from config.mk. Default is $(REFERENCE_GENOME_READABLE_NAME)."
	@echo "REFERENCE_GENOME_FASTA: Input FASTA. Default is $(REFERENCE_GENOME_FASTA)."
	@echo "GCF: NCBI assembly accession for download_ncbi."
	@echo "REFERENCE_INCLUDE: NCBI files to download. Default is $(REFERENCE_INCLUDE)."
	@echo "GENCODE_RELEASE and GENCODE_GENOME: GENCODE download settings from config.mk."
	@echo "START_SMALL: Use the subset FASTA for STAR when true. Default is $(START_SMALL)."
	@echo "GENOME_SUBREGION_FOR_SMALL_START: Contig or region to extract with get_genome_subregion."
	@echo "#"
	@echo "targets:"
	@echo "download_ncbi: Downloads and tests the NCBI ZIP archive."
	@echo "extract_ncbi: Extracts the dataset and links the reference files."
	@echo "download_gencode: Downloads and tests the GENCODE gzip files."
	@echo "extract_gencode: Decompresses the FASTA and GTF into $(REFERENCE_DIR)."
	@echo "get_genome_subregion: Extracts a region from the input FASTA to $(SUBSET_FASTA)."
	@echo "bowtie2_index: Indexes the reference genome using Bowtie2."
	@echo "star_index: Indexes the full or subset reference with STAR. Full build untested due to insufficient RAM."
	@echo "hisat2_index: Indexes the reference genome using HISAT2."
	@echo "samtools_index_fai: Creates a FASTA index with samtools faidx."
	@echo "clean: Removes the reference indexes."
	@echo "#"

SOURCE_DIR = $(REFERENCE_DIR)/source
NCBI_DATA_DIR = $(SOURCE_DIR)/ncbi_dataset/data/$(GCF)
GENCODE_URL = https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_$(GENCODE_RELEASE)
GENCODE_FASTA_GZ = $(GENCODE_GENOME).genome.fa.gz
GENCODE_GTF_GZ = gencode.v$(GENCODE_RELEASE).annotation.gtf.gz
WGET_OPTIONS = --tries=10 --retry-connrefused --waitretry=5 --timeout=30

.PHONY: download_ncbi extract_ncbi download_gencode extract_gencode

# Give each provider, assembly, release and choice of annotations its own
# REFERENCE_GENOME_READABLE_NAME. Run download before extract.
# Each recipe uses one shell. set -e stops it on failure, and the EXIT trap
# removes its private staging directory. Each mv publishes one complete file.
# Keeping the temporary directory beside the outputs avoids cross-device copies.

download_ncbi:
	@echo "Downloading $(GCF) from NCBI with include options $(REFERENCE_INCLUDE)"
	mkdir -p "$(SOURCE_DIR)"
	@set -eu; \
	tmp=$$(mktemp -d "$(SOURCE_DIR)/.download.XXXXXXXX"); \
	trap 'rm -rf -- "$$tmp"' EXIT; \
	datasets download genome accession "$(GCF)" \
		--include "$(REFERENCE_INCLUDE)" --filename "$$tmp/dataset.zip"; \
	unzip -tq "$$tmp/dataset.zip"; \
	mv -fT "$$tmp/dataset.zip" "$(SOURCE_DIR)/dataset.zip"
	@echo "Download complete. Run extract_ncbi to unpack the dataset."

# Bash arrays check the FASTA match. globstar walks the entire dataset,
# including its metadata. Never unzip in place under an existing symlink.
extract_ncbi: SHELL := /bin/bash
extract_ncbi:
	@echo "Extracting the NCBI dataset for $(GCF)"
	@set -eu; \
	tmp=$$(mktemp -d "$(SOURCE_DIR)/.extract.XXXXXXXX"); \
	trap 'rm -rf -- "$$tmp"' EXIT; \
	unzip -q "$(SOURCE_DIR)/dataset.zip" -d "$$tmp"; \
	data="$$tmp/ncbi_dataset/data/$(GCF)"; \
	shopt -s nullglob globstar dotglob; \
	fasta=("$$data/"*_genomic.fna); \
	if [[ $${#fasta[@]} != 1 || ! -s "$${fasta[0]}" ]]; then \
		echo "Expected one non-empty genomic FASTA in $$data" >&2; exit 1; \
	fi; \
	if [[ ",$(REFERENCE_INCLUDE)," == *,gff3,* && ! -s "$$data/genomic.gff" ]]; then \
		echo "Missing or empty GFF3 annotation for $(GCF)" >&2; exit 1; \
	fi; \
	if [[ ",$(REFERENCE_INCLUDE)," == *,gtf,* && ! -s "$$data/genomic.gtf" ]]; then \
		echo "Missing or empty GTF annotation for $(GCF)" >&2; exit 1; \
	fi; \
	for file in "$$tmp"/**/*; do \
		[[ -f "$$file" ]] || continue; \
		dest="$(SOURCE_DIR)/$${file#"$$tmp"/}"; \
		mkdir -p "$${dest%/*}"; \
		mv -fT "$$file" "$$dest"; \
	done; \
	ln -srfT "$(NCBI_DATA_DIR)/$${fasta[0]##*/}" "$(REFERENCE_GENOME_FASTA)"; \
	if [[ ",$(REFERENCE_INCLUDE)," == *,gff3,* ]]; then \
		ln -srfT "$(NCBI_DATA_DIR)/genomic.gff" "$(REFERENCE_GFF3)"; \
	fi; \
	if [[ ",$(REFERENCE_INCLUDE)," == *,gtf,* ]]; then \
		ln -srfT "$(NCBI_DATA_DIR)/genomic.gtf" "$(REFERENCE_GTF)"; \
	fi
	@echo "NCBI extraction complete."

download_gencode:
	@echo "Downloading GENCODE release $(GENCODE_RELEASE) for $(GENCODE_GENOME)"
	mkdir -p "$(SOURCE_DIR)"
	@set -eu; \
	tmp=$$(mktemp -d "$(SOURCE_DIR)/.download.XXXXXXXX"); \
	trap 'rm -rf -- "$$tmp"' EXIT; \
	wget $(WGET_OPTIONS) -O "$$tmp/fasta.gz" "$(GENCODE_URL)/$(GENCODE_FASTA_GZ)"; \
	wget $(WGET_OPTIONS) -O "$$tmp/gtf.gz" "$(GENCODE_URL)/$(GENCODE_GTF_GZ)"; \
	gzip -t "$$tmp/fasta.gz" "$$tmp/gtf.gz"; \
	mv -fT "$$tmp/fasta.gz" "$(SOURCE_DIR)/$(GENCODE_FASTA_GZ)"; \
	mv -fT "$$tmp/gtf.gz" "$(SOURCE_DIR)/$(GENCODE_GTF_GZ)"
	@echo "Download complete. Run extract_gencode to decompress both files."

extract_gencode:
	@echo "Extracting GENCODE release $(GENCODE_RELEASE)"
	@set -eu; \
	tmp=$$(mktemp -d "$(REFERENCE_DIR)/.extract.XXXXXXXX"); \
	trap 'rm -rf -- "$$tmp"' EXIT; \
	gunzip -c "$(SOURCE_DIR)/$(GENCODE_FASTA_GZ)" > "$$tmp/genome.fa"; \
	gunzip -c "$(SOURCE_DIR)/$(GENCODE_GTF_GZ)" > "$$tmp/annotation.gtf"; \
	test -s "$$tmp/genome.fa"; \
	test -s "$$tmp/annotation.gtf"; \
	mv -fT "$$tmp/genome.fa" "$(REFERENCE_GENOME_FASTA)"; \
	mv -fT "$$tmp/annotation.gtf" "$(REFERENCE_GTF)"
	@echo "GENCODE extraction complete."


bowtie2_index:
	@echo "Indexing the genome..."
	mkdir -p "$(dir $(BOWTIE2_INDEX))"
	bowtie2-build $(REFERENCE_GENOME_FASTA) "$(BOWTIE2_INDEX)"
	@echo "Indexing complete. Bowtie2 index prefix: $(BOWTIE2_INDEX)."

NUMBER_OF_THREADS ?= 1

ifeq ($(START_SMALL),true)
STAR_FASTA = $(SUBSET_FASTA)
STAR_SA_INDEX_NBASES = 11
STAR_GTF_OPTION =
else
STAR_FASTA = $(REFERENCE_GENOME_FASTA)
STAR_SA_INDEX_NBASES = 14
STAR_GTF_OPTION = --sjdbGTFfile "$(REFERENCE_GTF)"
endif

star_index:
	@echo "Indexing the genome with STAR..."
	mkdir -p "$(STAR_INDEX_DIR)"
	STAR --runMode genomeGenerate \
		--runThreadN $(NUMBER_OF_THREADS) \
		--genomeDir "$(STAR_INDEX_DIR)" \
		--genomeFastaFiles "$(STAR_FASTA)" \
		--genomeSAindexNbases $(STAR_SA_INDEX_NBASES) \
		$(STAR_GTF_OPTION) \
		--outFileNamePrefix "$(STAR_INDEX_DIR)/build."
	@echo "Indexing complete. STAR index files generated in $(STAR_INDEX_DIR)."

hisat2_index:
	@echo "Indexing the genome with HISAT2..."
	mkdir -p "$(REFERENCE_DIR)/indices/hisat2"
	hisat2-build $(REFERENCE_GENOME_FASTA) "$(REFERENCE_DIR)/indices/hisat2/genome"
	@echo "Indexing complete. HISAT2 index files generated in $(REFERENCE_DIR)/indices/hisat2."

#Apparently I need to index the reference genome in yet another way for bedtools to work, so I need to generate a .fai file
samtools_index_fai:
	@echo "Indexing reference genome for bedtools..."
	samtools faidx $(REFERENCE_GENOME_FASTA)
	@echo "Reference genome indexed for bedtools: $(REFERENCE_GENOME_FAI)."

get_genome_subregion:
	mkdir -p "$(dir $(SUBSET_FASTA))"
	samtools faidx $(REFERENCE_GENOME_FASTA) "$(GENOME_SUBREGION_FOR_SMALL_START)" > "$(SUBSET_FASTA)"

clean:
	@echo "Cleaning up reference indexes..."
	rm -r "$(REFERENCE_DIR)/indices"
	@echo "Cleanup complete."

