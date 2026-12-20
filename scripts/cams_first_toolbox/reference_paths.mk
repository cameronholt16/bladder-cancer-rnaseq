#ai gen'd, not checked

include config.mk

REFERENCE_ROOT = data/reference_genome

REFERENCE_DIR = $(REFERENCE_ROOT)/$(REFERENCE_GENOME_READABLE_NAME)

REFERENCE_GENOME_FASTA = $(REFERENCE_DIR)/genome.fa

SUBSET_FASTA = $(REFERENCE_DIR)/subset.fa

REFERENCE_GENOME_FAI = $(REFERENCE_GENOME_FASTA).fai

REFERENCE_GTF = $(REFERENCE_DIR)/annotation.gtf

REFERENCE_GFF3 = $(REFERENCE_DIR)/annotation.gff3

STAR_INDEX = $(REFERENCE_DIR)/indices/star

ifeq ($(START_SMALL),true)
STAR_INDEX_DIR = $(STAR_INDEX)_subset
else
STAR_INDEX_DIR = $(STAR_INDEX)
endif

BOWTIE2_INDEX = $(REFERENCE_DIR)/indices/bowtie2/genome