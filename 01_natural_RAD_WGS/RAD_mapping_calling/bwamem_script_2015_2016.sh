#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=20gb
#SBATCH --account=<account>
#SBATCH --error=data/radseq_data/processed_data_ref_genome_feb2025/logs/bwamem_published%j.err
#SBATCH --output=data/radseq_data/processed_data_ref_genome_feb2025/logs/bwamem_published%J.out
#SBATCH --array=1-134  # 147 samples in demultiplexed directory


module purge  # Unloads all loaded modules to avoid conflicts
module load bio/SAMtools/1.18-GCC-12.3.0
module load bio/BWA/0.7.18-GCCcore-12.3.0



# Define paths
input_dir="data/radseq_data/rawdata/published_2015_2016"
output_dir="data/radseq_data/processed_data_ref_genome_feb2025"
reference_genome="data/ref_genomes/new_version_feb_2025/An_pseudochrom_invert_Ch1-8.fasta"

# Load sample names
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" data/radseq_data/rawdata/published_2015_2016/sample_list_published_2015_2016.txt)

# Define input FASTQ files
fq1=${input_dir}/${sample}.1.fq
fq2=${input_dir}/${sample}.2.fq

# Define output BAM file
bam=${output_dir}/${sample}.bam

# Run BWA-MEM alignment and sorting
bwa mem -t 6 $reference_genome $fq1 $fq2 | \
samtools view -b -h | \
samtools sort -o $bam
