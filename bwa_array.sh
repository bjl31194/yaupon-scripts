#!/bin/bash
#SBATCH --job-name=bwa_ivo_array_hap2
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64gb
#SBATCH --time=7-00:00:00
#SBATCH --array=1-480
#SBATCH --mail-type=END,FAIL
#SBATCH --output=/scratch/bjl31194/logs/%x_%j.out
#SBATCH --error=/scratch/bjl31194/logs/%x_%j.error

name=$(awk "NR==${SLURM_ARRAY_TASK_ID}" /scratch/bjl31194/yaupon/wgs/plates1-5/read_array.txt)

# command for making read array file:
# ls -1 | sed 's/_L006_R.*//' | uniq > read_array.txt

OUTDIR="/scratch/bjl31194/yaupon/wgs/plates1-5/align_hap2"
if [ ! -d $OUTDIR ]
then
    mkdir -p $OUTDIR
fi
cd $OUTDIR

# name of assembly file (using haplotype 2)
assembly='/scratch/bjl31194/yaupon/references/Ilex_vomitoria_var_GA_F_4_HAP2_V1_release/Ilex_vomitoria_var_GA_F_4/sequences/Ilex_vomitoria_var_GA_F_4.HAP2.mainGenome.fasta'

# if using haplotype 1
#assembly='/scratch/bjl31194/yaupon/references/Ilex_vomitoria_var_GA_F_4_HAP1_V1_release/Ilex_vomitoria_var_GA_F_4/sequences/I_vomitoria_GA_F4_HAP1.fa'

# paths to reads
R1='/scratch/bjl31194/yaupon/wgs/plates1-5/trimmed_reads/'${name}'_R1_trimmed.fastq.gz'
R2='/scratch/bjl31194/yaupon/wgs/plates1-5/trimmed_reads/'${name}'_R2_trimmed.fastq.gz'

# load samtools and bwa
ml SAMtools/1.16.1-GCC-11.3.0
ml BWA/0.7.17-GCCcore-11.3.0


​# map reads to new indexed reference 
bwa mem -t 32 $assembly $R1 $R2 | samtools view -@ 32 -O BAM | samtools sort -@ 32 -O BAM -o $name.Ivo.sorted.bam 

# index bam
samtools index $name.Ivo.sorted.bam

# ( for i in $OUTDIR/*.bam ; do samtools flagstat $i | awk -F "[(|%]" 'NR == 7 {print $2}' ; done) > mapping_percentages.txt

# while read old new; do
#   for bam in "$old"; do
#     new_name=$new
#     echo mv "$bam" "${bam%/*}/$new_name"  # add echo before mv to test
#   done
# done <name-change.txt

