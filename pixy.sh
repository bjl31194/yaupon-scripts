#!/bin/bash
#SBATCH --job-name=test_pixy
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=20gb
#SBATCH --time=1-00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --output=/scratch/bjl31194/logs/%x_%j.out
#SBATCH --error=/scratch/bjl31194/logs/%x_%j.error

# name=$(awk "NR==${SLURM_ARRAY_TASK_ID}" /scratch/bjl31194/yaupon/wgs/plate1/read_array.txt)

# command for making read array file:
# ls -1 | sed 's/_L006_R.*//' | uniq > read_array.txt

# set parameters
DATADIR="/scratch/bjl31194/yaupon/wgs/plates1-5/vcfnew"

VCF="/scratch/bjl31194/yaupon/wgs/plates1-5/vcfnew/Ivom1-5_names_nofilter.vcf.gz"

PREFIX="Ilex1-5"

SUBSET="Ivom_wild"

STRUCT_IN="/scratch/bjl31194/yaupon/wgs/plates1-5/vcfnew/structure/Ivom1-5_forStructure.recode.strct_in"

OUTDIR="/scratch/bjl31194/yaupon/wgs/plates1-5/vcfnew/"

if [ ! -d $OUTDIR ]
then
    mkdir -p $OUTDIR
fi

# load modules
ml pixy/2.0.0.beta13
ml tabix/0.2.6-GCCcore-13.3.0
#ml PLINK/2.0.0-a.6.20-gfbf-2024a
#ml ADMIXTURE/1.3.0
#ml Beagle/5.4.22Jul22.46e-Java-11
ml BCFtools/1.21-GCC-13.3.0

# move to the proper directory
cd $DATADIR

## BEFORE STARTING: 
# make sure you have a filtered VCF that includes invariant sites
# make sure it has been indexed and bgzipped
# create the popfile (tab delimited file with individuals on first col and pop names on second)

## index VCF if needed
#bcftools index Ilex_names_filtered_1.vcf.gz

## run pixy
pixy --stats pi fst dxy watterson_theta tajima_d \
--vcf Ilex_names_filtered_1.vcf.gz \
--populations pixy_popfile.txt \
--window_size 5000 \
--n_cores 8 \
--output_folder /scratch/bjl31194/yaupon/wgs/plates1-5/vcfnew/pixy
