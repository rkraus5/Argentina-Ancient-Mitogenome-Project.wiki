Welcome to the Argentina-Ancient-Mitogenome-Project wiki!

This wiki describes the bioinformatic pipeline for analyzing ancient human mitogenomes. Steps include quality control, trimming raw reads, aligning reads to the revised Cambridge Reference Sequence, removing duplicate reads and filtering aligned reads, merging paired-end data, calculating mitogenome coverage, calling and filtering variants, determining mtDNA haplogroup, assessing post-mortem damage profiles, and estimating modern mtDNA contamination rates. 

Each of the following computational steps was performed on the University of Tennessee's ISAAC Next Generation high performance computing cluster. 

Location of raw data and analysis steps:
```
/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002
```

# 1. Quality Control with `FastQC`
This step uses `FastQC` to check the quality of raw sequencing reads.

Unzip all of the `fastq.gz` files:
```
gunzip *gz
```
Create a new directory for the `fastqc` analysis and symbolically link all of the raw data:
```
mkdir 1_fastqc
cd 1_fastqc
ln -s ../raw_data/*.fastq .
```
Write a script named `fastqc.sh` for running the `fastqc` program:
```
#!/bin/bash
#SBATCH -J fastqc
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 00:30:00

module load fastqc

fastqc *.fastq
```
Run the script with `sbatch fastqc.sh`.

In a local terminal, copy the resulting `.html` files to your personal computer for inspection:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/1_fastqc/\*html .
```

# 2. Trimming with `AdapterRemoval v2`
This step uses `AdapterRemoval v2` to trim adapters, ultra-short fragments (<30 bp), and low-quality bases (Q<30).

Create a new directory and symbolically link all of the raw data:
```
mkdir 2_adapterremoval
cd 2_adapterremoval
ln -s ../raw_data/*.fastq .
```
Create a conda environment for `AdapterRemoval v2` and install the program:
```
conda create -n adapterremoval bioconda::adapterremoval
```
Create a file with a list of sample names (one per line) called `samples.txt`. 

Write a script named `adapterremoval.sh` for running the trimming step:
```
#!/bin/bash
#SBATCH -J adapterremoval
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate adapterremoval

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples.txt)

AdapterRemoval \
--file1 ${SAMPLE}_R1_001.fastq \
--file2 ${SAMPLE}_R2_001.fastq \
--adapter1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
--adapter2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
--trimqualities \
--minquality 30 \
--minlength 30 \
--output1 ${SAMPLE}_trimmed_R1.fastq \
--output2 ${SAMPLE}_trimmed_R2.fastq \
--singleton ${SAMPLE}_singleton.fastq
```
Run the script with `sbatch adapterremoval.sh`.

Afterwards, re-run `FastQC` on the trimmed `.fastq` files to check the quality and see how many sequences were removed.

# 3. Alignment to the Revised Cambridge Reference Sequence with `bwa`
This step uses `bwa mem` to align the trimmed forward and reverse reads to the Revised Cambridge Reference Sequence.

Create a new directory and symbolically link all of the trimmed `.fastq` files (R1 and R2):
```
mkdir 3_bwa
cd 3_bwa
ln -s ../2_adapterremoval/*trimmed*.fastq .
```
Download the reference genome from NCBI using their Entrez Direct tool:
```
conda create -n entrezdirect bioconda::entrez-direct
conda active entrezdirect
efetch -db nucleotide -id NC_012920.1 -format fasta > rCRS.fasta
conda deactivate
```
Create a conda environment for `bwa` and install the program:
```
conda create -n bwa bioconda::bwa
```
Index the reference genome:
```
#!/bin/bash
#SBATCH -J bwaindex
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00

eval "$(conda shell.bash hook)"
conda activate bwa

bwa index rCRS.fasta
```
Run this with `sbatch bwaindex.sh`.

Now we can run `bwa`! Create a script named `bwa_align.sh`:
```
#!/bin/bash
#SBATCH -J bwa_align
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate bwa
module load samtools

OUTDIR=aligned

mkdir -p ${OUTDIR}

SAMPLE="S${SLURM_ARRAY_TASK_ID}"

R1=${SAMPLE}_trimmed_R1.fastq
R2=${SAMPLE}_trimmed_R2.fastq

BAM=${OUTDIR}/${SAMPLE}.bam

bwa mem -t 8 \
rCRS.fasta \
${R1} \
${R2} \
| samtools sort -@ 8 -m 16G \
-o ${BAM}
```
Run the script with `sbatch bwa_align.sh`.

Change into the new `aligned` directory where your BAM files are stored. Now, we can extract stats from the BAM files using `samtools flagstat` and redirect that output to a new file. Create a script named `bam_stats.sh`:
```
#!/bin/bash
#SBATCH -J bam_stats
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00

module load samtools

for file in *bam
do
samtools flagstat $file > $file.stats
done
```
Run the script with `sbatch bam_stats.sh`.

Finally, we need to add read group information to our alignment files with GATK's `AddOrReplaceReadGroups` tool. Write a base script named `add_read_groups.sh`:
```
#!/bin/bash
#SBATCH -J add_read_groups
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00

module load gatk

gatk \
AddOrReplaceReadGroups \
--INPUT S1.bam \
--OUTPUT S1.RG.bam \
--RGSM  S1 \
--RGLB NEBNext \
--RGPL ILLUMINA \
--RGPU VL00838.5.AAG73HLM5.1.ATCACG
```
Run this with `sbatch add_read_groups.sh`. Modify this script to include the correct read group information and run it separately for each sample. 

# 4. Deduplication, Quality Filtering, and Merging Paired-End Reads with `samtools`
This step will use various `samtools` commands to mark and remove duplicate reads, filter out unaligned reads and those with mapping qualities <30, and then merge paired-end data.

Move out of the `3_bwa` folder, create a new directory for this step, change into it, and symbolically link the `.RG.bam` files from the last step:
```
mkdir 4_DedupFilterMerge
cd 4_DedupFilterMerge
ln -s ../3_bwa/aligned/*.RG.bam .
```

Create a script named `dedup_filter_merge.sh` to process the BAM files using `samtools`:
```
#!/bin/bash
#SBATCH -J dedup_filter_merge
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=5
#SBATCH --mem 12G
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8
#SBATCH --error=dedup_filter_merge_%A_%a.err

module load samtools/1.16.1-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.RG.bam"
QUERY_SORT_BAM="${SAMPLE}.query.sort.bam"
FIXMATE_BAM="${SAMPLE}.fixmate.bam"
COORD_SORT_BAM="${SAMPLE}.coord.sort.bam"
DEDUP_BAM="${SAMPLE}.dedup.bam"
FILTERED_BAM="${SAMPLE}.filtered.bam"
MERGED_BAM="${SAMPLE}.final.merged.bam"

samtools sort -n -@ 4 -o "${QUERY_SORT_BAM}" "${INPUT_BAM}"

samtools fixmate -m -@ 4 "${QUERY_SORT_BAM}" "${FIXMATE_BAM}"

samtools sort -@ 4 -o "${COORD_SORT_BAM}" "${FIXMATE_BAM}"

samtools markdup -r -@ 4 -s "${COORD_SORT_BAM}" "${DEDUP_BAM}"

samtools view -b -F 4 -q 30 -@ 4 -o "${FILTERED_BAM}" "${DEDUP_BAM}"

input_filter=$(samtools view -c "${DEDUP_BAM}")
passed_filter=$(samtools view -c -F 4 -q 30 "${DEDUP_BAM}")
echo "Reads input to filtering (after deduplication): $input_filter"
echo "Reads passing filtering (mapping quality >30 and aligned): $passed_filter"

samtools merge -@ 4 -o "${MERGED_BAM}" "${FILTERED_BAM}"

samtools index "${MERGED_BAM}"

echo "Sample ${SAMPLE} completed."
```
Run the script with `sbatch dedup_filter_merge.sh`.

Here's an explanation of each step:
1. `samtools sort -n` sorts the BAM file by query name which is required for `samtools fixmate` to work.
2. `samtools fixmate` adds mate information (`-m`) to paired-end reads which is necessary before duplicate marking.
3. `samtools sort` (without the `-n` flag) sorts the BAM file by coordinate (i.e., position in the reference genome) which is required for deduplication.
4. `samtools markdup` marks and removes (`-r`) any duplicate reads.
5. `samtools view` filters out unaligned reads (`-F 4`) and reads with a mapping quality less than 30 (`-q 30`) and generates a BAM output file (`-b`).
6. The "input_filter" and "passed_filter" will calculate how many reads were retained after deduplication and how many reads passed the filtering step. These values will be printed to the task-specific standard output (in this case, the `slurm.out` files).
7. `samtools merge` merges the filtered paired-end reads.
8. `samtools index` indexes the final BAM file, generating a `.bai` file for downstream analyses.

This line `#SBATCH --error=dedup_filter_merge_%A_%a.err` will also generate an error log for each task, which will contain some stats on the deduplication step.

After processing, check that the original read group information was retained with:
```
samtools view -H *.final.merged.bam | grep '@RG'
```
This should print the Read Group line of the BAM file to the terminal, and the information should match what you input with the `add_read_groups.sh` script.

# 5. Assess Post-Mortem Damage and Rescale BAM Files with `mapdamage2`
This step will run `mapdamage2` on each of the `.final.merged.bam` files from the previous step. This will produce statistical outputs and graphical representations of damage patterns and will rescale quality scores to downweigh likely-damaged positions during variant calling.

Move out of the `4_DedupFilterMerge` analysis folder, create a new directory for `mapdamage2`, change into it, and symbolically link all necessary files (i.e., the `.final.merged.bam` files from the previous analysis and the reference sequence with index):
```
mkdir 5_mapdamage
cd 5_mapdamage
ln -s ../4_DedupFilterMerge/*.final.merged.bam .
ln -s ../3_bwa/rCRS* .
```
Install `mapdamage2` and create a conda environment for the program:
```
conda install bioconda::mapdamage2
conda create -n mapdamage bioconda::mapdamage2
```
Write a script named `mapdamage.sh`:
```
#!/bin/bash
#SBATCH -J mapdamage
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8
#SBATCH --error=mapdamage_%A_%a.err

eval "$(conda shell.bash hook)"
conda activate mapdamage

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.bam"

mapDamage -i ${INPUT_BAM} -r rCRS.fasta --rescale
```
Run the script with `sbatch mapdamage.sh`.
This step will generate separate results directories for each sample containing various `.txt` files and PDF plots. The `3pGtoA_freq.txt` and `5pCtoT_freq.txt` files contain the frequencies of 5’ C>T and 3' G>A substitutions at read positions 1-25.

In a local terminal, copy the resulting PDF plotsto your personal computer for inspection. This will have to be run separately for each sample-specific results directory. For example:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/5_mapdamage/results_S1.final.merged/\*pdf .
```

Move all of the .rescaled.bam files from within the sample-specific results directories into the `5_mapdamage` directory for easier access in downstream steps. For example (make sure you are in the `5_mapdamage` directory when running this command):
```
mv results_S1.final.merged/*bam .
```

# 6. Estimate PMD Scores and Generate Deamination Plots with `PMDtools`
In this step we will be running `PMDtools` on the `.final.merged.bam` files to calculate post-mortem damage (PMD) scores and assess cytosine deamination damage patterns. 

Move out of the `5_mapdamage` folder, create a new directory for `PMDtools`, change into it, and symbolically link all of the `.final.merged.bam` files.
```
mkdir 6_pmdtools
cd 6_pmdtools
ln -s ../4_DedupFilterMerge/*.final.merged.bam .
```
Create a conda environment for `PMDtools` and install the program:
```
conda create -n pmdtools bioconda::pmdtools
```
We will also be using two R scripts to plot the results. Download these from the following locations to your personal computer. Then, use `scp` to copy them to the `6_pmdtools` directory.
```
https://github.com/pontussk/PMDtools/blob/master/plotPMD.v2.R
https://github.com/mnievesc/Ancient_mtDNA_Pipeline/blob/master/pmd_hist_v3.R
```

`PMDtools` requires that the BAM/SAM files have the MD field present. To check if the MD tag exists, do:
```
samtools view S1.final.merged.bam | head
```
Make sure that you see a `MD:Z:<value>` tag within the optional fields at the end of each line. If not, you can use the `samtools calmd` tool to add the MD field to the file. 

First we will produce distributions of PMD scores and plot them in a histogram. Write a script called `1_pmdscoredist.sh`:
```
#!/bin/bash
#SBATCH -J 1_pmdscoredist
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate pmdtools
module load samtools/1.16.1-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.bam"

samtools view ${INPUT_BAM} | pmdtools -p > ${SAMPLE}.pmdscores.txt
Rscript pmd_hist_v3.R ${SAMPLE}
```
Run the script with `sbatch 1_pmdscoredist.sh`. Once complete, copy the resulting PDF files to a terminal on your local computer:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/6_pmdtools/\*pdf .
```

Next, we will run `pmdtools` at damage thresholds of 0 and 3. Write a script called `2_thresholds.sh`:
```
#!/bin/bash
#SBATCH -J 2_thresholds
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate pmdtools
module load samtools/1.16.1-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.bam"

samtools view -h ${INPUT_BAM} | pmdtools --threshold 0 --header --stats 2> ${SAMPLE}.pmd0.out | samtools view -Sb - > ${SAMPLE}.pmd0.bam

samtools view -h ${INPUT_BAM} | pmdtools --threshold 3 --header --stats 2> ${SAMPLE}.pmd3.out | samtools view -Sb - > ${SAMPLE}.pmd3.bam
```
Run the script with `sbatch 2_thresholds.sh`. The `.out` files generated by this step will contain information on how many sequences were read and how many sequences passed the PMD score thresholds.

Lastly, we will generate deamination plots for each sample. For this step, the R script used to generate the deamination plots requires an input text file named `PMD_temp.txt`. If all samples are processed in parallel with an array, each task will create and write to `PMD_temp.txt` which could result in the file being overwritten. Therefore, we will use a for loop to process the samples one at a time and remove the `PMD_temp.txt` after each sample.

Write a script called `3_deaminationplot.sh`:
```
#!/bin/bash
#SBATCH -J 3_deaminationplot
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00

eval "$(conda shell.bash hook)"
conda activate pmdtools
module load samtools/1.16.1-gcc

for i in {1..8}; do
SAMPLE="S$i"
INPUT_BAM="${SAMPLE}.final.merged.bam"

echo "Processing ${SAMPLE} deamination plot"

samtools view ${INPUT_BAM} | pmdtools --platypus --requirebaseq 30 > PMD_temp.txt
Rscript plotPMD.v2.R
mv PMD_plot.frag.pdf ${SAMPLE}.deamplot.pdf
rm PMD_temp.txt

echo "Deamination plot completed for ${SAMPLE}"

done

echo "All samples processed"
```
Run the script with `sbatch 3_deaminationplot.sh`. Then, copy the `.deamplot.pdf` files to your local computer:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/6_pmdtools/\*.deamplot.pdf .
```

# 7. Calculate Mitogenome Coverage with `qualimap`
Move out of the `6_pmdtools` analysis folder, create a new directory for calculating mitogenome coverage, change into it, and symbolically link all of the `.rescaled.bam` files from the `5_mapdamage` directory.
```
mkdir 7_qualimap
cd 7_qualimap
ln -s ../5_mapdamage/*.rescaled.bam .
```
Create a conda environment for `qualimap` and install the program:
```
conda create -n qualimap bioconda::qualimap
```
Write a script named `qualimap.sh`:
```
#!/bin/bash
#SBATCH -J qualimap
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=9
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

export JAVA_TOOL_OPTIONS="-Djava.awt.headless=true"

eval "$(conda shell.bash hook)"
conda activate qualimap

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.rescaled.bam"

qualimap bamqc -bam "${INPUT_BAM}" -outdir "${SAMPLE}_results" -outfile "${SAMPLE}.report.pdf"
```
Then run the script with `sbatch qualimap.sh`. This will generate separate result directories for each sample. The `genome_results.txt` files contain verious coverage statistics, and the PDFs have graphical representations of these stats. Copy the PDF files to your local computer to view. For example:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/7_qualimap/S1_results/\*pdf .
```

# 8. Generate Pileup and Call/Filter Variants
Move out of the `7_qualimap` analysis folder, create a new directory for variant calling, change into it, and symbolically link all of the necessary files (i.e., the `.rescaled.bam` files as well as the reference sequence and index).
```
mkdir 8_callvariants
cd 8_callvariants
ln -s ../5_mapdamage/*.rescaled.bam .
ln -s ../3_bwa/rCRS* .
```
We first need to index the `.rescaled.bam` files. Create a script called `indexrescaled.sh`:
```
#!/bin/bash
#SBATCH -J indexrescaled
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

module load samtools/1.16.1-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.rescaled.bam"

samtools index ${INPUT_BAM}
```
Run the script with `sbatch indexrescaled.sh`.

Create a conda environment for `rtg-tools` and install the program:
```
conda create -n rtg bioconda::rtg-tools
```

Write a script called `pileup_variants.sh`:
```
#!/bin/bash
#SBATCH -J pileup_variants
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate rtg
module load bcftools/1.16-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM="${SAMPLE}.final.merged.rescaled.bam"
VARIANTS_BCF="${SAMPLE}.variants.bcf"
VARIANTS_VCF="${SAMPLE}.variants.vcf.gz"
FILTERED_VCF="${SAMPLE}.filtered.variants.vcf.gz"

bcftools mpileup -q 30 -Q 30 -f rCRS.fasta ${INPUT_BAM} -o ${VARIANTS_BCF}

bcftools call -v -c --ploidy 1 -O z ${VARIANTS_BCF} -o ${VARIANTS_VCF}

rtg vcffilter -d 5 -q 30 -i ${VARIANTS_VCF} -o ${FILTERED_VCF}
```
Run the script with `sbatch pileup_variants.sh`.

Here's an explanation of each step:
1. `bcftools mpileup` computes the genotype likelihoods for each BAM file. `-q 30` filters out reads with mapping qualities <30 and `-Q 30` filters out bases with qualities <30.
2. `bcftools call` calls the variants from the genotype likelihoods generated in the previous step. `-O z` will output a compressed VCF file, `-v` includes variant sites only, `-c` calls consensus genotypes, and `--ploidy 1` sets the ploidy status to haploid which is appropriate for mtDNA. 
3. `rtg vcffilter` filters the variants called in the previous step. `-d 5` only includes variants with a depth ≥5, and `-q 30` only includes variants with a quality score ≥30.

Afterwards, verify the filtered VCF file to ensure it looks correct:
```
zcat S1.filtered.variants.vcf.gz | egrep -v '##' | head -n 10
```

# 9. Make Mitogenome Consensus Sequences
In this step, we will be using the filtered variants to generate mtDNA consensus sequences for each sample.

Move out of the `8_callvariants` directory, create a new directory, change into it, and copy over the required files.
```
mkdir 9_consensus
cd 9_consensus
cp ../8_callvariants/*.filtered.variants.vcf.gz .
ln -s ../3_bwa/rCRS* .
```
First, unzip all of the `.filtered.variants.vcf.gz` files:
```
gunzip *.filtered.variants.vcf.gz
```
Create a conda environment for `htslib`, which contains the programs `bgzip` and `tabix`:
```
conda create -n htslib bioconda::htslib
```
Write a script called `consensus.sh`:
```
#!/bin/bash
#SBATCH -J consensus
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate htslib
module load bcftools/1.16-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_VCF=${SAMPLE}.filtered.variants.vcf

bcftools norm -f rCRS.fasta ${INPUT_VCF} -Ob -o ${SAMPLE}.norm.bcf

bcftools view --types snps ${SAMPLE}.norm.bcf -Oz -o ${SAMPLE}.norm.filtered.vcf.gz

zcat ${SAMPLE}.norm.filtered.vcf.gz | bgzip -c > ${SAMPLE}.norm.filtered.fix.vcf.gz && tabix ${SAMPLE}.norm.filtered.fix.vcf.gz

cat rCRS.fasta | bcftools consensus ${SAMPLE}.norm.filtered.fix.vcf.gz > ${SAMPLE}.mtDNAconsensus.fa
```
Run the script with `sbatch consensus.sh`.
Here's a description of each step:
1. `bcftools norm` normalizes the indels from the `.filtered.variants.vcf` with respect to the reference genome and generates a normalized BCF file.
2. `bcftools view --types snps` extracts only the single nucleotide polymorphisms (SNPs) from the normalized BCF file and generates a `.vcf.gz` file.
3. `zcat` decompresses the `.vcf.gz` file, which is then recompressed by `bgzip` to ensure proper formatting and then saved with the new `.fix.vcf.gz` extension. `tabix` then creates an index file (`.tbi`) for the compressed VCF.
4. `bcftools consensus` then applies the variants to the reference sequence to create a consensus sequence.

# 10. Call mtDNA Haplogroup with `haplogrep`
This step uses `haplogrep` to determine mtDNA haplogroup assignments based on the filtered variant VCF files.

Move out of the `9_consensus` directory, create a new directory, change into it, and copy over the `.filtered.variants.vcf.gz` files.
```
mkdir 10_haplogrep
cd 10_haplogrep
cp ../8_callvariants/*.filtered.variants.vcf.gz .
```
Unzip all of the `.filtered.variants.vcf.gz` files:
```
gunzip *.filtered.variants.vcf.gz
```
Create a conda environment and install `haplogrep`:
```
conda create -n haplogrep bioconda::haplogrep
```
Write a script named `haplogrep.sh`:
```
#!/bin/bash
#SBATCH -J haplogrep
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8

eval "$(conda shell.bash hook)"
conda activate haplogrep

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_VCF=${SAMPLE}.filtered.variants.vcf

haplogrep classify --in ${INPUT_VCF} --format vcf --out ${SAMPLE}.haplogroup.txt --extend-report --hits 3 --lineage 1
```
Run the script with `sbatch haplogrep.sh`. A `.haplogroup.txt` file will be generated for each sample which lists the top 3 haplogroup hits with quality scores and information about the included and missing polymorphisms. 

The `--lineage 1` parameter creates a graph of the input samples with genotypes as a DOT file. To convert this to a PDF, we will use `graphviz`.
Create a new conda environment and install `graphviz`:
```
conda create -n graphviz conda-forge::graphviz
conda activate graphviz
```
Then, convert each DOT file to a PDF. For example:
```
dot S1.haplogroup.dot -Tpdf > S1.haplogroup.graph.pdf
```
You can then secure copy the PDF files to your personal computer:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/10_haplogrep/\*pdf .
```

# 11. Estimating Modern mtDNA Contamination with `contamMix`
The last step estimates the percentage of modern mtDNA contamination in the ancient samples using `contamMix`.

Move out of the `10_haplogrep` folder, create a new directory for this analysis, change into it, and copy all of the required files for running this analysis (i.e., the `.rescaled.bam` files, the rCRS reference sequence and index).
```
mkdir 11_contammix
cd 11_contammix
cp ../5_mapdamage/*.rescaled.bam .
cp ../ref_seq/rCRS.fasta .
cp ../ref_seq/rCRS.fasta.fai .
```

A representative sample of 311 mitochondrial genomes was used to check for modern contamination. Download this file from https://github.com/mpieva/mapping-iterative-assembler/blob/master/misc/mt311.fa to your local computer, then `scp` it to the `11_contammix` directory.

First, we must create MIA (Mapping Iterative Assembler) consensus sequences for each sample. 
Create a conda environment and install `mapping-iterative-assembler`:
```
conda create -n mia bioconda::mapping-iterative-assembler
```
Write a script for this step called `1_MIAconsensus.sh`:
```
#!/bin/bash
#SBATCH -J 1_MIAconsensus
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH -p campus-bigmem
#SBATCH -q campus-bigmem
#SBATCH -t 24:00:00
#SBATCH --array=1-8
#SBATCH --error=1_MIAconsensus_%A_%a.err

eval "$(conda shell.bash hook)"
conda activate mia
module load gcc/10.2.0
module load bedtools2/2.30.0

SAMPLE="S${SLURM_ARRAY_TASK_ID}"
INPUT_BAM=${SAMPLE}.final.merged.rescaled.bam

bedtools bamtofastq -i ${INPUT_BAM} -fq ${SAMPLE}.rescaled.fastq
mia -r rCRS.fasta -f ${SAMPLE}.rescaled.fastq -c -C -U -i -F -k 14 -m ${SAMPLE}.rescaled.fastq.maln
ma -M ${SAMPLE}.rescaled.fastq.maln.* -f 5 -I ${INPUT_BAM} > ${SAMPLE}.mia.consensus.fasta
```
Run the script with `sbatch 1_MIAconsensus.sh`.
Here's an explanation of each step:
1. `bedtools bamtofastq` converts the `.final.rescaled.bam` file to FASTQ format.
2. `mia` generates a consensus sequence from the FASTQ file. Here are the options:
     * `-r` is the reference sequence and `-f` is the FASTA file to align.
     * `-c` means that the reference/assembly is circular.
     * `-C` collapses sequences with the same start, end, and strand infor into a single sequence.
     * `-U` keeps repeat sequences in the fasta file based on the sum of q-scores.
     * `-i` iterates the assembly until convergence.
     * `-F` outputs only the final assembly, not each iteration.
     * `-k 14` uses a kmer filter with a length of 14.
     * `-m` specifies the name for the maln output file.
3. `ma` creates a consensus FASTA based on the `.maln` input files. `-M` is the maln input, `-f 5` generates a FASTA format output of the assembled sequence only, and `-I` specifies the ID to assign to the assembly sequence.

Then, we will combine and align the consensus sequences with the contaminating sequences for each sample. Write a script called `2_align_contam.sh`:
```
#!/bin/bash
#SBATCH -J 2_align_contam
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8
#SBATCH --error=2_align_contam_%A_%a.err

module load mafft/7.481-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"

cat ${SAMPLE}.mia.consensus.fasta mt311.fa > ${SAMPLE}.mt311.fasta
mafft --auto ${SAMPLE}.mt311.fasta > ${SAMPLE}.mt311.MAFFT.fasta
``` 
In this step, `cat` combines the sample consensus sequence with the modern contaminating sequences (mt311.fa), and then `mafft --auto` is used to align the multiple sequences in the resulting file.

We will then remap reads to the consensus sequences for each sample, which improves accuracy for contamination detection. Write a script called `3_remap_consensus.sh`
```
#!/bin/bash
#SBATCH -J 3_remap_consensus
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --array=1-8
#SBATCH --mail-user=rkraus5@vols.utk.edu
#SBATCH --mail-type=ALL
#SBATCH --error=3_remap_consensus_%A_%a.err

module load bwa/0.7.17
module load samtools/1.16.1-gcc

SAMPLE="S${SLURM_ARRAY_TASK_ID}"

bwa index ${SAMPLE}.mia.consensus.fasta
bwa aln -l 1000 -n 0.01 ${SAMPLE}.mia.consensus.fasta ${SAMPLE}.rescaled.fastq > ${SAMPLE}.remapped.sai
bwa samse ${SAMPLE}.mia.consensus.fasta ${SAMPLE}.remapped.sai ${SAMPLE}.rescaled.fastq > ${SAMPLE}.remapped.sam
samtools faidx ${SAMPLE}.mia.consensus.fasta
samtools view -bSh ${SAMPLE}.remapped.sam > ${SAMPLE}.remapped.bam
```
Run the script with `sbatch 3_remap_consensus.sh`.
Here's a description of each step:
1. `bwa index` indexes the consensus FASTA files so that it can be used as a reference sequence in subsequent steps.
2. `bwa aln` aligns the FASTQ reads (converted from the .final.rescaled.bam file) to the reference consensus sequence we generated. `-l 1000' sets the seed length to 1000, which effectively disables seeding and improves alingment accuracy for ancient DNA by allowing mismatches. `-n 0.01` sets the maximum mismatch rate to 1% of the read length. 
3. `bwa samse` converts the resulting `.sai` file from the previous step to SAM format.
4. `samtools faidx` creates a `.fai` index file for the consensus FASTA.
5. `samtools view` converts the SAM file from Step 3 to a BAM file for downstream use. `-bSh` indicates that the input is in SAM format and the output should be in BAM format with the header included.

Now we can finally run `contamMix`. First, create a conda environment for the program and install it with:
```
conda create -n contammix bioconda::contammix
```
Then write a script called `4_contammix.sh`:
```
#!/bin/bash
#SBATCH -J 4_contammix
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH -p long-bigmem
#SBATCH -q long-bigmem
#SBATCH -t 72:00:00
#SBATCH --array=1-8
#SBATCH --error=4_contammix_%A_%a.err

eval "$(conda shell.bash hook)"
conda activate contammix

SAMPLE="S${SLURM_ARRAY_TASK_ID}"

contammix --samFn ${SAMPLE}.remapped.bam --malnFn ${SAMPLE}.mt311.MAFFT.fasta --figure ${SAMPLE}.contammix_fig --tabOutput
```
Run the script with `sbatch 4_contammix.sh`. This will generate a `.contammix_fig.pdf` for each sample. Copy this file to your local computer to view:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/11_contammix/\*pdf .
```