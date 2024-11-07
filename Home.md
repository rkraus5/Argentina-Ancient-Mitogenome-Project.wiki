Welcome to the Argentina-Ancient-Mitogenome-Project wiki!


# 1. Quality Control with `FastQC`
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
#SBATCH --mail-user=rkraus5@vols.utk.edu
#SBATCH --mail-type=ALL

module load fastqc

fastqc *.fastq
```
Then, run the script with `sbatch fastqc.sh`.

In a new terminal, copy the resulting `.html` files to your personal computer for inspection:
```
scp rkraus5@login.isaac.tennessee.edu:/lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002/1_fastqc/\*html .
```

# 2. Trimming with `AdapterRemoval v2`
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
Write a script named `adapterremoval.sh` for running the trimming step:
```
#!/bin/bash
#SBATCH -J adapterremoval
#SBATCH -A ISAAC-UTK0329
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH -p short
#SBATCH -q short
#SBATCH -t 03:00:00
#SBATCH --mail-user=rkraus5@vols.utk.edu
#SBATCH --mail-type=ALL

eval "$(conda shell.bash hook)"
conda activate adapterremoval

AdapterRemoval --file1 MA4238_710_KrausOct2024_S1_R1_001.fastq MA4244_735_KrausOct2024_S2_R1_001.fastq MA4246_748_KrausOct2024_S3_R1_001.fastq MA4275_555_KrausOct2024_S4_R1_001.fastq MA4277_720_KrausOct2024_S5_R1_001.fastq MA4293_626_2364_KrausOct2024_S6_R1_001.fastq MA4296_79RI_KrausOct2024_S7_R1_001.fastq MA4300_731_KrausOct2024_S8_R1_001.fastq --file2 MA4238_710_KrausOct2024_S1_R2_001.fastq MA4244_735_KrausOct2024_S2_R2_001.fastq MA4246_748_KrausOct2024_S3_R2_001.fastq MA4275_555_KrausOct2024_S4_R2_001.fastq MA4277_720_KrausOct2024_S5_R2_001.fastq MA4293_626_2364_KrausOct2024_S6_R2_001.fastq MA4296_79RI_KrausOct2024_S7_R2_001.fastq MA4300_731_KrausOct2024_S8_R2_001.fastq --adapter1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
```
Then, run the script with `sbatch adapterremoval.sh`.
