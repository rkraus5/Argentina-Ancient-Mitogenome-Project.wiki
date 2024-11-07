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

AdapterRemoval --file1 reads_1.fastq.gz --file2 reads_2.fastq.gz
```
Then, run the script with `sbatch adapterremoval.sh`.
