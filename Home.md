Welcome to the Argentina-Ancient-Mitogenome-Project wiki!

# ISAAC Login and Project ID
Project ID: ISAAC-UTK0329
```
ssh rkraus5@login.isaac.tennessee.edu
cd /lustre/isaac/proj/UTK0329/UTKGenomicsCoreSequencingData/241002_VL00838_5_AAG73HLM5/UTK0329_gcabana_Cabana_Kraus_241002
```
# FastQC
Unzip all of the `fastq.gz` files:
```
gunzip *gz
```
Create a new directory for the `fastqc` analysis and symbolically link all of the raw data:
```
mkdir 1_fastqc
cd 1_fastqc
ln -s ../fastq/*.fastq .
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