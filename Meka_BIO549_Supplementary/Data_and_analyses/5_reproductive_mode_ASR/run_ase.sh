#!/bin/bash
#SBATCH -A class_bio539fall2026
#SBATCH -p general
#SBATCH -q class
#SBATCH -t 0-02:00
#SBATCH -c 1
#SBATCH -o ase_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=smeka8@asu.edu
module load revbayes/1.2.2
rb repro_ase.Rev
