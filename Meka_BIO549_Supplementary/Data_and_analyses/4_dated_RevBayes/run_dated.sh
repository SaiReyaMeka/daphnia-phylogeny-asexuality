#!/bin/bash
#SBATCH -A class_bio539fall2026
#SBATCH -p general
#SBATCH -q class
#SBATCH -t 0-14:00
#SBATCH -c 2
#SBATCH -o dated_%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=smeka8@asu.edu
module load revbayes/1.2.2
rb COI_dated.Rev
