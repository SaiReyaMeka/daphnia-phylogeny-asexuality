# Who Needs Males? A Daphnia Phylogeny and the Evolution of Asexuality

Fossil-calibrated phylogeny of 79 *Daphnia* species built from mitochondrial COI, used to trace where obligate asexuality evolved in the genus. Final project for BIO 549 (Integrative Phylogeny Project), Arizona State University, Fall 2026.

## What I did
1. Pulled 2,175 COI records from GenBank and kept one sequence per species (79 *Daphnia* + *Simocephalus vetulus* as the outgroup)
2. Aligned with MAFFT and checked alignment quality with EMBOSS Transeq, MView (EMBL-EBI Job Dispatcher) and a Python script
3. Built a maximum likelihood tree in IQ-TREE (GTR+F+I+R5, 1,000 ultrafast bootstraps)
4. Built a Bayesian tree in RevBayes, partitioned by codon position (639 bp trimmed alignment)
5. Dated the tree in RevBayes with a relaxed clock and a fossil calibration of at least 145 Myr on crown *Daphnia*
6. Reconstructed ancestral reproductive mode (cyclical vs. obligate asexual) with an Mk model

Analyses were run on ASU's Sol supercomputer.

## Main results
- COI resolves recent groups well (pulex complex, longispina group, carinata complex) but not the deep backbone: 33/77 ML nodes and 26/77 Bayesian nodes were strongly supported
- Third codon positions evolve 13 to 16x faster than 1st and 2nd positions and are saturated
- Crown *Daphnia* dated to about 165 Myr, though deep ages mostly reflect the fossil calibration
- Obligate asexuality is found in only 4 species, all in the *D. pulex* complex, and the ancestor of *Daphnia* was cyclical

## Repository contents
```
Meka_BIO549_Supplementary/
Figures/              Fig 1 to 5 from the report
Tables/               Taxon sampling, alignment QC summary, reproductive mode coding
Data_and_analyses/
  1_alignment_and_QC/        Alignments, Transeq and MView output, alignment_QC.py
  2_ML_IQTREE/               IQ-TREE output
  3_Bayesian_RevBayes/       MAP tree and MCMC logs
  4_dated_RevBayes/          Rev script, Sol job script, MCC tree, logs
  5_reproductive_mode_ASR/   Rev script, Sol job script, trait matrix, logs, ancestral state tree
```

## Tools
MAFFT, IQ-TREE, RevBayes, Tracer, FigTree, EMBOSS Transeq, MView, R (treeio, ape), Python (numpy, matplotlib)

## Author
Sai Reya Meka, Arizona State University
