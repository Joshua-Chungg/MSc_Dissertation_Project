# MSc dissertation: gene expression and relapse in ETV6::RUNX1 leukaemia

R code from my MSc Oncology project at UCL, on the ETV6::RUNX1 subtype of acute lymphoblastic leukaemia.

## Scripts
- `Unsupervised_ML.R`: batch correction, clustering (k-means, PAM, hierarchical, consensus), then mutation, karyotype, pathway and relapse comparisons between clusters
- `MSc_Project_SupervisedML.R`: relapse prediction using Boruta feature selection and random forests on gene expression, pathway and transcription factor scores, tested on a held out 20% of patients

## Finding
Relapse was not significantly enriched in any of the six consensus clusters (Fisher's exact test, all p > 0.3).

## Running it
The data files are not included, and the file paths are specific to my computer, so the scripts will not run as they are.
