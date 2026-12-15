MOGI Multi-Omics Subtyping Analysis



## Getting started

This repository contains tools and scripts for running MOGI-based analysis
and performing downstream analysis on the result of MOGI.

The analysis is a sequence of R Markdown (.Rmd) scripts that must be run in order.

> **Note on data access:** The data extraction script (`01_data_query.Rmd`) is
> not included in this repository. It contained code specific to a private,
> access-controlled data environment and was removed for privacy and
> confidentiality reasons. No patient-level data are provided here.


### Workflow (Execution Order)

The analysis must be run in the following order:
  
1. 01_data_query.Rmd 
2. 02_Run_MOGI.Rmd
3. 03_Pareto_plot
4. 04_data_preprocessing
5. 05_heatmap_top_fators
6. 06_factor_survival_plot
7. 07_consensus_clustering

⚠️ Running scripts out of order may result in missing objects or errors.

###Description of R Markdown Files


####01_data_query.Rmd 

- Queries gene sets from Tempus and generates a required GMT file for MOGI
- Extracts multi-omics data from Tempus, including:
  - Gene expression (EXP)
- Copy number variation (CNV)
- Single nucleotide variants (SNV)
- Harmonizes and aligns the different data modalities into a consistent format
- Saves all processed data to the working directory:
  - ~/testMOGI/
  - Creates a map_id table that:
  - Links patient IDs to corresponding sample IDs
- Is used in downstream steps to retrieve additional metadata

####02_Run_MOGI.Rmd 

- Loads the processed multi-omics data generated in the previous step
- Sources MOGI functions from the MOGI/ directory
- Runs the MOGI model using different parameter configurations
- Evaluates model behavior under varying settings (e.g., tuning parameters)
- Saves MOGI output results for downstream analysis



####03_Pareto_plot.Rmd 

- Uses the results generated from the MOGI runs with different parameter settings
- Constructs a Pareto plot to compare MOGIs output across different parameters 
- Evaluates trade-offs between:
  - Explained variance
- Number of non-overwritten (stable) factors
- Helps identify the optimal parameter set by highlighting models with:
  - High explained variance
- A high number of nonoverwritten factors
- Provides a visual guide (Pareto-front-plot) for selecting the best-performing MOGI result


####04_data_preprocessing.Rmd

- Takes the selected MOGI result based on the Pareto plot evaluation
- Sorts factors based on explained variance and displays the explained variance value for each factor, allowing the user to manually select the top factors for further analysis.
- Re-scores factors based on gene set directionality:
  - Determines whether gene sets are enriched in high or low scores
- Refines and standardizes factor naming:
  -  Assigns clean, interpretable names to factors
- Produces a processed set of factors for downstream analysis
- Updates the MOGI results by incorporating MOFA objects and top factor scores, and saves the combined output as the final result


####05_heatmap_top_fators.Rmd

- Uses the processed factors generated in the previous step
- Generates heatmaps to visualize top variance factors patterns across samples
- plots different heatmaps including:
  - Scaled / z-score normalized factors
- Correlation-based/Euclidean distance


####06_factor_survival_plot.Rmd

- Assesses the association between MOGI-derived factors and patient survival
- Applies quintile-based clustering for each factor:
  - Divides samples into three equal-sized groups: low, medium, and high
- Performs survival analysis to evaluate differences across groups:
  - Tests whether survival differs significantly among all three clusters
- Additionally compares high vs. low groups directly
- Estimates hazard ratios while adjusting for relevant covariates
- Provides insight into the clinical relevance and prognostic value of each factor


####07_consensus_clustering.Rmd

- Performs consensus clustering using the selected top MOGI factors
- Sets a maximum number of clusters (e.g., K = 25) as input for the analysis
- Runs ConsensusClusterPlus to evaluate clustering stability across K values
- Produces a delta (Δ) plot to summarize clustering stability and structure across different K choices
- The user selects the final number of clusters manually based on the delta plot results
- Characterizes the resulting clusters using downstream analyses:
  - Pathway enrichment analysis to identify biological differences between clusters
- Immune infiltration analysis to evaluate tumor microenvironment differences
- Assigns biologically meaningful cluster names based on enrichment patterns
- Assesses clinical relevance of clusters:
  - Generates dot plots showing associations between cluster membership and clinical variables

####08_factor_clinical_association.Rmd
- Patients are divided into low, medium, and high groups for each factor.
- Associations with clinical variables are tested using chi-square tests.
- Categories with standardized residual > 2 are considered over-represented.
- Point size indicates the strength of over-representation, while color indicates the associated score group(s).
- Clinical variables include age, stage, sex, metastatic status, biopsy site, and sample source.

####09_Uninformed_analysis.Rmd

This R Markdown contains the downstream analyses of the Uninformed factor reported in the MOGI manuscript, including:
  
  - Gene-set enrichment analysis
- Immune infiltration associations
- Survival analysis
- Cox regression with different covariate combinations (immune infiltration, therapy, cluster, and factor scores)
- Gene alteration analysis
- Across-cohort and within-cohort analyses


####10_P53_analysis.Rmd

This R Markdown contains the downstream analyses of the P53 factor reported in the MOGI manuscript, including:
  
  - Gene-set enrichment analysis
- Immune infiltration associations
- Survival analysis
- Cox regression with different covariate combinations (immune infiltration, therapy, cluster, and factor scores)
- Gene alteration analysis
- Across-cohort and within-cohort analyses


####11_B_cell_analysis.Rmd

This R Markdown contains the downstream analyses of the B-cells factor reported in the MOGI manuscript, including:
  
  - Gene-set enrichment analysis
- Immune infiltration associations
- Survival analysis
- Cox regression with different covariate combinations (immune infiltration, therapy, cluster, and factor scores)
- Gene alteration analysis
- Across-cohort and within-cohort analyses

####12_within_sclc_uninformed.Rmd

This R Markdown contains the downstream analyses of the SCLC subtype within the Uninformed factor, comparisons between SCLC_H1 and SCLC_H2:
  
  - Gene-set enrichment analysis 
- Immune infiltration associations
- Survival analysis
- Cox regression with different covariate combinations (immune infiltration, therapy, cluster, and factor scores)
- Gene alteration analysis
- Across-cohort and within-cohort analyses


####13_within_lusc_p53.Rmd

This R Markdown contains the downstream analyses of the LUSC subtype within the P53 factor, comparisons between LUSC_H1 and LUSC_H2:
  
  - Gene-set enrichment analysis 
- Immune infiltration associations
- Survival analysis
- Cox regression with different covariate combinations (immune infiltration, therapy, cluster, and factor scores)
- Gene alteration analysis
- Across-cohort and within-cohort analyses


####14_validation_mogi.Rmd

This R Markdown contains the validation of the trained MOGI model on an independent cohort, including:
  
  - Loading and preprocessing the validation multi-omics data (CNV amplification, CNV deletion, loss-of-function alterations, and gene expression)
- Matching and ordering patients across all molecular data views
- Preparing gene sets and model parameters consistent with the discovery analysis
- Normalizing the validation data and creating the validation MOFA object
- Loading the MOGI model previously trained on the discovery cohort
- Projecting validation patients onto the molecular programs learned from the discovery cohort while keeping the learned model weights fixed
- Extracting and saving the factor scores for the validation cohort for downstream analyses
- The factor scores in submat_valid can then be used to apply the downstream analyses described in R Markdown files 04–13 to the new patients, including factor-based grouping, clinical associations, survival analyses, immune associations, and other downstream analyses



```
```
