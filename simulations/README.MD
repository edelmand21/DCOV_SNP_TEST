# Simulation Pipeline

This folder contains all simulations for the paper "A generalized distance covariance framework for
genome-wide association studies" by Edelmann, Castro-Prado and Goeman. 
Dominic Edelmann is responsible for the implementation of these simulations.

The folder functions contains the implementation of the test procedure.
sim_functions_revised.R contains the code used for these simulations
sim_functions_imputation.R contains an experimental version of the code that also works for imputed data
pvalue_python.py contains the Python implementation of the p-value calculation that is called via the R package reticulate


"plots_revision.R" creates the plots from the generated simulation results.


All other functions in the main folder generate results, which are explained below:

typeI_005_norm.R and typeI_5e5_norm.R: Type I error simulations under normality, Figure 3 in the main paper

typeI_5e5_t7.R and typeI_5e5_lognorm.R: Type I error simulations under violation of normality, Figure 4 in the main paper

powersimu5e2_nocov.R and powersimu5e8_nocov.R : Power simulations without covariates, Figure 5 and Figure 6 in the main paper.

comptime_revision.R: Computation time, Figure S1 in Supplementary Material (These results are of course not reproducible)

powersimu5e2_nocov.R and powersimu5e8_nocov.R : Figure S2 and S3 in Supplementary Material 

powersimu5e8_nocov_beta2.R: Power simulation with strong effect size, Figures S5 in the Supplementary Material

powersimu_rare.R: Power simulations for rare SNPs, Figure S6 in the Supplementary Material







