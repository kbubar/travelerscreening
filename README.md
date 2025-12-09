# A fundamental limit to the effectiveness of traveller screening with molecular tests

This repo accompanies the publication: Bubar K, Middleton C, Larremore D, Gostic K. A fundamental limit to the effectiveness of traveller screening with molecular tests. Epidemiol Infect. 2025 Aug 15;153:e95. doi: 10.1017/S0950268825100381. PMID: 40813124; PMCID: PMC12394024.

**To run this code:**
Run the script main.R to sample viral load trajectories and run the analysis discussed in the manuscript (including the time to an outbreak with and without airport testing in place). It sources helpers.R and get_pathogen_params.R  In main.R, choose a pathogen and number of viral loads to simulate. 

The results used in the published paper are also stored as results/"pathogen"_results.csv.

**Description of supplementary files:**

`helpers.R`: includes all relevant functions (methods, analysis, plotting)

`get_pathogen_params.R`: specifies pathogen specific parameters and calculate normalizing constant

'SARS_1_lognormal_incubation_period.R` and `SARS_1_time_to_hosp.R`: details for converting literature estimates to estimate necessary model parameters for SARS-CoV-1
