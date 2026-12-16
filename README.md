# DNA Methylation and Mental Health

This repository contains R scripts for a network-based 
investigation of DNA methylation in relation to mental 
health and brain structure.

The primary analysis uses weighted gene co-expression 
network analysis (WGCNA) to identify co-methylation 
modules in adolescence. The analyses also include 
assessment of module preservation and external 
replication of selected DNA methylation–brain structure 
associations using data from the ENIGMA consortium.

## Repository contents

### DNA methylation network analysis

- `WGCNA.R`: Construction of DNA methylation networks 
  and identification of co-methylation modules at age 14.
- `Module_preservation.R`: Assessment of module 
  preservation across randomly split subsamples.
- `full list of each module.xlsx`: CpG probe assignments 
  for the identified co-methylation modules.

### External replication in ENIGMA

- `EWAS of subcortical regions.R`: Cohort-level EWAS 
  of subcortical brain volumes.
- `EWAS of subcortical volumes-for twins study.R`: 
  EWAS accounting for within-family correlations 
  using generalised estimating equations (GEE).
- `EWAS of subcortical regions.md`: Instructions for 
  conducting cohort-level EWAS.
- `ENIGMA_meta_analysis.R`: Cross-cohort meta-analysis 
  of selected CpG–subcortical volume associations.

## Software requirements

The analyses were conducted in R using the following 
packages:

- WGCNA
- minfi
- gee
- readxl

## Data availability

Individual-level DNA methylation, neuroimaging and 
phenotypic data are subject to the data access policies 
of the participating cohorts.
