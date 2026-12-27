\# CryoSat-2 biweekly data



This directory contains the version 2.0 year-round CryoSat-2 sea-ice products used in the revised sea-ice density parameterization study.



The large NetCDF files are not included in this repository because of their size.



\## Source



Landy, J., Braakmann-Folgmann, A., \& Salganik, E. (2026). \*Year-round Arctic sea ice thickness from CryoSat-2 Baseline-E observations 2010–2025, V2\* \[Dataset]. Norwegian Polar Institute.



DOI: https://doi.org/10.21334/NPOLAR.2026.6581F94E



Dataset archive: https://data.npolar.no/dataset/6581f94e-d88d-4237-a555-712d19b1e527



\## Required files



The analysis uses biweekly version 2.0 NetCDF products from the `year\_round\_sit\_v2p0` collection.



Required filenames follow the pattern:



`\*\_YYYYMMDD\_v2p0.nc`



where `YYYYMMDD` identifies the product date.



The locally tested dataset contains 308 NetCDF files. The MATLAB scripts search recursively, so the original subdirectory structure may be retained.



\## Installation



Download the version 2.0 products from the Norwegian Polar Institute archive.



Place the required NetCDF files in:



`data/cs2\_biweekly/`



The default location is defined in `repo\_paths.m`:



```matlab

p.cs2Biweekly = fullfile(repoRoot,'data','cs2\_biweekly');

```



\## Use in this repository



The biweekly products are used for satellite predictor coverage, core–satellite collocation and sensitivity analyses.



They are required by the corresponding production scripts and additional analyses in `revision/`.



The separate monthly CryoSat-2 products used for regional density and thickness maps are documented in `data/cs2/README.md`.



\## Verification



From the repository root, run:



```matlab

p = repo\_paths();

files = dir(fullfile(p.cs2Biweekly,'\*\*','\*\_v2p0.nc'));

fprintf('CryoSat-2 V2 files: %d\\n',numel(files));

```



The tested local collection contained 308 matching NetCDF files.



To verify the input dependencies:



```matlab

preflight('rebuild','all')

```



\## Reproducibility



Preserve the original filenames and product dates. Large NetCDF files should remain excluded from Git version control through `.gitignore`.



Users should cite the Landy et al. (2026) dataset when using these CryoSat-2 products.



