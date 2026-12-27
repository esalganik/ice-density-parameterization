# Arctic Sea-Ice Density Parameterization

MATLAB code, observational datasets, and reproducibility materials accompanying:

**Salganik, E., Divine, D., Landy, J. C., Kauker, F., Nicolaus, M., & Stroeve, J.**  
*An observation-based year-round parameterization of Arctic sea-ice density.*  
Geophysical Research Letters (submitted).

This repository provides the processing and analysis code used to develop and evaluate observation-based sea-ice density parameterizations. It reproduces the manuscript figures, Supporting Information, fitted model coefficients, cross-validation results, and additional analyses performed in response to peer review.

## Repository structure

```text
repository/
├── run_all.m
├── repo_paths.m
├── scripts/
│   ├── process/
│   ├── analysis/
│   ├── checks/
│   └── utils/
├── data/
│   ├── raw/
│   ├── cached/
│   ├── processed/
│   ├── final/
│   ├── model/
│   │   ├── ERA5/
│   │   └── MERRA2/
│   ├── cs2/
│   ├── cs2_biweekly/
│   └── colormaps/
├── external/
├── figures/
├── results/
├── revision/
│   ├── README.md
│   ├── run_revision_check.m
│   ├── data/
│   ├── results/
│   └── figures/
├── README.md
├── CITATION.cff
└── LICENSE
```

The `scripts/` directory contains the main production code. The `revision/` directory contains additional numerical analyses and figure-generation scripts developed during peer review.

The manuscript workflow and reviewer-response workflow are separate.

## Requirements

The workflow was tested using MATLAB R2024b.

MATLAB toolboxes used include:

- Mapping Toolbox
- Statistics and Machine Learning Toolbox
- Curve Fitting Toolbox

External MATLAB utilities include M_Map, ncpolarm, inpaint_nans, and scientific colormaps.

The repository includes third-party MATLAB utilities under `external/`, including M_Map, ncpolarm, inpaint_nans, and scientific colormaps. The large ETOPO1 topography dataset must be downloaded separately and placed in `external/topo/`.

Input locations are configured through the repository-relative paths in `repo_paths.m`. Third-party software retains its original licensing and attribution requirements.

## Reproducing the revised manuscript

Run MATLAB from the repository root.

### Full reconstruction from raw observations

```matlab
run_all('rebuild',1000,'all')
```

This workflow:

1. Imports and processes the original observational datasets.
2. Merges the campaign datasets.
3. Collocates ERA5- and MERRA-2-forced SnowModel-LG products.
4. Reconstructs the integrated density dataset.
5. Fits and evaluates the density parameterizations.
6. Performs cross-validation and uncertainty calculations.
7. Runs the satellite analyses.
8. Generates the manuscript and Supporting Information figures.

The full reconstruction was verified using 1,000 bootstrap realizations, with 999 successful bootstrap fits.

The reconstructed dataset contains 127 records, including 126 valid observations for temperature-based density analysis, of which 107 are Arctic pack-ice observations and 19 are Svalbard landfast-ice observations.

### Reproducing from cached inputs

```matlab
run_all('cached',1000,'all')
```

This mode uses the repository's cached integrated core observations rather than repeating the complete observational data import. Satellite inputs and other dependencies are still required for the corresponding analyses.

### Dependency verification

Before running the complete workflow, check the installed inputs and external MATLAB utilities:

```matlab
addpath(fullfile(pwd,'scripts','utils'));
preflight('rebuild','all')
```

Input locations are configured in `repo_paths.m` relative to the repository root. Machine-specific overrides can be provided through `local_paths.m`.

The repository does not require the original development directory.

## Manuscript figures and results

The workflow generates three main manuscript figures:

- **Figure 1:** Observed Arctic sea-ice density and the temperature–thickness parameterization.
- **Figure 2:** Snow-thickness- and freeboard-dependent density formulations.
- **Figure 3:** CryoSat-2 density and thickness estimates under alternative density parameterizations.

It also generates all twelve Supporting Information figures, `FigS1.png` through `FigS12.png`.

Generated figures are stored in:

`figures/`

Numerical outputs and validation tables are stored in:

`results/`

Processed and merged observational datasets are stored in:

`data/processed/` and `data/final/`

The complete raw-data reconstruction, including all 15 manuscript and Supporting Information figures, was successfully verified against the revised manuscript.

## Reviewer-response analyses

Additional analyses performed in response to peer review are preserved in:

`revision/`

These include functional-form comparisons, alternative parameterization tests, snow-threshold sensitivities, satellite predictor coverage, core–satellite collocation, and analyses of seasonal density transitions.

The scripts are independent of the main production workflow.

To reproduce the reviewer-response analyses, run the verification script from the `revision/` directory:

```matlab
run_revision_check
```

The verification script executes the retained analyses in dependency order and checks the expected figure outputs.

The eight reviewer-response figures (R1–R8) were verified against the response document. Their generated filenames differ from the figure numbering used in the response.

See `revision/README.md` for the individual scripts, numerical outputs, dependencies, and figure mapping.

## Input datasets

The repository includes smaller observational inputs and derived data needed for the analysis.

The large SnowModel-LG and CryoSat-2 NetCDF products are not distributed with the code because of their size. They must be obtained separately from their original archives.

### Observational datasets

| Campaign or dataset | Reference |
|---|---|
| CONTRASTS | [PANGAEA.993687](https://doi.org/10.1594/PANGAEA.993687) |
| GoNorth | [PANGAEA.962567](https://doi.org/10.1594/PANGAEA.962567) |
| MOSAiC FYI | [PANGAEA.956732](https://doi.org/10.1594/PANGAEA.956732) |
| MOSAiC SYI | [PANGAEA.959830](https://doi.org/10.1594/PANGAEA.959830) |
| MOSAiC Leg 5 | [PANGAEA.971266](https://doi.org/10.1594/PANGAEA.971266) |
| Nansen Legacy | [Divine et al. (2025)](https://doi.org/10.1002/gdj3.70001) |
| N-ICE2015, SUDARCO, and Svalbard compilation | [Norwegian Polar Institute](https://doi.org/10.21334/NPOLAR.2026.7B676D79) |
| CIRFA22 | [Salganik et al. (2026), CIRFA-22 processing workflow and dataset, v1.0.0](https://doi.org/10.5281/zenodo.25562102) |

The relevant raw files are stored under `data/raw/`.

### SnowModel-LG

The analysis uses ERA5- and MERRA-2-forced SnowModel-LG snow thickness and snow density.

Source: [NSIDC, SnowModel-LG](https://doi.org/10.5067/27A0P5M6LZBI)

Place the required NetCDF files in:

- `data/model/ERA5/`
- `data/model/MERRA2/`

See the accompanying SnowModel-LG README for the required input files.

### Monthly CryoSat-2 products

The February and July 2011–2023 CryoSat-2 products used for regional density, thickness, and sea-ice volume comparisons are archived at:

[Landy and Salganik (2026), Zenodo](https://doi.org/10.5281/zenodo.21839354)

Place the required monthly NetCDF files in:

`data/cs2/`

See `data/cs2/README.md` for filenames and installation instructions.

### Biweekly CryoSat-2 V2 products

The satellite predictor and collocation analyses use the updated year-round CryoSat-2 V2.0 products:

**Landy, J., Braakmann-Folgmann, A., & Salganik, E. (2026).**  
*Year-round Arctic sea ice thickness from CryoSat-2 Baseline-E observations 2010–2025, V2.*

[Dataset DOI](https://doi.org/10.21334/NPOLAR.2026.6581F94E)

Place the required biweekly NetCDF files in:

`data/cs2_biweekly/`

The tested local collection contained 308 files. See `data/cs2_biweekly/README.md` for installation instructions.

### Topography and colormaps

Map generation uses ETOPO1 topography and scientific colour maps.

ETOPO1: [Amante and Eakins (2009)](https://doi.org/10.7289/V5C8276M)

Scientific colormaps: [Crameri et al. (2020)](https://doi.org/10.1038/s41467-020-19160-7)

Required topography and third-party utilities must be installed as described in the repository's path configuration.

## Data and software availability

The MATLAB scripts, retained derived outputs, and documentation support reproduction of the published numerical analyses and figures.

Large external model and satellite products are distributed through their original data repositories and are not duplicated here.

The original observational data providers and external software authors retain their respective attribution requirements and licenses.

## Citation

When using this repository, please cite the accompanying manuscript and the archived software release:

**Salganik, E., & Landy, J. C. (2026).** *Arctic sea-ice density parameterization* [Software]. Zenodo.

https://doi.org/10.5281/zenodo.21849713

Users of the underlying observational and satellite products should also cite the relevant source datasets listed above.

## License

The original MATLAB code is distributed under the MIT License. See `LICENSE`.

Third-party MATLAB tools and external datasets are subject to their own licenses and terms of use.
