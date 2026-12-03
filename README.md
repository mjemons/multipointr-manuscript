# Code repository for "Model-based statistical analysis of spatial omics data with `multipointR`"
Repository organising the code to generate the results of the `multipointR` manuscript. `multipointR` is available on [Bioconductor](https://bioconductor.org/packages/multipointR)

The analysis is written as a `snakemake` workflow. In order to run the scripts [install snakemake](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html)

## Requirements

### Dependencies

To run this project you need to have installed `snakemake --version 9.16.3`, `conda` or a similar option like `mamba` and `apptainer`. You can also run this project with `conda` only, but then you have to specify your `python` environments yourself.

### Data

The dataset of the breast cancer study is available through `Bioconductors` `ExperimentHub` via the package `SpatialDatasets` and downloaded directly in the workflow. The original data was deposited at https://mibi-share.ionpath.com/.

The raw data of the NSCLC study can be accessed on Zenodo https://zenodo.org/records/7961844 and is also automatically downloaded in the workflow

## Quick start

In order to run the self-contained reproducible environment please run:

### 1. Clone analysis repo and move to the correct directory

```
git clone https://github.com/mjemons/multipointr-manuscript.git
cd multipointr-manuscript/
```
### 2. Run the workflow

```
snakemake --cores <nCores> --sdm conda apptainer
```

If you want to use only the `conda` environment without `apptainer` you might need to specify a correct `python` installation.

It can happen that you run into an `apptainer` error when setting up the environment. In this case please specify a new `tmp` directory via `--apptainer-args`

### AI usage

Parts of this code were generated with the assistance of claude Opus 5.5 and lower
as well as ChatGPT 6 and lower. We take full responsibility for all code
in this repository. 

### Citation

Will be added upon addition of the preprint ot bioRxiv

## Contact

For questions, please open an issue in this repository