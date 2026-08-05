[![Conda Version](https://img.shields.io/conda/v/bioconda/polystest.svg?style=flat-square)](https://anaconda.org/bioconda/polystest)
[![bio.tools](https://img.shields.io/badge/bio.tools-PolySTest-005472)](https://bio.tools/polystest)


**Welcome to the repository of PolySTest**
developed at the [Protein Research Group](http://www.sdu.dk/en/Om_SDU/Institutter_centre/Bmb_biokemi_og_molekylaer_biologi/Forskning/Forskningsgrupper/Protein.aspx)  
Department of Biochemistry and Molecular Biology  
[University of Southern Denmark](http://www.sdu.dk)  

## Citation
When using PolySTest, please cite our paper:  
Veit Schwämmle, Christina E Hagensen, Adelina Rogowska-Wrzesinska, and Ole N. Jensen, doi: https://doi.org/10.1074/mcp.RA119.001777

PolySTest can be run as shiny app on our server or using the docker version of the tool to avoid installation issues and computational bottlenecks.

A command-line version is available to run PolySTest as workflow component (see below).

## Shiny app

### Web service

You can use our web server http://computproteomics.bmb.sdu.dk:

http://computproteomics.bmb.sdu.dk/Apps/PolySTest

Be aware that the tool does allow only one user to run the background R calculations at a time. Therefore the app might become temporarily irresponsive. However, multiple sessions are separated and your data won't be shared between sessions or overwritten. 

### Implementation on own computer

The easiest option is to use the docker image or as bioconda package.

#### Docker

`docker pull veitveit/polystest`

`docker run -t -i -p 3838:3838 veitveit/polystest`

and access the shiny app through http://localhost:3838

#### Bioconda

Install the package

`conda install -c bioconda polystest`

`run_app.sh`

and access the shiny app through http://localhost:3838


### Installation
Download the files from this repository

Install the following R libraries in R:
`library(BiocManager)
 BiocManager::install(c('matrixStats','fdrtool','parallel','qvalue','circlize','DT','UpSetR','heatmaply','gplots','shinyBS','shinydashboard','limma'),ask=F)`

You can run the shiny app from the server.R or ui.R files using [Rstudio](http://rstudio.com) or run the app on a [shiny-server](https://www.rstudio.com/products/shiny/shiny-server/)

Alternatively, just (in Linux) call the script `run_app.sh` and access the app through  http://localhost:3838

*Be aware that you need to have all files and all necessary R libraries described in the Installation*


### Build and use Docker image
A Dockerfile has been created on the basis of an OpenSuse distribution. Copy the repository to a folder and carry out the following command to build the images (takes a while)

`docker build -t veitveit/polystest .`

You can run the image by

`docker run -t -i -p 3838:3838 veitveit/polystest`

and access the server through http://localhost:3838

### Optional MissBayes workflow

MissBayes is an optional, unpaired-only Bayesian workflow. Ordinary PolySTest
package loading and analysis do not require MissBayes, JAGS, rjags, or mirai;
those dependencies are needed only by a deployment that enables the MissBayes
workflow. Paired or blocked designs are rejected both in the interface and by
the server-side adapter rather than being treated as unpaired data.

The ROPE control is a half-width on the log2 fold-change scale, so a value of
`0.2` represents the interval `[-0.2, 0.2]`. The posterior-error cutoff must
satisfy `0 < alpha < 0.5`. Results retain every input feature and use these
decision categories:

- `up`
- `down`
- `practically_unchanged`
- `uncertain`

The `fit_status` field distinguishes `estimated`, `fit_failed`, and
`not_estimable` rows. The reported Bayesian directional local FDR is a
posterior directional error measure; it is not a Benjamini-Hochberg FDR or a
q-value. A posterior plot is produced only on explicit request and is a fresh
single-feature MCMC refit, not a plot of stored posterior draws from the table
run.

The Shiny process keeps a clean, copied `experimentInput()` for MissBayes
snapshots. This is deliberately separate from result-bearing `currse()`, which
continues to serve the original PolySTest workflow. MissBayes tasks receive
only plain copied data and settings. A single named mirai pool is created per
Shiny process; each MissBayes fit runs with its own internal `parallel = FALSE`.
Set `POLYSTEST_MISSBAYES_WORKERS` to a positive integer to change the pool size;
missing or invalid values safely fall back to one worker. Repeated submissions
are identified by experiment and run IDs so older completions cannot replace
newer state.

#### Deployment requirements

The deployment runtime requires JAGS, rjags, mirai, promises, and Shiny with
`ExtendedTask` (Shiny 1.8.1 or newer). The final Dockerfile deliberately
preserves Shiny 1.10.0 and installs missBayes from the revision recorded in
`Config/PolySTest/missBayes-commit` in `DESCRIPTION`. It also verifies the
installed `RemoteSha`; package installation never fetches unpinned MissBayes
source implicitly.

Build the release image from the repository root without changing the stable
Dockerfile or stable image tags:

```sh
docker build -f inst/docker/Dockerfile.missbayes-final \
  --build-arg POLYSTEST_BASE_IMAGE=polystest-stable:latest \
  --build-arg POLYSTEST_SOURCE_REVISION=$(git rev-parse HEAD) \
  -t polystest-missbayes-final:latest .
docker run --rm -p 3838:3838 polystest-missbayes-final:latest
```

The installed package and mirai workers use the shared R site library; no
source mount, developer library, or `R_LIBS` override is needed. Requested
seeds and software versions are recorded, but bit-for-bit reproducibility is
not claimed across different R, JAGS, package, operating-system, or hardware
environments.

#### Maintainer tests

Run the canonical suite from a writable source checkout:

```sh
R -q -e "devtools::test(reporter = 'summary')"
```

In a runtime containing the optional dependencies, run the three real
contracts explicitly:

```sh
POLYSTEST_RUN_MISSBAYES_CONTRACT=true Rscript tests/contract/missbayes-contract.R
POLYSTEST_RUN_MISSBAYES_BACKGROUND_CONTRACT=true Rscript tests/contract/missbayes-background-contract.R
POLYSTEST_RUN_MISSBAYES_PLOT_CONTRACT=true Rscript tests/contract/missbayes-plot-contract.R
```

## Command-line version
You can run PolySTest via the file _runPolySTestCLI.R_. You need to specify a parameter file (yaml) to set parameters and the input file. See _polystest.yml_ for an example and extensive description of the parameters

### Installation
The command-line version comes with all version of PolySTest.


## Contact
For software issues and general questions, please submit an issue.

## License
GPL-2 or higher
