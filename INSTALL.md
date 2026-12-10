# Installing dndsR

| Route | Best for | Tested |
|---|---|---|
| Singularity or Apptainer | Linux and HPC clusters; no root needed | Yes, on Linux amd64: Singularity CE 4.1.2 and Apptainer 1.5.4 on an HPC cluster, and Apptainer 1.5.4 in continuous integration |
| Docker | Linux, macOS, and Windows with Docker | The image, with Docker on Linux amd64 in continuous integration. The installer's Docker mode, and Docker on macOS or Windows, are not tested |
| Conda or micromamba | R use on Linux, including HPC, with prebuilt packages | Yes, from scratch on Linux: the pairwise example in continuous integration, and the pairwise, phylogenetic and lineage examples on an HPC cluster |
| Native R from CRAN and Bioconductor | When you manage your own R and system libraries | Failed on the tested HPC module; `R CMD check` passes on Ubuntu, macOS and Windows; see below |

The release image contains dndsR and every tool it uses: DIAMOND, MAFFT, HyPhy 2.5.103, PAML 4.10.10 and KaKs_Calculator 2.0.1. `tools/dndsr-install` runs it with dndsR installed from your clone into a home-directory R library, so keep the clone in place.

## Singularity or Apptainer

See the [getting started tutorial](docs/tutorials/getting-started.md). Replace `singularity` with `apptainer` if needed.

The installer writes to `~/.config/dndsr`, `~/.dndsr/rlib`, and `~/.local/bin`, and adds shell completions. For zsh users it also edits `~/.zshrc`.

The current folder is visible inside the container. For input files elsewhere, bind their location at install time and use absolute paths:

```
tools/dndsr-install install --engine singularity --sif dndsr.sif --bind /path/to/data
```

To check an installation:

```
tools/dndsr-install doctor
dndsr doctor
```

## Docker

The image is tested with Docker on Linux amd64, run directly, in continuous integration. The installer's Docker mode below has not been tested, nor has Docker on macOS or Windows. The image is `linux/amd64`, so Apple-silicon Macs would run it under emulation, which can be slow on large genomes.

```
docker pull scrumpis/dndsr@sha256:4b504a265c2f31a94a79f9befa20199c52fc2c3205b8a367c1041c9d4da318d4
tools/dndsr-install install --engine docker --image scrumpis/dndsr@sha256:4b504a265c2f31a94a79f9befa20199c52fc2c3205b8a367c1041c9d4da318d4 --docker-platform linux/amd64
```

## Conda or micromamba

The simplest way to use dndsR from R. No compiling, and it includes DIAMOND.

```
git clone --branch v0.5.1 https://github.com/Scrumpis/dndsR
cd dndsR
conda env create -f tools/environment.yml
conda activate dndsr
Rscript -e "options(repos = c(CRAN = 'https://cloud.r-project.org', BiocManager::repositories())); remotes::install_github('drostlab/orthologr@06c3098adfba1e32135d904f72ea81a76902c664', upgrade = 'never')"
R CMD INSTALL .
install -m 0755 inst/scripts/dndsr "$CONDA_PREFIX/bin/dndsr"
```

Then `dndsr example` works as in the [tutorial](docs/tutorials/getting-started.md), and `library(dndsR)` works in R.

## Native R

Prefer conda unless you already manage a working Bioconductor setup. In testing on an HPC R 4.5.1 module, this route failed: `rtracklayer` did not compile against the cluster's OpenSSL, and `rsvg` (needed by the optional `RIdeogram`) needs librsvg. Your system may differ.

Continuous integration runs `R CMD check` on the package with R on Ubuntu, macOS and Windows, without DIAMOND or the other tools, whose tests then skip. That checks the R code on those systems; a complete installation on macOS or Windows has not been tested.

You need R 4.5 or later (older R versions cannot install the current Bioconductor packages this needs), a C++ compiler, and DIAMOND 2.1.8 or later on your `PATH`.

DIAMOND on Linux:

```
mkdir -p "$HOME/.local/bin"
curl -fsSL https://github.com/bbuchfink/diamond/releases/download/v2.1.14/diamond-linux64.tar.gz | tar -xz -C "$HOME/.local/bin" diamond
export PATH="$HOME/.local/bin:$PATH"
```

In R. This compiles many packages and can take an hour or more:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c(
  "AnnotationDbi", "BiocGenerics", "Biostrings", "GenomeInfoDb", "GenomicFeatures",
  "Rsamtools", "S4Vectors", "txdbmaker", "pwalign", "topGO", "GO.db", "IHW", "qvalue"
), update = FALSE, ask = FALSE)
install.packages(c("cli", "data.table", "ggplot2", "jsonlite", "scales", "showtext", "svglite", "sysfonts", "xml2", "RIdeogram", "testthat", "withr"))
remotes::install_github("drostlab/orthologr@06c3098adfba1e32135d904f72ea81a76902c664", upgrade = "never")
remotes::install_github("Scrumpis/dndsR", ref = "dev", upgrade = "never")
```

Then follow [Using dndsR from R](docs/tutorials/using-r.md), starting with `verify_example()`.
