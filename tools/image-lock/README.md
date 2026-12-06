# Image lock

The versions `tools/Dockerfile` must install, checked at build time (`IMAGE_LOCK=check`, the default):

- `r-packages.tsv`: every R package in the image before dndsR itself, with version and library. CRAN and Bioconductor come from Posit Package Manager snapshots of the dates set by the Dockerfile's `CRAN_SNAPSHOT` and `BIOC_SNAPSHOT` (Bioconductor `BIOC_VERSION`); the base image is pinned by digest, and the GitHub packages by commit and SHA-256.
- `conda-tools-linux-64.txt`: the explicit conda lock (package URLs with MD5) of the `tools` environment: HyPhy, PAML, KaKs_Calculator, OrthoFinder and its aligners.

A build whose packages differ fails. To change a dependency on purpose, change the snapshot date or version in the Dockerfile, build with `--build-arg IMAGE_LOCK=update`, copy `/opt/dndsr-image-manifest/r-packages.tsv` and `conda-tools-linux-64.txt` from that image here, rebuild with `check`, and run the image validation ([docs/dev/RELEASE.md](../../docs/dev/RELEASE.md), "Image dependencies").

Every image also records, in `/opt/dndsr-image-manifest/`, the system packages (`dpkg.tsv`, not pinned: Ubuntu's archive serves current security updates), the checksums of the DIAMOND and micromamba binaries (pinned by SHA-256 in the Dockerfile), the R version, and the build arguments.
