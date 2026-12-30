# Installation

ExpansionHunter runs on Linux and macOS. You can use the [Docker image](#docker), or [build it from source](#building-from-source).

## Docker

The image `weisburd/expansion-hunter` (see the latest version at the top of the [README](../README.md)) contains ExpansionHunter (`/usr/bin/ExpansionHunter`), the [merging and QC utils](08_MergingAndQcUtils.md) (`generate_multisample_tsv`, `generate_multisample_qc_stats`, `check_for_pathogenic_RFC1_expansions`), samtools and htslib, and the [catalogs](../catalogs) of known disease-associated loci (in `/catalogs`).

To run ExpansionHunter via the Docker image:

```bash
docker run --rm weisburd/expansion-hunter:latest ExpansionHunter --help
```

The image is built only for x86-64. On a Mac with an Apple Silicon chip, add `--platform linux/amd64` after `docker run`, or [build from source](#building-from-source) to get a program that runs natively.

Files on your computer have to be made visible inside the container with `-v`. For example, if the BAM or CRAM file and the reference are in the current directory, this genotypes the known disease-associated loci, using the hg38 [catalog](04_VariantCatalogFiles.md) in the image (for the other references, use `/catalogs/known_disease_loci.hg19.json` or `/catalogs/known_disease_loci.chm13.json`):

```bash
docker run --rm -v "$PWD":/data -w /data weisburd/expansion-hunter:latest \
    ExpansionHunter --reads sample.cram \
                    --reference reference.fa \
                    --catalog /catalogs/known_disease_loci.hg38.json \
                    --output-prefix sample
```

To build the image yourself, run `make -C docker build` in the top-level directory of the repository.

## Building from source

ExpansionHunter has been rewritten in Rust. 

Prerequisites:

 - Download the source code as a [zip file](https://github.com/bw2/ExpansionHunter/archive/refs/heads/master.zip), or by running
   ```bash
   git clone https://github.com/bw2/ExpansionHunter.git
   ```
 - **Rust**. To install it, download [rustup](https://rustup.rs), which will install the Rust version that ExpansionHunter needs the first time you run `cargo` in the repository
 - **C compiler**, `make`, [CMake](https://cmake.org/) and libclang, which are used to build the libraries written in C. To install them:
     - Debian and Ubuntu
       - `sudo apt install build-essential cmake libclang-dev`
     - macOS
       - `xcode-select --install` (the Xcode command line tools), and `brew install cmake`

Assuming that the source code is contained in a directory `ExpansionHunter/`, the program can be built as follows:

```bash
cd ExpansionHunter
cargo build --release
```

If this step was successful, the ExpansionHunter executable can be found in:

    build/release/ExpansionHunter

The same directory will contain the three [merging and QC utils](08_MergingAndQcUtils.md): 

*  `generate_multisample_tsv`
* `generate_multisample_qc_stats` 
*  `check_for_pathogenic_RFC1_expansions`

htslib and libcurl are built from source and linked statically, so they don't need to be installed on the computer where ExpansionHunter is built or used.

### Checking the build

To check the build, run ExpansionHunter on the small dataset in the `example` directory. This overwrites `repeats.json` and `repeats.vcf` in `example/output`:

```bash
bash example/run.sh
```
