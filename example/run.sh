#!/usr/bin/env bash

scriptDir=$(cd $(dirname $0) && pwd -P)
cd $scriptDir

# The default is where `cargo build --release` puts ExpansionHunter (see docs/02_Installation.md). Set EH_BINARY to run
# another binary; a relative path is taken relative to this directory.
${EH_BINARY:-../build/release/ExpansionHunter} \
  --reads input/variants.bam \
  --reference input/reference.fa \
  --catalog input/variants.json \
  --output-prefix output/repeats
