# Genotype quality model data

`genotype_quality_model_from_HG002_and_CHM1_CHM13_plus50.20261221.json.gz` specifies a pretrained gradient-boosted decision tree model 
that ExpansionHunter uses to generate the `PredictedLengthCorrectionFactor`,
`pOk`, `pTooShort`, and `pTooLong` fields within the output JSON `AlleleQualityMetrics` section.

To override the default model, specify `--genotype-quality-model PATH`.

The pipeline used to train this model is available in:

https://github.com/bw2/ExpansionHunterGenotypeQualityModel

It was trained on HG002 (10x, 20x and 31x), CHM1_CHM13 (46x) and 50 1kGP/HPRC samples.

The truth data was generated from T2T assemblies as described in [[Weisburd 2023](https://pubmed.ncbi.nlm.nih.gov/37214979/)] using the pipelines in 

https://github.com/broadinstitute/str-truth-set-v2

Also, simulated expanded alleles were added at known disease-associated loci, because genomes from 1kGP
carry very few alleles in the pathogenic range. The simulated set covers carriers at every disease locus, including
heterozygous and hemizygous expansions at dominant and X-linked loci as well as biallelic expansions at autosomal recessive loci,
and alleles just above each locus's pathogenic threshold.

## How this model was made

- Training code: ExpansionHunterGenotypeQualityModel commit `c8e90c4`, recorded with the training command and the
  training tables' sha256 in the model's `training_provenance`. One `train.py --recipe genotype_quality_model_recipe.json`
  run makes all three genotyping regimes; rerunning it on the same tables gives the same model.
- Each regime's settings were chosen by 5-fold chromosome-clean cross-validation on the training samples
  (`tuning/selection_rule.md` in that repo).
- Training tables: ExpansionHunter-bw2 `c1013dc`
  (`weisburd/str-analysis-with-expansion-hunter@sha256:8961550565a67ea2b17dc781686bc21bc1b38eadc08f469bd237d8c85855e9a0`),
  optimized-streaming mode, on the TRExplorer v2.1 catalog. The simulated-expansion samples were genotyped with
  ExpansionHunter-bw2 `b44b23a`
  (`weisburd/str-analysis-with-expansion-hunter@sha256:0cdc4d636046b949fb3b983022eac84a1880549431f0ca37a9a340af8bdf00ee`),
  in optimized-streaming and seeking modes. Both builds, and the later `e590a52`, give identical output on the same inputs.
