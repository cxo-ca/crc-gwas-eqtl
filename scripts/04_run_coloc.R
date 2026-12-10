source('R/bootstrap.R'); source('R/utils.R'); source('R/coloc_pipeline.R'); source('config.R')
inputs <- c('data/input/gwas.tsv', 'data/input/eqtl.tsv', 'data/input/metadata.R')
if (!all(file.exists(inputs))) stop('Prepare gwas.tsv, eqtl.tsv and metadata.R; see docs/DATA_DICTIONARY.md')
source('data/input/metadata.R')
outdir <- file.path('results/coloc', format(Sys.time(), '%Y%m%d_%H%M%S'))
gwas <- read_tsv(inputs[1], colClasses = c(locus = 'character',
  effect_allele = 'character', other_allele = 'character'))
eqtl <- read_tsv(inputs[2], colClasses = c(locus = 'character', gene_id = 'character', tissue = 'character',
  effect_allele = 'character', other_allele = 'character'))
run_coloc(gwas, eqtl, metadata, config, outdir)
manifest(inputs, file.path(outdir, 'input_manifest.tsv'))
