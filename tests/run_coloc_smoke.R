# Actual R integration on preserved synthetic data, with output confined to tempdir().
source('tests/coloc/environment.R')
check_coloc_test_environment()
source('R/utils.R'); source('R/coloc_pipeline.R'); source('config.R')
input <- read_tsv('results/demo/harmonized.tsv')
trait_input <- function(kind) {
  common <- c('locus', 'chr', 'pos', 'build')
  trait <- c('effect_allele', 'other_allele', 'beta', 'se', 'p')
  d <- input[c(common, paste0(trait, '_', kind))]
  names(d) <- c(common, trait)
  if (kind == 'eqtl') d <- cbind(d, input[c('gene_id', 'tissue', 'sdY')])
  unique(d)
}
meta <- list(full_region_gwas = TRUE, full_region_eqtl = TRUE, allele_strand = 'forward',
             gwas_source = 'PRESERVED SYNTHETIC DEMO', eqtl_source = 'PRESERVED SYNTHETIC DEMO')
outdir <- tempfile('coloc-smoke-')
actual <- run_coloc(trait_input('gwas'), trait_input('eqtl'), meta, config, outdir)
expected <- read_tsv('results/demo/coloc_sensitivity.tsv')
stopifnot(nrow(actual) == 6L, nrow(expected) == 6L)
keys <- c('locus', 'gene_id', 'tissue', 'p1', 'p2', 'p12')
stopifnot(!anyDuplicated(actual[keys]), !anyDuplicated(expected[keys]))
compared <- merge(actual, expected, by = keys, suffixes = c('_actual', '_expected'))
stopifnot(nrow(compared) == 6L, all(compared$nsnps_actual == 240L))
for (hypothesis in paste0('PP_H', 0:4)) {
  observed <- compared[[paste0(hypothesis, '_actual')]]
  reference <- compared[[paste0(hypothesis, '_expected')]]
  stopifnot(all(is.finite(observed)), all(observed >= 0 & observed <= 1),
            all(abs(observed - reference) <= 1e-10 * reference))
}
stopifnot(all(abs(rowSums(actual[paste0('PP_H', 0:4)]) - 1) < 1e-12))
qc <- read_tsv(file.path(outdir, 'qc.tsv'))
group_keys <- c('locus', 'gene_id', 'tissue')
stopifnot(nrow(qc) == 2L, all(qc$n_shared == 240L), all(qc$n_flipped == 120L),
          all(qc$status == 'analyzed'), !anyDuplicated(qc[group_keys]),
          nrow(merge(qc[group_keys], unique(expected[group_keys]), by = group_keys)) == 2L)
aligned <- read_tsv(file.path(outdir, 'harmonized.tsv'))
row_keys <- c(group_keys, 'key')
stopifnot(nrow(aligned) == 480L, !anyDuplicated(aligned[row_keys]),
          !anyDuplicated(input[row_keys]))
aligned <- merge(aligned, input, by = row_keys, suffixes = c('_actual', '_expected'))
stopifnot(nrow(aligned) == 480L,
          isTRUE(all.equal(aligned$beta_eqtl_aligned_actual,
                           aligned$beta_eqtl_aligned_expected, tolerance = 1e-12)),
          identical(aligned$allele_flipped_actual, aligned$allele_flipped_expected))
cat('PASS: coloc 5.2.3 integration; six fits, 30 posteriors, allele flips and QC\n')

# All-ineligible runs retain diagnostic QC in a fresh directory, including no-GWAS groups.
g <- trait_input('gwas')
e <- trait_input('eqtl')
ineligible <- e[e$pos %in% head(g$pos, config$min_shared_snps - 1L), ]
no_gwas <- head(e, 10L); no_gwas$locus <- 'SYNTHETIC_NO_GWAS'
ineligible <- rbind(ineligible, no_gwas)
must_fail <- function(expr, message) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, 'error'), grepl(message, conditionMessage(err), fixed = TRUE))
}
fresh <- tempfile('coloc-ineligible-')
must_fail(run_coloc(g, ineligible, meta, config, fresh), 'No eligible coloc groups.')
skipped <- read_tsv(file.path(fresh, 'qc.tsv'))
stopifnot(nrow(skipped) == 3L, !anyDuplicated(skipped[group_keys]),
          nrow(merge(skipped[group_keys], unique(ineligible[group_keys]), by = group_keys)) == 3L,
          all(skipped$status == 'insufficient_shared_snps'),
          all(skipped$n_shared[skipped$locus == 'SIMULATED_LOCUS'] == 49L),
          sum(skipped$locus == 'SYNTHETIC_NO_GWAS') == 1L)
missing <- skipped[skipped$locus == 'SYNTHETIC_NO_GWAS', ]
stopifnot(missing$n_gwas == 0L, missing$n_shared == 0L, missing$n_eqtl == 10L,
          missing$fraction_gwas_shared == 0, missing$fraction_eqtl_shared == 0,
          nrow(read_tsv(file.path(fresh, 'warnings.tsv'))) == 0L,
          setequal(list.files(fresh), c('qc.tsv', 'warnings.tsv')))

# Reusing a successful directory must not pair old posteriors with newly skipped QC.
paths <- list.files(outdir, full.names = TRUE)
before <- tools::md5sum(paths)
must_fail(run_coloc(g, ineligible, meta, config, outdir), 'Existing output preserved')
stopifnot(identical(before, tools::md5sum(paths)),
          identical(paths, list.files(outdir, full.names = TRUE)))
cat('PASS: all-ineligible QC, missing GWAS and preservation of existing output\n')

# Invalid priors must be rejected before changed inputs can overwrite prior plots.
changed_g <- g; changed_g$p <- sqrt(changed_g$p)
paths <- list.files(outdir, full.names = TRUE)
before <- tools::md5sum(paths)
for (priors in list(NULL, numeric(), -1e-5, Inf, '1e-5')) {
  bad_config <- config; bad_config$p12 <- priors
  must_fail(run_coloc(changed_g, e, meta, bad_config, outdir), 'Invalid config$p12')
  stopifnot(identical(before, tools::md5sum(paths)),
            identical(paths, list.files(outdir, full.names = TRUE)))
}
for (prior_name in c('p1', 'p2')) {
  for (priors in list(NULL, numeric(), -1e-5, Inf, '1e-5', c(1e-5, 1e-4))) {
    bad_config <- config; bad_config[[prior_name]] <- priors
    must_fail(run_coloc(changed_g, e, meta, bad_config, outdir),
              paste0('Invalid config$', prior_name))
    stopifnot(identical(before, tools::md5sum(paths)),
              identical(paths, list.files(outdir, full.names = TRUE)))
  }
}

# Preserve coloc's supported zero prior and SNP-count-based automatic adjustment.
one_gene <- e[e$gene_id == 'SIM_SHARED', ]
for (prior_name in c('p1', 'p2', 'p12')) {
  for (prior in c(0, 2)) {
    compatible <- config; compatible$p12 <- 1e-5; compatible[[prior_name]] <- prior
    fit <- run_coloc(g, one_gene, meta, compatible, tempfile('coloc-prior-'))
    posterior <- unlist(fit[paste0('PP_H', 0:4)], use.names = FALSE)
    stopifnot(nrow(fit) == 1L, all(is.finite(posterior)),
              abs(sum(posterior) - 1) < 1e-12,
              fit[[paste0(prior_name, '_requested')]] == prior)
    if (prior == 0) {
      zero_hypotheses <- switch(prior_name, p1 = c('PP_H1', 'PP_H3'),
                               p2 = c('PP_H2', 'PP_H3'), p12 = 'PP_H4')
      stopifnot(fit[[prior_name]] == 0, all(fit[zero_hypotheses] == 0))
    } else stopifnot(fit[[prior_name]] == 1 / (nrow(one_gene) + 1))
  }
}
cat('PASS: prior validation (p1, p2, p12), output preservation, zero prior and automatic adjustment\n')

# Malformed QC settings must not replace existing plots, flags or result rows.
bad_qc <- list(min_shared_snps = list(NULL, NA_real_, 0, 1.5, '50', c(1, 2)),
               pp4_threshold = list(NULL, NA_real_, c(.5, .8), -.01, 1.01))
for (field in names(bad_qc)) {
  for (value in bad_qc[[field]]) {
    bad_config <- config; bad_config[[field]] <- value
    must_fail(run_coloc(changed_g, e, meta, bad_config, outdir), paste0('Invalid config$', field))
    stopifnot(identical(before, tools::md5sum(paths)),
              identical(paths, list.files(outdir, full.names = TRUE)))
  }
}

# A positive minimum of one and the documented exact 50-SNP boundary are supported.
for (minimum in c(1L, 50L)) {
  boundary_config <- config; boundary_config$min_shared_snps <- minimum
  boundary_config$p12 <- 1e-5
  boundary_output <- tempfile('coloc-count-boundary-')
  fit <- run_coloc(g, head(one_gene, minimum), meta, boundary_config, boundary_output)
  boundary_qc <- read_tsv(file.path(boundary_output, 'qc.tsv'))
  posterior <- unlist(fit[paste0('PP_H', 0:4)], use.names = FALSE)
  stopifnot(nrow(fit) == 1L, fit$nsnps == minimum, nrow(boundary_qc) == 1L,
            boundary_qc$n_shared == minimum, boundary_qc$status == 'analyzed',
            all(is.finite(posterior)), abs(sum(posterior) - 1) < 1e-12)
  if (minimum == 1L) stopifnot(fit$PP_H3 == 0)
}
# PP.H4=0 at a zero sharing prior also exercises the inclusive cutoff at zero.
for (cutoff in c(0, 1)) {
  boundary_config <- config; boundary_config$p12 <- 0; boundary_config$pp4_threshold <- cutoff
  fit <- run_coloc(g, one_gene, meta, boundary_config, tempfile('coloc-cutoff-boundary-'))
  stopifnot(nrow(fit) == 1L, fit$PP_H4 == 0, !is.na(fit$passes_pp4),
            identical(fit$passes_pp4, cutoff == 0))
}
cat('PASS: QC setting validation, output preservation and supported count/cutoff boundaries\n')

# Space-containing identifiers must not pool distinct phenotypes into each fit.
first <- head(one_gene, 120L); first$gene_id <- 'GENE WITH'; first$tissue <- 'SPACE'
second <- tail(one_gene, 120L); second$gene_id <- 'GENE'; second$tissue <- 'WITH SPACE'
separate <- rbind(
  run_coloc(g, first, meta, config, tempfile('coloc-first-group-')),
  run_coloc(g, second, meta, config, tempfile('coloc-second-group-')))
interleaved <- rbind(first, second)
interleaved <- interleaved[as.vector(rbind(1:120, 121:240)), ]
group_output <- tempfile('coloc-identifier-groups-')
together <- run_coloc(g, interleaved, meta, config, group_output)
group_qc <- read_tsv(file.path(group_output, 'qc.tsv'))
group_aligned <- read_tsv(file.path(group_output, 'harmonized.tsv'))
stopifnot(nrow(together) == 6L, all(together$nsnps == 120L),
          nrow(group_qc) == 2L, all(group_qc$n_eqtl == 120L),
          all(group_qc$n_shared == 120L), all(group_qc$status == 'analyzed'),
          identical(together$gene_id, separate$gene_id),
          identical(together$tissue, separate$tissue),
          nrow(group_aligned) == 240L, !anyDuplicated(group_aligned[row_keys]))
comparison <- merge(together, separate, by = keys, suffixes = c('_together', '_separate'))
stopifnot(nrow(comparison) == 6L)
for (hypothesis in paste0('PP_H', 0:4)) {
  observed <- comparison[[paste0(hypothesis, '_together')]]
  reference <- comparison[[paste0(hypothesis, '_separate')]]
  stopifnot(all(is.finite(observed)), all(abs(observed - reference) <= 1e-10 * reference))
}
cat('PASS: distinct identifier tuples match separate fits without pooled SNPs\n')

# TSV readers infer integer locus IDs; they still identify regions by value.
for (loci in list(2L, c(10L, 2L))) {
  regional_g <- bind_rows(lapply(loci, function(id) { d <- g; d$locus <- id; d }))
  regional_e <- bind_rows(lapply(loci, function(id) { d <- e; d$locus <- id; d }))
  absent <- head(regional_e, 10L); absent$locus <- 99L
  regional_e <- rbind(regional_e, absent)
  gwas_path <- tempfile('numeric-locus-gwas-', fileext = '.tsv')
  eqtl_path <- tempfile('numeric-locus-eqtl-', fileext = '.tsv')
  write_tsv(regional_g, gwas_path); write_tsv(regional_e, eqtl_path)
  regional_g <- read_tsv(gwas_path); regional_e <- read_tsv(eqtl_path)
  stopifnot(is.integer(regional_g$locus), is.integer(regional_e$locus))
  numeric_output <- tempfile('coloc-numeric-loci-')
  observed <- run_coloc(regional_g, regional_e, meta, config, numeric_output)
  reference <- bind_rows(lapply(loci, function(id) { d <- expected; d$locus <- id; d }))
  numeric_qc <- read_tsv(file.path(numeric_output, 'qc.tsv'))
  missing_qc <- numeric_qc[numeric_qc$locus == 99L, ]
  stopifnot(nrow(observed) == nrow(reference), all(observed$nsnps == 240L),
            identical(observed$locus, reference$locus),
            nrow(numeric_qc) == 2L * length(loci) + 1L,
            all(numeric_qc$n_gwas[numeric_qc$locus != 99L] == 240L),
            all(numeric_qc$n_shared[numeric_qc$locus != 99L] == 240L),
            nrow(missing_qc) == 1L, missing_qc$n_gwas == 0L,
            missing_qc$n_eqtl == 10L, missing_qc$n_shared == 0L,
            missing_qc$status == 'insufficient_shared_snps')
  comparison <- merge(observed, reference, by = keys, suffixes = c('_actual', '_expected'))
  stopifnot(nrow(comparison) == nrow(reference))
  for (hypothesis in paste0('PP_H', 0:4)) {
    posterior <- comparison[[paste0(hypothesis, '_actual')]]
    saved <- comparison[[paste0(hypothesis, '_expected')]]
    stopifnot(all(is.finite(posterior)), all(abs(posterior - saved) <= 1e-10 * saved))
  }
}
cat('PASS: integer locus IDs from TSV match named regions and missing-GWAS QC\n')

# The user-input entry point must retain literal identifiers before validation.
ids <- data.frame(locus = c('01', '1'), gene_id = c('001', '1'), tissue = c('1e2', '100'))
literal_g <- g; literal_g$locus <- rep(ids$locus, each = 120L)
literal_e <- one_gene
for (field in group_keys) literal_e[[field]] <- rep(ids[[field]], each = 120L)
reference <- bind_rows(lapply(seq_len(nrow(ids)), function(i) {
  run_coloc(literal_g[literal_g$locus == ids$locus[i], ],
            literal_e[literal_e$locus == ids$locus[i], ], meta, config,
            tempfile('coloc-literal-reference-'))
}))
project <- tempfile('coloc-user-input-'); dir.create(project)
for (path in c('R/bootstrap.R', 'R/utils.R', 'R/coloc_pipeline.R', 'config.R',
               'scripts/04_run_coloc.R')) {
  destination <- file.path(project, path)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(path, destination))
}
write_tsv(literal_g, file.path(project, 'data/input/gwas.tsv'))
write_tsv(literal_e, file.path(project, 'data/input/eqtl.tsv'))
writeLines(c('metadata <-', capture.output(dput(meta))), file.path(project, 'data/input/metadata.R'))
run_entrypoint <- function(project) {
  previous <- getwd(); on.exit(setwd(previous))
  setwd(project)
  source('scripts/04_run_coloc.R', local = TRUE)
}
run_entrypoint(project)
outputs <- list.dirs(file.path(project, 'results/coloc'), recursive = FALSE, full.names = TRUE)
stopifnot(length(outputs) == 1L)
read_ids <- function(path) read.delim(path, stringsAsFactors = FALSE, quote = '', comment.char = '',
  colClasses = c(locus = 'character', gene_id = 'character', tissue = 'character'))
entry_fit <- read_ids(file.path(outputs, 'coloc_sensitivity.tsv'))
entry_qc <- read_ids(file.path(outputs, 'qc.tsv'))
entry_aligned <- read_ids(file.path(outputs, 'harmonized.tsv'))
stopifnot(nrow(entry_fit) == 6L, all(entry_fit$nsnps == 120L),
          nrow(entry_qc) == 2L, all(entry_qc$n_gwas == 120L), all(entry_qc$n_shared == 120L),
          nrow(entry_aligned) == 240L, !anyDuplicated(entry_aligned[row_keys]))
for (field in group_keys) {
  stopifnot(identical(entry_fit[[field]], reference[[field]]),
            identical(entry_qc[[field]], ids[[field]]),
            identical(unique(entry_aligned[[field]]), ids[[field]]))
}
comparison <- merge(entry_fit, reference, by = keys, suffixes = c('_entry', '_reference'))
stopifnot(nrow(comparison) == 6L)
for (hypothesis in paste0('PP_H', 0:4)) {
  observed <- comparison[[paste0(hypothesis, '_entry')]]
  expected <- comparison[[paste0(hypothesis, '_reference')]]
  stopifnot(all(is.finite(observed)), all(abs(observed - expected) <= 1e-10 * expected))
}
cat('PASS: user-input script preserves literal identifiers and matches separate fits\n')

# Ragged user input must fail before replacing files or making a new run folder.
result_paths <- list.files(file.path(project, 'results/coloc'), recursive = TRUE, full.names = TRUE)
result_hashes <- tools::md5sum(result_paths)
run_folders <- list.dirs(file.path(project, 'results/coloc'), recursive = FALSE)
for (trait in c('gwas', 'eqtl')) {
  path <- file.path(project, 'data/input', paste0(trait, '.tsv'))
  lines <- readLines(path, encoding = 'UTF-8')
  writeLines(c(lines[1], paste0('DISCARDED_', seq_along(lines[-1]), '\t', lines[-1])),
             path, useBytes = TRUE)
  must_fail(run_entrypoint(project), paste0('TSV field count mismatch in data/input/', trait, '.tsv'))
  stopifnot(identical(list.dirs(file.path(project, 'results/coloc'), recursive = FALSE), run_folders),
            identical(list.files(file.path(project, 'results/coloc'), recursive = TRUE,
                                 full.names = TRUE), result_paths),
            identical(tools::md5sum(result_paths), result_hashes))
  writeLines(lines, path, useBytes = TRUE)
}
cat('PASS: ragged user TSVs rejected before output; existing run files preserved\n')

# An all-T allele column must stay nucleotide text, not logical TRUE.
for (t_column in c('effect_allele', 'other_allele')) {
  for (flip in c(FALSE, TRUE)) {
    allele_g <- g; allele_e <- one_gene
    allele_g$effect_allele <- 'C'; allele_g$other_allele <- 'C'
    allele_g[[t_column]] <- 'T'
    allele_e$effect_allele <- if (flip) allele_g$other_allele else allele_g$effect_allele
    allele_e$other_allele <- if (flip) allele_g$effect_allele else allele_g$other_allele
    if (flip) allele_e$beta <- -allele_e$beta
    reference <- run_coloc(allele_g, allele_e, meta, config, tempfile('coloc-T-reference-'))
    project <- tempfile('coloc-T-input-'); dir.create(project)
    for (path in c('R/bootstrap.R', 'R/utils.R', 'R/coloc_pipeline.R', 'config.R',
                   'scripts/04_run_coloc.R')) {
      destination <- file.path(project, path)
      dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
      stopifnot(file.copy(path, destination))
    }
    write_tsv(allele_g, file.path(project, 'data/input/gwas.tsv'))
    write_tsv(allele_e, file.path(project, 'data/input/eqtl.tsv'))
    writeLines(c('metadata <-', capture.output(dput(meta))), file.path(project, 'data/input/metadata.R'))
    run_entrypoint(project)
    outputs <- list.dirs(file.path(project, 'results/coloc'), recursive = FALSE, full.names = TRUE)
    stopifnot(length(outputs) == 1L)
    fit <- read_tsv(file.path(outputs, 'coloc_sensitivity.tsv'))
    qc <- read_tsv(file.path(outputs, 'qc.tsv'))
    aligned <- read_tsv(file.path(outputs, 'harmonized.tsv'), colClasses = c(
      effect_allele_gwas = 'character', other_allele_gwas = 'character',
      effect_allele_eqtl = 'character', other_allele_eqtl = 'character'))
    stopifnot(nrow(fit) == 3L, all(fit$nsnps == 240L), nrow(qc) == 1L,
              qc$n_shared == 240L, qc$n_gwas_excluded_alleles == 0L,
              qc$n_eqtl_excluded_alleles == 0L, qc$n_flipped == if (flip) 240L else 0L,
              nrow(aligned) == 240L, all(aligned$allele_flipped == flip),
              identical(aligned$effect_allele_gwas, allele_g$effect_allele),
              identical(aligned$other_allele_gwas, allele_g$other_allele),
              identical(aligned$effect_allele_eqtl, allele_e$effect_allele),
              identical(aligned$other_allele_eqtl, allele_e$other_allele),
              isTRUE(all.equal(aligned$beta_eqtl_aligned, one_gene$beta, tolerance = 1e-12)))
    comparison <- merge(fit, reference, by = keys, suffixes = c('_entry', '_reference'))
    stopifnot(nrow(comparison) == 3L)
    for (hypothesis in paste0('PP_H', 0:4)) {
      observed <- comparison[[paste0(hypothesis, '_entry')]]
      expected <- comparison[[paste0(hypothesis, '_reference')]]
      stopifnot(all(is.finite(observed)), all(abs(observed - expected) <= 1e-10 * expected))
    }
  }
}
cat('PASS: user-input script retains all-T allele columns, aligned effects and reference posteriors\n')

# Finite input fields can still yield NaN or unnormalized model posteriors.
paths <- list.files(outdir, full.names = TRUE); before <- tools::md5sum(paths)
for (trait in c('gwas', 'eqtl')) {
  for (effect in c(1e200, 1e150)) {
    bad_g <- g; bad_e <- e
    if (trait == 'gwas') { bad_g$beta[1] <- effect; bad_g$se[1] <- .05 }
    else { bad_e$beta[1] <- effect; bad_e$se[1] <- .05 }
    rejected <- tempfile('coloc-invalid-posterior-')
    must_fail(run_coloc(bad_g, bad_e, meta, config, rejected), 'Invalid coloc posterior')
    stopifnot(dir.exists(rejected), length(list.files(rejected)) == 0L)
    must_fail(run_coloc(bad_g, bad_e, meta, config, outdir), 'Invalid coloc posterior')
    stopifnot(identical(paths, list.files(outdir, full.names = TRUE)),
              identical(before, tools::md5sum(paths)))
  }
}

# Large effects remain supported when the actual model probabilities are valid.
large_config <- config; large_config$min_shared_snps <- 2L; large_config$p12 <- 1e-5
for (trait in c('gwas', 'eqtl')) {
  large_g <- head(g, 2L); large_g$beta <- c(.2, .3); large_g$se <- .05
  large_e <- head(one_gene, 2L); large_e$beta <- c(.2, .3); large_e$se <- .05
  if (trait == 'gwas') large_g$beta[1] <- 10 else large_e$beta[1] <- 10
  fit <- run_coloc(large_g, large_e, meta, large_config, tempfile('coloc-large-effect-'))
  posterior <- unlist(fit[paste0('PP_H', 0:4)], use.names = FALSE)
  stopifnot(nrow(fit) == 1L, fit$nsnps == 2L, all(is.finite(posterior)),
            all(posterior >= 0 & posterior <= 1), abs(sum(posterior) - 1) <= 1e-10)
}
cat('PASS: invalid posteriors rejected before output; valid large-effect fits retained\n')

# A later model failure must not replace an earlier group's old plot.
changed_g <- g; changed_g$p <- sqrt(changed_g$p)
late_bad <- e; late_bad$beta[which(late_bad$gene_id == 'SIM_DISTINCT')[1]] <- 1e200
late_error <- 'Invalid coloc posterior for SIMULATED_LOCUS/SIM_DISTINCT/SIMULATED_COLON'
paths <- list.files(outdir, full.names = TRUE); before <- tools::md5sum(paths)
must_fail(run_coloc(changed_g, late_bad, meta, config, outdir), late_error)
stopifnot(identical(paths, list.files(outdir, full.names = TRUE)),
          identical(before, tools::md5sum(paths)))
fresh <- tempfile('coloc-late-failure-')
must_fail(run_coloc(changed_g, late_bad, meta, config, fresh), late_error)
stopifnot(dir.exists(fresh), length(list.files(fresh)) == 0L)

# Deferred plots retain original group numbers across skipped groups and list holes.
skipped <- lapply(c('MISSING_FIRST', 'MISSING_MIDDLE', 'MISSING_LAST'), function(id) {
  d <- head(e, 1L); d$locus <- id; d
})
mixed <- rbind(skipped[[1]], e[e$gene_id == 'SIM_SHARED', ], skipped[[2]],
               e[e$gene_id == 'SIM_DISTINCT', ], skipped[[3]])
mixed_output <- tempfile('coloc-mixed-groups-')
fit <- run_coloc(g, mixed, meta, config, mixed_output)
mixed_qc <- read_tsv(file.path(mixed_output, 'qc.tsv'))
stopifnot(nrow(fit) == 6L, nrow(mixed_qc) == 5L,
          identical(mixed_qc$status, c('insufficient_shared_snps', 'analyzed',
            'insufficient_shared_snps', 'analyzed', 'insufficient_shared_snps')),
          identical(list.files(mixed_output, pattern = '^locus_[0-9]+[.]png$'),
                    c('locus_002.png', 'locus_004.png')))
tables <- c('coloc_sensitivity.tsv', 'harmonized.tsv')
stopifnot(identical(unname(tools::md5sum(file.path(mixed_output, tables))),
                    unname(tools::md5sum(file.path(outdir, tables)))),
          identical(unname(tools::md5sum(file.path(mixed_output, c('locus_002.png', 'locus_004.png')))),
                    unname(tools::md5sum(file.path(outdir, c('locus_001.png', 'locus_002.png'))))))
cat('PASS: later model failure preserves output; deferred plots retain group indexes and content\n')

# Cairo can open a PNG device before a later drawing error discovers a bad path.
check_graphics_cleanup <- function() {
  initial_devices <- dev.list(); initial_current <- dev.cur()
  on.exit({
    for (device in setdiff(dev.list(), initial_devices)) dev.off(device)
    if (initial_current > 1L && initial_current %in% dev.list()) dev.set(initial_current)
  }, add = TRUE)
  pdf(NULL); pdf(NULL)
  caller <- dev.cur(); caller_devices <- dev.list()
  run_cairo <- run_coloc
  cairo_environment <- new.env(parent = environment(run_coloc))
  cairo_environment$failure_index <- NULL
  cairo_environment$opened <- 0L
  cairo_environment$png <- function(filename, ...) {
    if (!is.null(cairo_environment$failure_index) &&
        basename(filename) == sprintf('locus_%03d.png', cairo_environment$failure_index)) {
      filename <- file.path(dirname(filename), 'device-failure', basename(filename))
    }
    result <- grDevices::png(filename, ..., type = 'cairo')
    cairo_environment$opened <- cairo_environment$opened + 1L
    invisible(result)
  }
  environment(run_cairo) <- cairo_environment
  baseline <- tempfile('coloc-cairo-baseline-')
  invisible(run_cairo(g, e, meta, config, baseline))
  for (index in 1:2) {
    dev.set(caller)
    rejected <- tempfile('coloc-plot-failure-')
    blocker <- file.path(rejected, 'device-failure', sprintf('locus_%03d.png', index))
    dir.create(blocker, recursive = TRUE)
    cairo_environment$failure_index <- index; cairo_environment$opened <- 0L
    must_fail(run_cairo(g, e, meta, config, rejected), 'device-failure')
    stopifnot(cairo_environment$opened == index,
              identical(dev.list(), caller_devices), identical(dev.cur(), caller))
  }
  cairo_environment$failure_index <- NULL
  recovered <- tempfile('coloc-cairo-recovery-')
  invisible(run_cairo(g, e, meta, config, recovered))
  files <- list.files(baseline)
  stopifnot(identical(dev.list(), caller_devices), identical(dev.cur(), caller),
            identical(list.files(recovered), files),
            identical(unname(tools::md5sum(file.path(baseline, files))),
                      unname(tools::md5sum(file.path(recovered, files)))))
}
stopifnot(capabilities('cairo'))
check_graphics_cleanup()
cat('PASS: Cairo plot failures close owned devices, restore caller state and allow identical subsequent run\n')

# Detect directory collisions before any artifact can replace a prior run.
snapshot <- function(folder) {
  paths <- list.files(folder, recursive = TRUE, all.files = TRUE, full.names = TRUE,
                      include.dirs = TRUE, no.. = TRUE)
  list(paths = paths, hashes = tools::md5sum(paths[!dir.exists(paths)]))
}
changed_g <- g; changed_g$p <- sqrt(changed_g$p)
for (target in c('qc.tsv', 'warnings.tsv', 'coloc_sensitivity.tsv', 'harmonized.tsv',
                 'analysis_settings.rds', 'sessionInfo.txt', 'locus_001.png', 'locus_002.png')) {
  rejected <- tempfile('coloc-output-collision-'); dir.create(rejected)
  stopifnot(all(file.copy(list.files(outdir, full.names = TRUE), rejected)))
  blocker <- file.path(rejected, target)
  unlink(blocker); dir.create(blocker)
  writeLines('KEEP DIRECTORY CONTENT', file.path(blocker, 'keep.txt'))
  before <- snapshot(rejected)
  must_fail(suppressWarnings(run_coloc(changed_g, e, meta, config, rejected)), target)
  stopifnot(identical(before, snapshot(rejected)))
}
skipped_input <- head(one_gene, config$min_shared_snps - 1L)
rejected <- tempfile('coloc-qc-collision-')
dir.create(file.path(rejected, 'warnings.tsv'), recursive = TRUE)
writeLines('KEEP OLD QC', file.path(rejected, 'qc.tsv'))
before <- snapshot(rejected)
must_fail(suppressWarnings(run_coloc(g, skipped_input, meta, config, rejected)), 'warnings.tsv')
stopifnot(identical(before, snapshot(rejected)))
# Artifacts that this run will not write must not prevent diagnostic QC.
diagnostic <- tempfile('coloc-unplanned-directory-')
dir.create(file.path(diagnostic, 'sessionInfo.txt'), recursive = TRUE)
must_fail(run_coloc(g, skipped_input, meta, config, diagnostic), 'No eligible coloc groups.')
stopifnot(dir.exists(file.path(diagnostic, 'sessionInfo.txt')),
          setequal(list.files(diagnostic), c('qc.tsv', 'warnings.tsv', 'sessionInfo.txt')))
for (index in c(1L, 3L, 5L)) {
  dir.create(file.path(mixed_output, sprintf('locus_%03d.png', index)))
}
fit <- run_coloc(g, mixed, meta, config, mixed_output)
plot_paths <- list.files(mixed_output, pattern = '^locus_[0-9]+[.]png$', full.names = TRUE)
stopifnot(nrow(fit) == 6L,
          identical(basename(plot_paths[!dir.exists(plot_paths)]), c('locus_002.png', 'locus_004.png')),
          identical(basename(plot_paths[dir.exists(plot_paths)]),
                    c('locus_001.png', 'locus_003.png', 'locus_005.png')))
cat('PASS: planned output directory collisions preserve files; unplanned paths allow QC\n')
