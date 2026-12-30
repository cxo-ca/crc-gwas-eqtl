# Refit the five observed gene/tissue combinations without changing the original run.
source('R/bootstrap.R')
source('R/utils.R')
stopifnot(as.character(packageVersion('coloc')) == '5.2.3')

run <- 'results/coloc/20260923_094957_real'
ids <- c(LINC02044 = 'ENSG00000243795.1', ACTR1B = 'ENSG00000115073.7',
         LMOD1 = 'ENSG00000163431.12')
groups <- read_tsv('results/final/candidate_groups.tsv')
groups <- groups[groups$gene_id %in% ids & groups$n_shared > 0, ]
fits <- read_tsv(file.path(run, 'coloc_sensitivity.tsv'))

# Stream the aligned table once, retaining only the selected versioned IDs.
read_selected <- function(path, ids) {
  con <- gzfile(path, 'rt')
  on.exit(close(con))
  selected <- readLines(con, n = 1L)
  repeat {
    lines <- readLines(con, n = 20000L)
    if (!length(lines)) break
    keep <- Reduce('|', lapply(ids, function(id) grepl(paste0('\t', id, '\t'), lines, fixed = TRUE)))
    selected <- c(selected, lines[keep])
  }
  read.delim(text = selected, quote = '', stringsAsFactors = FALSE,
             colClasses = c(effect_allele = 'character', other_allele = 'character'))
}

aligned <- read_selected('data/processed/harmonization/shared.aligned.tsv.gz', ids)
gwas_fields <- c('locus', 'key', 'build', 'gwas_rsids', 'effect_allele', 'other_allele',
                 'beta_gwas', 'se_gwas', 'p_gwas', 'gwas_source_row')
priors <- c(1e-6, 1e-5, 1e-4)
posterior <- paste0('PP_H', 0:4)

# Normalize each trait over the whole region before selecting markers for display.
expression_sd <- read_tsv('data/processed/acquisition/gtex_expression_sdY.tsv')
linc_markers <- function(z, abf) {
  meta <- expression_sd[expression_sd$gene_id == z$gene_id[1] &
                        expression_sd$tissue == z$tissue[1], ]
  stopifnot(nrow(meta) == 1L, meta$sdY == z$sdY[1], meta$n > 0, nrow(z) == 3248L,
            !anyDuplicated(abf$snp), setequal(abf$snp, z$key))
  abf <- abf[match(z$key, abf$snp), ]
  weights <- function(log_bf) {
    bf <- exp(log_bf - max(log_bf))
    bf / sum(bf)
  }
  gw <- weights(abf$lABF.df1)
  eq <- weights(abf$lABF.df2)
  overlap <- sum(gw * eq)
  stopifnot(overlap > 0, overlap < 1, max(abs(gw * eq / overlap - abf$SNP.PP.H4)) < 1e-10)
  alleles <- c(rs13086367 = 'A:G', rs2613946 = 'A:G', rs2399434 = 'A:G', rs2293560 = 'C:T')
  markers <- names(alleles)
  i <- match(markers, z$gwas_rsids)
  stopifnot(!anyNA(i), sum(z$gwas_rsids %in% markers) == length(markers),
            all(z$eqtl_rsids[i] == markers),
            all(paste(z$other_allele[i], z$effect_allele[i], sep = ':') == alleles))
  data.frame(locus = z$locus[i], gene_id = z$gene_id[i], tissue = z$tissue[i],
             expression_n = meta$n, sdY = meta$sdY, n_shared = nrow(z),
             key = z$key[i], rsid = markers, effect_allele = z$effect_allele[i],
             beta_eqtl = z$beta_eqtl_aligned[i], se_eqtl = z$se_eqtl[i], p_eqtl = z$p_eqtl[i],
             eqtl_p_rank = rank(z$p_eqtl, ties.method = 'min')[i],
             gwas_p_rank = rank(z$p_gwas, ties.method = 'min')[i],
             eqtl_abf_share = eq[i], gwas_abf_share = gw[i], sum_products = overlap,
             snp_pp_given_h4 = abf$SNP.PP.H4[i])
}

compare_group <- function(g, z) {
  ref <- fits[fits$locus == g$locus & fits$gene_id == g$gene_id & fits$tissue == g$tissue, ]
  ref <- ref[order(ref$p12), ]
  stopifnot(identical(ref$p12, priors), all(ref$p1 == 1e-4), all(ref$p2 == 1e-4),
            all(ref$nsnps == nrow(z)), nrow(z) == g$n_shared, !anyDuplicated(z$key),
            all(z$build == 'GRCh38'), length(unique(z$sdY)) == 1L,
            all(is.finite(z$p_eqtl) & z$p_eqtl > 0 & z$p_eqtl <= 1))
  d1 <- list(snp = z$key, position = z$pos, beta = z$beta_gwas, varbeta = z$se_gwas^2, type = 'cc')
  d2 <- list(snp = z$key, position = z$pos, beta = z$beta_eqtl_aligned, varbeta = z$se_eqtl^2,
             type = 'quant', sdY = z$sdY[1])
  lead <- which(z$p_eqtl == min(z$p_eqtl))
  rep_row <- which(z$key == g$representative_key)
  stopifnot(length(lead) == 1L, length(rep_row) == 1L,
            z$gwas_rsids[rep_row] == g$representative_rsids,
            z$effect_allele[rep_row] == g$effect_allele,
            z$beta_eqtl_aligned[rep_row] == g$beta_eqtl_aligned)
  markers <- NULL
  out <- vector('list', length(priors))
  for (i in seq_along(priors)) {
    invisible(capture.output(fit <- coloc::coloc.abf(d1, d2, p1 = ref$p1[i], p2 = ref$p2[i],
                                                   p12 = ref$p12[i])))
    pp <- unname(fit$summary[paste0('PP.H', 0:4, '.abf')])
    best <- fit$results[which.max(fit$results$SNP.PP.H4), ]
    stopifnot(all(is.finite(pp)), all(pp >= 0 & pp <= 1), abs(sum(pp) - 1) < 1e-10,
              max(abs(pp - as.numeric(ref[i, posterior]))) < 1e-10,
              best$snp == g$representative_key,
              abs(best$SNP.PP.H4 - g$representative_snp_pp_given_H4) < 1e-10)
    if (g$gene_id == ids[['LINC02044']] && ref$p12[i] == 1e-5) {
      markers <- linc_markers(z, fit$results)
    }
    out[[i]] <- data.frame(
               gene_symbol = g$gene_symbol, ref[i, c('locus', 'gene_id', 'tissue', 'nsnps', 'p12', posterior)],
               h4_rsid = g$representative_rsids, snp_pp_given_h4 = best$SNP.PP.H4,
               effect_allele = g$effect_allele, beta_gwas = z$beta_gwas[rep_row],
               beta_eqtl = z$beta_eqtl_aligned[rep_row], se_eqtl = z$se_eqtl[rep_row],
               eqtl_p_rank = 1L + sum(z$p_eqtl < z$p_eqtl[rep_row]),
               min_eqtl_p_rsid = z$eqtl_rsids[lead], min_eqtl_p = z$p_eqtl[lead])
  }
  list(signals = bind_rows(out), markers = markers)
}

result <- list()
for (symbol in names(ids)) {
  tissues <- if (symbol == 'LMOD1') 'Colon_Sigmoid' else c('Colon_Sigmoid', 'Colon_Transverse')
  gene <- groups[groups$gene_id == ids[[symbol]], ]
  stopifnot(all(gene$gene_symbol == symbol), identical(sort(gene$tissue), tissues))
  previous <- NULL
  for (tissue in tissues) {
    g <- gene[gene$tissue == tissue, ]
    z <- aligned[aligned$locus == g$locus & aligned$gene_id == g$gene_id & aligned$tissue == tissue, ]
    z <- z[order(z$key), ]
    rownames(z) <- NULL
    if (!is.null(previous) && !identical(previous[gwas_fields], z[gwas_fields])) {
      stop('Different GWAS inputs across tissues for ', symbol)
    }
    if (!is.null(previous) && symbol == 'LINC02044') {
      ratio <- previous$se_eqtl / z$se_eqtl
      cat('LINC02044 sigmoid vs transverse: larger SE at', sum(ratio > 1), 'of', length(ratio),
          'variants. Median SE ratio:', median(ratio),
          'after scaling by expression SD:', median(ratio * z$sdY / previous$sdY), '\n')
    }
    previous <- z
    result[[length(result) + 1L]] <- compare_group(g, z)
  }
}
markers <- bind_rows(lapply(result, '[[', 'markers'))
stopifnot(nrow(markers) == 8L)
write_tsv(bind_rows(lapply(result, '[[', 'signals')), 'results/followup/tissue_signals.tsv')
write_tsv(markers, 'results/followup/linc02044_precision.tsv')
cat('Matched GWAS inputs for both pairs. Verified 15 refits and 75 posteriors.\n')
