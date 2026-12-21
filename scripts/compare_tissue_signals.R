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
  out <- lapply(seq_along(priors), function(i) {
    invisible(capture.output(fit <- coloc::coloc.abf(d1, d2, p1 = ref$p1[i], p2 = ref$p2[i],
                                                   p12 = ref$p12[i])))
    pp <- unname(fit$summary[paste0('PP.H', 0:4, '.abf')])
    best <- fit$results[which.max(fit$results$SNP.PP.H4), ]
    stopifnot(all(is.finite(pp)), all(pp >= 0 & pp <= 1), abs(sum(pp) - 1) < 1e-10,
              max(abs(pp - as.numeric(ref[i, posterior]))) < 1e-10,
              best$snp == g$representative_key,
              abs(best$SNP.PP.H4 - g$representative_snp_pp_given_H4) < 1e-10)
    data.frame(gene_symbol = g$gene_symbol, ref[i, c('locus', 'gene_id', 'tissue', 'nsnps', 'p12', posterior)],
               h4_rsid = g$representative_rsids, snp_pp_given_h4 = best$SNP.PP.H4,
               effect_allele = g$effect_allele, beta_gwas = z$beta_gwas[rep_row],
               beta_eqtl = z$beta_eqtl_aligned[rep_row], se_eqtl = z$se_eqtl[rep_row],
               eqtl_p_rank = 1L + sum(z$p_eqtl < z$p_eqtl[rep_row]),
               min_eqtl_p_rsid = z$eqtl_rsids[lead], min_eqtl_p = z$p_eqtl[lead])
  })
  bind_rows(out)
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
    if (!is.null(previous) && !identical(previous, z[gwas_fields])) {
      stop('Different GWAS inputs across tissues for ', symbol)
    }
    previous <- z[gwas_fields]
    result[[length(result) + 1L]] <- compare_group(g, z)
  }
}
write_tsv(bind_rows(result), 'results/followup/tissue_signals.tsv')
cat('Matched GWAS inputs for both pairs. Verified 15 refits and 75 posteriors.\n')
