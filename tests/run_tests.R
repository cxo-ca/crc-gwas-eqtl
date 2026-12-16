source('R/bootstrap.R'); source('R/utils.R'); source('R/coloc_pipeline.R')
must_fail <- function(expr, expected) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, 'error'),
            grepl(expected, conditionMessage(err), fixed = TRUE))
}

# Failed serialization or replacement must preserve the previous complete TSV.
check_tsv_writes <- function() {
  folder <- tempfile('tsv-write-'); dir.create(folder)
  path <- file.path(folder, 'previous.tsv')
  reference <- file.path(folder, 'reference.tsv')
  blocked <- file.path(folder, 'directory.tsv'); dir.create(blocked)
  good <- data.frame(label = c('대장', 'control'), value = c(.125, NA_real_))
  write.table(good, reference, sep = '\t', quote = FALSE, row.names = FALSE,
              na = 'NA', fileEncoding = 'UTF-8')
  writeLines('PREVIOUS COMPLETE OUTPUT', path)
  bytes <- function(file) readBin(file, 'raw', n = file.info(file)$size)
  original <- bytes(path)
  files <- list.files(folder, all.files = TRUE, no.. = TRUE)
  unchanged <- function() stopifnot(identical(bytes(path), original),
    identical(list.files(folder, all.files = TRUE, no.. = TRUE), files))
  bad <- data.frame(id = 1); bad$nested <- list(c(1, 2))
  must_fail(write_tsv(bad, path), 'EncodeElement')
  unchanged()
  invalid_utf8 <- rawToChar(as.raw(c(0x61, 0xff, 0x62))); Encoding(invalid_utf8) <- 'UTF-8'
  bad <- data.frame(label = invalid_utf8)
  fresh <- file.path(folder, 'fresh.tsv')
  for (destination in c(path, fresh)) {
    must_fail(write_tsv(bad, destination), 'output conversion')
    unchanged()
  }
  must_fail(suppressWarnings(write_tsv(good, blocked)), 'Cannot save TSV')
  unchanged()
  stopifnot(dir.exists(blocked), !length(list.files(blocked, all.files = TRUE, no.. = TRUE)))
  if (.Platform$OS.type == 'windows') {
    connection <- file(path, 'rb')
    tryCatch(must_fail(suppressWarnings(write_tsv(good, path)), 'Cannot save TSV'),
             finally = close(connection))
    unchanged()
  }
  write_tsv(good, path); write_tsv(good, fresh)
  stopifnot(identical(bytes(path), bytes(reference)), identical(bytes(fresh), bytes(reference)),
    identical(list.files(folder, all.files = TRUE, no.. = TRUE), sort(c(files, 'fresh.tsv'))))
}
check_tsv_writes()

# Reject ragged physical rows before R can infer row names, pad or split them.
check_tsv_reads <- function() {
  path <- tempfile('tsv-read-', fileext = '.tsv')
  malformed <- list(c('id\tvalue', 'DISCARDED\t01\t2'), c('id\tvalue', '01'),
    c('id\tvalue', '01\t2\textra'), c('id\tvalue', rep('01\t2', 6L), '1\t3\textra'))
  for (lines in malformed) {
    writeLines(lines, path)
    must_fail(read_tsv(path), paste0('TSV field count mismatch in ', path))
  }
  good <- data.frame(id = c('01', '1', ''), effect_allele = 'T', value = c(.2, NA, .3),
                     note = c('대장 # "literal', '', 'annotation'))
  write_tsv(good, path)
  lines <- c('', readLines(path, encoding = 'UTF-8'), '')
  classes <- c(id = 'character', effect_allele = 'character')
  for (ending in c('\n', '\r\n')) {
    writeLines(lines, path, sep = ending, useBytes = TRUE)
    stopifnot(identical(read_tsv(path, colClasses = classes), good))
  }
  compressed <- paste0(path, '.gz')
  con <- gzfile(compressed, 'wt', encoding = 'UTF-8')
  tryCatch(writeLines(lines, con), finally = close(con))
  stopifnot(identical(read_tsv(compressed, colClasses = classes), good))
  writeLines(c('id\tvalue', '\t'), path)
  stopifnot(nrow(read_tsv(path)) == 1L, all(is.na(read_tsv(path))))
  write_tsv(good[0, ], path)
  stopifnot(nrow(read_tsv(path)) == 0L, identical(names(read_tsv(path)), names(good)))
}
check_tsv_reads()
g <- data.frame(locus = 'L1', chr = 1, pos = 1:4, effect_allele = c('A','A','A','C'),
  other_allele = c('C','G','T','G'), beta = c(.2,.3,.1,.4), se = .05,
  p = c(.001,.002,.03,.01), build = 'GRCh38')
e <- g; e$gene_id <- 'TEST'; e$tissue <- 'TEST'; e$sdY <- 1
e$effect_allele[1] <- 'C'; e$other_allele[1] <- 'A'; e$beta[1] <- -.2
# Duplicate required headers must never select the first conflicting column.
invalid_columns <- list(gwas = list(), eqtl = list())
for (kind in names(invalid_columns)) {
  original <- if (kind == 'gwas') g else e
  annotated <- original; annotated$source_note <- 'retained annotation'
  stopifnot(identical(validate_stats(annotated, kind)$source_note, annotated$source_note))
  for (field in c('beta', 'se', 'build', if (kind == 'eqtl') c('gene_id', 'tissue', 'sdY'))) {
    bad <- cbind(original, original[field]); names(bad)[ncol(bad)] <- field
    repeated <- bad
    bad[[ncol(bad)]] <- if (is.numeric(original[[field]])) Inf else 'CONFLICTING'
    path <- tempfile('duplicate-columns-', fileext = '.tsv')
    write_tsv(bad, path)
    parsed <- read_tsv(path)
    stopifnot(identical(names(parsed), names(bad)))
    message <- paste0(kind, ': duplicate required columns: ', field)
    must_fail(validate_stats(parsed, kind), message)
    must_fail(validate_stats(bad, kind), message)
    must_fail(validate_stats(repeated, kind), message)
    invalid_columns[[kind]][[field]] <- parsed
  }
}
# Exercise the real compressed reader without running the analysis entry point.
check_clean_reader <- function() {
  definitions <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) &&
    identical(x[[2]], as.name('read_clean')), as.list(parse('scripts/05_run_real_coloc.R')))
  stopifnot(length(definitions) == 1L)
  reader <- new.env(parent = environment())
  reader$base <- tempfile('cleaned-input-'); dir.create(reader$base)
  eval(definitions[[1]], reader)
  write_clean <- function(d, path) {
    con <- gzfile(path, 'wt', encoding = 'UTF-8'); on.exit(close(con))
    write.table(d, con, sep = '\t', quote = FALSE, row.names = FALSE, na = 'NA')
  }
  read_raw <- function(path) {
    con <- gzfile(path, 'rt'); on.exit(close(con))
    read.delim(con, stringsAsFactors = FALSE, check.names = FALSE, quote = '', comment.char = '')
  }
  for (kind in names(invalid_columns)) {
    original <- if (kind == 'gwas') g else e
    path <- file.path(reader$base, paste0(kind, '.cleaned.tsv.gz'))
    for (field in names(invalid_columns[[kind]])) {
      repeated <- cbind(original, original[field]); names(repeated)[ncol(repeated)] <- field
      for (bad in list(invalid_columns[[kind]][[field]], repeated)) {
        write_clean(bad, path)
        must_fail(reader$read_clean(kind), paste0(kind, ': duplicate required columns: ', field))
      }
    }
    original$chr <- paste0('chr', original$chr)
    original$effect_allele <- tolower(original$effect_allele)
    original$source_note <- NA_character_; original$key <- 'source annotation'
    write_clean(original, path)
    expected <- read_raw(path)[names(if (kind == 'gwas') g else e)]
    actual <- reader$read_clean(kind)
    stopifnot(identical(actual, expected), all(actual$chr == original$chr),
              identical(actual$effect_allele, original$effect_allele),
              !any(c('source_note', 'key') %in% names(actual)))
  }
}
check_clean_reader()

# Both production gzip boundaries must reject changes to physical row shape.
check_gzip_shapes <- function() {
  write_gz <- function(lines, path) {
    con <- gzfile(path, 'wt', encoding = 'UTF-8'); on.exit(close(con))
    writeLines(lines, con)
  }
  for (script in c('scripts/05_run_real_coloc.R', 'scripts/verify_harmonization.R')) {
    name <- if (grepl('05_run', script, fixed = TRUE)) 'read_clean' else 'read_gz'
    definitions <- Filter(function(x) is.call(x) && identical(x[[1]], as.name('<-')) &&
      identical(x[[2]], as.name(name)), as.list(parse(script)))
    stopifnot(length(definitions) == 1L)
    reader <- new.env(parent = environment())
    reader$base <- tempfile('gzip-shape-'); dir.create(reader$base)
    eval(definitions[[1]], reader)
    for (kind in c('gwas', 'eqtl')) {
      original <- if (kind == 'gwas') g else e
      columns <- names(original)
      original <- original[rep(seq_len(nrow(original)), 2L), ]; rownames(original) <- NULL
      original$pos <- seq_len(nrow(original))
      original$source_note <- c('대장 # "literal', rep('', nrow(original) - 1L))
      text_path <- tempfile(fileext = '.tsv'); write_tsv(original, text_path)
      lines <- readLines(text_path, encoding = 'UTF-8')
      file <- paste0(kind, '.cleaned.tsv.gz'); path <- file.path(reader$base, file)
      load <- function() if (name == 'read_clean') reader$read_clean(kind) else reader$read_gz(file)
      short <- lines; short[2] <- sub('\t[^\t]*$', '', short[2])
      malformed <- list(c(lines[1], paste0('DROPPED_', seq_along(lines[-1]), '\t', lines[-1])),
                        short, c(lines[1:7], paste(lines[8], lines[9], sep = '\t')))
      for (i in seq_along(malformed)) {
        write_gz(malformed[[i]], path)
        expected <- paste0('TSV field count mismatch in ', path, ' at line ', c(2L, 2L, 8L)[i],
                           ': expected ', length(columns) + 1L, ', found ',
                           c(length(columns) + 2L, length(columns), 2L * (length(columns) + 1L))[i])
        must_fail(load(), expected)
      }
      write_gz(c('', lines, ''), path)
      con <- gzfile(path, 'rt')
      expected <- tryCatch(read.delim(con, stringsAsFactors = FALSE, check.names = FALSE,
                                     quote = '', comment.char = ''), finally = close(con))
      if (name == 'read_clean') expected <- expected[columns]
      stopifnot(identical(load(), expected))
    }
  }
}
check_gzip_shapes()

a <- validate_stats(g, 'gwas'); b <- validate_stats(e, 'eqtl')
h <- harmonize_pair(a, b)
stopifnot(nrow(h) == 2, sum(h$allele_flipped) == 1,
          isTRUE(all.equal(h$beta_eqtl_aligned[1], .2)))
bad <- g; bad$se[1] <- 0; must_fail(validate_stats(bad, 'gwas'), 'invalid SE')
bad <- g; bad$p[1] <- -1; must_fail(validate_stats(bad, 'gwas'), 'p must be in (0,1]')
bad <- g; bad$beta[1] <- NA
must_fail(validate_stats(bad, 'gwas'), 'missing values in required fields')
must_fail(validate_stats(rbind(g, g[1, ]), 'gwas'), 'duplicate variant within analysis group')
# Distinct identifier tuples may have the same space-joined representation.
first <- e; first$gene_id <- 'GENE WITH'; first$tissue <- 'SPACE'
second <- e; second$gene_id <- 'GENE'; second$tissue <- 'WITH SPACE'
third <- e; third$locus <- 'L1 GENE'; third$gene_id <- 'WITH'; third$tissue <- 'SPACE'
separate_groups <- rbind(first, second, third)
stopifnot(nrow(validate_stats(separate_groups, 'eqtl')) == nrow(separate_groups))
must_fail(validate_stats(rbind(separate_groups, first[1, ]), 'eqtl'),
          'duplicate variant within analysis group')
bad <- g; bad$chr[1] <- 2
must_fail(validate_stats(bad, 'gwas'), 'each locus must lie on a single chromosome')
stopifnot(nrow(harmonize_pair(a[0, ], b)) == 0)
# sdY describes the gene/tissue phenotype, including variants later excluded.
bad <- e; bad$sdY[1] <- 2
invalid_sdY <- list(shared = bad)
bad <- e; bad$sdY[3] <- 2
invalid_sdY$palindromic <- bad
bad <- e; bad$pos[1] <- 1000; bad$sdY[1] <- 2
invalid_sdY$unshared <- bad
other_locus <- e; other_locus$locus <- 'L2'
stopifnot(nrow(validate_stats(rbind(e, other_locus), 'eqtl')) == 2 * nrow(e))
other_locus$sdY <- 2
invalid_sdY$across_loci <- rbind(e, other_locus)
for (bad in invalid_sdY) {
  must_fail(validate_stats(bad, 'eqtl'), 'sdY must be constant within gene/tissue')
}
other_gene <- e; other_gene$gene_id <- 'OTHER_GENE'; other_gene$sdY <- 2
other_tissue <- e; other_tissue$tissue <- 'OTHER_TISSUE'; other_tissue$sdY <- 3
stopifnot(nrow(validate_stats(rbind(e, other_gene, other_tissue), 'eqtl')) == 3 * nrow(e))
source('config.R')
meta <- list(full_region_gwas = TRUE, full_region_eqtl = TRUE,
  allele_strand = 'forward', gwas_source = 'test', eqtl_source = 'test')
outdir <- tempfile('rejected-coloc-')
protected <- tempfile('preserved-coloc-'); dir.create(protected)
sentinel <- file.path(protected, 'coloc_sensitivity.tsv')
writeLines('PREVIOUS COMPLETE OUTPUT', sentinel)
before <- tools::md5sum(sentinel)
for (kind in names(invalid_columns)) {
  for (field in names(invalid_columns[[kind]])) {
    for (destination in c(outdir, protected)) {
      must_fail(run_coloc(if (kind == 'gwas') invalid_columns[[kind]][[field]] else g,
                          if (kind == 'eqtl') invalid_columns[[kind]][[field]] else e,
                          meta, config, destination),
                paste0(kind, ': duplicate required columns: ', field))
      stopifnot(!dir.exists(outdir), identical(list.files(protected), basename(sentinel)),
                identical(tools::md5sum(sentinel), before))
    }
  }
}
invalid_priors <- list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, -1e-5,
                      c(1e-5, NA_real_), c(1e-5, -1e-5), '1e-5', TRUE, 1+0i, list(1e-5))
for (priors in invalid_priors) {
  bad_config <- config; bad_config$p12 <- priors
  must_fail(run_coloc(g, e, meta, bad_config, outdir), 'Invalid config$p12')
}
for (prior_name in c('p1', 'p2')) {
  for (priors in c(invalid_priors, list(c(1e-5, 1e-4)))) {
    bad_config <- config; bad_config[[prior_name]] <- priors
    must_fail(run_coloc(g, e, meta, bad_config, outdir), paste0('Invalid config$', prior_name))
  }
}
invalid_qc <- list(
  min_shared_snps = list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, 0, -1, 1.5,
                         c(1, 2), '50', TRUE, 1+0i, list(1)),
  pp4_threshold = list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, -.01, 1.01,
                      c(.5, .8), '0.8', TRUE, 1+0i, list(.8)))
for (field in names(invalid_qc)) {
  for (value in invalid_qc[[field]]) {
    bad_config <- config; bad_config[[field]] <- value
    must_fail(run_coloc(g, e, meta, bad_config, outdir), paste0('Invalid config$', field))
  }
}
for (bad in invalid_sdY) {
  must_fail(run_coloc(g, bad, meta, config, outdir), 'sdY must be constant within gene/tissue')
}
for (field in c('full_region_gwas', 'full_region_eqtl')) {
  bad_meta <- meta; bad_meta[[field]] <- FALSE
  must_fail(run_coloc(g, e, bad_meta, config, outdir),
            'Coloc requires unthresholded regional statistics for both traits')
}
bad_meta <- meta; bad_meta$allele_strand <- 'reverse'
must_fail(run_coloc(g, e, bad_meta, config, outdir), 'Confirm forward-strand alleles')
for (field in c('gwas_source', 'eqtl_source')) {
  bad_meta <- meta; bad_meta[[field]] <- ''
  must_fail(run_coloc(g, e, bad_meta, config, outdir), 'Record both data sources in metadata')
}
bad <- g; bad$build <- 'GRCh37'
must_fail(run_coloc(bad, e, meta, config, outdir), 'Genome build mismatch')
bad <- e; bad$build <- 'GRCh37'
must_fail(run_coloc(g, bad, meta, config, outdir), 'Genome build mismatch')
stopifnot(!dir.exists(outdir))
checks <- c('TSV save safety', 'TSV row widths', 'allele flips', 'ambiguous SNP removal', 'invalid input', 'duplicates',
  'duplicate required columns',
  'compressed input columns',
  'compressed input row widths',
  'identifier tuples', 'single chromosome per locus', 'empty overlap',
  'sdY per gene/tissue', 'prior settings', 'QC settings', 'full-region guard', 'strand guard',
  'source metadata guard', 'build guard')
writeLines(c(paste('PASS:', paste(checks, collapse = ', ')),
  format(Sys.time(), tz = 'UTC', usetz = TRUE)), 'logs/test_results.txt')
cat(readLines('logs/test_results.txt'), sep = '\n')
