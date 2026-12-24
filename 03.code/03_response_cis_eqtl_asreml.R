#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(optparse))


fit_pairs <- function(directory, kinship_path) {
    suppressPackageStartupMessages(library(asreml))
    suppressPackageStartupMessages(library(ASRgenomics))
    kin <- as.matrix(read.delim(kinship_path, row.names = 1, check.names = FALSE))
    stopifnot(is.numeric(kin), all(is.finite(kin)),
              !anyDuplicated(rownames(kin)), !anyDuplicated(colnames(kin)),
              setequal(rownames(kin), colnames(kin)))
    kin <- kin[, rownames(kin), drop = FALSE]
    stopifnot(isSymmetric(kin, tol = 1e-8))
    diag(kin) <- diag(kin) + 0.01
    ginv <- G.inverse(kin, sparseform = TRUE)$Ginv.sparse
    files <- sort(list.files(directory, pattern = "\\.txt$", full.names = TRUE))
    if (!length(files)) stop("No model input files (*.txt) in --model-input-dir")
    covariates <- paste0("PC", 1:20)
    # Keep the tested interaction last in the incremental Wald test.
    fixed_formula <- reformulate(
        c("dosage", "Env", covariates, paste0(covariates, ":Env"), "dosage:Env"),
        response = "expression"
    )
    fit_pair <- function(path) {
        d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
        stopifnot(ncol(d) == 24L,
                  identical(names(d)[c(1, 3, 5:24)], c("ID", "Env", covariates)))
        gene <- names(d)[2]
        snp <- names(d)[4]
        names(d)[c(2, 4)] <- c("expression", "dosage")
        stopifnot(nrow(d) > 0L, all(d$Env %in% c(0, 1)),
                  all(d$ID %in% rownames(kin)), !anyDuplicated(d[c("ID", "Env")]))
        d$ID <- factor(d$ID)
        fit <- asreml(fixed = fixed_formula, random = ~vm(ID, ginv),
                      residual = ~idv(units),
                      na.action = na.method(y = "include", x = "include"), data = d)
        if (!isTRUE(fit$converge)) stop("Nonconverged fit: ", gene, " ", snp)
        coefs <- summary(fit, coef = TRUE)$coef.fixed
        wald <- wald.asreml(fit, denDF = "none", ssType = "incremental")
        if (is.null(dim(wald))) wald <- wald$Wald
        term <- intersect(c("dosage:Env", "Env:dosage"), rownames(coefs))
        wterm <- intersect(c("dosage:Env", "Env:dosage"), rownames(wald))
        stopifnot(length(term) == 1L, length(wterm) == 1L,
                  all(c("solution", "std error") %in% colnames(coefs)),
                  "Pr(Chisq)" %in% colnames(wald))
        data.frame(Gene = gene, SNP = snp, Beta = coefs[term, "solution"],
                   SE = coefs[term, "std error"], P = wald[wterm, "Pr(Chisq)"])
    }
    do.call(rbind, lapply(files, fit_pair))
}


adjust_tests <- function(tests) {
    tests <- tests[, c("Gene", "SNP", "Beta", "SE", "P")]
    if (!nrow(tests) || anyNA(tests[c("Gene", "SNP")]) ||
        any(tests$Gene == "" | tests$SNP == "")) {
        stop("Expected nonempty Gene and SNP identifiers")
    }
    if (anyDuplicated(tests[c("Gene", "SNP")])) {
        stop("Each Gene/SNP pair must occur exactly once")
    }
    if (!all(is.finite(as.matrix(tests[c("Beta", "SE", "P")])))) {
        stop("Non-finite Wald input: supply a complete family of fitted tests")
    }
    if (any(tests$SE <= 0 | tests$P < 0 | tests$P > 1)) {
        stop("Expected positive SE and 0 <= P <= 1")
    }
    names(tests)[names(tests) == "P"] <- "P_Wald"
    # Retain the archived zero-P substitution only in the BH input.
    tests$P_for_BH <- ifelse(tests$P_Wald == 0, 2.2e-16, tests$P_Wald)
    tests$Q <- p.adjust(tests$P_for_BH, method = "BH")
    tests[order(tests$Q, tests$Gene, tests$SNP), ]
}


select_matrix_rows <- function(path, identifiers) {
    stream <- file(path, open = "rt", encoding = "UTF-8")
    on.exit(close(stream))
    header <- sub("^\ufeff", "", readLines(stream, n = 1L, warn = FALSE))
    samples <- strsplit(header, "\t", fixed = TRUE)[[1]][-1]
    if (!length(samples) || any(samples == "") || anyDuplicated(samples)) {
        stop("Missing or duplicate accession columns in ", path)
    }
    selected <- list()
    repeat {
        lines <- readLines(stream, n = 1000L, warn = FALSE)
        if (!length(lines)) break
        keep <- sub("\t.*", "", lines) %in% identifiers
        if (any(keep)) selected[[length(selected) + 1L]] <- lines[keep]
    }
    text <- paste(c(header, unlist(selected, use.names = FALSE)), collapse = "\n")
    data <- read.delim(text = text, row.names = 1, check.names = FALSE,
                       stringsAsFactors = FALSE)
    if (!setequal(rownames(data), identifiers)) {
        stop("Missing requested identifiers in ", path)
    }
    as.matrix(data)
}


classify_allele_response <- function(pairs, control_path, salt_path, dosage_path) {
    empty <- data.frame(
        Gene = character(), SNP = character(), n_major = integer(), n_minor = integer(),
        major_control_mean_CPM = numeric(), major_salt_mean_CPM = numeric(),
        minor_control_mean_CPM = numeric(), minor_salt_mean_CPM = numeric(),
        major_log2FC = numeric(), minor_log2FC = numeric(), response_category = character()
    )
    if (!nrow(pairs)) return(empty)
    control <- select_matrix_rows(control_path, unique(pairs$Gene))
    salt <- select_matrix_rows(salt_path, unique(pairs$Gene))
    dosage <- select_matrix_rows(dosage_path, unique(pairs$SNP))
    if (!setequal(colnames(control), colnames(salt)) ||
        !all(colnames(control) %in% colnames(dosage))) {
        stop("Missing or inconsistent accession IDs in CPM or dosage matrices")
    }
    salt <- salt[, colnames(control), drop = FALSE]
    dosage <- dosage[, colnames(control), drop = FALSE]
    rows <- lapply(seq_len(nrow(pairs)), function(i) {
        gene <- pairs$Gene[i]
        snp <- pairs$SNP[i]
        genotype <- dosage[snp, ]
        if (!all(genotype[!is.na(genotype)] %in% c(0, 1, 2))) {
            stop("Expected 0, 1, 2 or missing dosage for ", snp)
        }
        ck <- control[gene, ]
        sa <- salt[gene, ]
        if (!all(is.finite(c(ck, sa))) || min(ck, sa) < 0) {
            stop("Expected finite, nonnegative CPM for ", gene)
        }
        major <- !is.na(genotype) & genotype == 0
        minor <- !is.na(genotype) & genotype == 2
        if (!any(major) || !any(minor)) {
            stop("Both homozygous classes are required for ", snp)
        }
        means <- c(mean(ck[major]), mean(sa[major]), mean(ck[minor]), mean(sa[minor]))
        major_fc <- log2((means[2] + 1) / (means[1] + 1))
        minor_fc <- log2((means[4] + 1) / (means[3] + 1))
        use_major <- abs(major_fc) > abs(minor_fc)
        allele <- if (use_major) "Major" else "Minor"
        fc <- if (use_major) major_fc else minor_fc
        data.frame(
            Gene = gene, SNP = snp, n_major = sum(major), n_minor = sum(minor),
            major_control_mean_CPM = means[1], major_salt_mean_CPM = means[2],
            minor_control_mean_CPM = means[3], minor_salt_mean_CPM = means[4],
            major_log2FC = major_fc, minor_log2FC = minor_fc,
            response_category = paste(allele, if (fc > 0) "salt" else "control")
        )
    })
    do.call(rbind, rows)
}


main <- function() {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
    release_dir <- dirname(dirname(normalizePath(script, winslash = "/")))
    project_dir <- normalizePath(file.path(release_dir, "..", "..", ".."), winslash = "/")
    archive_dir <- file.path(project_dir, "04.eqtl", "03.reqtl", "02.asreml")
    parser <- OptionParser(
        description = "Identify response cis-eQTLs with ASReml-R genotype-by-condition Wald tests.",
        option_list = list(
            make_option("--model-input-dir", dest = "model_input_dir", type = "character",
                        help = "Directory of per-pair model inputs; defaults to the project archive"),
            make_option("--kinship", type = "character", default = file.path(archive_dir, "kin.txt"),
                        help = "Named accession-by-accession kinship matrix"),
            make_option("--wald", type = "character",
                        help = "Use existing Gene/SNP/Beta/SE/P tests instead of fitting models"),
            make_option("--control-cpm", dest = "control_cpm", type = "character",
                        default = file.path(release_dir, "01.data", "expression_control_CPM.tsv")),
            make_option("--salt-cpm", dest = "salt_cpm", type = "character",
                        default = file.path(release_dir, "01.data", "expression_salt-stress_CPM.tsv")),
            make_option("--dosage", type = "character",
                        default = file.path(dirname(archive_dir), "826sample_snp.txt"),
                        help = "SNP-by-accession TSV; original coding 0=Major and 2=Minor"),
            make_option("--skip-allele-response", dest = "skip_allele_response",
                        action = "store_true", default = FALSE,
                        help = "Output association results and eGenes without allele classification"),
            make_option("--output-dir", dest = "output_dir", type = "character",
                        help = "Output directory (required)")
        )
    )
    args <- parse_args(parser)
    if (is.null(args$output_dir)) stop("--output-dir is required")
    if (!is.null(args$wald) && !is.null(args$model_input_dir)) {
        stop("Use either --wald or --model-input-dir, not both")
    }
    if (is.null(args$wald)) {
        if (is.null(args$model_input_dir)) args$model_input_dir <- file.path(archive_dir, "file")
        tests <- fit_pairs(args$model_input_dir, args$kinship)
    } else {
        tests <- read.delim(args$wald, check.names = FALSE, stringsAsFactors = FALSE)
    }
    tests <- adjust_tests(tests)
    significant <- tests[tests$Q < 0.05, , drop = FALSE]
    gene_snps <- split(significant$SNP, significant$Gene)
    egenes <- data.frame(
        Gene = as.character(names(gene_snps)), n_significant_pairs = as.integer(lengths(gene_snps)),
        significant_snps = vapply(gene_snps, paste, character(1), collapse = "|")
    )
    categories <- NULL
    if (!args$skip_allele_response) {
        categories <- classify_allele_response(significant, args$control_cpm,
                                              args$salt_cpm, args$dosage)
    }
    dir.create(args$output_dir, recursive = TRUE, showWarnings = FALSE)
    outputs <- list(response_cis_eqtl_all.tsv = tests,
                    response_cis_eqtl_significant.tsv = significant,
                    response_cis_egenes.tsv = egenes)
    if (!is.null(categories)) outputs$allele_response_by_pair.tsv <- categories
    options(digits = 17)
    for (name in names(outputs)) {
        write.table(outputs[[name]], file.path(args$output_dir, name),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    }
    if (!is.null(categories)) print(table(categories$response_category))
    cat(nrow(tests), "tested gene-SNP pairs;", nrow(significant), "have BH Q < 0.05 (",
        length(unique(significant$Gene)), "distinct genes).\n")
}


main()
