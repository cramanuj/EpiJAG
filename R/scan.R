# Author-facing interface to the original joint score kernel.
# No automatic download, dependency installation, or file-system side effects.
.check_matrix <- function(x, label) {
    if (!is.matrix(x) || !is.numeric(x) || any(dim(x) == 0L))
        stop(label, " must be a nonempty numeric matrix.", call. = FALSE)
    for (nms in list(rownames(x), colnames(x))) {
        if (is.null(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms))
            stop(label, " must have unique, nonempty row and column names.", call. = FALSE)
    }
    if (any(is.infinite(x))) stop(label, " contains infinite values.", call. = FALSE)
    storage.mode(x) <- "double"
    x
}

.check_metadata <- function(x, required, label) {
    if (!is.data.frame(x) || !all(required %in% names(x)) || nrow(x) == 0L)
        stop(label, " must be a nonempty data.frame with columns: ",
             paste(required, collapse = ", "), call. = FALSE)
    for (nm in required) {
        x[[nm]] <- as.character(x[[nm]])
        if (anyNA(x[[nm]]) || any(!nzchar(x[[nm]])))
            stop(label, "$", nm, " contains missing or empty IDs.", call. = FALSE)
    }
    x
}

# Extract by grouping and random-effect label rather than positional index.
.variance <- function(fit, group, term) {
    vc <- lme4::VarCorr(fit)
    hits <- which(vapply(seq_along(vc), function(i) {
        identical(names(vc)[i], group) &&
            term %in% rownames(vc[[i]])
    }, logical(1)))
    if (length(hits) != 1L)
        stop("Cannot identify random effect: ", group, "/", term)
    as.numeric(vc[[hits]][term, term])
}

.fit_null <- function(dat) {
    dat$IND <- droplevels(factor(dat$IND))
    dat$Tissue <- droplevels(factor(dat$Tissue))
    if (nlevels(dat$IND) < 2L || nlevels(dat$Tissue) < 2L ||
        nrow(dat) <= nlevels(dat$IND))
        stop("Need multiple tissues and repeated observations across subjects.")
    J <- stats::model.matrix(~ 0 + Tissue, dat)
    if (qr(cbind(J, dat$Meth))$rank < ncol(J) + 1L)
        stop("Methylation is constant or confounded with tissue.")
    fit <- lme4::lmer(Gene ~ 0 + Tissue + Meth + (1 | IND) +
                         (0 + Meth | Tissue),
                     data = dat, REML = FALSE, na.action = stats::na.fail)
    X <- stats::model.matrix(fit)
    Yhat <- matrix(dat$Gene - as.numeric(X %*% lme4::fixef(fit)), ncol = 1L)
    A <- stats::model.matrix(~ 0 + IND, dat)
    D <- J * dat$Meth
    V <- stats::sigma(fit)^2 * diag(nrow(dat)) +
        .variance(fit, "IND", "(Intercept)") * tcrossprod(A) +
        .variance(fit, "Tissue", "Meth") * tcrossprod(D)
    if (any(!is.finite(V))) stop("Non-finite null covariance.")
    chol(V) # positive-definiteness check
    list(Yhat = Yhat, V = V, J = J,
         singular = lme4::isSingular(fit))
}

.score_one <- function(g, meth, fit) {
    Z <- matrix(g, ncol = 1L)
    MG <- matrix(g * meth - mean(g * meth), ncol = 1L)
    B <- fit$J * g
    C <- B * meth
    # The historical C++ kernel computes all five score-test p-values.
    p <- as.numeric(joint_test1(fit$Yhat, Z, MG, B, C, fit$V))
    if (length(p) != 5L || any(!is.finite(p)) || any(p < 0 | p > 1))
        stop("Historical score kernel returned an invalid p-value.")
    p
}

#' Scan candidate expression-methylation-variant associations
#' @export
epijag_scan <- function(expression, methylation, genotype, samples, pairs,
                        adjust = TRUE) {
    expression <- .check_matrix(expression, "expression")
    methylation <- .check_matrix(methylation, "methylation")
    genotype <- .check_matrix(genotype, "genotype")
    if (any(genotype < 0 | genotype > 2, na.rm = TRUE))
        stop("genotype must contain additive dosages in [0, 2] or NA.")
    samples <- .check_metadata(samples, c("sample_id", "subject_id", "tissue"), "samples")
    if (anyDuplicated(samples$sample_id) ||
        anyDuplicated(samples[c("subject_id", "tissue")]))
        stop("Each sample and subject-tissue combination must be unique.")
    if (!setequal(samples$sample_id, colnames(expression)) ||
        !setequal(samples$sample_id, colnames(methylation)))
        stop("Expression/methylation sample IDs must match samples exactly.")
    subjects <- unique(samples$subject_id)
    if (!all(subjects %in% colnames(genotype)))
        stop("Genotype is missing subjects present in samples.")
    samples <- samples[match(colnames(expression), samples$sample_id), , drop = FALSE]
    methylation <- methylation[, samples$sample_id, drop = FALSE]
    genotype <- genotype[, subjects, drop = FALSE]
    have_snp <- "snp" %in% names(pairs)
    ids <- c("gene", "cpg", if (have_snp) "snp")
    pairs <- unique(.check_metadata(pairs, ids, "pairs")[ids])
    if (!all(pairs$gene %in% rownames(expression)) ||
        !all(pairs$cpg %in% rownames(methylation)) ||
        (have_snp && !all(pairs$snp %in% rownames(genotype))))
        stop("pairs includes IDs absent from input matrices.")
    if (!is.logical(adjust) || length(adjust) != 1L || is.na(adjust))
        stop("adjust must be TRUE or FALSE.")

    gene_cpg <- unique(pairs[c("gene", "cpg")])
    output <- vector("list", nrow(gene_cpg))
    for (i in seq_len(nrow(gene_cpg))) {
        gene <- gene_cpg$gene[i]; cpg <- gene_cpg$cpg[i]
        snps <- if (have_snp) {
            pairs$snp[pairs$gene == gene & pairs$cpg == cpg]
        } else rownames(genotype)
        dat <- data.frame(Gene = as.numeric(expression[gene, ]),
                          Meth = as.numeric(methylation[cpg, ]),
                          IND = samples$subject_id, Tissue = samples$tissue,
                          stringsAsFactors = FALSE)
        ok <- stats::complete.cases(dat)
        dat <- dat[ok, , drop = FALSE]
        ans <- data.frame(gene = gene, cpg = cpg, snp = snps,
                          n_samples = nrow(dat), n_subjects = length(unique(dat$IND)),
                          p_genotype = NA_real_, p_genotype_methylation = NA_real_,
                          p_genotype_tissue = NA_real_, p_genotype_methylation_tissue = NA_real_,
                          p_joint = NA_real_, status = "ok", detail = "",
                          stringsAsFactors = FALSE)
        fit_warnings <- character()
        fit <- tryCatch(withCallingHandlers(.fit_null(dat),
            warning = function(w) {
                fit_warnings <<- c(fit_warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }), error = function(e) e)
        if (inherits(fit, "error")) {
            ans$status <- "null_fit_failed"
            ans$detail <- conditionMessage(fit)
        } else {
            for (s in seq_along(snps)) {
                g_ind <- genotype[snps[s], ]
                # Match genotypes by subject identity; average over the input cohort
                # (historical centering on subject-level genotype, not tissue rows).
                if (anyNA(g_ind)) {
                    ans$status[s] <- "missing_genotype"
                    ans$detail[s] <- "Missing genotype in the study cohort."
                    next
                }
                g <- as.numeric(g_ind[match(dat$IND, subjects)] - mean(g_ind))
                if (length(unique(g)) < 2L) {
                    ans$status[s] <- "monomorphic"
                    next
                }
                score_warnings <- character()
                p <- tryCatch(withCallingHandlers(.score_one(g, dat$Meth, fit),
                    warning = function(w) {
                        score_warnings <<- c(score_warnings, conditionMessage(w))
                        invokeRestart("muffleWarning")
                    }), error = function(e) e)
                if (inherits(p, "error")) {
                    ans$status[s] <- "score_failed"
                    ans$detail[s] <- conditionMessage(p)
                } else {
                    ans[s, c("p_genotype", "p_genotype_methylation",
                             "p_genotype_tissue", "p_genotype_methylation_tissue",
                             "p_joint")] <- as.list(p)
                    if (length(fit_warnings) || length(score_warnings))
                        ans$status[s] <- "warning"
                    else if (fit$singular)
                        ans$status[s] <- "singular_null"
                    ans$detail[s] <- paste(unique(c(fit_warnings, score_warnings)), collapse = "; ")
                }
            }
        }
        output[[i]] <- ans
    }
    out <- do.call(rbind, output)
    rownames(out) <- NULL
    if (adjust) out$q_joint <- stats::p.adjust(out$p_joint, method = "BH")
    out
}
