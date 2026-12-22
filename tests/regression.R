library(EpiJAG)

# Independently express the existing C++ formulas in R to check native binding.
# This deliberately uses the historical diagonal-only joint variance.
legacy_r <- function(y, z, mg, b, c, v) {
    iv <- solve(v)
    Q <- list(tcrossprod(z), tcrossprod(mg), tcrossprod(b) / 2,
              tcrossprod(c) / 2)
    I <- lapply(Q, function(x) iv %*% x)
    mu <- vapply(I, function(x) sum(diag(x)), numeric(1))
    S <- outer(seq_len(4), seq_len(4), Vectorize(function(i, j) {
        2 * sum(diag(I[[i]] %*% I[[j]]))
    }))
    u <- vapply(Q, function(x) as.numeric(t(y) %*% iv %*% x %*% iv %*% y),
                numeric(1))
    a <- solve(S, rep(1, 4)); a <- a / sum(a)
    p <- function(u, m, vv) {
        ans <- 1 - stats::pchisq(u / (vv / (2 * m)), 2 * m^2 / vv)
        ifelse(ans == 0, 2e-16, ans)
    }
    c(p(u, mu, diag(S)), p(sum(a*u), sum(a*mu), sum(a^2*diag(S))))
}

set.seed(621)
n <- 60L
y <- matrix(rnorm(n), n, 1)
z <- matrix(rnorm(n), n, 1)
m <- rnorm(n)
mg <- matrix(as.numeric(z) * m - mean(as.numeric(z) * m), n, 1)
J <- model.matrix(~0 + factor(rep(1:5, length.out = n)))
b <- J * as.numeric(z); cmat <- b * m
A <- model.matrix(~0 + factor(rep(1:20, each = 3)))
V <- diag(n) + 0.2 * tcrossprod(A)
reference <- legacy_r(y, z, mg, b, cmat, V)
native <- as.numeric(EpiJAG:::joint_test1(y, z, mg, b, cmat, V))
stopifnot(isTRUE(all.equal(reference, native, tolerance = 1e-8)),
          length(native) == 5, all(is.finite(native)))

set.seed(2026)
d <- epijag_simulate(n_subjects = 100, n_tissues = 5,
                     theta_sd = 0.8, beta = 0.1, phi = 0.1)
original <- do.call(epijag_scan, d)
stopifnot(nrow(original) == 1L, original$n_samples == 500L,
          original$n_subjects == 100L, is.finite(original$p_joint),
          original$p_joint >= 0, original$p_joint <= 1)
# Independent R calculation from the same fitted model and input.
dat <- data.frame(Gene = as.numeric(d$expression), Meth = as.numeric(d$methylation),
                  IND = d$samples$subject_id, Tissue = d$samples$tissue)
fit <- EpiJAG:::.fit_null(dat)
g <- as.numeric(d$genotype[1, match(dat$IND, colnames(d$genotype))]) -
    mean(d$genotype)
B <- fit$J * g
expected <- legacy_r(fit$Yhat, matrix(g, ncol = 1),
                     matrix(g * dat$Meth - mean(g * dat$Meth), ncol = 1),
                     B, B * dat$Meth, fit$V)
pcols <- c("p_genotype", "p_genotype_methylation", "p_genotype_tissue",
           "p_genotype_methylation_tissue", "p_joint")
stopifnot(isTRUE(all.equal(as.numeric(unlist(original[pcols])), expected,
                          tolerance = 1e-7, check.attributes = FALSE)))

# Names, not input order, determine alignment.
rev_d <- d
rev_d$expression <- d$expression[, rev(seq_len(ncol(d$expression))), drop = FALSE]
rev_d$methylation <- d$methylation[, sample(ncol(d$methylation)), drop = FALSE]
rev_d$genotype <- d$genotype[, sample(ncol(d$genotype)), drop = FALSE]
rev_d$samples <- d$samples[sample(nrow(d$samples)), ]
rev_result <- do.call(epijag_scan, rev_d)
stopifnot(isTRUE(all.equal(original$p_joint, rev_result$p_joint, tolerance = 1e-5)))

# Missing expression is handled pairwise; missing genotype is flagged.
missing <- d
missing$expression[1, 3] <- NA_real_
miss_res <- do.call(epijag_scan, missing)
stopifnot(miss_res$n_samples == original$n_samples - 1L, is.finite(miss_res$p_joint))
missing$genotype[1, 1] <- NA_real_
miss_res <- do.call(epijag_scan, missing)
stopifnot(identical(miss_res$status, "missing_genotype"), is.na(miss_res$p_joint))
mono <- d
mono$genotype[1, ] <- 1
mono_res <- do.call(epijag_scan, mono)
stopifnot(identical(mono_res$status, "monomorphic"), is.na(mono_res$p_joint))

# Multiple SNPs and candidate filtering.
multi <- d
multi$genotype <- rbind(multi$genotype, snp2 = rep(c(0, 1, 2, 1), 25))
multi$pairs <- data.frame(gene = "gene1", cpg = "cpg1", snp = c("snp1", "snp2"))
multi_res <- do.call(epijag_scan, multi)
stopifnot(nrow(multi_res) == 2, identical(multi_res$snp, c("snp1", "snp2")),
          isTRUE(all.equal(multi_res$q_joint, p.adjust(multi_res$p_joint, "BH"))),
          isTRUE(all.equal(multi_res$p_joint[1], original$p_joint, tolerance = 1e-7)))
invalid <- d
invalid$samples$sample_id[1] <- "not_in_matrix"
stopifnot(inherits(try(do.call(epijag_scan, invalid), silent = TRUE), "try-error"))
cat("EpiJAG regression tests passed.\n")
