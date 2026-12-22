#' Reproducible synthetic multi-tissue data
#' @export
epijag_simulate <- function(n_subjects = 100L, n_tissues = 5L, maf = 0.3,
                            beta = 0.3, phi = 0.2, gamma_sd = 0.2,
                            delta_sd = 0.2, theta_sd = 0.4, tau_sd = 1,
                            error_sd = 1) {
    counts <- c(n_subjects, n_tissues)
    if (length(counts) != 2L || any(!is.finite(counts)) ||
        any(counts != floor(counts)) || any(counts < 2L))
        stop("n_subjects and n_tissues must be integers >= 2.")
    if (length(maf) != 1L || !is.finite(maf) || maf <= 0 || maf > 0.5)
        stop("maf must be between 0 (exclusive) and 0.5.")
    sd <- c(gamma_sd, delta_sd, theta_sd, tau_sd, error_sd)
    if (length(sd) != 5L || any(!is.finite(sd)) || any(sd < 0) ||
        error_sd <= 0 || length(beta) != 1L || length(phi) != 1L ||
        !is.finite(beta) || !is.finite(phi))
        stop("Effects must be finite; SDs non-negative and error_sd positive.")
    ids <- paste0("ID", seq_len(n_subjects))
    tissues <- paste0("T", seq_len(n_tissues))
    samples <- expand.grid(tissue = tissues, subject_id = ids,
                           KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    samples$sample_id <- paste(samples$subject_id, samples$tissue, sep = "_")
    g <- stats::rbinom(n_subjects, 2, maf)
    i <- match(samples$subject_id, ids)
    t <- match(samples$tissue, tissues)
    m <- stats::rnorm(nrow(samples))
    u <- stats::rnorm(n_subjects, sd = tau_sd)
    v <- stats::rnorm(n_tissues, sd = gamma_sd)
    w <- stats::rnorm(n_tissues, sd = delta_sd)
    x <- stats::rnorm(n_tissues, sd = theta_sd)
    y <- 5 + m + beta * g[i] + phi * g[i] * m +
        u[i] + v[t] * g[i] + w[t] * g[i] * m + x[t] * m +
        stats::rnorm(length(m), sd = error_sd)
    list(expression = matrix(y, 1, dimnames = list("gene1", samples$sample_id)),
         methylation = matrix(m, 1, dimnames = list("cpg1", samples$sample_id)),
         genotype = matrix(g, 1, dimnames = list("snp1", ids)),
         samples = samples,
         pairs = data.frame(gene = "gene1", cpg = "cpg1", snp = "snp1"))
}
