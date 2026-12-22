# EpiJAG

**Joint multi-tissue eQTL mapping with DNA methylation**

EpiJAG is the proposed R package follow-up to [JAGUAR](https://github.com/cramanuj/JAGUAR). It implements the historical joint score test introduced by Acharya, Owzar and Allen (2017) for detecting genetic associations with gene expression while leveraging DNA methylation measured across tissues from the same individuals.

**Development status:** version 0.1.0, source-package draft. The original score kernel is retained for reproducibility. Compilation, regression tests, statistical calibration and licensing must be verified before a public release or production analysis.

## Scientific rationale

JAGUAR jointly models genotype effects across tissues while accounting for correlated observations from the same individual. EpiJAG additionally incorporates methylation, allowing discovery of genetic associations that depend on methylation or vary by tissue. It accommodates four genetic association components:

| Component | Interpretation | Result |
|---|---|---|
| Additive genotype | Shared genetic effect across tissues | `p_genotype` |
| Genotype × methylation | Shared genotype-by-methylation interaction | `p_genotype_methylation` |
| Genotype × tissue | Tissue-specific genetic effect | `p_genotype_tissue` |
| Genotype × methylation × tissue | Tissue-specific genotype-by-methylation interaction | `p_genotype_methylation_tissue` |
| Joint score | Evidence against the global null | `p_joint` |

The joint null hypothesis sets all four genetic components to zero. The nuisance model includes tissue intercepts, a shared methylation effect, subject random intercepts and tissue-specific methylation random slopes. The null model is estimated by maximum likelihood once per gene–CpG pair and reused for the candidate SNPs, avoiding an alternative-model fit for each SNP.

The published study evaluated the approach in simulations and analyzed gene expression, methylation and genotype data from 150 adult human brain donors. The method can be especially useful when methylation-related genetic heterogeneity is present; it is not guaranteed to outperform JAGUAR when such effects are absent. The test reports associations rather than causal mediation or direction of effect.

Full model (notation of the paper):

```math
Y = J\alpha + G\beta + M\lambda + MG\phi + Au + Bv + Cw + Dx + \xi
```

Here, the genetic targets are beta, phi and the variance components of the tissue-specific random effects v and w. See the [2017 paper](https://doi.org/10.1186/s12859-017-1856-9) for the complete statistical derivation.

## Installation

Install the package dependencies from CRAN:

```r
install.packages(c("Rcpp", "RcppArmadillo", "lme4", "remotes"))
```

EpiJAG contains compiled C++ code. It requires a working R-compatible C++17 toolchain.

For this **local source draft**, extract the archive and, from the directory containing the EpiJAG directory, run:

```bash
R CMD INSTALL EpiJAG
```

After you create and populate a GitHub repository named `EpiJAG` in your own GitHub account, installation would use:

```r
# This URL is proposed; the new repository has not been published.
remotes::install_github("cramanuj/EpiJAG")
```

## Quick start

```r
library(EpiJAG)

set.seed(123)
d <- epijag_simulate(n_subjects = 100, n_tissues = 5, maf = 0.3)
results <- do.call(epijag_scan, d)
results
```

The simulated data contain one gene, one CpG, and one SNP. These are not the original brain cohort.

## Input format

`epijag_scan()` uses five objects:

| Argument | Rows | Columns / fields |
|---|---|---|
| `expression` | Gene or transcript IDs | Unique sample IDs |
| `methylation` | CpG IDs | The same sample IDs |
| `genotype` | SNP IDs | Subject IDs; additive dosage 0–2 |
| `samples` | One row per observation | `sample_id`, `subject_id`, `tissue` |
| `pairs` | Candidate gene–CpG–SNP combinations | `gene`, `cpg`, optional `snp` |

For example:

```r
# IDs must exist in the supplied matrices.
pairs <- data.frame(
  gene = c("GENE1", "GENE1"),
  cpg  = c("cg000001", "cg000001"),
  snp  = c("rs100", "rs200")
)

# expression and methylation have unique sample IDs as column names.
# genotype has subject IDs as column names.
# samples maps each observed sample to its subject and tissue.
result <- epijag_scan(expression, methylation, genotype, samples, pairs)
```

This interface matches identifiers explicitly and does not assume complete
balanced tissue blocks or an arbitrary tissue ordering. Expression and
methylation missingness is handled via pairwise complete observations.
SNPs with missing genotypes in the study cohort are not tested in this version;
those with no variation in the retained subjects are also skipped.

The supplied candidate table determines which pairs and variants to test. For
cis mapping, construct the table beforehand using consistent genome builds,
gene transcription start sites, CpG positions and SNP coordinates. The original
paper paired CpG sites near a transcript's TSS and evaluated nearby cis-SNPs.
The legacy analysis used a 100 kb SNP window. If `snp` is omitted, **every SNP**
in the genotype matrix is tested for each gene–CpG pair. Restrict the candidates
for practical genome-scale analyses.

## Interpretation and quality control

- `p_joint` is the historical combined score-test p-value.
- The four component p-values are calculated under the joint null. They
  do not isolate conditional effects after adjusting for all other genetic
  terms and should not be treated as effect sizes.
- `q_joint` applies BH adjustment to joint p-values within a single call.
  If splitting a scan into batches, adjust across the intended analysis family
  after combining batches; within-batch adjustment is not global FDR control.
- Inspect `status` and `detail`. Null-fit and score failures return NA;
  monomorphic or incompletely genotyped variants are skipped.
  Singular null models and optimizer/score warnings are flagged.
- Preprocess expression, methylation, genotype and technical factors appropriately.
  This draft does not yet model additional covariates, ancestry, batch effects,
  kinship, multiple visits per subject-tissue, or cell-type composition.
- For discovery work, use appropriate QC, type I error and power simulations
  and independent replication. The package does **not** perform causal mediation.

## Source fidelity and outstanding statistical work

The historical C++ source in `src/joint_test.cpp` is unchanged from the
[original R/C++ repository](https://github.com/cramanuj/Epigen_Rcodes)
(commit 0c97121af6d67fbf5baaafaa80f31e3a110da3db). The wrapper was rewritten
for modern R packages: it uses registered native calls, documented named inputs,
explicit subject/tissue matching, named variance-component extraction,
dimension-preserving operations and per-test error reporting. The original
research scripts are preserved in `inst/original/` for provenance only.
They are not automatically run or modernized.

**Important:** the historical kernel chooses weights using a full score
covariance matrix, but computes the final weighted-score variance by summing
only its diagonal terms. The variance of a weighted sum generally also includes
the cross-covariance terms. This should be reconciled with the published
derivation and original simulations before scientific release. The historical
kernel also uses explicit covariance inverses and computes upper-tail
probabilities by subtraction, with a 2e-16 floor for zero. These decisions are
preserved rather than silently altered. Calibration of the historical joint
p-values and stability around singular designs remain to be verified.

The standalone historical three-way interaction test and comparison workflows
are preserved as source but are not part of the exported API in this draft.
The component three-way score in the main joint test is not the standalone
conditional variance-component test.

## Local validation

From the parent directory:

```bash
R CMD build EpiJAG
R CMD check --no-manual EpiJAG_0.1.0.tar.gz
R CMD INSTALL EpiJAG
Rscript EpiJAG/tests/regression.R
```

Tests cover agreement with an independent R transcription of the original
kernel, ordering invariance, single-variant inputs, missingness, monomorphic
variants and invalid IDs. The CI workflow is provided for future GitHub runs.
Neither R nor the R package compiler was available in the drafting environment;
these tests have not yet been executed there.

## Citation

Acharya CR, Owzar K, Allen AS. Mapping eQTL by leveraging multiple tissues and
DNA methylation. *BMC Bioinformatics*. 2017;18:455.
[doi:10.1186/s12859-017-1856-9](https://doi.org/10.1186/s12859-017-1856-9).

Original JAGUAR:
[https://github.com/cramanuj/JAGUAR](https://github.com/cramanuj/JAGUAR).
Original manuscript:
[EPIGEN](https://github.com/cramanuj/EPIGEN).
Original analysis:
[Epigen_Rcodes](https://github.com/cramanuj/Epigen_Rcodes).

## License

The original EPIGEN analysis repository does not specify a software license.
This is a private source draft for the original author's review. Select a
distribution license with the rights holders and confirm the maintainer contact
before public publication. JAGUAR's GPL-2 license is one possible choice if
authorized by the rights holders.
