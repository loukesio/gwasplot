#' Body mass index GWAS (GIANT, 2015)
#'
#' Real association results for body mass index from the GIANT consortium's
#' meta-analysis of up to 339,224 people. The table is thinned for plotting:
#' it keeps every SNP with `P < 0.001`, about a quarter of those between 0.001
#' and 0.01, and about 1% of the rest. All 2,042 genome-wide significant
#' autosomal SNPs are present.
#'
#' Because weak associations were thinned, do not use this table for Q-Q
#' plots, genomic inflation or any other statistic that needs all p-values.
#'
#' @format A [tibble][tibble::tibble] with 58,406 rows, one per SNP:
#' \describe{
#'   \item{SNP}{rs identifier (character).}
#'   \item{CHR}{Chromosome 1 to 22 (factor in genomic order).}
#'   \item{POS}{Base-pair position on GRCh38 (numeric).}
#'   \item{P}{Association p-value (numeric).}
#'   \item{gene}{Gene usually named for the locus, for six well-known lead
#'     SNPs; `NA` for all others. A nearby gene is not proof of a causal gene.}
#' }
#' @source Locke AE, Kahali B, Berndt SI, et al. (2015). Genetic studies of
#'   body mass index yield new insights for obesity biology. *Nature* 518,
#'   197-206. \doi{10.1038/nature14177}. GWAS Catalog accession GCST002783. See
#'   `data-raw/gwas_bmi.R` for the preparation.
"gwas_bmi"

#' Example single-trait GWAS results
#'
#' A simulated genome-wide association study over 22 chromosomes with a uniform
#' null background and several injected association peaks. Generated with
#' [simulate_gwas()] using a fixed seed; see `data-raw/make_example_data.R`.
#'
#' @format A [tibble][tibble::tibble] with one row per SNP and columns:
#' \describe{
#'   \item{SNP}{Marker identifier (character).}
#'   \item{CHR}{Chromosome, an ordered factor in natural genomic order.}
#'   \item{POS}{Base-pair position within the chromosome (numeric).}
#'   \item{P}{Association p-value (numeric, in (0, 1]).}
#'   \item{gene}{Made-up gene name, one per 250 kb (character).}
#' }
#' @source Simulated with [simulate_gwas()].
"gwas_example"

#' Example multi-trait GWAS results
#'
#' A simulated study of three traits sharing the same genome layout, each with
#' its own injected association peaks. Intended for the multi-ring circular
#' plot (`gwas_circular()`). Generated with [simulate_gwas()]; see
#' `data-raw/make_example_data.R`.
#'
#' @format A [tibble][tibble::tibble] with one row per SNP-by-trait and columns:
#' \describe{
#'   \item{SNP}{Marker identifier (character).}
#'   \item{CHR}{Chromosome, an ordered factor in natural genomic order.}
#'   \item{POS}{Base-pair position within the chromosome (numeric).}
#'   \item{P}{Association p-value (numeric, in (0, 1]).}
#'   \item{gene}{Made-up gene name, one per 250 kb (character).}
#'   \item{trait}{Trait / phenotype name (character): one of `"height"`,
#'     `"bmi"`, `"glucose"`.}
#' }
#' @source Simulated with [simulate_gwas()].
"gwas_multi"

#' The FTO locus: association, linkage disequilibrium and genes
#'
#' Everything needed to draw one locus with [gwas_locus()]: chromosome 16,
#' 53.45 to 54.15 Mb (GRCh38), around the strongest signal for body mass index.
#'
#' @format A list with three elements:
#' \describe{
#'   \item{gwas}{Tibble of all SNPs tested in the region (`SNP`, `CHR`, `POS`,
#'     `P`, `gene`), from the same study as [gwas_bmi] but not thinned.}
#'   \item{ld}{Matrix of \eqn{r^2} between those SNPs, rounded to two decimals,
#'     from the phased haplotypes of the 503 European-ancestry samples of the
#'     1000 Genomes Project. A few tested SNPs have no match and are absent.}
#'   \item{genes}{Data frame of protein-coding genes (`type` `"gene"`) and the
#'     exons of their canonical transcripts (`type` `"exon"`).}
#' }
#' @source Association: Locke et al. (2015) \doi{10.1038/nature14177}. LD:
#'   1000 Genomes 30x data, Byrska-Bishop et al. (2022)
#'   \doi{10.1016/j.cell.2022.08.004}. Genes: Ensembl. See
#'   `data-raw/fto_locus.R`.
"fto_locus"

#' Body mass index loci known before 2015
#'
#' Variants with `P < 5e-8` in the earlier GIANT study of body mass index
#' (Speliotes et al. 2010), as listed in the GWAS Catalog. Use it as the `known`
#' argument with [gwas_bmi], which comes from the larger 2015 study. It holds one
#' study, not every association reported by then.
#'
#' @format A [tibble][tibble::tibble] with columns `SNP`, `CHR`, `POS` (GRCh38)
#'   and `P`.
#' @source Speliotes EK, Willer CJ, Berndt SI, et al. (2010). Association
#'   analyses of 249,796 individuals reveal 18 new loci associated with body
#'   mass index. *Nature Genetics* 42, 937-948. \doi{10.1038/ng.686}. GWAS
#'   Catalog accession GCST000830. See `data-raw/bmi_known.R`.
"bmi_known"

#' Chromosome bands of the human genome (GRCh38)
#'
#' Cytogenetic bands of chromosomes 1 to 22, X and Y, for [gwas_ideogram()] and
#' the `bands` argument of [gwas_locus()]. For other builds or species, read the
#' matching UCSC cytoBand table, or give one row per chromosome.
#'
#' @format A data frame with one row per band: `chr`, `start` and `end` (base
#'   pairs), `band` (such as `"q12.2"`) and `stain` (Giemsa stain).
#' @source UCSC Genome Browser, table `cytoBandIdeo` for hg38. See
#'   `data-raw/hg38_bands.R`.
"hg38_bands"

#' Good and bad Q-Q plots
#'
#' Four small simulated association studies whose truth is known, for learning to
#' read a Q-Q plot. Each has 4,000 people and 20,000 independent SNPs, tested one by
#' one with linear regression.
#'
#' * **Good**: 25 SNPs have a clear effect and the rest have none.
#' * **In between**: 25 SNPs have a clear effect and all SNPs have a tiny one, as in
#'   a highly polygenic trait. Nothing is wrong, but the plot alone cannot show that.
#' * **Inflated**: *no* SNP has an effect. The people come from two populations that
#'   differ in allele frequencies and in the average of the trait, and the test
#'   ignores this. Every SNP that passes the threshold is a false positive.
#' * **Deflated**: the same people, adjusted for population and then corrected a
#'   second time by dividing by the old lambda. The test is now too strict.
#'
#' @format A data frame with 80,000 rows and the columns `SNP`, `CHR`, `POS`, `P` and
#'   `trait` (the name of the study). Positions are placeholders.
#' @source Simulated; see `data-raw/qq_examples.R`.
#' @seealso [gwas_qq()], [gwas_lambda()]
"qq_examples"
