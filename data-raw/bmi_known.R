# Builds bmi_known: loci reported for body mass index before gwas_bmi's study.
# Run from the package root: Rscript data-raw/bmi_known.R <file>
#
# <file> is the GWAS Catalog's answer for Speliotes et al. (2010):
# https://www.ebi.ac.uk/gwas/rest/api/v2/associations?pubmed_id=20935630&size=200
devtools::load_all(quiet = TRUE)
j <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[1],
                        simplifyVector = FALSE)
stopifnot(j$page$totalPages == 1)
rows <- lapply(j[["_embedded"]]$associations, function(a) {
  at <- strsplit(a$locations[[1]], ":")[[1]]
  data.frame(SNP = a$snp_allele[[1]]$rs_id, CHR = at[1],
             POS = as.numeric(at[2]), P = a$p_value,
             trait = a$reported_trait[[1]])
})
known <- do.call(rbind, rows)
print(table(known$trait))
known <- known[known$trait == "Body mass index" & known$P < 5e-8, 1:4]
known <- known[order(known$P), ]
known <- known[!duplicated(known$SNP), ]
bmi_known <- validate_gwas(known)
bmi_known <- bmi_known[order(bmi_known$CHR, bmi_known$POS), ]
print(bmi_known, n = 50)
print(table(gwas_known(gwas_bmi, bmi_known)$status))
usethis::use_data(bmi_known, overwrite = TRUE, compress = "xz")
