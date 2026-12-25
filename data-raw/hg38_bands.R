# Builds hg38_bands. Run from the package root:
# Rscript data-raw/hg38_bands.R <cytoBandIdeo.txt.gz>
# https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBandIdeo.txt.gz
devtools::load_all(quiet = TRUE)
b <- read.delim(gzfile(commandArgs(trailingOnly = TRUE)[1]), header = FALSE,
                col.names = c("chr", "start", "end", "band", "stain"))
b <- b[b$chr %in% paste0("chr", c(1:22, "X", "Y")), ]
b$chr <- sub("chr", "", b$chr)
b <- b[order(match(b$chr, c(1:22, "X", "Y")), b$start), ]
rownames(b) <- NULL
hg38_bands <- b
str(hg38_bands)
usethis::use_data(hg38_bands, overwrite = TRUE, compress = "xz")
