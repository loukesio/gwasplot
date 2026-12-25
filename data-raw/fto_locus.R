# Builds fto_locus: association, genes and LD for chr16:53.45-54.15 Mb (GRCh38).
# Run from the package root: Rscript data-raw/fto_locus.R <folder>
#
# <folder> holds four files (about 7 MB):
#
# fto_gwas.tsv  rows of the harmonised GWAS Catalog file for GCST002783 in the
#               region; columns hm_rsid, hm_chrom, hm_pos, hm_other_allele,
#               hm_effect_allele, p_value (cut -f2-6,19)
# fto.vcf.gz    tabix -h <1000G>/1kGP_high_coverage_Illumina.chr16.filtered.
#               SNV_INDEL_SV_phased_panel.vcf.gz chr16:53450000-54150000
#               <1000G> = https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/
#               data_collections/1000G_2504_high_coverage/working/
#               20220422_3202_phased_SNV_INDEL_SV
# panel.txt     https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
#               integrated_call_samples_v3.20130502.ALL.panel
# genes.json    https://rest.ensembl.org/overlap/region/human/
#               16:53400000-54200000?feature=gene;feature=transcript;
#               feature=exon;content-type=application/json
devtools::load_all(quiet = TRUE)
dir <- commandArgs(trailingOnly = TRUE)[1]
path <- function(f) file.path(dir, f)

# --- Association: every SNP of the study in the region, not thinned
g <- read.delim(path("fto_gwas.tsv"))
gwas <- data.frame(SNP = g$hm_rsid, CHR = g$hm_chrom, POS = g$hm_pos,
                   P = g$p_value,
                   gene = ifelse(g$hm_rsid == "rs1421085", "FTO", NA))
gwas <- validate_gwas(gwas)
gwas <- gwas[order(gwas$POS), ]
stopifnot(!anyDuplicated(gwas$SNP))

# --- LD: r2 between phased haplotypes of the 503 unrelated Europeans
panel <- read.delim(path("panel.txt"), header = FALSE, skip = 1)
eur <- panel$V1[panel$V3 == "EUR"]
lines <- readLines(gzfile(path("fto.vcf.gz")))
head <- strsplit(grep("^#CHROM", lines, value = TRUE), "\t")[[1]]
stopifnot(eur %in% head)
lines <- lines[!startsWith(lines, "#")]
site <- do.call(rbind, strsplit(sub("^(([^\t]*\t){5}).*", "\\1", lines), "\t"))
key <- function(pos, a, b) paste(pos, pmin(a, b), pmax(a, b))
m <- match(key(g$hm_pos, g$hm_other_allele, g$hm_effect_allele),
           key(site[, 2], site[, 4], site[, 5]))
found <- which(!is.na(m))
cols <- match(eur, head)
hap <- vapply(strsplit(lines[m[found]], "\t"), function(f) {
  gt <- substr(f[cols], 1, 3)
  stopifnot(grepl("^[01][|][01]$", gt))
  as.integer(c(substr(gt, 1, 1), substr(gt, 3, 3)))
}, integer(2 * length(eur)))
colnames(hap) <- g$hm_rsid[found]
hap <- hap[, apply(hap, 2, var) > 0]
ld <- round(ld_r2(hap), 2)
ld <- ld[order(match(colnames(ld), gwas$SNP)), order(match(colnames(ld), gwas$SNP))]

# --- Genes: protein-coding genes with the exons of the canonical transcript
j <- jsonlite::fromJSON(path("genes.json"))
gene <- j[j$feature_type == "gene" & j$biotype == "protein_coding", ]
canon <- sub("\\..*", "", gene$canonical_transcript)
exon <- j[j$feature_type == "exon" & j$Parent %in% canon, ]
strand <- function(x) ifelse(x > 0, "+", "-")
genes <- rbind(
  data.frame(gene = gene$external_name, start = gene$start, end = gene$end,
             strand = strand(gene$strand), type = "gene"),
  data.frame(gene = gene$external_name[match(exon$Parent, canon)],
             start = exon$start, end = exon$end,
             strand = strand(exon$strand), type = "exon")
)
genes <- genes[order(genes$gene, genes$type != "gene", genes$start), ]
rownames(genes) <- NULL

fto_locus <- list(gwas = gwas, ld = ld, genes = genes)
str(fto_locus, max.level = 1)
cat(sum(gwas$P < 5e-8), "significant;", ncol(ld), "of", nrow(gwas), "with LD\n")
print(table(genes$gene, genes$type))
usethis::use_data(fto_locus, overwrite = TRUE, compress = "xz")
