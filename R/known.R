#' Split loci into known and novel
#'
#' Finds the lead marker of every locus that passes `threshold` and checks
#' whether a variant you already know about lies within `window` base pairs. If
#' so the locus is `"known"`, otherwise `"novel"`.
#'
#' "Novel" only means that nothing in *your* list is close by, so the answer is
#' as good as the list. It is a distance rule: a new, independent signal next to
#' a known variant still counts as known.
#'
#' @inheritParams gwas_manhattan
#' @param known The variants already reported: a data frame with chromosome and
#'   position (column names are detected as in [validate_gwas()], no p-value
#'   needed), or a character vector of SNP ids that occur in `data`. Positions
#'   must be on the same genome build as `data`.
#' @param window Largest distance in base pairs to a known variant (default
#'   `5e5`). Also separates loci from each other.
#'
#' @return A [tibble][tibble::tibble] with one row per locus, strongest first:
#'   the lead marker, its `status`, the nearest known variant on the chromosome
#'   (`known_snp`) and the `distance` to it in base pairs.
#' @seealso [gwas_manhattan()], whose `known` argument draws the result.
#' @export
#'
#' @examples
#' loci <- gwas_known(gwas_bmi, bmi_known)
#' table(loci$status)
#' subset(loci, status == "novel")
gwas_known <- function(data, known, window = 5e5, threshold = 5e-8) {
  data <- validate_gwas(data)
  leads <- .known_leads(data, known, window, threshold)
  keep <- intersect(c("SNP", "gene", "trait", "CHR", "POS", "P", "status",
                      "known_snp", "distance"), names(leads))
  tibble::as_tibble(leads[, keep, drop = FALSE])
}

.bare_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

# Known variants as SNP, CHR, POS, whatever form the user gave.
.known_table <- function(known, data) {
  if (is.character(known)) {
    m <- match(unique(known), data$SNP)
    if (all(is.na(m))) {
      stop("None of the `known` SNP ids are in `data`. ",
           "Give a data frame with chromosome and position instead.",
           call. = FALSE)
    }
    if (anyNA(m)) {
      message(sprintf(
        "%d of %d known SNP ids are not in `data` and were ignored; a data frame with positions avoids this.",
        sum(is.na(m)), length(m)))
    }
    return(data[m[!is.na(m)], c("SNP", "CHR", "POS")])
  }
  if (!is.data.frame(known)) {
    stop("`known` must be a data frame or a character vector of SNP ids.",
         call. = FALSE)
  }
  if (is.null(.match_column(names(known), "P", NULL))) {
    known$P <- rep(1, nrow(known))
  }
  if (nrow(known) == 0) {
    return(data.frame(SNP = character(), CHR = character(), POS = numeric()))
  }
  validate_gwas(known)[, c("SNP", "CHR", "POS")]
}

.known_leads <- function(data, known, window, threshold) {
  if (is.null(threshold)) {
    stop("`known` needs a `threshold`, because it sorts the loci above it.",
         call. = FALSE)
  }
  known <- .known_table(known, data)
  leads <- .lead_markers(data, threshold, window)
  near <- lapply(seq_len(nrow(leads)), function(i) {
    k <- known[.bare_chr(known$CHR) == .bare_chr(leads$CHR[i]), , drop = FALSE]
    d <- abs(k$POS - leads$POS[i])
    j <- which.min(d)
    if (length(j)) list(k$SNP[j], d[j]) else list(NA_character_, NA_real_)
  })
  leads$known_snp <- vapply(near, `[[`, character(1), 1)
  leads$distance <- vapply(near, `[[`, numeric(1), 2)
  leads$status <- ifelse(!is.na(leads$distance) & leads$distance < window,
                         "known", "novel")
  leads
}

# Give every significant marker the status of the lead marker that stands for it:
# the strongest lead within `window`, not the nearest one, which may be a weaker
# locus next door. Other markers get NA. `leads` is ordered by p-value.
.marker_status <- function(data, leads, window, threshold) {
  status <- rep(NA_character_, nrow(data))
  sig <- which(data$P < threshold)
  group <- .clump_group(data[sig, , drop = FALSE])
  lead_group <- .clump_group(leads)
  for (g in unique(group)) {
    rows <- sig[group == g]
    l <- leads[lead_group == g, , drop = FALSE]
    within <- abs(outer(data$POS[rows], l$POS, "-")) < window
    status[rows] <- l$status[max.col(within, ties.method = "first")]
  }
  status
}

# The signal layers of a Manhattan plot split by status. Both colours differ in
# lightness, and labels differ in fill, so colour is never the only cue.
.known_layers <- function(data, leads, hits, colors, size, interactive) {
  sig <- data[!is.na(data$status), , drop = FALSE]
  if (interactive) {
    sig$.tooltip <- paste0(.tooltip_text(sig), "<br/>Locus: ", sig$status)
  }
  tip <- function(d) {
    if (interactive) d$.tooltip <- sig$.tooltip[match(d$SNP, sig$SNP)]
    d
  }
  leads <- tip(leads)
  hits <- hits[!is.na(hits$status), , drop = FALSE]
  base <- ggplot2::aes(x = .data$cum_pos, y = .data$neg_log10_p,
                       tooltip = .data$.tooltip, data_id = .data$SNP)
  ringed <- function(d, k) {
    .point_geom(interactive, base, data = d, shape = .dot_shape(d, TRUE), colour = "white",
                fill = unname(colors[d$status]), stroke = 0.4,
                size = .lead_size(size) * k)
  }
  list(
    if (nrow(sig)) {
      .point_geom(interactive, base, data = sig, size = size * 1.25,
                  shape = .dot_shape(sig),
                  colour = unname(colors[sig$status]))
    },
    if (nrow(leads)) ringed(leads, 1),
    if (nrow(hits)) ringed(tip(hits), 1.25)
  )
}

# A top-left key with the number of loci of each kind.
.known_key <- function(leads, colors) {
  n <- table(factor(leads$status, names(colors)))
  labels <- sprintf("%s (%d %s)", c("Known", "Novel"), n,
                    ifelse(n == 1, "locus", "loci"))
  key <- data.frame(x = NA_real_, y = NA_real_,
                    kind = factor(names(colors), names(colors)))
  list(
    ggplot2::geom_point(ggplot2::aes(x = .data$x, y = .data$y,
                                     fill = .data$kind),
                        key, shape = 21, colour = "white", size = 3.5,
                        na.rm = TRUE),
    ggplot2::scale_fill_manual(values = colors, labels = labels, name = NULL)
  )
}
