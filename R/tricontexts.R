#' Trinucleotide context
#'
#' This function obtains the trinucleotide context for a given set of mutations.
#' The context is determined by examining the base pairs immediately flanking
#' the mutation site.
#'
#' @param sites A data.table of mutations. It should contain "CHROM", "POS",
#' "REF", and "ALT" columns, representing chromosome, position, reference allele,
#' and alternate allele, respectively.
#' @param fasta A named list representing the genome sequence. Names of the list
#' should correspond to chromosome names, and each item in the list should be a
#' character vector representing the sequence of the corresponding chromosome.
#'
#' @return A vector of contexts for each mutation.
#' @export

tricontexts <- function(sites, fasta, quiet = FALSE) {

  # Build complement lookup once
  comp_map <- c(A="T", T="A", C="G", G="C")

  # Warn about missing chromosomes
  chroms_not_found <- setdiff(sites[, CHROM], names(fasta))
  if (length(chroms_not_found) > 0) {
    warning("The following chromosomes from 'sites' are not found in the 'fasta': ",
            paste(chroms_not_found, collapse = ", "))
  }

  # Pre-collapse chromosome strings once
  chrom_strings <- list()
  for (chr in unique(sites$CHROM)) {
    if (chr %in% names(fasta)) {
      chrom_strings[[chr]] <- toupper(paste0(fasta[[chr]], collapse = ""))
    }
  }

  chrom  <- sites[, CHROM]
  pos    <- as.integer(sites[, POS])
  ref    <- sites[, REF]
  alt    <- sites[, ALT]
  n      <- length(chrom)

  # Pre-allocate output
  contexts <- character(n)

  # Pull upstream and downstream bases per chromosome in one shot
  up   <- character(n)
  down <- character(n)

  for (chr in unique(chrom)) {
    if (!(chr %in% names(chrom_strings))) next
    idx     <- which(chrom == chr)
    chr_str <- chrom_strings[[chr]]
    chr_len <- nchar(chr_str)

    bad <- pos[idx] > chr_len
    if (any(bad)) stop("POS exceeds chromosome length for rows: ",
                       paste(idx[bad], collapse = ", "))

    # substr is vectorised — extract all positions at once
    up[idx]   <- substr(rep(chr_str, length(idx)), pos[idx] - 1, pos[idx] - 1)
    down[idx] <- substr(rep(chr_str, length(idx)), pos[idx] + 1, pos[idx] + 1)
  }

  # Identify indels and missing chroms — set to NA
  bad_mask <- nchar(ref) != 1 | nchar(alt) != 1 | !(chrom %in% names(chrom_strings))
  contexts[bad_mask] <- NA

  # Build context strings vectorised
  good <- !bad_mask
  context_str <- paste0(up[good], "[", ref[good], ">", alt[good], "]", down[good])

  # SBS canonical pyrimidine bases
  pyrimidine <- ref[good] %in% c("C", "T")

  # For non-pyrimidine, take reverse complement
  needs_flip <- !pyrimidine

  ref_f  <- ref[good]
  alt_f  <- alt[good]
  up_f   <- up[good]
  down_f <- down[good]

  ref_f[needs_flip]  <- comp_map[ref[good][needs_flip]]
  alt_f[needs_flip]  <- comp_map[alt[good][needs_flip]]
  # reverse complement flips up/down
  new_up             <- comp_map[down_f[needs_flip]]
  new_down           <- comp_map[up_f[needs_flip]]
  up_f[needs_flip]   <- new_up
  down_f[needs_flip] <- new_down

  # After building up_f, ref_f, down_f vectors, before final paste:
  valid_bases <- c("A","T","C","G")
  ambig_mask <- !(up_f %in% valid_bases & down_f %in% valid_bases &
                    ref_f %in% valid_bases & alt_f %in% valid_bases)
  contexts[good][ambig_mask] <- NA

  contexts[good] <- paste0(up_f, ref_f, down_f, ">", up_f, alt_f, down_f)

  return(contexts)
}
