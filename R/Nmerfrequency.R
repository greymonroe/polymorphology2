#' N-mer Frequency
#'
#' Calculate the frequency of N-mers in given genomic features.
#'
#' @param features A `data.table` containing genomic features. It must include the columns "CHROM", "START", "STOP", and "ID".
#' @param fasta A named list representing the genome sequence. Names of the list should correspond to chromosome names, and each item in the list should be a character vector representing the sequence of the corresponding chromosome.
#' @param Nmer numeric value (2 would give dimers, 3 would give trimers, etc)
#' @param mode a string that can be either "prop" or "counts" to return either Nmer frequencies as total numbers or proportions.
#' @param chunk_size an integer, the number of rows per chunk for faster processing and lower memory use
#'
#' @return A `data.table` containing the frequency of each N-mer for each genomic feature.
#' @export

Nmerfrequency <- function(features, fasta, Nmer, mode = "prop", parallel = FALSE, chunk_size = 500) {
  required_cols <- c("CHROM", "START", "STOP", "ID")
  if (any(!(required_cols %in% colnames(features)))) {
    stop(paste("Features must contain the columns:", paste(required_cols, collapse = ", ")))
  }
  if (any(!(features$CHROM %in% names(fasta)))) {
    warning(paste("The following CHROM from features are not found in names of fasta object:",
                  paste(features$CHROM[!features$CHROM %in% names(fasta)], collapse = ", ")))
  }

  # Generate all possible N-mers
  motifs <- do.call(paste0, expand.grid(rep(list(c("A", "T", "C", "G")), Nmer)))

  # Pre-collapse chromosome strings once
  chrom_strings <- list()
  for (chr in unique(features$CHROM)) {
    if (chr %in% names(fasta)) {
      chrom_strings[[chr]] <- toupper(paste0(fasta[[chr]], collapse = ""))
    }
  }

  # --- Fast fully-vectorized path for Nmer == 1 ---
  # substr() is vectorized over start/stop, so we extract all sequences in one
  # call per chromosome, then count bases with fixed-string gsub — no per-row
  # loops, no intermediate lists.
  if (Nmer == 1) {
    seqs <- rep(NA_character_, nrow(features))
    for (chr in unique(features$CHROM)) {
      if (chr %in% names(chrom_strings)) {
        idx <- which(features$CHROM == chr)
        seqs[idx] <- stringr::str_sub(chrom_strings[[chr]], features$START[idx], features$STOP[idx])
      }
    }

    count_base <- function(b) {
      counts <- nchar(seqs) - nchar(gsub(b, "", seqs, fixed = TRUE))
      counts[is.na(seqs)] <- 0L
      counts
    }

    A <- count_base("A")
    T_col <- count_base("T")
    C <- count_base("C")
    G <- count_base("G")

    if (mode == "prop") {
      total <- A + T_col + C + G
      total[total == 0L] <- 1L
      A <- A / total; T_col <- T_col / total
      C <- C / total; G <- G / total
    }

    out <- data.table(A = A, T = T_col, C = C, G = G, ID = features$ID)
    setcolorder(out, c(motifs, "ID"))
    return(out)
  }

  # --- General path for Nmer > 1: lazy per-chunk splitting ---
  # Avoids the massive upfront split(features, seq_len(nrow(features))) that
  # previously allocated 1.6 M list elements before any work started.
  getNmercounts <- function(x) {
    chrom <- x[["CHROM"]]
    start <- as.integer(x[["START"]])
    stop  <- as.integer(x[["STOP"]])

    if (!(chrom %in% names(chrom_strings))) {
      row <- as.data.table(matrix(0, nrow = 1, ncol = length(motifs)))
      setnames(row, motifs)
      row[, ID := x[["ID"]]]
      return(row)
    }

    seq_str <- substr(chrom_strings[[chrom]], start, stop)
    len     <- nchar(seq_str)
    starts  <- seq_len(len - Nmer + 1)
    walk    <- substr(rep(seq_str, length(starts)), starts, starts + Nmer - 1)
    walk    <- walk[!grepl("[^ACGT]", walk)]

    counts <- tabulate(factor(walk, levels = motifs), nbins = length(motifs))
    if (mode == "prop") counts <- counts / sum(counts)

    row <- as.data.table(matrix(counts, nrow = 1))
    setnames(row, motifs)
    row[, ID := x[["ID"]]]
    return(row)
  }

  n          <- nrow(features)
  num_chunks <- ceiling(n / chunk_size)

  # Each chunk is split lazily here, not upfront
  process_chunk <- function(chunk_idx) {
    start_row  <- (chunk_idx - 1) * chunk_size + 1
    end_row    <- min(chunk_idx * chunk_size, n)
    chunk      <- features[start_row:end_row]
    chunk_rows <- split(chunk, seq_len(nrow(chunk)))
    rbindlist(lapply(chunk_rows, getNmercounts), fill = TRUE)
  }

  # Parallelise at the chunk level (better than per-row on macOS fork)
  if (parallel) {
    out <- rbindlist(
      parallel::mclapply(seq_len(num_chunks), process_chunk,
                         mc.cores = parallel::detectCores() - 1),
      fill = TRUE
    )
  } else {
    out <- rbindlist(
      pbapply::pblapply(seq_len(num_chunks), process_chunk),
      fill = TRUE
    )
  }

  # ensure all motif columns present and NA -> 0
  empty_dt <- as.data.table(matrix(0, nrow = 0, ncol = length(motifs)))
  setnames(empty_dt, motifs)
  out <- rbind(empty_dt, out, fill = TRUE)
  out[is.na(out)] <- 0

  return(out)
}
