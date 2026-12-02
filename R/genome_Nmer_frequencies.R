
#' Calculate N-mer Frequencies in Genomic Sequences
#'
#' This function calculates the frequencies of N-mers (specified by the user) in genomic sequences
#' provided as a FASTA object. It is designed to efficiently process large genomic sequences by
#' optionally limiting the analysis to the first `stop` positions of each chromosome. The results
#' are summarized in a data.table showing the counts of each N-mer across all processed sequences.
#'
#' @param genome A FASTA object as read by `seqinr::read.fasta()`. This should be a list where
#'        each element represents a chromosome or sequence, with names corresponding to chromosome
#'        or sequence identifiers.
#' @param Nmer An integer specifying the size of the N-mer to analyze.
#' @param stop An optional integer. If provided, the analysis is limited to the first `stop`
#'        positions of each sequence. By default (`NULL`), the entire length of each sequence is
#'        considered.
#'
#' @return A data.table with two columns: `context`, representing the unique N-mers identified across
#'         all sequences, and `N`, representing the sum of occurrences of each N-mer. This table
#'         provides a comprehensive overview of N-mer frequencies within the specified genomic regions.
#'
#' @examples
#' # Assuming `fasta_object` is read using seqinr::read.fasta()
#' Nmer_counts <- calculate_Nmer_frequencies(fasta_object, Nmer = 3, stop = 10000)
#'
#' @import data.table
#' @export
genome_Nmer_frequencies <- function(genome, Nmer, stop = NULL) {

  # pre-collapse chromosome strings once
  chrom_strings <- lapply(names(genome), function(n) {
    s <- toupper(paste0(genome[[n]], collapse = ""))
    if (!is.null(stop)) s <- substr(s, 1, stop)
    s
  })
  names(chrom_strings) <- names(genome)

  # count kmers per chromosome and sum across all
  motifs <- do.call(paste0, expand.grid(rep(list(c("A","T","C","G")), Nmer)))

  counts <- integer(length(motifs))
  names(counts) <- motifs

  for (chr in names(chrom_strings)) {
    s   <- chrom_strings[[chr]]
    len <- nchar(s)
    if (len < Nmer) next

    starts <- seq_len(len - Nmer + 1)
    kmers  <- substr(rep(s, length(starts)), starts, starts + Nmer - 1)
    kmers  <- kmers[!grepl("[^ACGT]", kmers)]  # drop ambiguous

    tab <- tabulate(factor(kmers, levels = motifs), nbins = length(motifs))
    counts <- counts + tab
  }

  result <- data.table(context = motifs, N = counts)
  result$TRI <- result$context
  return(result)
}
