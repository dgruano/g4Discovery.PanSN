library(pqsfinder)
library(rtracklayer)
library(Biostrings)

args = commandArgs(trailingOnly=TRUE)
if (length(args) != 4) {
  stop("Specify the fasta file, output file, minimum score, and overlapping flag (1 or 0, for True or False)", call.=FALSE)
}

FastaFile  = args[1]
OutputFile = args[2]
MinScore   = as.numeric(args[3])
Overlapping = as.numeric(args[4])
Strand = "+"  # Hardcoded forward strand now for transcript mode

message("[g4Discovery] FastaFile:   ", FastaFile)
message("[g4Discovery] OutputFile:  ", OutputFile)
message("[g4Discovery] MinScore:    ", MinScore)
message("[g4Discovery] Overlapping: ", Overlapping)

message("[g4Discovery] Reading FASTA file...")
# readDNAStringSet (Biostrings/C++) closes its file handle deterministically on return,
# avoiding the dangling gzip connection that seqinr::read.fasta() left open and that
# caused R's finalizer to emit "Error: unexpected end of input" at script exit.
seq_list <- readDNAStringSet(FastaFile)
n_seqs   <- length(seq_list)
message("[g4Discovery] ", n_seqs, " sequence(s) found")

all_pqs <- DNAStringSet()

for (i in seq_along(seq_list)) {
  seq_name  <- names(seq_list)[i]
  seq       <- toupper(as.character(seq_list[[i]]))
  dnaString <- DNAString(seq)

  message(sprintf("[g4Discovery] [%d/%d] Running pqsfinder on: %s (%d bp)",
                  i, n_seqs, seq_name, nchar(seq)))
  pqs <- pqsfinder(dnaString, strand=Strand, min_score=MinScore, overlapping=(Overlapping == 1))
  message(sprintf("[g4Discovery] [%d/%d] %d PQS candidate(s) found on: %s",
                  i, n_seqs, length(pqs), seq_name))

  if (length(pqs) > 0) {
    pqs_set   <- as(pqs, "DNAStringSet")
    # Replace the generic seqname (first semicolon-delimited field) with the
    # actual sequence name so the Python parser can map results back to contigs.
    names(pqs_set) <- sub("^[^;]*", seq_name, names(pqs_set))
    all_pqs <- c(all_pqs, pqs_set)
  }
}

message(sprintf("[g4Discovery] Total PQS candidates across all sequences: %d", length(all_pqs)))
if (length(all_pqs) > 0) {
  message("[g4Discovery] Writing output to: ", OutputFile)
  writeXStringSet(all_pqs, file=OutputFile, format="fasta")
  message("[g4Discovery] Done.")
} else {
  message("[g4Discovery] No PQS found across all sequences; output file not created.")
}
