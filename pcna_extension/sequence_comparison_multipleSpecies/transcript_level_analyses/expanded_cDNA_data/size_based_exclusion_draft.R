install.packages("BiocManager")  
BiocManager::install("ShortRead")
library(ShortRead)

folder <- "C:/Users/angel/Downloads/Research project summer/expanded_cDNA_data/expanded_cDNA_amplicons/fastq/BelugacDNAPCNAEx1Ex6"
files <- list.files(folder, pattern = "\\.(fastq|fq)(\\.gz)?$",
                    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (!length(files)) stop("No FASTQ files found. Check the folder path.")
print(files)

#plotting a histogram to properly check reads
reads <- readFastq(files)
bp <- width(sread(reads))

hist(bp[bp >= 550 & bp < 725], breaks = seq(550, 725, by = 5),
     right = FALSE, main = "Beluga read lengths", xlab = "Read length (bp)")
main <- bp >= 580 & bp < 610
small <- bp >= 670 & bp < 690

c(main_peak = sum(main), smaller_peak = sum(small),
  outside_windows = sum(!main & !small))

out <- file.path(dirname(folder), "Beluga_peak_exports")
dir.create(out, showWarnings = FALSE)

writeFastq(reads[main], file.path(out, "Beluga_580-609bp.fastq.gz"))
writeFastq(reads[small], file.path(out, "Beluga_670-689bp.fastq.gz"))

# making consensus sequences
library(DECIPHER)
library(Biostrings)

make_consensus <- function(selected) {
  seqs <- ShortRead::sread(reads[selected])
  if (length(seqs) < 2L) stop("Need at least two reads in this peak.")
  oriented <- OrientNucleotides(seqs, verbose = FALSE)
  aligned <- AlignSeqs(oriented, verbose = FALSE)
  ConsensusSequence(aligned, noConsensusChar = "N")
}

cons <- c(make_consensus(main), make_consensus(small))
names(cons) <- c("Beluga_580-609bp", "Beluga_670-689bp")

fasta <- file.path(out, "Beluga_peak_consensus.fasta")
writeXStringSet(cons, fasta)
cat(readLines(fasta), sep = "\n")

# trying to characterize sequence in smaller bin- used minimap2 in commandline to [erform a bunch of checks]
path <- "C:/Users/angel/Downloads/Research project summer/expanded_cDNA_data/expanded_cDNA_amplicons/fastq/Beluga_peak_exports/Beluga_overlap_pairs.txt"
if (!file.exists(path)) stop("R can't find the file at this path.")

pairs <- read.table(path, colClasses = "character")
graph <- igraph::simplify(igraph::graph_from_data_frame(pairs, directed = FALSE))
sizes <- igraph::components(graph)$csize
sort(c(sizes, rep(1L, 34L - igraph::vcount(graph))), decreasing = TRUE)

#
membership <- igraph::components(graph)$membership
read_ids <- sub("[[:space:]].*$", "", as.character(ShortRead::id(reads)))
group_order <- order(sizes, decreasing = TRUE)

for (group in group_order) {
  members <- names(membership)[membership == group]
  selected <- small & (read_ids %in% members)
  stopifnot(sum(selected) == length(members))
  cat("\nBeluga 670–689 bp group with", length(members), "reads\n")
  inspect_peak(selected)
}