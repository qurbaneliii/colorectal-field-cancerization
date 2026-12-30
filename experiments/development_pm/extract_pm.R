# One HG-U219 CEL. Probe ordering is supplied by the pinned pd.hg.u219 design.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3L,4L), getRversion() == "4.5.1",
          packageVersion("affyio") == "1.78.0", packageVersion("preprocessCore") == "1.70.0")
design <- readBin(args[2], integer(), n=file.size(args[2])/4, size=4, endian="little")
fid <- design[seq(1L, length(design), 2L)]
group <- design[seq(2L, length(design), 2L)]
header <- affyio::read.celfile.header(args[1])
stopifnot(identical(header$cdfName, if (length(args)==4L) args[4] else "HG-U219"))
raw <- affyio::read.celfile(args[1], intensity.means.only=TRUE)
pm <- raw$INTENSITY$MEAN[fid]
stopifnot(all(is.finite(pm)))
corrected <- as.numeric(preprocessCore::rma.background.correct(matrix(pm, ncol=1)))
stopifnot(all(is.finite(corrected)), all(corrected > 0))
ranks <- (rank(corrected, ties.method="average") - 0.5)/length(corrected)
# Median in every manufacturer probeset, equal to tapply(ranks, group, median).
ordered <- ranks[order(group, ranks, method="radix")]
sizes <- tabulate(group)
ends <- cumsum(sizes)
medians <- (ordered[ends - sizes %/% 2L] + ordered[ends - (sizes-1L) %/% 2L])/2
grid <- quantile(corrected, probs=seq(0, 1, length.out=4097), names=FALSE, type=7)
writeBin(c(medians, grid), args[3], size=8L, endian="little")
