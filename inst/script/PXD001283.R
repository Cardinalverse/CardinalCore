
library(CardinalCore)
library(S4Vectors)

mzml <- CardinalIO::parseImzML("/Volumes/Local/Data/public/pride/PXD001283/HR2MSI\ mouse\ urinary\ bladder\ S096.imzML", ibd=TRUE)

mzml$ibd$mz

spectrum <- function(i) {
	data.frame(mz=mzml$ibd$mz[[i]], intensity=mzml$ibd$intensity[[i]])
}

i <- 1
s <- spectrum(i)
p <- peakPick(s)

peakGroup(p, y="snr", tolerance=1)

peakAlign(p, ref=list(mz=c(533, 570, 707)), tolerance=0.1)

peaks_summary(s$intensity, s$mz, sizes=c(1000, 129))


