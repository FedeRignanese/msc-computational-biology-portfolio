library(DNAcopy)
folder = "."
cn <- read.table(file.path(folder,"SCNA.copynumber.called"),header=T)

pdf(file.path(folder, "SegPlot.pdf"))

cn$adjusted_log_ratio <- as.double(gsub(",", ".", cn$adjusted_log_ratio))

plot(cn$raw_ratio,pch=".",ylim=c(-2.5,2.5))
plot(cn$adjusted_log_ratio,pch=".",ylim=c(-2.5,2.5))

CNA.object <-CNA(genomdat = cn$adjusted_log_ratio, 
                 chrom = cn$chrom,
                 maploc = cn$chr_start, data.type = 'logratio')

CNA.smoothed <- smooth.CNA(CNA.object)

segs <- segment(CNA.smoothed, min.width=2,
                undo.splits="sdundo", #undoes splits that are not at least this many SDs apart.
                undo.SD=3,verbose=1)

plot(segs,plot.type="w")   


dev.off()

#.seg file
segs2 = segs$output
write.table(segs2, file=file.path(folder,"SCNA.copynumber.called.seg"), row.names=F, col.names=T, quote=F, sep="\t")

#copynumber.regions.bed  
bed_df = segs2[c(2:4,6)]
colnames(bed_df) = c("chrom", "start", "end", "mean_ratio")
write.table(bed_df, file=file.path(folder,"copynumber.regions.bed"), row.names=F, col.names=T, quote=F, sep="\t")

#hemi.deletions.bed 
hist(bed_df$mean_ratio, breaks = 100)
abline(v=c(-0.85, -0.25), col="red")
hemi_del_df = subset(bed_df, mean_ratio >=-0.85 & mean_ratio <=-0.25)
write.table(hemi_del_df, file=file.path(folder,"hemi.deletions.bed"), row.names=F, col.names=T, quote=F, sep="\t")

