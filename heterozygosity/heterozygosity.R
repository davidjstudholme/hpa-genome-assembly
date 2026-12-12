



emoy2<-read.table("Emoy2.versus.hpaV8.3.renamed.rmdup.pileup.bins.txt", header=T)
noks1<-read.table("Noks.versus.hpaV8.3.renamed.rmdup.pileup.bins.txt", header=T)
cala2<-read.table("Cala2.versus.hpaV8.3.renamed.rmdup.pileup.bins.txt", header=T)




for (scaffold.number in 1:100) {

scaffold.name <- paste("scaffold", scaffold.number, sep="_")

file.name <- paste(scaffold.name, "png", sep='.')

png(filename=file.name, height=600, width=1200)

par(mfrow=c(2,1))
options(scipen=10)


plot(jitter(midpoint[noks1$scaffold==scaffold.name & noks1$bin66==0 & noks1$bin75==0]),
jitter(noks1$bin50[noks1$scaffold==scaffold.name & noks1$bin66==0 & noks1$bin75==0]), type='p', col='blue', cex=1,
main = scaffold.name,
xlab="", ylab="heterozygosity", pch=0,
ylim=c(0,20) )

points(jitter(emoy2$midpoint[emoy2$scaffold==scaffold.name & emoy2$bin66==0 & emoy2$bin75==0]), jitter(emoy2$bin50[emoy2$scaffold==scaffold.name & emoy2$bin66==0 & emoy2$bin75==0]),
type='p', col='green', cex=1, pch=1 )

points(jitter(cala2$midpoint[cala2$scaffold==scaffold.name & cala2$bin66==0 & cala2$bin75==0]), jitter (cala2$bin50[cala2$scaffold==scaffold.name & cala2$bin66==0 & cala2$bin75==0]),
type='p', col='red', cex=1, pch=2)


plot(
(cala2$midpoint[cala2$scaffold==scaffold.name] ),
(cala2$mean_depth[cala2$scaffold==scaffold.name]  / median(cala2$mean_depth) ),
log='y', type='l', col='red', lwd=5,
xlab='',
ylab='depth of coverage',
ylim=c(0.2, 5)

)

lines(
(noks1$midpoint[noks1$scaffold==scaffold.name]),
(noks1$mean_depth[noks1$scaffold==scaffold.name]/ median(noks1$mean_depth) ),
type='l', col='blue', lwd=5)


lines(
(emoy2$midpoint[emoy2$scaffold==scaffold.name]),
(emoy2$mean_depth[emoy2$scaffold==scaffold.name] / median(emoy2$mean_depth)),
type='l', col='green', lwd=5)

abline(h=1, col = "gray60")
abline(h=0.5, col = "gray60")
abline(h=2, col = "gray60")




dev.off()

}


