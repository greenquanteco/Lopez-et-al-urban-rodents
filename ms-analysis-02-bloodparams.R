# blood parameter analysis

library(dunn.test)

in.name <- "dat_cort_field_2024-04-02.csv"
crt <- read.csv(in.name)
                
                
in.name <- "dat_for_blood_analysis_2024-04-05.csv" 
dat  <- read.csv(in.name)

# average replicate samples
cort <- aggregate(conc~samp, data=crt, mean, na.rm=TRUE)

# remove "unknown" tags from cortisol data
cort$samp <- as.numeric(cort$samp)
cort <- cort[which(!is.na(cort$samp)),]

# merge cortisol data with blood data
dat$cort <- crt$conc[match(dat$tag, crt$samp)]

# make dx, dataset for analyis
use.cols <- c("spp", "tag", "chol", "hdl", "trig",
              "cort", "mass.mn", "urb")
dx <- dat[,use.cols]

# assign some colors
urbcols <- c("green2", "deepskyblue2", "tomato")
names(urbcols) <- c("rural", "suburban", "urban")  
dx$urbcol <- urbcols[dat$urb]

# change urbanization to factor
dx$urb <- factor(dat$urb, ordered=TRUE,
                 levels=c("rural", "suburban", "urban"))

# test for correlations
cor.pairs <- combn(names(dx)[3:7], 2)
npairs <- ncol(cor.pairs)
cor.df <- data.frame(t(cor.pairs))
cor.df$rho <- NA
cor.df$S <- NA
cor.df$pvalue <- NA
for(i in 1:npairs){
  res <- cor.test(dx[,cor.df$X1[i]],
                  dx[,cor.df$X2[i]],
                  method="spearman")
  cor.df$rho[i] <- res$estimate
  cor.df$S[i] <- res$statistic
  cor.df$pvalue[i] <- res$p.value
}
cor.df

# Kruskal-Wallis tests
kruskal.test(chol~urb, data=dx)
kruskal.test(hdl~urb, data=dx)
kruskal.test(trig~urb, data=dx)
kruskal.test(cort~urb, data=dx)

# dunn test (post hoc) for TRIG KW test
dunn.test(x=dx$trig, g=dx$urb, method="holm", altp=TRUE)

# make figure 4
fig.name <- "fig-04-bloodparams.jpeg"
jpeg(fig.name, width=12, height=10, units="in", res=500)
par(mfrow=c(2,2),
    mar=c(7.1, 7.1, 1.1, 1.1), bty="n", 
    lend=1, las=1, cex.axis=2.1, cex.lab=2.1,
    xpd=NA, oma=c(0, 0, 1.1, 0),
    cex.main=5)
# a. cholesterol
boxplot(chol~urb, data=dx, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(100, 400), yaxt="n")
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
axis(side=2, at=1:4*100)
title(ylab="Serum CHOL (mg/dl)", line=5)
title(xlab="Site type", line=3.5)
title(main="a", font.main=2, adj=main.adj)
# b. hdl
boxplot(hdl~urb, data=dx, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(20, 130), yaxt="n")
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
axis(side=2, at=seq(30, 120, by=30))
title(ylab="Serum HDL (mg/dl)", line=5)
title(xlab="Site type", line=3.5)
title(main="b", font.main=2, adj=main.adj)
# c. trig
boxplot(trig~urb, data=dx, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(50, 600), yaxt="n")
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
axis(side=2, at=c(50, 1:5*100))
text(1:3, c(666, 641, 691), c("a", "b", "a"), cex=2.5, font=2)
title(ylab="Serum TRIG (mg/dl)", line=5)
title(xlab="Site type", line=3.5)
title(main="c", font.main=2, adj=main.adj)
# d. cort
boxplot(cort~urb, data=dx, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(1, 30), yaxt="n")
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
axis(side=2, at=c(1, 5, 10, 20, 30))
title(ylab="Serum CORT (ng/ml)", line=5)
title(xlab="Site type", line=3.5)
title(main="d", font.main=2, adj=main.adj)
dev.off()

# end script!