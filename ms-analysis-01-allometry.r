# using R 4.5.1

in.name <- "allo_data_2026-04-24.csv"
dx <- read.csv(in.name)

in.name <- "data_sites_2026-04-24.csv"
mx <- read.csv(in.name)

# convert to numeric
dx$mass <- as.numeric(dx$mass)
dx$length <- as.numeric(dx$length)

# aggregate measurements
## aggregate separately because some individuals
## missing length or mass
agg <- aggregate(mass~u_ind, data=dx, mean, na.rm=TRUE)
names(agg)[2] <- "mass.mn"

agg2 <- aggregate(length~u_ind, data=dx, mean, na.rm=TRUE)
names(agg2)[2] <- "len.mn"

agg$len.mn <- agg2$len.mn[match(agg$u_ind, agg2$u_ind)]
rm(agg2)

# organize by individual
uind <- sort(unique(agg$u_ind))
dat <- agg
dat$spp <- sapply(strsplit(dat$u_ind, "_"), "[", 1)
dat$tag <- sapply(strsplit(dat$u_ind, "_"), "[", 2)
table(dat$spp)

# just need these columns
dat <- dat[,c(1, 4, 2, 3)]

# only analyze these species:
use.spp <- c(
    "glvo",
    "mipe",
    "mipi",
    "mumu",
    "ocnu",
    "pego", 
    "pele",
    "rano",
    "rehu",
    "scca",
    "sihi",
    "tast"
)
dat <- dat[which(dat$spp %in% use.spp),]

# add site and urban to dat
dat$site <- dx$site[match(dat$u_ind, dx$u_ind)]
dat$site <- trimws(dat$site)
dat$urb <- mx$urb[match(dat$site, mx$site)]

# specify urban factor order
dat$urb <- factor(dat$urb, levels=c("rural", "suburban", "urban"), ordered=TRUE)

# add colors for plot
uspp <- sort(unique(dat$spp))
nspp <- length(uspp)
cols <- rainbow(nspp)
dat$color <- cols[match(dat$spp, uspp)]

# model mass vs. length
dat$logmass <- log(dat$mass.mn)
dat$loglen <- log(dat$len.mn)

# set pele as baseline because most common
# remove ocnu (n=1)
dat <- dat[which(dat$spp != "ocnu"),]
dat$spp.fac <- dat$spp
dat$spp.fac <- relevel(factor(dat$spp.fac), ref="pele")

# model 1: length * species (interaction)
mod1 <- lm(logmass~loglen*spp.fac, data=dat)
anova(mod1)
summary(mod1)


# Urbanization effect hard to fit for most species, 
# due to sample size, so don't present models 2 or 3
# and instead do species-specific models for species
# that can fit an urbanization effect.
# Models 2 and 3 are also problematic because not clear
# where interaction should be (if there should even 
# be one).
mod2 <- lm(logmass~loglen*spp.fac+urb, data=dat)
summary(mod2)
anova(mod2)

mod3 <- lm(logmass~loglen+spp.fac*urb, data=dat)
summary(mod3)
anova(mod3)

# conclusion: use model 1 for main mass:length allometry
#             analysis (all species)
#             fit species-specific models for 
#             PELE, TAST, SIHI
#             to test for urbanization.

# model pele mass vs. length and urbanization
dat.pl <- dat[which(dat$spp == "pele"),]
mod4 <- lm(logmass~loglen*urb, data=dat.pl)
summary(mod4)
anova(mod4)

# model sihi mass vs. length and urbanization
dat.sh <- dat[which(dat$spp == "sihi"),]
mod5 <- lm(logmass~loglen*urb, data=dat.sh)
summary(mod5)
anova(mod5)

# interaction n.s., refit without it
mod6 <- lm(logmass~loglen+urb, data=dat.sh)
summary(mod6)
anova(mod6)

# model tast mass vs. length and urbanization
dat.ta <- dat[which(dat$spp == "tast"),]
mod7 <- lm(logmass~loglen*urb, data=dat.ta)
summary(mod7)
anova(mod7)

# interaction n.s., refit without it
mod8 <- lm(logmass~loglen+urb, data=dat.ta)
summary(mod8)
anova(mod8)

# urbanization n.s., refit without it
mod9 <- lm(logmass~loglen, data=dat.ta)
summary(mod9)
anova(mod9)

# generate predictions
## model 1: all species
agg2 <- aggregate(loglen~spp, data=dat, range, na.rm=TRUE)
uspp <- agg2$spp
nspp <- nrow(agg2)
len.list <- vector("list", length=nspp)
pred.n <- 100
for(i in 1:nspp){
  z <- data.frame(spp.fac=agg2$spp[i], 
                  loglen=seq(agg2$loglen[i,1], agg2$loglen[i,2], length=pred.n))
  len.list[[i]] <- z
}
prx <- do.call(rbind, len.list)
prx$spp.fac <- relevel(factor(prx$spp.fac), ref="pele")
pred1 <- predict(mod1, newdata=data.frame(prx),
                 se.fit=TRUE, interval="confidence")
prx1 <- cbind(prx, pred1$fit)
prx1[,-1] <- exp(prx1[,-1])

## model 4: pele ~ length * urbanization
agg3 <- aggregate(loglen~urb, data=dat.pl, range, na.rm=TRUE)
z1 <- data.frame(urb="rural",
                 loglen=seq(agg3$loglen[1,1],
                            agg3$loglen[1,2], length=pred.n))
z2 <- data.frame(urb="suburban",
                 loglen=seq(agg3$loglen[2,1],
                            agg3$loglen[2,2], length=pred.n))
z3 <- data.frame(urb="urban",
                 loglen=seq(agg3$loglen[3,1],
                            agg3$loglen[3,2], length=pred.n))
prx.pele <- rbind(z1, z2, z3)
rm(list=c("z1", "z2", "z3"))
prx.pele$urb <- factor(prx.pele$urb, ordered=TRUE)
pred2 <- predict(mod4, newdata=prx.pele,
                 se.fit=TRUE, interval="confidence")
prx.pele <- cbind(prx.pele, pred2$fit)
prx.pele[,-1] <- exp(prx.pele[,-1])

# model 6: sihi ~ length + urbanization
agg4 <- aggregate(loglen~urb, data=dat.sh, range, na.rm=TRUE)
z1 <- data.frame(urb="rural",
                 loglen=seq(agg4$loglen[1,1],
                            agg4$loglen[1,2], length=pred.n))
z2 <- data.frame(urb="suburban",
                 loglen=seq(agg4$loglen[2,1],
                            agg4$loglen[2,2], length=pred.n))
prx.sihi <- rbind(z1, z2)
rm(list=c("z1", "z2"))
prx.sihi$urb <- factor(prx.sihi$urb, ordered=TRUE)
pred3 <- predict(mod6, newdata=prx.sihi,
                 se.fit=TRUE, interval="confidence")
prx.sihi <- cbind(prx.sihi, pred3$fit)
prx.sihi[,-1] <- exp(prx.sihi[,-1])

# make plots of allometry with urbanization

cols.a <- c(
  "#a6cee3",
  "#1f78b4",
  "#b2df8a",
  "#33a02c",
  "#fb9a99",
  "#e31a1c",
  "#fdbf6f",
  "#ff7f00",
  "#cab2d6",
  "#6a3d9a"
)
names(cols.a) <- agg2$spp
cols.a2 <- adjustcolor(cols.a, alpha.f=0.3)
names(cols.a2) <- names(cols.a)
dat$color <- cols.a[dat$spp]

urbcols1 <- c("green2", "deepskyblue2", "tomato")
names(urbcols1) <- c("rural", "suburban", "urban")  
urbcols2 <- adjustcolor(urbcols1, alpha.f=0.3)
dat.pl$color <- urbcols1[dat.pl$urb]
dat.sh$color <- urbcols1[dat.sh$urb]

leg.names <- c(
  expression(italic(Glaucomys~volans)),
  expression(italic(Microtus~pinetorum)),
  expression(italic(Mus~musculus)),
  expression(italic(Peromyscus~gossypinus)),
  expression(italic(Peromyscus~leucopus)),
  expression(italic(Rattus~norvegicus)),
  expression(italic(Reithrodontomys~humulis)),
  expression(italic(Sciurus~carolinensis)),
  expression(italic(Sigmodon~hispidus)),
  expression(italic(Tamias~striatus))
)

fig.name <- "fig-02-mass-len.jpeg"

mat <- matrix(c(1, 1,
                2, 3),
              nrow = 2, byrow = TRUE)

jpeg(fig.name, width=12, height=12, units="in", res=500)
layout(mat,
       widths = c(1, 1),
       heights = c(1.1,0.9))
par(mar=c(7.1, 7.1, 1.1, 1.1), bty="n", 
    lend=1, las=1, cex.axis=2.1, cex.lab=2.1)
plot(dat$len.mn, dat$mass.mn, 
     xlab="", ylab="", xaxt="n", yaxt="n",
     xlim=c(80, 500), ylim=c(5, 500),
     log="xy", type="n", cex=1.6)
par(mgp=c(3, 1.5, 0))
axis(side=1, at=c(80, 1:5*100))
axis(side=1, at=c(80, 100), labels=c("80", NA), tcl=-0.4)
par(mgp=c(3, 1, 0))
axis(side=2, at=c(5, 10, 25, 50, 100, 200, 500))
title(main="a", font.main=2, cex.main=5, adj=0.02, line=-3)
title(ylab="Body mass (g)", line=4.5)
title(xlab="Total length (mm)", line=4.5)
for(i in 1:nspp){
  flag <- which(prx$spp.fac == uspp[i])
  px <- prx1$loglen[flag]
  lo <- prx1$lwr[flag]
  up <- prx1$upr[flag]
  polygon(x=c(px, rev(px)),
          y=c(lo, rev(up)), border=NA, col=cols.a2[uspp[i]])
}#i
for(i in 1:nspp){
  flag <- which(prx$spp.fac == uspp[i])
  px <- prx1$loglen[flag]
  mn <- prx1$fit[flag]
  points(px, mn, type="l", lwd=4, col=cols.a[uspp[i]])
}
points(dat$len.mn, dat$mass.mn, pch=21,
       bg="white", col=dat$color, lwd=2, cex=1.1)
legend("bottomright", legend=leg.names, col=cols.a, bty="n", 
       lwd=4, cex=1.5)
## pele panel
plot(dat.pl$len.mn, dat.pl$mass.mn, 
     xlab="", ylab="", xaxt="n", yaxt="n",
     xlim=c(80, 180), ylim=c(5, 40),
     log="xy", type="n")
title(main="b", font.main=2, cex.main=5, adj=0.02, line=-3)
par(mgp=c(3,1.5, 0))
axis(side=1, at=seq(80, 180, by=20))
axis(side=1, at=c(160, 180), labels=c("160", "180"))
par(mgp=c(3, 1.5, 0))
axis(side=2, at=c(5, 10, 20, 30, 40))
title(ylab="Body mass (g)", line=4.5)
title(xlab="Total length (mm)", line=4.5)
flag1 <- which(prx.pele$urb == "rural")
flag2 <- which(prx.pele$urb == "suburban")
flag3 <- which(prx.pele$urb == "urban")
polygon(x=c(prx.pele$loglen[flag1],
            rev(prx.pele$loglen[flag1])),
        y=c(prx.pele$lwr[flag1],
            rev(prx.pele$upr[flag1])),
        border=NA, col=urbcols2[1])
polygon(x=c(prx.pele$loglen[flag2],
            rev(prx.pele$loglen[flag2])),
        y=c(prx.pele$lwr[flag2],
            rev(prx.pele$upr[flag2])),
        border=NA, col=urbcols2[2])
polygon(x=c(prx.pele$loglen[flag3],
            rev(prx.pele$loglen[flag3])),
        y=c(prx.pele$lwr[flag3],
            rev(prx.pele$upr[flag3])),
        border=NA, col=urbcols2[3])
points(prx.pele$loglen[flag1], prx.pele$fit[flag1], type="l", lwd=4, col=urbcols1[1])
points(prx.pele$loglen[flag2], prx.pele$fit[flag2], type="l", lwd=4, col=urbcols1[2])
points(prx.pele$loglen[flag3], prx.pele$fit[flag3], type="l", lwd=4, col=urbcols1[3])
points(dat.pl$len.mn, dat.pl$mass.mn, pch=21, cex=1.1,
       bg="white", col=dat.pl$color, lwd=2)
legend("bottomright", legend=c("Rural", "Suburban", "Urban"),
       cex=1.7, pch=21, pt.bg="white", pt.lwd=3,
       col=urbcols1, bty="n")
# sihi panel
plot(dat.sh$len.mn, dat.sh$mass.mn, 
     xlab="", ylab="", xaxt="n", yaxt="n",
     xlim=c(100, 300), ylim=c(10, 200),
     log="xy", type="n", cex=1.6)
par(mgp=c(3,1.5,0))
axis(side=1, at=seq(100, 300, by=50))
axis(side=1, at=c(250, 300), labels=c(NA, "300"))
par(mgp=c(3,1,0))
axis(side=2, at=c(10, 25, 50, 100, 200))
title(main="c", font.main=2, cex.main=5, adj=0.02, line=-3)
title(ylab="Body mass (g)", line=4.5)
title(xlab="Total length (mm)", line=4.5)
flag1 <- which(prx.sihi$urb == "rural")
flag2 <- which(prx.sihi$urb == "suburban")
polygon(x=c(prx.sihi$loglen[flag1],
            rev(prx.sihi$loglen[flag1])),
        y=c(prx.sihi$lwr[flag1],
            rev(prx.sihi$upr[flag1])),
        border=NA, col=urbcols2[1])
polygon(x=c(prx.sihi$loglen[flag2],
            rev(prx.sihi$loglen[flag2])),
        y=c(prx.sihi$lwr[flag2],
            rev(prx.sihi$upr[flag2])),
        border=NA, col=urbcols2[2])

points(prx.sihi$loglen[flag1], prx.sihi$fit[flag1], type="l", lwd=4, col=urbcols1[1])
points(prx.sihi$loglen[flag2], prx.sihi$fit[flag2], type="l", lwd=4, col=urbcols1[2])
points(dat.sh$len.mn, dat.sh$mass.mn, pch=21, cex=1,
       bg="white", col=dat.sh$color, lwd=2)
legend("bottomright", legend=c("Rural", "Suburban"),
       cex=1.7, pch=21, pt.bg="white", pt.lwd=3,
       col=urbcols1[1:2], bty="n")
dev.off()

# analysis 2: length vs. urbanization

# all species
mod10 <- lm(loglen~urb, data=dat)
anova(mod10)
summary(mod10)
TukeyHSD(aov(loglen~urb, data=dat))

# pele
mod11 <- lm(loglen~urb, data=dat.pl)
anova(mod11)
summary(mod11)
TukeyHSD(aov(loglen~urb, data=dat.pl))

# sihi
mod12 <- lm(loglen~urb, data=dat.sh)
anova(mod12)
summary(mod12)

# tast
mod13 <- lm(loglen~urb, data=dat.ta)
anova(mod13)
summary(mod13)

main.adj <- 0.02

fig.name <- "fig-03-length-urb.jpg"
jpeg(fig.name, width=12, height=10, units="in", res=500)
par(mfrow=c(2,2),
    mar=c(7.1, 7.1, 1.1, 1.1), bty="n", 
    lend=1, las=1, cex.axis=2.1, cex.lab=2.1,
    xpd=NA, oma=c(0, 0, 1.1, 0),
    cex.main=5)
boxplot(len.mn~urb, data=dat, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(80, 500), yaxt="n")
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
title(ylab="Total length (mm)", line=5)
title(xlab="Site type", line=3.5)
axis(side=2, at=c(80, 1:5*100))
title(main="a", font.main=2, adj=main.adj)
text(1:3, c(364, 571, 555), c("a", "a", "b"), font=2, cex=2)

boxplot(len.mn~urb, data=dat.pl, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(80, 180))
text(1:3, c(186, 188, 181), c("a", "b", "ab"), font=2, cex=2)
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
title(ylab="Total length (mm)", line=5)
title(xlab="Site type", line=3.5)
axis(side=2, at=seq(80, 180, by=20))
title(main="b", font.main=2, adj=main.adj)


boxplot(len.mn~urb, data=dat.sh, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(100,300))
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
title(ylab="Total length (mm)", line=5)
title(xlab="Site type", line=3.5)
axis(side=2, at=seq(100, 300, by=50))
title(main="c", font.main=2, adj=main.adj)

boxplot(len.mn~urb, data=dat.ta, log="y",
        ylab="", xlab="",
        xaxt="n", ylim=c(180,300))
text(2:3, c(281, 264), c("a", "b"), font=2, cex=2)
axis(side=1, at=1:3, labels=c("Rural", "Suburban", "Urban"))
title(ylab="Total length (mm)", line=5)
title(xlab="Site type", line=3.5)
title(main="d", font.main=2, adj=main.adj)
dev.off()

# end script!