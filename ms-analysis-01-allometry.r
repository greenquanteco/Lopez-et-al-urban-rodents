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
dat$spp.fac <- dat$spp
dat$spp.fac <- relevel(factor(dat$spp.fac), ref="pele")

# model 1: length * species (interaction)
mod1 <- lm(logmass~loglen*spp.fac, data=dat)
anova(mod1)
summary(mod1)


# urbanization effect hard to fit for most species, 
# due to sample size, so don't present this model
# and instead do species-specific models for species
# that can fit an urbanization effect.
# also not clear where interaction should be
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

# model pele mass vs. length and urbanization
dat.pl <- dat[which(dat$spp == "pele"),]
mod2 <- lm(logmass~loglen*urb, data=dat.pl)
summary(mod2)
anova(mod2)

# model sihi mass vs. length and urbanization
dat.sh <- dat[which(dat$spp == "sihi"),]
mod3 <- lm(logmass~loglen*urb, data=dat.sh)
summary(mod3)
anova(mod3)

# interaction n.s., refit without it
mod3 <- lm(logmass~loglen+urb, data=dat.sh)
summary(mod3)
anova(mod3)

# model tast mass vs. length and urbanization
dat.ta <- dat[which(dat$spp == "tast"),]
mod4 <- lm(logmass~loglen*urb, data=dat.ta)
summary(mod4)
anova(mod4)

# interaction n.s., refit without it
mod4 <- lm(logmass~loglen+urb, data=dat.ta)
summary(mod4)
anova(mod4)

# urbanization n.s., refit without it
mod4 <- lm(logmass~loglen, data=dat.ta)
summary(mod4)
anova(mod4)

# make plots of allometry with urbanization