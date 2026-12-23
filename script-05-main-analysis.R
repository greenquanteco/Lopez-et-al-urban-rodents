# script to run re-analysis of mass-length data

# dataset with individual, weather, and site data
# use doy, tmin, and precip3 as temporal 
# and weather covariates

library(lme4)
library(MuMIn)
library(lmerTest)

dx <- read.csv("data-ind-weather-site.csv")

# simple summaries
# number of individuals
nrow(dx)
#[1] 587]

# number of individuals by species
table(dx$species, useNA="ifany")
#blca glvo mipi mumu pego pele rano rehu sihi tast 
#   9    3   19    7   15  411    8   14   70   31 

# sex distribution
table(dx$species, dx$sex, useNA="ifany")

#        f   m <NA>
# blca   5   3    1
# glvo   2   1    0
# mipi  10   5    4
# mumu   3   4    0
# pego   4  10    1
# pele 184 213   14
# rano   3   5    0
# rehu  12   2    0
# sihi  37  33    0
# tast  16  13    2

table(dx$sex, useNA="ifany")
#     f    m <NA> 
#   276  289   22 

# number of mass measurements by species
tapply(dx$nmass, dx$species, function(x){length(which(!is.na(x)))})
# blca glvo mipi mumu pego pele rano rehu sihi tast 
#    9    3   19    7   15  411    8   14   70   31 

# number of length measurements by species
tapply(dx$length, dx$species, function(x){length(which(!is.na(x)))})
# blca glvo mipi mumu pego pele rano rehu sihi tast 
#    6    2   16    6   15  408    8   13   69   30 

# number of individuals with both measurements by species
tapply(as.numeric(dx$mass+dx$length>0),
       dx$species, sum, na.rm=TRUE)
# blca glvo mipi mumu pego pele rano rehu sihi tast 
#    6    2   16    6   15  408    8   13   69   30 

# log-transform mass and length
dx$logmass <- log(dx$mass)
dx$loglen <- log(dx$length)


# --------------------------------------
# species-specific datasets
# --------------------------------------

dx.pele <- dx[dx$species == "pele",]
dx.sihi <- dx[dx$species == "sihi",]
dx.tast <- dx[dx$species == "tast",]

# center length
dx.pele$loglen.c <- dx.pele$loglen - mean(dx.pele$loglen, na.rm=TRUE)
dx.sihi$loglen.c <- dx.sihi$loglen - mean(dx.sihi$loglen, na.rm=TRUE)
dx.tast$loglen.c <- dx.tast$loglen - mean(dx.tast$loglen, na.rm=TRUE)



# --------------------------------------
# model mass vs. length for pele
# --------------------------------------

mod.names <- paste0("mod", formatC(1:18, width=2, flag="0"))
nmods <- length(mod.names)
pele.list <- vector("list", length=nmods)
names(pele.list) <- mod.names

# Fixed-effects models: baseline and additive effects
pele.list[[1]] <- lm(logmass ~ loglen.c + doy + tmin + precip3,
                     data=dx.pele)

pele.list[[2]] <- lm(logmass ~ loglen.c + doy + tmin + precip3 + human,
                     data=dx.pele)

pele.list[[3]] <- lm(logmass ~ loglen.c + doy + tmin + precip3 + imp,
                     data=dx.pele)

pele.list[[4]] <- lm(logmass ~ loglen.c + doy + tmin + precip3 + forest,
                     data=dx.pele)

pele.list[[5]] <- lm(logmass ~ loglen.c + doy + tmin + precip3 + dev,
                     data=dx.pele)

# Fixed-effects models: interactive effects
pele.list[[6]] <- lm(logmass ~ loglen.c*human + doy + tmin + precip3,
                     data=dx.pele)

pele.list[[7]] <- lm(logmass ~ loglen.c*imp + doy + tmin + precip3,
                     data=dx.pele)

pele.list[[8]] <- lm(logmass ~ loglen.c*forest + doy + tmin + precip3,
                     data=dx.pele)

pele.list[[9]] <- lm(logmass ~ loglen.c*dev + doy + tmin + precip3,
                     data=dx.pele)

# Mixed-effects models: baseline and additive effects
pele.list[[10]] <- lmer(logmass ~ loglen.c + doy + tmin + precip3 +
                          (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[11]] <- lmer(logmass ~ loglen.c + doy + tmin + precip3 +
                          human + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[12]] <- lmer(logmass ~ loglen.c + doy + tmin + precip3 +
                          imp + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[13]] <- lmer(logmass ~ loglen.c + doy + tmin + precip3 +
                          forest + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[14]] <- lmer(logmass ~ loglen.c + doy + tmin + precip3 +
                          dev + (1|site),
                        data=dx.pele, REML=FALSE)

# Mixed-effects models: interactive effects
pele.list[[15]] <- lmer(logmass ~ loglen.c*human + doy + tmin +
                          precip3 + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[16]] <- lmer(logmass ~ loglen.c*imp + doy + tmin +
                          precip3 + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[17]] <- lmer(logmass ~ loglen.c*forest + doy + tmin +
                          precip3 + (1|site),
                        data=dx.pele, REML=FALSE)

pele.list[[18]] <- lmer(logmass ~ loglen.c*dev + doy + tmin +
                          precip3 + (1|site),
                        data=dx.pele, REML=FALSE)



aicdf <- data.frame(
  mod = names(pele.list),
  formula = sapply(pele.list, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(pele.list, nobs),
  k = sapply(pele.list, function(x)
    attr(logLik(x), "df")),
  aic = sapply(pele.list, AIC),
  aicc = sapply(pele.list, AICc),
  singular = sapply(pele.list, function(x)
    if(inherits(x, "merMod")) isSingular(x) else NA)
)

# Check that models use the same sample size
stopifnot(length(unique(aicdf$n)) == 1)

# Calculate delta AICc and Akaike weights
aicdf$delta <- aicdf$aicc - min(aicdf$aicc)
aicdf$weight <- exp(-0.5*aicdf$delta) /
  sum(exp(-0.5*aicdf$delta))

# round to reasonable precision
aicdf$aic <- round(aicdf$aic, 3)
aicdf$aicc <- round(aicdf$aicc, 3)
aicdf$delta <- round(aicdf$delta, 3)
aicdf$weight <- round(aicdf$weight, 3)

# Sort by AICc
aicdf <- aicdf[order(aicdf$aicc), ]

print(aicdf, row.names=FALSE)


# All model summaries
lapply(pele.list, summary)

# Best model
pele.best <- pele.list[[aicdf$mod[1]]]
summary(pele.best)

# Fixed-effects coefficient tables
pele.coef <- lapply(pele.list, function(x)
  coef(summary(x)))

# Random-effects variance components
pele.var <- lapply(pele.list[10:18], VarCorr)

# Site-level standard deviations
sapply(pele.list[10:18], function(x)
  attr(VarCorr(x)$site, "stddev")[1])



library(emmeans)

# Allometric exponent as a function of impervious cover
imp.vals <- seq(min(dx.pele$imp, na.rm=TRUE),
                max(dx.pele$imp, na.rm=TRUE),
                length.out=100)

pele.slope <- as.data.frame(
  emtrends(pele.best, ~ imp, var="loglen.c",
           at=list(imp=imp.vals))
)

# Effect of impervious cover as a function of length
len.vals <- seq(min(dx.pele$loglen.c, na.rm=TRUE),
                max(dx.pele$loglen.c, na.rm=TRUE),
                length.out=100)

pele.effect <- as.data.frame(
  emtrends(pele.best, ~ loglen.c, var="imp",
           at=list(loglen.c=len.vals))
)





# base model with no urbanization effects
mod.names <- paste0("mod", formatC(1:5, width=2, flag="0"))
nmods <- length(mod.names)
pele.list <- vector("list", length=nmods)
names(pele.list) <- mod.names
pele.list[[1]] <- lm(logmass~loglen+doy+tmin+precip3, data=dx.pele)
pele.list[[2]] <- lm(logmass~loglen+doy+tmin+precip3+human, data=dx.pele)
pele.list[[3]] <- lm(logmass~loglen+doy+tmin+precip3+imp, data=dx.pele)
pele.list[[4]] <- lm(logmass~loglen+doy+tmin+precip3+forest, data=dx.pele)
pele.list[[5]] <- lm(logmass~loglen+doy+tmin+precip3+dev, data=dx.pele)

aicdf <- data.frame(mod=mod.names,
                    aic=sapply(pele.list, AIC))
aicdf

lapply(pele.list, summary)
