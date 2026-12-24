# script to run re-analysis of mass-length data

# dataset with individual, weather, and site data
# use doy, tmin, and precip3 as temporal 
# and weather covariates

library(lme4)
library(MuMIn)
library(lmerTest)
library(emmeans)
library(spdep)

dx <- read.csv("data-ind-weather-site.csv")
lw <- readRDS("data-weights-157km.rds")
xy <- read.csv("data-explanatory-revised.csv")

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

mod.names <- paste0("mod", formatC(1:27, width=2, flag="0"))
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
# models with random slope and intercept by site,
# slope and intercept uncorrelated (covariance constrained to 0)
# based on exploration of original best model (16) 
# with different random effects structures
pele.list[[19]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[20]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    human + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[21]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    imp + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[22]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    forest + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[23]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    dev + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[24]] <- lmer(
  logmass ~ loglen.c*human + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[25]] <- lmer(
  logmass ~ loglen.c*imp + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)

pele.list[[26]] <- lmer(
  logmass ~ loglen.c*forest + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.list[[27]] <- lmer(
  logmass ~ loglen.c*dev + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

# AIC and AICc table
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

# no models are singular
print(aicdf, row.names=FALSE)
if(!any(aicdf$singular, na.rm=TRUE)){
  aicdf$singular <- NULL  
}

print(aicdf, row.names=FALSE)

# model 25 is the best supported
pele.best <- pele.list[["mod25"]]

# investigate what weather and seasonality are 
# doing in the model. There are two questions:

# Predictive importance: Does including weather or day of year
#                        improve model fit sufficiently to
#                        justify the additional parameters?

# Confounding:           Does including or excluding those
#                        variables materially change the
#                        estimated urbanization effects?

pele.weather <- vector("list", length=9)
names(pele.weather) <- paste0("wmod",
                               formatC(1:length(pele.weather),
                                       width=0, flag="0")
                               )
pele.weather[[1]] <- pele.best
pele.weather[[2]] <- lmer(
  logmass ~ loglen.c*imp + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)
pele.weather[[3]] <- lmer(
  logmass ~ loglen.c*imp + doy + tmin +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)
pele.weather[[4]] <- lmer(
  logmass ~ loglen.c*imp + doy + precip3 + 
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)

pele.weather[[5]] <- lmer(
  logmass ~ loglen.c*imp + doy +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)

pele.weather[[6]] <- lmer(
  logmass ~ loglen.c*imp + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)
pele.weather[[7]] <- lmer(
  logmass ~ loglen.c*imp + tmin +
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)
pele.weather[[8]] <- lmer(
  logmass ~ loglen.c*imp + precip3 + 
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)
pele.weather[[9]] <- lmer(
  logmass ~ loglen.c*imp + 
    (1 + loglen.c || site),
  data=dx.pele, REML=FALSE
)

# AIC and AICc table
aicdf <- data.frame(
  mod = names(pele.weather),
  formula = sapply(pele.weather, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(pele.weather, nobs),
  k = sapply(pele.weather, function(x)
    attr(logLik(x), "df")),
  aic = sapply(pele.weather, AIC),
  aicc = sapply(pele.weather, AICc),
  singular = sapply(pele.weather, function(x)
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

# no models are singular
if(!any(aicdf$singular, na.rm=TRUE)){
  aicdf$singular <- NULL  
}


pele.sens <- t(sapply(pele.weather, function(x) {
  cf <- coef(summary(x))
  c(
    imp = cf["imp", 1],
    imp.se = cf["imp", 2],
    int = cf["loglen.c:imp", 1],
    int.se = cf["loglen.c:imp", 2]
  )
}))
# shows that doy, tmin, and precip3 are
# not contributing much
print(aicdf, row.names=FALSE)


round(pele.sens[aicdf$mod,], 5)

# repeat the nine urbanization models without the nuisance covariates.
mod.names <- paste0("fmod", formatC(1:9, width=2, flag="0"))
pele.final <- vector("list", length=9)
names(pele.final) <- mod.names

# Baseline model
pele.final[[1]] <- lmer(
  logmass ~ loglen.c + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

# Additive models
pele.final[[2]] <- lmer(
  logmass ~ loglen.c + human + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[3]] <- lmer(
  logmass ~ loglen.c + imp + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[4]] <- lmer(
  logmass ~ loglen.c + forest + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[5]] <- lmer(
  logmass ~ loglen.c + dev + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

# Interaction models
pele.final[[6]] <- lmer(
  logmass ~ loglen.c*human + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[7]] <- lmer(
  logmass ~ loglen.c*imp + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[8]] <- lmer(
  logmass ~ loglen.c*forest + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

pele.final[[9]] <- lmer(
  logmass ~ loglen.c*dev + (1 + loglen.c || site),
  data=dx.pele, REML=FALSE)

# AIC and AICc table
aicdf <- data.frame(
  mod = names(pele.final),
  formula = sapply(pele.final, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(pele.final, nobs),
  k = sapply(pele.final, function(x)
    attr(logLik(x), "df")),
  aic = sapply(pele.final, AIC),
  aicc = sapply(pele.final, AICc),
  singular = sapply(pele.final, function(x)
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

# no models are singular
if(!any(aicdf$singular, na.rm=TRUE)){
  aicdf$singular <- NULL  
}

print(aicdf, row.names=FALSE)

# Neither sampling date nor weather conditions
# improved model support for P. leucopus.
# The most parsimonious model excluded day of year,
# minimum daily temperature, and cumulative three-day
# precipitation. Inclusion of all three covariates
# changed the estimated main effect of impervious 
# surface cover and its interaction with body length
# by less than 6%, indicating that the estimated 
# relationships were robust to adjustment for these
# temporal and environmental covariates.

# refit the best model using REML
pele.best <- update(pele.final[["fmod07"]], REML=TRUE)

summary(pele.best)
VarCorr(pele.best)
isSingular(pele.best)

MuMIn::r.squaredGLMM(pele.best)


par(mfrow=c(2,2))

plot(fitted(pele.best), resid(pele.best))
abline(h=0, lty=2)

qqnorm(resid(pele.best))
qqline(resid(pele.best))

plot(model.frame(pele.best)$loglen.c, resid(pele.best))
abline(h=0, lty=2)

plot(model.frame(pele.best)$imp, resid(pele.best))
abline(h=0, lty=2)

par(mfrow=c(1,1))


# leave one out crossvalidation
site.names <- unique(dx.pele$site)

pele.loo <- lapply(site.names, function(x) {
  lmer(logmass ~ loglen.c*imp + (1 + loglen.c || site),
       data=subset(dx.pele, site != x),
       REML=TRUE)
})

names(pele.loo) <- site.names

pele.loo.coef <- t(sapply(pele.loo, fixef))
pele.loo.sing <- sapply(pele.loo, isSingular)

round(pele.loo.coef, 5)
pele.loo.sing


par(mfrow=c(1,2))

plot(pele.loo.coef[,"imp"], pch=16,
     xlab="Omitted site", ylab="Impervious coefficient")
abline(h=fixef(pele.best)["imp"], lty=2)

plot(pele.loo.coef[,"loglen.c:imp"], pch=16,
     xlab="Omitted site", ylab="Interaction coefficient")
abline(h=fixef(pele.best)["loglen.c:imp"], lty=2)

par(mfrow=c(1,1))

pele.sens <- t(sapply(pele.weather, function(x) {
  cf <- coef(summary(x))
  c(
    imp = cf["imp", 1],
    imp.se = cf["imp", 2],
    int = cf["loglen.c:imp", 1],
    int.se = cf["loglen.c:imp", 2]
  )
}))

round(pele.sens, 5)

# check spatial autocorrelation in residuals

# Extract residuals and site identifiers
dr <- data.frame(
  site = model.frame(pele.best)$site,
  resid = residuals(pele.best, type="pearson")
)

# Calculate mean residual by site
r.site <- tapply(dr$resid, dr$site, mean)
r.site <- r.site[!is.na(r.site)]

# Subset spatial weights to occupied sites
site.ids <- attr(lw$neighbours, "region.id")
# warning is okay
lw.pele <- subset(lw, subset=site.ids %in% names(r.site),
                  zero.policy=TRUE)

# Reorder residuals to match spatial weights
site.ids.pele <- attr(lw.pele$neighbours, "region.id")
r.site <- r.site[site.ids.pele]

# Verify alignment
stopifnot(identical(names(r.site), site.ids.pele))
stopifnot(!anyNA(r.site))

# Check connectivity
n.comp.nb(lw.pele$neighbours)
card(lw.pele$neighbours)

# Number of connected components before and after subsetting
n.comp.nb(lw$neighbours)$nc
n.comp.nb(lw.pele$neighbours)$nc

# Number of neighbors per site
table(card(lw.pele$neighbours))

# Identify isolated sites, if any
site.ids.pele[card(lw.pele$neighbours) == 0]



# Moran's I for conditional residuals
set.seed(123)
moran.mc(r.site, lw.pele,
         nsim=9999,
         alternative="two.sided",
         zero.policy=TRUE)

# moran scatterplot
moran.plot(as.numeric(r.site), lw.pele,
           labels=names(r.site),
           zero.policy=TRUE,
           xlab="Mean site residual",
           ylab="Spatially lagged mean site residual")

# check autocorrelation in site random effects
# Extract site-level random effects
re.site <- ranef(pele.best)$site

# Reorder to match spatial weights
re.site <- re.site[site.ids.pele, , drop=FALSE]
stopifnot(identical(rownames(re.site), site.ids.pele))

# test moran's I for random intercepts
set.seed(123)
moran.mc(re.site[,"(Intercept)"], lw.pele,
         nsim=9999,
         alternative="two.sided",
         zero.policy=TRUE)

# test moran's I for random slopes
set.seed(123)
moran.mc(re.site[,"loglen.c"], lw.pele,
         nsim=9999,
         alternative="two.sided",
         zero.policy=TRUE)


# residuals based on fixed-effects predictions
dr$marginal <- model.response(model.frame(pele.best)) -
  predict(pele.best, re.form=NA)

r.marginal <- tapply(dr$marginal, dr$site, mean)
r.marginal <- r.marginal[site.ids.pele]

set.seed(123)
moran.mc(r.marginal, lw.pele,
         nsim=9999,
         alternative="two.sided",
         zero.policy=TRUE)


# language for Methods:
# We evaluated spatial autocorrelation in site-level mean conditional and marginal residuals and estimated site-level random effects using Moran's I. We used row-standardized, distance-based spatial weights and assessed significance using two-sided permutation tests with 9,999 permutations. Spatial weights were subset to the sites occupied by each species while retaining a common neighborhood distance threshold.

# language for Results
# We detected no significant spatial autocorrelation in site-level mean conditional or marginal residuals, random intercepts, or random slopes for P. leucopus (all P ≥ 0.103).


#------------------------------------------------
# SIHI models   
#------------------------------------------------

# remove an individual with missing length
# individual was at noon
dx.sihi <- dx.sihi[!is.na(dx.sihi$length),]
dx.sihi$loglen.c <- dx.sihi$loglen - mean(dx.sihi$loglen)

table(dx.sihi$site)

tapply(dx.sihi$loglen.c, dx.sihi$site, sd, na.rm=TRUE)


par(mfrow=c(2,4), mar=c(3,3,2,1))

for(s in unique(dx.sihi$site)) {
  dz <- subset(dx.sihi, site == s)
  
  plot(dz$loglen.c, dz$logmass,
       xlim=range(dx.sihi$loglen.c, na.rm=TRUE),
       ylim=range(dx.sihi$logmass, na.rm=TRUE),
       main=paste0(s, " (n=", nrow(dz), ")"),
       xlab="Centered log length",
       ylab="Log mass",
       pch=16)
  
  if(nrow(dz) >= 3 && sd(dz$loglen.c, na.rm=TRUE) > 0) {
    abline(lm(logmass ~ loglen.c, data=dz),
           col="red", lwd=2)
  }
}

par(mfrow=c(1,1))

# exploratory models
sihi.lm <- lm(
  logmass ~ loglen.c + doy + tmin + precip3,
  data=dx.sihi)

sihi.ri <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.rs <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.sihi, REML=FALSE)

MuMIn::AICc(sihi.lm, sihi.ri, sihi.rs)

isSingular(sihi.ri)
isSingular(sihi.rs)

VarCorr(sihi.ri)
VarCorr(sihi.rs)

# fit some models
# Candidate models for SIHI
nmods <- 9
mod.names <- paste0("mod", formatC(1:nmods, width=2, flag="0"))
sihi.list <- vector("list", length=nmods)
names(sihi.list) <- mod.names

# Baseline model
sihi.list[[1]] <- lm(
  logmass ~ loglen.c + doy + tmin + precip3,
  data=dx.sihi)

# Additive urbanization models
sihi.list[[2]] <- lm(
  logmass ~ loglen.c + human + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[3]] <- lm(
  logmass ~ loglen.c + imp + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[4]] <- lm(
  logmass ~ loglen.c + forest + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[5]] <- lm(
  logmass ~ loglen.c + dev + doy + tmin + precip3,
  data=dx.sihi)

# Interactive urbanization models
sihi.list[[6]] <- lm(
  logmass ~ loglen.c*human + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[7]] <- lm(
  logmass ~ loglen.c*imp + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[8]] <- lm(
  logmass ~ loglen.c*forest + doy + tmin + precip3,
  data=dx.sihi)

sihi.list[[9]] <- lm(
  logmass ~ loglen.c*dev + doy + tmin + precip3,
  data=dx.sihi)

# AIC and AICc table
aicdf <- data.frame(
  mod = names(sihi.list),
  formula = sapply(sihi.list, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(sihi.list, nobs),
  k = sapply(sihi.list, function(x)
    attr(logLik(x), "df")),
  aic = sapply(sihi.list, AIC),
  aicc = sapply(sihi.list, AICc),
  singular = sapply(sihi.list, function(x)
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

# no models are singular
if(!any(aicdf$singular, na.rm=TRUE)){
  aicdf$singular <- NULL  
}

print(aicdf, row.names=FALSE)
summary(sihi.list$mod04)

# try some random effects models
# Baseline random-intercept model
sihi.list[[10]] <- lmer(
  logmass ~ loglen.c + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

# Additive urbanization models
sihi.list[[11]] <- lmer(
  logmass ~ loglen.c + human + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[12]] <- lmer(
  logmass ~ loglen.c + imp + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[13]] <- lmer(
  logmass ~ loglen.c + forest + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[14]] <- lmer(
  logmass ~ loglen.c + dev + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

# Interactive urbanization models
sihi.list[[15]] <- lmer(
  logmass ~ loglen.c*human + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[16]] <- lmer(
  logmass ~ loglen.c*imp + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[17]] <- lmer(
  logmass ~ loglen.c*forest + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

sihi.list[[18]] <- lmer(
  logmass ~ loglen.c*dev + doy + tmin + precip3 +
    (1 | site),
  data=dx.sihi, REML=FALSE)

# Update model names
nmods <- length(sihi.list)
mod.names <- paste0("mod", formatC(1:nmods, width=2, flag="0"))
names(sihi.list) <- mod.names

# AIC and AICc table
aicdf <- data.frame(
  mod = names(sihi.list),
  formula = sapply(sihi.list, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(sihi.list, nobs),
  k = sapply(sihi.list, function(x)
    attr(logLik(x), "df")),
  aic = sapply(sihi.list, AIC),
  aicc = sapply(sihi.list, AICc),
  singular = sapply(sihi.list, function(x)
    if(inherits(x, "merMod")) isSingular(x) else NA)
)

# Check that models use the same sample size
stopifnot(length(unique(aicdf$n)) == 1)

# omit singular fits
aicdf$aicc[aicdf$singular] <- NA

# Calculate delta AICc and Akaike weights
aicdf$delta <- aicdf$aicc - min(aicdf$aicc, na.rm=TRUE)
aicdf$weight <- exp(-0.5*aicdf$delta) /
  sum(exp(-0.5*aicdf$delta), na.rm=TRUE)

# round to reasonable precision
aicdf$aic <- round(aicdf$aic, 3)
aicdf$aicc <- round(aicdf$aicc, 3)
aicdf$delta <- round(aicdf$delta, 3)
aicdf$weight <- round(aicdf$weight, 3)

# Sort by AICc
aicdf <- aicdf[order(aicdf$aicc), ]

# no models are singular
#if(!any(aicdf$singular, na.rm=TRUE)){
#  aicdf$singular <- NULL  
#}

print(aicdf, row.names=FALSE)
summary(sihi.list$mod04)

dx.sihi2 <- dx.sihi[,c("uid", "site", "sex", "mass", "length", 
                       "loglen.c", "logmass")]
dx.sihi2$residual <- residuals(sihi.list$mod04)
dx.sihi2[order(-dx.sihi2$mass),]

plot(dx.sihi2$length, dx.sihi2$mass, log="xy")
points(170, 157.5, pch=16, col="red")

# check some random slope models
# Additive forest model with random slope only
sihi.list[[19]] <- lmer(
  logmass ~ loglen.c + forest + doy + tmin + precip3 +
    (0 + loglen.c | site),
  data=dx.sihi, REML=FALSE)

# Interactive forest model with random slope only
sihi.list[[20]] <- lmer(
  logmass ~ loglen.c*forest + doy + tmin + precip3 +
    (0 + loglen.c | site),
  data=dx.sihi, REML=FALSE)

# Additive forest model with random intercept and slope
sihi.list[[21]] <- lmer(
  logmass ~ loglen.c + forest + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.sihi, REML=FALSE)

# Interactive forest model with random intercept and slope
sihi.list[[22]] <- lmer(
  logmass ~ loglen.c*forest + doy + tmin + precip3 +
    (1 + loglen.c || site),
  data=dx.sihi, REML=FALSE)

nmods <- length(sihi.list)
mod.names <- paste0("mod", formatC(1:nmods, width=2, flag="0"))
names(sihi.list) <- mod.names

# check on individual sihi_0159, who is anomalously large
# at 157.5 g at 170 mm and yet recorded a juvenile.
# Identify observation with largest studentized residual
i <- which.max(abs(rstudent(sihi.list$mod04)))
id <- rownames(model.frame(sihi.list$mod04))[i]

# Remove observation for sensitivity analysis
dx.sihi.sub <- dx.sihi[dx.sihi$uid != "sihi_0159", ]
plot(dx.sihi.sub$length, dx.sihi.sub$mass, log="xy")

# Refit additive model
sihi.sub04 <- update(sihi.list$mod04,
                     data=dx.sihi.sub)

# Refit interactive model
sihi.sub08 <- update(sihi.list$mod08,
                     data=dx.sihi.sub)

# Compare parameter estimates
round(cbind(full=coef(sihi.list$mod04),
      reduced=coef(sihi.sub04)),4)

round(cbind(full=coef(sihi.list$mod08),
      reduced=coef(sihi.sub08)),4)

# Compare relative model support without the observation
MuMIn::AICc(sihi.sub04, sihi.sub08)

#------------------------------
# remove sihi_0159 for now
#------------------------------

# PROVISIONAL EXCLUSION:
# Female SIHI captured at pond, recorded as juvenile,
# mass = 157 g, length = 170 mm.
# Measurements are inconsistent with the general mass-length
# relationship. Original spreadsheet confirms these values;
# original field data sheet has not yet been checked.
# Sensitivity analysis conducted with and without individual.

# Preserve original candidate models
sihi.list.full <- sihi.list

# Refit all candidate models without questionable observation
sihi.list <- lapply(sihi.list.full, function(m) {
  update(m, data=dx.sihi.sub)
})


# AIC and AICc table
aicdf <- data.frame(
  mod = names(sihi.list),
  formula = sapply(sihi.list, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(sihi.list, nobs),
  k = sapply(sihi.list, function(x)
    attr(logLik(x), "df")),
  aic = sapply(sihi.list, AIC),
  aicc = sapply(sihi.list, AICc),
  singular = sapply(sihi.list, function(x)
    if(inherits(x, "merMod")) isSingular(x) else NA)
)

# Check that models use the same sample size
stopifnot(length(unique(aicdf$n)) == 1)

# omit singular fits
aicdf$aicc[aicdf$singular] <- NA

# Calculate delta AICc and Akaike weights
aicdf$delta <- aicdf$aicc - min(aicdf$aicc, na.rm=TRUE)
aicdf$weight <- exp(-0.5*aicdf$delta) /
  sum(exp(-0.5*aicdf$delta), na.rm=TRUE)

# round to reasonable precision
aicdf$aic <- round(aicdf$aic, 3)
aicdf$aicc <- round(aicdf$aicc, 3)
aicdf$delta <- round(aicdf$delta, 3)
aicdf$weight <- round(aicdf$weight, 3)

# Sort by AICc
aicdf <- aicdf[order(aicdf$aicc), ]

# no models are singular
#if(!any(aicdf$singular, na.rm=TRUE)){
#  aicdf$singular <- NULL  
#}

print(aicdf, row.names=FALSE)
summary(sihi.list$mod04)

#--------------------------------------------------
# check whether doy and weather need to be included
# as was done for pele
#--------------------------------------------------

nmods <- 16
mod.names <- paste0("wmod", formatC(1:nmods, width=2, flag="0"))
sihi.weather <- vector("list", length=nmods)
names(sihi.weather) <- mod.names

# Additive forest cover models
sihi.weather[[1]] <- lm(
  logmass ~ loglen.c + forest,
  data=dx.sihi.sub)

sihi.weather[[2]] <- lm(
  logmass ~ loglen.c + forest + doy,
  data=dx.sihi.sub)

sihi.weather[[3]] <- lm(
  logmass ~ loglen.c + forest + tmin,
  data=dx.sihi.sub)

sihi.weather[[4]] <- lm(
  logmass ~ loglen.c + forest + precip3,
  data=dx.sihi.sub)

sihi.weather[[5]] <- lm(
  logmass ~ loglen.c + forest + doy + tmin,
  data=dx.sihi.sub)

sihi.weather[[6]] <- lm(
  logmass ~ loglen.c + forest + doy + precip3,
  data=dx.sihi.sub)

sihi.weather[[7]] <- lm(
  logmass ~ loglen.c + forest + tmin + precip3,
  data=dx.sihi.sub)

# equivalent to sihi.list$mod04 (current best supported)
sihi.weather[[8]] <- lm(
  logmass ~ loglen.c + forest + doy + tmin + precip3,
  data=dx.sihi.sub)

# Interactive forest cover models
sihi.weather[[9]] <- lm(
  logmass ~ loglen.c*forest,
  data=dx.sihi.sub)

sihi.weather[[10]] <- lm(
  logmass ~ loglen.c*forest + doy,
  data=dx.sihi.sub)

sihi.weather[[11]] <- lm(
  logmass ~ loglen.c*forest + tmin,
  data=dx.sihi.sub)

sihi.weather[[12]] <- lm(
  logmass ~ loglen.c*forest + precip3,
  data=dx.sihi.sub)

sihi.weather[[13]] <- lm(
  logmass ~ loglen.c*forest + doy + tmin,
  data=dx.sihi.sub)

sihi.weather[[14]] <- lm(
  logmass ~ loglen.c*forest + doy + precip3,
  data=dx.sihi.sub)

sihi.weather[[15]] <- lm(
  logmass ~ loglen.c*forest + tmin + precip3,
  data=dx.sihi.sub)

sihi.weather[[16]] <- lm(
  logmass ~ loglen.c*forest + doy + tmin + precip3,
  data=dx.sihi.sub)

# AIC and AICc table
aicdf <- data.frame(
  mod = names(sihi.weather),
  formula = sapply(sihi.weather, function(x)
    paste(deparse(formula(x)), collapse=" ")),
  n = sapply(sihi.weather, nobs),
  k = sapply(sihi.weather, function(x)
    attr(logLik(x), "df")),
  aic = sapply(sihi.weather, AIC),
  aicc = sapply(sihi.weather, AICc)
)

# Check that models use the same sample size
stopifnot(length(unique(aicdf$n)) == 1)

# Calculate delta AICc and Akaike weights
aicdf$delta <- aicdf$aicc - min(aicdf$aicc, na.rm=TRUE)
aicdf$weight <- exp(-0.5*aicdf$delta) /
  sum(exp(-0.5*aicdf$delta), na.rm=TRUE)

# round to reasonable precision
aicdf$aic <- round(aicdf$aic, 3)
aicdf$aicc <- round(aicdf$aicc, 3)
aicdf$delta <- round(aicdf$delta, 3)
aicdf$weight <- round(aicdf$weight, 3)

# Sort by AICc
aicdf <- aicdf[order(aicdf$aicc), ]

print(aicdf, row.names=FALSE)
summary(sihi.list$mod04)

# compare coefficients with and without interaction coefficient
sihi.sens <- t(sapply(sihi.weather, function(m) {
  b <- coef(summary(m))
  
  c(forest = b["forest", 1],
    forest.se = b["forest", 2],
    int = if("loglen.c:forest" %in% rownames(b))
      b["loglen.c:forest", 1] else NA_real_,
    int.se = if("loglen.c:forest" %in% rownames(b))
      b["loglen.c:forest", 2] else NA_real_)
}))

round(sihi.sens[aicdf$mod, ], 5)

# coefficients from the eight additive models
round(sihi.sens[1:8, ], 5)

# correlations among the estimated coefficients in the best model
summary(sihi.weather$wmod05,
        correlation=TRUE)

cov2cor(vcov(sihi.weather$wmod05))

plot(dx.sihi.sub$forest, dx.sihi.sub$mass, log="y")

# remaining SIHI analyses
# Recheck random-effects structures without precipitation.
# Examine residuals and influential observations.
# Conduct leave-one-site-out sensitivity analysis.
# Calculate CR2 cluster-robust standard errors.
# Test spatial autocorrelation in site-level mean residuals.

# Reevaluate random-effects structures for selected SIHI model
# All models are fitted using ML for comparison by AICc

sihi.lm <- lm(
  logmass ~ loglen.c + forest + doy + tmin,
  data=dx.sihi.sub)

# Random intercept
sihi.ri <- lmer(
  logmass ~ loglen.c + forest + doy + tmin +
    (1 | site),
  data=dx.sihi.sub, REML=FALSE)

# Random slope only
sihi.rs <- lmer(
  logmass ~ loglen.c + forest + doy + tmin +
    (0 + loglen.c | site),
  data=dx.sihi.sub, REML=FALSE)

# Uncorrelated random intercept and slope
sihi.ris <- lmer(
  logmass ~ loglen.c + forest + doy + tmin +
    (1 + loglen.c || site),
  data=dx.sihi.sub, REML=FALSE)

# Compare model support
MuMIn::AICc(sihi.lm, sihi.ri, sihi.rs, sihi.ris)

# Check for singularity
isSingular(sihi.ri)
isSingular(sihi.rs)
isSingular(sihi.ris)

# Examine estimated variance components
VarCorr(sihi.ri)
VarCorr(sihi.rs)
VarCorr(sihi.ris)


# Assign final model
sihi.best <- sihi.lm

# Examine parameter estimates and model fit
summary(sihi.best)
confint(sihi.best)

# Extract R-squared and adjusted R-squared
summary(sihi.best)$r.squared
summary(sihi.best)$adj.r.squared

# Extract data actually used to fit the model
# This ensures alignment of observations and residuals
ds <- model.frame(sihi.best)

# Recover site identifiers, which are not in the LM formula
ds$site <- dx.sihi.sub$site[
  match(rownames(ds), rownames(dx.sihi.sub))]

stopifnot(!anyNA(ds$site))
stopifnot(nrow(ds) == nobs(sihi.best))

# Extract fitted values and residuals
ds$fit <- fitted(sihi.best)
ds$resid <- residuals(sihi.best)
ds$std.resid <- rstandard(sihi.best)
ds$stud.resid <- rstudent(sihi.best)

# Examine residuals against fitted values and predictors
par(mfrow=c(2,3))

plot(ds$fit, ds$resid, pch=16,
     xlab="Fitted value", ylab="Residual")
abline(h=0, lty=2)

qqnorm(ds$std.resid, pch=16)
qqline(ds$std.resid)

plot(ds$loglen.c, ds$resid, pch=16,
     xlab="Centered log length", ylab="Residual")
abline(h=0, lty=2)

plot(ds$forest, ds$resid, pch=16,
     xlab="Forest cover", ylab="Residual")
abline(h=0, lty=2)

plot(ds$doy, ds$resid, pch=16,
     xlab="Day of year", ylab="Residual")
abline(h=0, lty=2)

plot(ds$tmin, ds$resid, pch=16,
     xlab="Minimum temperature", ylab="Residual")
abline(h=0, lty=2)

par(mfrow=c(1,1))

# Examine residual distributions among sites
boxplot(resid ~ site, data=ds,
        xlab="Site", ylab="Residual")
abline(h=0, lty=2)


# Calculate leverage and Cook's distance
ds$leverage <- hatvalues(sihi.best)
ds$cook <- cooks.distance(sihi.best)

# Calculate DFBETAS for each coefficient
sihi.dfb <- dfbetas(sihi.best)

# Number of observations and regression coefficients
n <- nobs(sihi.best)
p <- length(coef(sihi.best))

# Plot influence diagnostics
par(mfrow=c(2,2))

# Externally studentized residuals
plot(ds$stud.resid, pch=16,
     xlab="Observation", ylab="Studentized residual")
abline(h=c(-3,3), lty=2, col="red")

# Leverage
plot(ds$leverage, pch=16,
     xlab="Observation", ylab="Leverage")
abline(h=2*p/n, lty=2, col="red")

# Cook's distance
plot(ds$cook, type="h",
     xlab="Observation", ylab="Cook's distance")
abline(h=4/n, lty=2, col="red")

# Influence on the forest cover coefficient
plot(sihi.dfb[,"forest"], pch=16,
     xlab="Observation", ylab="DFBETAS (forest)")
abline(h=c(-2,2)/sqrt(n), lty=2, col="red")

par(mfrow=c(1,1))

# Identify observations with largest absolute residuals
head(ds[order(abs(ds$stud.resid),
              decreasing=TRUE), ], 5)

# Identify observations with largest Cook's distances
head(ds[order(ds$cook,
              decreasing=TRUE), ], 5)

# Identify observations with greatest influence
# on the forest cover coefficient
head(sihi.dfb[order(abs(sihi.dfb[,"forest"]),
                    decreasing=TRUE), ], 5)

# leave-one-out cross validation
# Identify sites represented in the final model
site.names <- sort(unique(as.character(ds$site)))

# Refit model after excluding each site individually
sihi.loo <- lapply(site.names, function(x) {
  lm(logmass ~ loglen.c + forest + doy + tmin,
     data=subset(ds, site != x))
})

names(sihi.loo) <- site.names

# Extract coefficient estimates
sihi.loo.coef <- t(sapply(sihi.loo, coef))

# Extract coefficient standard errors
sihi.loo.se <- t(sapply(sihi.loo, function(m) {
  coef(summary(m))[,2]
}))

# Examine coefficient estimates
round(sihi.loo.coef, 5)

# Examine coefficient standard errors
round(sihi.loo.se, 5)

# Calculate percentage change relative to full-data estimates
sihi.loo.change <- sweep(sihi.loo.coef, 2,
                         coef(sihi.best), FUN="-")

sihi.loo.change <- 100*sweep(sihi.loo.change, 2,
                             coef(sihi.best), FUN="/")

round(sihi.loo.change, 1)


# Summarize forest cover coefficient for each omitted site
sihi.loo.forest <- data.frame(
  omitted=site.names,
  n=sapply(sihi.loo, nobs),
  estimate=sihi.loo.coef[,"forest"],
  se=sihi.loo.se[,"forest"],
  pct.change=sihi.loo.change[,"forest"],
  row.names=NULL
)

# Calculate nominal 95% confidence intervals
sihi.loo.forest$df <- sapply(sihi.loo, df.residual)

sihi.loo.forest$lcl <- with(sihi.loo.forest,
                            estimate - qt(0.975, df)*se)

sihi.loo.forest$ucl <- with(sihi.loo.forest,
                            estimate + qt(0.975, df)*se)

print(sihi.loo.forest, digits=4, row.names=FALSE)

# Plot leave-one-site-out coefficient estimates
# Dashed line represents estimate from full dataset

par(mfrow=c(2,2))

for(v in c("loglen.c", "forest", "doy", "tmin")) {
  
  b <- sihi.loo.coef[,v]
  se <- sihi.loo.se[,v]
  df <- sapply(sihi.loo, df.residual)
  
  lcl <- b - qt(0.975, df)*se
  ucl <- b + qt(0.975, df)*se
  
  plot(seq_along(site.names), b,
       ylim=range(lcl, ucl, coef(sihi.best)[v]),
       xaxt="n", pch=16,
       xlab="Omitted site", ylab=v)
  
  axis(1, at=seq_along(site.names),
       labels=site.names, las=2, cex.axis=0.8)
  
  arrows(seq_along(site.names), lcl,
         seq_along(site.names), ucl,
         angle=90, code=3, length=0.04)
  
  abline(h=coef(sihi.best)[v], lty=2)
  abline(h=0, col="gray70")
}

par(mfrow=c(1,1))


# sensitivity to the most heavily sampled sites
# Exclude both heavily sampled sites
sihi.loo.both <- lm(
  logmass ~ loglen.c + forest + doy + tmin,
  data=subset(ds, !site %in% c("pond", "noon")))

# Examine parameter estimates
summary(sihi.loo.both)

# Compare estimates with full-data model
round(cbind(
  full=coef(sihi.best),
  no.pond=coef(sihi.loo[["pond"]]),
  no.noon=coef(sihi.loo[["noon"]]),
  neither=coef(sihi.loo.both)
), 5)

# Compare standard errors
round(cbind(
  full=coef(summary(sihi.best))[,2],
  no.pond=coef(summary(sihi.loo[["pond"]]))[,2],
  no.noon=coef(summary(sihi.loo[["noon"]]))[,2],
  neither=coef(summary(sihi.loo.both))[,2]
), 5)

library(clubSandwich)

# Calculate cluster-robust variance-covariance matrix
# Sites are treated as independent clusters
sihi.vcov.cr2 <- vcovCR(
  sihi.best,
  cluster=ds$site,
  type="CR2"
)

# Test coefficients using cluster-robust standard errors
# and small-sample-adjusted degrees of freedom
sihi.cr2 <- coef_test(
  sihi.best,
  vcov=sihi.vcov.cr2,
  test="Satterthwaite"
)

print(sihi.cr2)

# Calculate cluster-robust 95% confidence intervals
sihi.cr2.ci <- conf_int(
  sihi.best,
  vcov=sihi.vcov.cr2,
  level=0.95,
  test="Satterthwaite"
)

print(sihi.cr2.ci)


# Compare conventional and cluster-robust SEs
sihi.se.comp <- data.frame(
  term=names(coef(sihi.best)),
  estimate=unname(coef(sihi.best)),
  se.lm=unname(coef(summary(sihi.best))[,2]),
  se.cr2=unname(sqrt(diag(sihi.vcov.cr2)))
)

# Calculate ratio of robust to conventional SE
sihi.se.comp$ratio <- with(sihi.se.comp,
                           se.cr2/se.lm)

print(sihi.se.comp, digits=4, row.names=FALSE)


## check spatial autocorrelation with Moran's I
# Calculate mean residual for each occupied site
r.site <- tapply(ds$resid, ds$site, mean)
r.site <- r.site[!is.na(r.site)]

# Extract site identifiers from original spatial weights
site.ids <- attr(lw$neighbours, "region.id")

# Verify that all occupied sites occur in spatial weights
stopifnot(all(names(r.site) %in% site.ids))

# Subset original spatial weights to occupied SIHI sites
lw.sihi <- subset(
  lw,
  subset=site.ids %in% names(r.site),
  zero.policy=TRUE
)

# Extract site identifiers from subsetted spatial weights
site.ids.sihi <- attr(lw.sihi$neighbours, "region.id")

# Reorder residuals to match spatial weights
r.site <- r.site[site.ids.sihi]

# Verify alignment
stopifnot(identical(names(r.site), site.ids.sihi))
stopifnot(!anyNA(r.site))

# Examine connectivity of subsetted neighborhood graph
n.comp.nb(lw.sihi$neighbours)

# Examine number of neighbors per site
card(lw.sihi$neighbours)
table(card(lw.sihi$neighbours))

# Identify isolated sites
site.ids.sihi[card(lw.sihi$neighbours) == 0]

# Verify symmetry of neighborhood graph
is.symmetric.nb(lw.sihi$neighbours, force=TRUE)

# Test spatial autocorrelation in site-level mean residuals
# Only proceed if the neighborhood graph contains connections

if(sum(card(lw.sihi$neighbours)) > 0) {
  
  set.seed(123)
  
  sihi.moran <- moran.mc(
    as.numeric(r.site),
    lw.sihi,
    nsim=9999,
    alternative="two.sided",
    zero.policy=TRUE
  )
  
  print(sihi.moran)
  
  # Construct Moran scatterplot
  moran.plot(
    as.numeric(r.site),
    lw.sihi,
    labels=names(r.site),
    zero.policy=TRUE,
    xlab="Mean site residual",
    ylab="Spatially lagged mean site residual"
  )
  
} else {
  
  message("No spatial connections among occupied SIHI sites.")
  
}

# plot the network
# Subset coordinates to sites occupied by SIHI
xy.sihi <- xy[match(site.ids.sihi, site.ids), c("lon", "lat") ]

# Plot neighborhood network
plot(lw.sihi$neighbours, xy.sihi,
     pch=16, col="gray50", asp=1)

# Add site labels
text(xy.sihi, labels=site.ids.sihi,
     pos=3, cex=0.8)

# Identify connected components of the network
comp <- n.comp.nb(lw.sihi$neighbours)

# Assign colors to connected components
comp.cols <- c("steelblue", "darkorange", "red")
site.cols <- comp.cols[comp$comp.id]

# Plot connections among sites
plot(lw.sihi$neighbours, xy.sihi,
     pch=16, col="gray60", asp=1)

# Overlay sites colored by connected component
points(xy.sihi, pch=21, bg=site.cols,
       col="black", cex=1.5)

# Label sites
text(xy.sihi, labels=site.ids.sihi,
     pos=3, cex=0.8)

legend("topright",
       legend=paste("Component", 1:comp$nc),
       pt.bg=comp.cols, pch=21, bty="n")

# repeat without liz, the only site with no neighbors
# Remove isolated sites from neighborhood object
keep <- card(lw.sihi$neighbours) > 0

lw.sihi.connected <- subset(
  lw.sihi, subset=keep, zero.policy=TRUE)

# Subset residuals in corresponding order
r.connected <- as.numeric(r.site[keep])

# Repeat Moran's I test without isolated site
set.seed(123)

moran.mc(r.connected,
         lw.sihi.connected,
         nsim=999,
         alternative="two.sided",
         zero.policy=TRUE)

# Methods text
# For *Sigmodon hispidus*, we evaluated additive and interactive effects of landscape composition on the relationship between log-transformed body mass and total length using linear models and linear mixed-effects models. Candidate random-effects structures included site-specific intercepts, site-specific slopes for centered log-transformed total length, and uncorrelated site-specific intercepts and slopes. Following identification of the best-supported landscape predictor, we evaluated all combinations of three potential temporal covariates (day of year, daily minimum temperature, and cumulative precipitation over the preceding three days) for models with and without an interaction between length and the landscape predictor. We then reevaluated the candidate landscape predictors and random-effects structures using the best-supported combination of temporal covariates.
# Because *S. hispidus* was captured at relatively few sites and sample sizes were unevenly distributed among sites, we assessed the sensitivity of parameter estimates to spatial replication by sequentially excluding each site and refitting the selected model. We additionally refitted the model after simultaneously excluding the two sites with the largest sample sizes. To account for potential within-site dependence, we calculated cluster-robust standard errors using the CR2 variance estimator with site as the clustering variable and Satterthwaite approximations for the degrees of freedom of individual coefficient tests (R package *clubSandwich*). We evaluated residual spatial autocorrelation using a permutation test of Moran's *I* (9,999 permutations) applied to site-level mean residuals, retaining the

# Results text
# The analysis of body mass and total length for *Sigmodon hispidus* included 68 individuals from eight sites. Forest cover was the best-supported landscape predictor, with greater support for an additive effect than for an interaction between forest cover and length. Models incorporating both day of year and minimum temperature received greater support than models incorporating either covariate individually, whereas precipitation received little support. The best-supported model included additive effects of length, forest cover, day of year, and minimum temperature. Models incorporating site-specific random intercepts yielded singular fits, and inclusion of site-specific random slopes did not improve model support (ΔAICc = 2.36). The selected linear model explained 87.2% of the variation in log-transformed body mass.
# Body mass at a given length was positively associated with forest cover (β = 0.0120), corresponding to an estimated 12.7% increase in mass per 10-percentage-point increase in forest cover. The estimated forest cover coefficient was positive across all combinations of temporal covariates but was approximately 29% larger when both day of year and minimum temperature were included than when neither was included. There was little evidence that the allometric relationship between mass and length varied with forest cover.
# Although the forest cover coefficient differed significantly from zero under conventional linear model inference (*P* = 0.0001), uncertainty increased when potential within-site dependence was accounted for using cluster-robust inference (95% CI: −0.0053–0.0292; *P* = 0.095). Similarly, the negative coefficient for day of year (β = −0.0069) and positive coefficient for minimum temperature (β = 0.0769) did not differ significantly from zero under cluster-robust inference (*P* = 0.142 and 0.217, respectively).
# The estimated forest cover coefficient remained positive following exclusion of each site individually (range: 0.0081–0.0151) and following simultaneous exclusion of the two sites accounting for 64.7% of individuals (β = 0.0060). Estimates of the temporal coefficients were more sensitive to site exclusion, particularly minimum temperature. We did not detect spatial autocorrelation in site-level mean residuals (Moran's *I* = −0.266, *P* = 0.615), although the small number of occupied sites and limited connectivity of the spatial neighborhood network constrained the power of this diagnostic. Collectively, these results suggest a positive association between forest cover and mass at a given length, although limited spatial replication precluded a more definitive conclusion.

