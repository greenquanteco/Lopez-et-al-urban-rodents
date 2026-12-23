# combine individual measurements, weather, and site data
# to produce final dataset for main analysis

# weather data
wet <- read.csv("data-weather.csv")

# individual data
ind <- read.csv("data-individuals-revised.csv")

# site data
sit <- read.csv("data-explanatory-revised.csv")

# join weather data to individual-level data
# Convert capture dates to Date objects
ind$date <- as.Date(ind$date, format = "%m/%d/%Y")

# Calculate day of year
ind$doy <- as.integer(format(ind$date, "%j"))

# Check for duplicate site-date combinations in weather data
# must be 0
anyDuplicated(wet[, c("site", "doy")])

# merge as left join
n.before <- nrow(ind)

dx <- dplyr::left_join(ind, wet,
                       by = c("site", "doy"),
                       relationship = "many-to-one")

# Verify that no records were added or lost
stopifnot(nrow(dx) == n.before)

# Check for unmatched weather records
sum(is.na(dx$tmin))
sum(is.na(dx$tmax))

# check for correlations
wet.cols <- c("precip", "srad", "tmax", "tmin",
              "tmax3", "tmin3", "tmax7", "tmin7",
              "anom.tmax3", "anom.tmax7",
              "anom.tmin3", "anom.tmin7",
              "precip3", "precip7")

panel.cor <- function(x, y, digits = 2, prefix = "", cex.cor, ...)
{
  par(usr = c(0, 1, 0, 1))
  r <- abs(cor(x, y))
  txt <- format(c(r, 0.123456789), digits = digits)[1]
  txt <- paste0(prefix, txt)
  if(missing(cex.cor)) cex.cor <- 0.8/strwidth(txt)
  text(0.5, 0.5, txt, cex = cex.cor * r)
}
cx <- unique(dx[,c("doy", wet.cols)])

graphics::pairs(cx[,-1], lower.panel=panel.smooth,
                upper.panel=panel.cor,
                gap=0)

# looks like tmin and precip 3 capture most of the 
# meaningful variation in weather
cx <- unique(dx[,c("doy", "tmin", "precip3")])

graphics::pairs(cx, lower.panel=panel.smooth,
                upper.panel=panel.cor,
                gap=0)

dx <- dx[,c("uid", "doy", "mass", "length",
            "tmin", "precip3")]

# aggregate across records to level of individual
ax <- as.data.frame(sapply(dx[,-1],
                           tapply,
                           dx$uid,
                           mean, na.rm=TRUE)
                    )
ax$uid <- rownames(ax)
rownames(ax) <- NULL
ax[is.na(ax)] <- NA

# must be TRUE:
all(names(table(dx$uid))==ax$uid)

# summarize captures and number of measurements
ax$ncaptures <- table(dx$uid)
ax$nmass <- tapply(dx$mass, dx$uid,
                   function(x){length(which(!is.na(x)))})
ax$nlength <- tapply(dx$length, dx$uid,
                   function(x){length(which(!is.na(x)))})

# remove individuals missing
# mass AND length
rm.inds <- which(ax$nmass+ax$nlength == 0)
ax <- ax[-rm.inds,]

# add individual-level info
# depends only on site
ind.to.join <- ind[,c("uid", "site", "species", "sex.ind")]
names(ind.to.join)[4] <- "sex"
ind.to.join <- unique(ind.to.join)

bx <- dplyr::left_join(ax, ind.to.join,
                       by = "uid",
                       relationship = "many-to-one")

# add land cover to bx
mx.to.join <- mx[,c("site", "urb", "imp",
                    "forest", "dev", "human")]
mx.to.join$imp <- round(mx.to.join$imp, 2)
mx.to.join$human <- round(mx.to.join$human, 2)

gx <- dplyr::left_join(bx, mx.to.join,
                       by = c("site"),
                       relationship = "many-to-one")
cols.order <- c("uid", "species", "sex", "mass", "length",
                "ncaptures","nmass", "nlength",
                "site", "doy", "tmin", "precip3",  
                "urb", "imp", "forest", 
                "dev", "human")
gx <- gx[,cols.order]

# write out final dataset with 
# individual, weather, and site data
# use doy, tmin, and precip3 as temporal 
# and weather covariates

out <- gx

write.csv(out, "data-ind-weather-site.csv", row.names=FALSE)

# end script!
