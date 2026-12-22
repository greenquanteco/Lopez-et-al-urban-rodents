# script to pull weather data for each capture day

library(daymetr)
library(terra)
library(zoo)

# individual data
dx <- read.csv("data-individuals-revised.csv")

# site data
mx <- read.csv("data-explanatory-revised.csv")


# site polygons
sites <- vect("sites.gpkg")

# Retain 2023 sampling sites
sites23 <- sites[!sites$name %in% c("arbor", "metro", "watts"), ]

# Geographic coordinates of site centroids
xy <- crds(project(centroids(sites23), "EPSG:4326"))

# Test with the first site
wx <- download_daymet(
  site = as.character(sites23$name[1]),
  lat = xy[1, 2],
  lon = xy[1, 1],
  start = 2023,
  end = 2023,
  internal = TRUE
)

str(wx)
str(wx$data)

# weather data frame names
wet.names <- c("site", "year", "doy",
               "daylength", "precip", "srad",
               "swe", "tmax", "tmin", "vapor")

# loop over all 23 sites
site.names <- sort(sites23$name)
nsites <- length(site.names)
wlist <- vector("list", length(site.names))
for(i in 1:nsites){
  iweather <- download_daymet(
    site = site.names[i],
    lat = xy[i, 2],
    lon = xy[i, 1],
    start = 2023,
    end = 2023,
    internal = TRUE
  )
  iwet <- iweather$data
  iwet$site <- site.names[i]
  
  iwet <- iwet[,c(ncol(iwet), 1:(ncol(iwet)-1))]
  
  names(iwet) <- wet.names
  
  # 3 day running average temperatures
  iwet$tmax3 <- rollmean(iwet$tmax, k=3, fill=NA, align="right")
  iwet$tmin3 <- rollmean(iwet$tmin, k=3, fill=NA, align="right")
  
  # 7 day running average temperatures
  iwet$tmax7 <- rollmean(iwet$tmax, k=7, fill=NA, align="right")
  iwet$tmin7 <- rollmean(iwet$tmin, k=7, fill=NA, align="right")

  # temperature anomalies
  iwet$anom.tmax3 <- iwet$tmax - iwet$tmax3
  iwet$anom.tmax7 <- iwet$tmax - iwet$tmax7
  iwet$anom.tmin3 <- iwet$tmin - iwet$tmin3
  iwet$anom.tmin7 <- iwet$tmin - iwet$tmin7
  
  # 3 and 7 day running total precipitation
  iwet$precip3 <- rollmean(iwet$precip, k=3, fill=NA, align="right")
  iwet$precip7 <- rollmean(iwet$precip, k=7, fill=NA, align="right")

  wlist[[i]] <- iwet
  cat("site", i, "of", nsites, "complete!\n")
  flush.console()
}

wet <- do.call(rbind, wlist)

head(wet)

# swe is always 0
range(wet$swe)
wet$swe <- NULL

# round to reasonable precision
wet[,4:ncol(wet)] <- round(wet[,4:ncol(wet)], 2)

# only need dates with sampling
# Convert capture dates to Date objects
dx$date <- as.Date(dx$date, format = "%m/%d/%Y")

# Calculate day of year
dx$doy <- as.integer(format(dx$date, "%j"))

# Check for duplicate site-date combinations in weather data
# must be 0
anyDuplicated(wet[, c("site", "doy")])

dx.before <- dx
n.before <- nrow(dx)

dx <- dplyr::left_join(dx, wet,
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

# correlation with urbanization or land cover?
gx <- dplyr::left_join(dx, mx,
                       by = c("site"),
                       relationship = "many-to-one")

hx <- unique(gx[,c("site", "doy", "tmin", "precip3",
                   "imp", "forest", "human", "dev")])
graphics::pairs(hx[,2:ncol(hx)], lower.panel=panel.smooth,
                upper.panel=panel.cor,
                gap=0)

# write out individual and weather data
# use doy, tmin, and precip3 as temporal 
# and weather covariates

out <- dx

write.csv(out, "data-individual-weather.csv")

# end script!