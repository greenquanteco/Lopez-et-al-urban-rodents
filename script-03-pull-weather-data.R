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


# write out
write.csv(wet, "data-weather.csv", row.names=FALSE)

# end script
