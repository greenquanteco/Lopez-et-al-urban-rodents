# script to add geospatial data to sites
# use same file used for casement et al manuscript

library(terra)
library(spdep)

sites <- vect("sites.gpkg")

mx <- read.csv("data_sites_2026-04-24.csv")
ex <- read.csv("dat-explanatory.csv")

setdiff(mx$site, ex$site)
mx$site[grep("field", mx$site)]
ex$site[grep("field", ex$site)]
sites$name

# rename field station to field
mx$site[mx$site=="field station"] <- "field"

# Retain 2023 sampling sites
sites23 <- sites[!sites$name %in% c("arbor", "metro", "watts"), ]

# Project to UTM Zone 16N
sites23 <- project(sites23, "EPSG:26916")

# Calculate site centroids
xy <- crds(centroids(sites23))

# Construct neighborhood network
nb <- dnearneigh(xy, d1 = 0, d2 = 15700,
                 row.names = as.character(sites23$name),
                 longlat = FALSE)

# Calculate row-standardized weights
lw <- nb2listw(nb, style = "W")

# check network structure
summary(nb)
n.comp.nb(nb)$nc
card(nb)

# visualize
plot(sites23, col = "grey80")
plot(nb, xy, add = TRUE, col = "grey50")
points(xy, pch = 19)

# confirm the site identifiers and row standardization
attr(lw$neighbours, "region.id")
rowSums(listw2mat(lw))

# combine site and explanatory variables
mx$siteno <- NULL
res <- merge(ex, mx[,c("site", "lat", "lon", "urb")], by="site")

# export
write.csv(res, "data-explanatory-revised.csv", row.names=FALSE)

saveRDS(lw, "data-weights-157km.rds")
write.csv(listw2mat(lw), "data-weights-157km.csv")

# end script!