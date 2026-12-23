# script to clean up data issues

dx <- read.csv("allo_data_2026-04-24.csv")
mx <- read.csv("data_sites_2026-04-24.csv")

# keep original as dx
d <- dx

# Assign permanent record-level identifiers
d$rec_id <- seq_len(nrow(d))

#------------------------------------------------
# standardize categorical variables and 
# convert measurements to numeric
#------------------------------------------------

# Inspect categorical variables
table(d$site, useNA="always")
table(d$species, useNA="always")
table(d$sex, useNA="always")

# fix whitespace
d$site <- trimws(d$site)

# keep only these species
keep.spp <- c("blca", "glvo", "mipi", "mumu", "pego", "pele",
              "rano", "rehu", "sihi", "tast")
d <- d[d$species %in% keep.spp,]
d <- d[!is.na(d$species),]
# change any unknown or uncertain sex to NA
d$sex[!d$sex %in% c("m", "f")] <- NA

# verify that every tag has only one species
ag <- aggregate(species~u_ind, data=dx, function(x){length(unique(x))})
sum(ag$species != 1)

# Identify nonnumeric morphometric records
# shows that all nonnumeric values are notes
# and can be deleted
unique(d$mass[is.na(suppressWarnings(as.numeric(d$mass)))])
unique(d$length[is.na(suppressWarnings(as.numeric(d$length)))])
d$mass <- as.numeric(d$mass)
d$length <- as.numeric(d$length)


#------------------------------------------------
# remove exact duplicate records
#------------------------------------------------

# Identify exact duplicates, ignoring record identifier
dup <- duplicated(d[, names(d) != "rec_id"])

# Inspect redundant records
d[dup, ]

# Remove redundant records
d <- d[!dup, ]

# Verify removal
sum(duplicated(d[, names(d) != "rec_id"]))

# Verify record identifier uniqueness
anyDuplicated(d$rec_id)


#------------------------------------------------
# resolve untagged animals and vouchers
#------------------------------------------------

# Identify vouchers and untagged animals
is.vo <- grepl("vo$", d$u_ind, ignore.case=TRUE)

is.untagged <- is.na(d$tag) |
  trimws(d$tag) %in% c("", "0", "0000", "no tag")

# Inspect all affected records
check.ids <- d[is.vo | is.untagged, ]

check.ids <- check.ids[order(
  check.ids$species,
  check.ids$site,
  as.Date(check.ids$date, format="%m/%d/%Y")), ]

check.ids

# most animals in check.ids are easy to resolve.
# Only two cases of uncertain individual identity
# rec_id 524, 526, 539: Three females captured 
#                       at fraz on consecutive days.
#                       Record 524 could represent
#                       either of the other two.
# rec_id 213, 229:      Captured on consecutive days.
#                       Could be the same individual,
#                       but record 213 has no measurements.

# All other records could be treated as distinct individuals:
# Vouchers: necessarily distinct individuals,
#           including the two mipi vouchers
#           collected at Fraz on the same date.
# Shrews at Expo: distinct based on sex.
# Male shrew at Fraz: distinct from the three female records.
# Two mipi at Pond: distinct based on same-day capture
#                   and an 8 g difference in mass.
# Remaining records: no other untagged individuals of the same
#                    species at the same site.

# There is still the general possibility that an untagged 
# animal was subsequently tagged, or that a previously
# tagged animal lost its tag, but we cannot resolve that
# from these records alone.

# Remove untagged records with unresolved individual identity
exclude.ids <- c(524, 213)

# Verify records to be excluded
d[d$rec_id %in% exclude.ids, ]

# Remove records
d <- d[!d$rec_id %in% exclude.ids, ]


#------------------------------------------------
# create uid, which replaces u_ind
#------------------------------------------------

# Number of sites associated with each individual ID
nsite <- tapply(d$site, d$u_ind,
                function(x) length(unique(x)))

table(nsite)
nsite[nsite > 1]

# Inspect records with IDs occurring at multiple sites
check.ids <- d[d$u_ind %in% names(nsite[nsite > 1]), ]
check.ids[order(check.ids$u_ind),]

# create a corrected individual identifier, uid,
# while preserving the original u_ind.
# Identify remaining vouchers and untagged animals
is.vo <- grepl("vo$", d$u_ind, ignore.case=TRUE)

is.untagged <- is.na(d$tag) |
  trimws(d$tag) %in% c("", "0", "0000", "no tag")

ii <- which(is.vo | is.untagged)

# Preserve original individual identifiers
d$uid <- d$u_ind

# Assign unique synthetic identifiers
d$uid[ii] <- paste0(d$species[ii], "_u",
                    sprintf("%04d", d$rec_id[ii]))

# Inspect corrected identifiers
d[ii, ]


#-----------------------------------------------------
# verify consistency of site and species within uid
#-----------------------------------------------------

# verify the correction
# Number of synthetic identifiers (expected: 29)
length(ii)

# Check uniqueness of synthetic identifiers (expected: 0)
anyDuplicated(d$uid[ii])

# Check for individuals associated with multiple sites
nsite <- tapply(d$site, d$uid,
                function(x) length(unique(x)))

table(nsite)
nsite[nsite > 1]

table(tapply(d$species, d$uid, function(x){length(unique(x))}))


#-----------------------------------------------------
# identify and resolve same-day conflicts
#-----------------------------------------------------

# Identify multiple records of the same individual on the same date
capture.key <- d[, c("uid", "date")]

dup <- duplicated(capture.key) |
  duplicated(capture.key, fromLast=TRUE)

# Inspect all conflicting records
check.dup <- d[dup, ]
check.dup <- check.dup[order(check.dup$uid,
                             check.dup$date), ]
check.dup

# Resolve conflicting duplicate capture records
# Corrections based on inspection of original spreadsheet:
# 19: duplicate of rec_id 17 with incorrect capture date
# 1059: erroneous duplicate of rec_id 1058 (incorrect mass)
# 6: redundant capture record without morphometric measurements

exclude.ids <- c(19, 1059, 6)
d <- d[!d$rec_id %in% exclude.ids, ]

# Record 826 inferred to be a different individual based on
# capture location and morphometric measurements
d$uid[d$rec_id == 826] <- "pele_u0826"

# Verify corrected records
d[d$u_ind %in% c("pele_0362", "pele_0467",
                 "pele_0589", "pele_1785"), ]


# Verify no individual was recorded twice on the same date
stopifnot(
  anyDuplicated(d[, c("uid", "date")]) == 0
)

#-----------------------------------------------------
# verify each individual has <=4 capture records
#-----------------------------------------------------

# Verify no individual has more than four capture records
ncapt <- table(d$uid)
table(ncapt)

stopifnot(all(ncapt <= 4))

#------------------------------------------------
# resolve contradictory sex assignments
#------------------------------------------------

# Number of known sexes associated with each individual
nsex <- tapply(d$sex, d$uid, function(x) {
  length(unique(na.omit(x)))
})

table(nsex)

# Identify individuals with contradictory sex records
check.sex <- d[d$uid %in% names(nsex[nsex > 1]), ]

# Sort by individual and capture date
check.sex <- check.sex[order(
  check.sex$uid,
  as.Date(check.sex$date, format="%m/%d/%Y")), ]

check.sex

# Infer individual sex from available capture records
# use majority rule for contradictory assignments,
# NA for ties, and only recorded sex if NA on some 
# occasions
sex.ind <- tapply(d$sex, d$uid, function(x) {
  n.m <- sum(x == "m", na.rm=TRUE)
  n.f <- sum(x == "f", na.rm=TRUE)
  
  if (n.m > n.f) return("m")
  if (n.f > n.m) return("f")
  
  return(NA_character_)
})

# Inspect proposed assignments for contradictory individuals
sex.ind[names(nsex[nsex > 1])]

# Exclude individual with uncertain identity:
# contradictory sex and implausible change in body mass
d <- d[d$uid != "pele_0345", ]

# Recalculate number of known sexes per individual
nsex <- tapply(d$sex, d$uid, function(x) {
  length(unique(na.omit(x)))
})

table(nsex)

# rules for assigning sex:
# If all known sex assignments agree, use that sex for the individual.
# If sex assignments disagree, use the majority assignment.
# If sex assignments are tied or all are missing, assign NA.
# Determine individual-level sex from capture records
sex.ind <- tapply(d$sex, d$uid, function(x) {
  n.m <- sum(x == "m", na.rm=TRUE)
  n.f <- sum(x == "f", na.rm=TRUE)
  
  if (n.m > n.f) return("m")
  if (n.f > n.m) return("f")
  
  return(NA_character_)
})

# Assign inferred sex to each capture record
d$sex.ind <- unname(sex.ind[d$uid])

# Inspect corrected assignments
d[d$uid %in% names(nsex[nsex > 1]), ]

# Verify consistency within individuals (all should be 1)
table(tapply(d$sex.ind, d$uid,
             function(x) length(unique(x))))

# Tabulate sex at the individual level
table(sex.ind, useNA="always")

#------------------------------------------------
# final integrity checks
#------------------------------------------------

# final integrity check
stopifnot(
  anyDuplicated(d$rec_id) == 0,
  !anyNA(d$uid),
  all(tapply(d$site, d$uid,
             function(x) length(unique(x))) == 1),
  all(tapply(d$species, d$uid,
             function(x) length(unique(x))) == 1),
  all(tapply(d$sex.ind, d$uid,
             function(x) length(unique(x))) == 1)
)

# Capture records
nrow(d)
# 1110

# Unique individuals
length(unique(d$uid))
# [1] 596

# Capture records by species
table(d$species)
# blca glvo mipi mumu pego pele rano rehu sihi tast 
#   11    3   22   14   24  845   13   15  114   49 

# Individuals by species
table(d$species[!duplicated(d$uid)])
# blca glvo mipi mumu pego pele rano rehu sihi tast 
#   11    3   21    7   15  414    9   14   71   31 

# rename field station to field
d$site[d$site=="field station"] <- "field"

# write out revised individual dataset
write.csv(d, "data-individuals-revised.csv", row.names=FALSE)

# end script!