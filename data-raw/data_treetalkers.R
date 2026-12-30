# Data set data_treetalkers: hourly dendrometer data of four trees, 2026
#
# Input: tt_dendrometer_export.rds, written by the script
# tt_dendrometer_export.R from the cleaned TreeTalker data.
# Run this script in the main folder of the package.

export <- readRDS("tt_dendrometer_export.rds")

trees <- c("beech_91263126", "fir_91263131", "spruce_91263117", "spruce_91263120")

species <- c(beech = "Beech", fir = "Fir", spruce = "Spruce")

hourly <- export$hourly[export$hourly$tree %in% trees, ]

data_treetalkers <- data.frame(
  species = unname(species[sub("_.*", "", hourly$tree)]),
  tree = sub(".*_", "", hourly$tree),
  time = hourly$time,                 # CET (UTC+1) all year
  radius = hourly$radius_um)

# only complete days
day <- as.Date(data_treetalkers$time, tz = "Etc/GMT-1")
data_treetalkers <- data_treetalkers[day >= as.Date("2026-05-08") &
                                       day <= as.Date("2026-12-29"), ]
rownames(data_treetalkers) <- NULL

save(data_treetalkers, file = "data/data_treetalkers.rda", compress = "xz",
     version = 2)
