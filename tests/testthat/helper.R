# Objects used by several test files

ID_trees <- c("Species", "Tissue", "Site", "Year", "Tree")

# XPSgrowth() without the progress bar and without warnings
quiet_fit <- function(...){

  output <- NULL
  utils::capture.output(output <- suppressWarnings(XPSgrowth(...)))
  output

}

# The measurements of selected trees from data_trees
select_trees <- function(species, tissue, trees){

  data_trees[data_trees$Species == species & data_trees$Tissue == tissue &
               data_trees$Tree %in% trees, ]

}
