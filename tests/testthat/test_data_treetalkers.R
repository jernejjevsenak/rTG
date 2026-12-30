test_that("data_treetalkers has complete hourly values of four trees", {

  data(data_treetalkers)

  expect_equal(colnames(data_treetalkers), c("species", "tree", "time", "radius"))
  expect_false(anyNA(data_treetalkers))
  expect_equal(length(unique(data_treetalkers$tree)), 4)
  expect_equal(length(unique(data_treetalkers$species)), 3)

  # hourly values in the order of time, without duplicates
  steps <- tapply(as.numeric(data_treetalkers$time), data_treetalkers$tree, diff)
  expect_true(all(unlist(steps) >= 3600))
})

test_that("hourly values are aggregated for local days", {

  data(data_treetalkers)

  daily <- prepare_growth_data(data_treetalkers, date_var = "time",
                               width_var = "radius", aggregate = "max")

  # 1 July is day 182, in the time zone of the data (UTC+1) and not in UTC
  one_day <- data_treetalkers$tree == "91263120" &
    format(data_treetalkers$time, "%m-%d") == "07-01"
  expect_equal(sum(one_day), 24)
  expect_equal(daily$width[daily$tree == "91263120" & daily$doy == 182],
               max(data_treetalkers$radius[one_day]))

  # the beech finishes its growth earlier than the conifers
  season <- daily[daily$doy >= 135 & daily$doy <= 300, ]
  start <- tapply(season$width[season$doy < 142], season$tree[season$doy < 142], mean)
  season$width <- season$width - start[season$tree]

  fits <- quiet_fit(season, ID_vars = c("species", "tree"), fitting_method = "gompertz")
  expect_equal(nrow(fits$failed), 0)

  dates <- growth_phenology(fits)
  expect_true(all(dates$onset > 130 & dates$onset < 160))
  expect_true(all(dates$cessation[dates$species != "Beech"] >
                    dates$cessation[dates$species == "Beech"] + 21))
})
