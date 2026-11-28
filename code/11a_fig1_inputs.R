### CA carbon revision pipeline
### Stage 11a. Figure 1 and Figure S1 inputs
###
### WHAT THIS STAGE DOES
###
### Reduces the 104 million pixel grid to small tables the laptop can draw. It
### is the only part of stage 11 that has to run on Alpine, because it is the
### only part that touches the grid rather than the estimates.
###
###   fig1_composition.csv    forest type by ecoregion and ownership, Figure 1A
###   fig1_disturbance.csv    disturbance category by ecoregion and ownership
###   fig1_group_counts.csv   class, analysis group, ecoregion, and for the
###                           forest management groups the silvicultural class.
###                           Figure 1B and every quoted share aggregate from it
###   fig1_class_shares.csv   forest management as a share of forest area, the
###                           classes as shares of forest management, and each
###                           ecoregion's share of statewide forest management
###   figS1_map.csv.gz        modal analysis group per coarse cell, the
###                           Revision 1 map and the reference for check 5
###   figS1_map_mgmt.csv.gz   modal class per coarse cell with T1 to T3 merged
###                           to one forest management class per ownership (MP,
###                           MNP) before the mode is taken. Figure S1
###
### SOURCES
###
###   groups      stage 6a, ca_group_path()
###   ecoregion   stage 3d extract, ca_static_path("ecoregion_l3", lulc). The
###               stage 4b table, ca_covariate_path(), is the fallback. 4b
###               copies the 3d extract into its ecoregion_l3 column unchanged,
###               so the two give identical codes and 4b is not needed here
###   class       stage 5a thinning events, ca_event_path("thin", lulc)
###
### THE SILVICULTURAL CLASS, minor revision 2026-11-14 (R1.1, R1.2)
###
### Figure 1B subdivides forest management (T1 to T3 at stage 6) into
### Thinning, Clearcut, and Other forest management. The class is assigned per
### pixel by ca_thin_event_class() in ca_config.R section 0.7a, the rule
### 9a_did_units.R restratify applied to the matched units. It reads the
### cohort-year treatment_LMH records at the stage 6 winning intensity and
### returns thin, clearcut, other, conflict, or no_record. Stage 6 is not
### changed. The class is added here, for every analysis-eligible forest
### management pixel, because Figure 1B is in area units rather than matched
### units.
###
###   Thinning                  thin
###   Clearcut                  clearcut
###   Other forest management   other and conflict
###   no_record                 must be zero. The check mode fails otherwise
###
### Knight intensity appears in no output. stratum is read from the groups file
### only to supply the winning intensity to ca_thin_event_class().
###
### WHY THE MAP IS A TABLE AND NOT A RASTER
###
### A 30 m classified GeoTIFF of forested California is gigabytes and cannot be
### drawn on a laptop. Coarsened to ca_fig$coarsen_factor, which is 33 cells or
### 990 m, the same map is a few hundred thousand rows carrying a coordinate
### pair and a modal class. The coarse cell is integer arithmetic on pixel_id,
### the terra cell index of the frozen NLCD 2001 grid. Nothing is reprojected.
### figS1_map.csv.gz carries the analysis group. figS1_map_mgmt.csv.gz takes
### the mode after merging T1 to T3 per ownership, so Figure S1 shows forest
### management wherever the three groups together are modal.
###
### THE MODE IS TAKEN ACROSS LAND COVER CLASSES
###
### Each task counts its own class into a sparse coarse cell by group table.
### combine sums the three and takes the modal group per cell.
###
### Usage
###   Rscript 11a_fig1_inputs.R tasks     print the array and exit
###   Rscript 11a_fig1_inputs.R           run one array task, one lulc class
###   Rscript 11a_fig1_inputs.R combine   bind the tasks and write the tables
###   Rscript 11a_fig1_inputs.R check     compare against meta/rev1_backup and
###                                       the stage 9a classes, writes
###                                       meta/fig1_checks.csv
###
###   CA_OVERWRITE=1                      recompute a class that already has
###                                       output

rm(list = ls())

source(file.path(Sys.getenv("HOME"), "ca_config.R"))
source(file.path(Sys.getenv("HOME"), "ca_clean.R"))

ca_require(c("arrow", "dplyr"))

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
})

arrow::set_cpu_count(ca_threads())

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) && args[1] %in% c("tasks", "combine", "check")) {
  args[1]
} else "run"
OVERWRITE <- "overwrite" %in% args || nzchar(Sys.getenv("CA_OVERWRITE"))

CLASSES     <- ca_lulc_labels
FACT        <- ca_fig$coarsen_factor
MGMT_GROUPS <- ca_analysis_groups$group[ca_analysis_groups$arm == "thin"]
FIG_CLASSES <- c("Thinning", "Clearcut", "Other")

part_dir <- function() {
  d <- ca_work("fig", "fig1_parts")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
count_part <- function(lulc) file.path(part_dir(), sprintf("counts_%s.csv", lulc))
map_part   <- function(lulc) file.path(part_dir(), sprintf("map_%s.csv.gz", lulc))
class_part <- function(lulc) file.path(part_dir(), sprintf("class_%s.parquet", lulc))
rev1_meta  <- function(f) ca_meta("rev1_backup", f)

# Figure class of a forest management pixel. ca_thin_class_label names the two
# classes that are strata at stage 10. Everything else that carries a record at
# the winning intensity is other forest management. no_record is kept visible
# so the check can fail on it.
fig1_mgmt_class <- function(thin_class) {
  out <- unname(ca_thin_class_label[thin_class])
  out[thin_class %in% c("other", "conflict")] <- "Other"
  out[thin_class %in% "no_record"] <- "No record"
  out[is.na(thin_class) | !nzchar(thin_class)] <- ""
  out
}

# The ecoregion code per pixel. The 3d extract carries it as value, the 4b
# table as ecoregion_l3. Both are returned under ecoregion_l3.
eco_source <- function(lulc) {
  sp <- ca_static_path("ecoregion_l3", lulc)
  if (file.exists(sp)) {
    return(list(path = sp,
                ds = arrow::open_dataset(sp) |>
                  dplyr::select(pixel_id, ecoregion_l3 = value)))
  }
  cp <- ca_covariate_path(lulc)
  if (file.exists(cp)) {
    return(list(path = cp,
                ds = arrow::open_dataset(cp) |>
                  dplyr::select(pixel_id, ecoregion_l3)))
  }
  stop("No ecoregion source for ", lulc, ". Expected the stage 3d extract\n  ",
       sp, "\nor the stage 4b table\n  ", cp)
}

if (mode == "tasks") {
  cat("array size:", length(CLASSES), "\n")
  for (i in seq_along(CLASSES)) cat(sprintf("  %d  %s\n", i, CLASSES[i]))
  quit(save = "no")
}


# ---------------------------------------------------------------------------
# CLASS SHARES
# ---------------------------------------------------------------------------
# Three measures, each statewide and by ecoregion, for all ownership and for PAs
# and non-PAs separately, on two spatial domains.
#
#   management_of_forest               forest management area / forest area
#   class_of_management                class area / forest management area
#   ecoregion_of_statewide_management  ecoregion forest management area /
#                                      statewide forest management area
#
#   all_ecoregions     every analysis-eligible pixel, including ecoregions the
#                      figure does not draw and pixels with no ecoregion code
#   figure_ecoregions  the six ecoregions of ca_fig$ecoregions, the subset 11b
#                      draws
#
# Forest area is every pixel carrying an analysis group, the same denominator
# as Figure 1A.

class_shares <- function(cnt, cell_area_km2) {

  d <- cnt
  d$ecoregion_l3[!nzchar(d$ecoregion_l3)] <- "none"
  d$mgmt <- d$arm %in% "thin"
  d <- rbind(transform(d, ownership = "All"), d)

  doms <- list(all_ecoregions    = rep(TRUE, nrow(d)),
               figure_ecoregions = d$ecoregion_l3 %in% names(ca_fig$ecoregions))

  out <- do.call(rbind, lapply(names(doms), function(dn) {
    x <- d[doms[[dn]], , drop = FALSE]

    st <- x |> group_by(ownership) |>
      summarise(forest_n = sum(n), mgmt_n = sum(n[mgmt]), .groups = "drop")
    ec <- x |> group_by(ownership, ecoregion_l3) |>
      summarise(forest_n = sum(n), mgmt_n = sum(n[mgmt]), .groups = "drop")
    cs <- x |> filter(mgmt) |> group_by(ownership, mgmt_class) |>
      summarise(k = sum(n), .groups = "drop")
    ce <- x |> filter(mgmt) |> group_by(ownership, ecoregion_l3, mgmt_class) |>
      summarise(k = sum(n), .groups = "drop")

    r <- bind_rows(
      st |> transmute(ownership, scope = "statewide",
                      ecoregion_l3 = "statewide",
                      measure = "management_of_forest",
                      class = "Forest management",
                      value_n = mgmt_n, denom_n = forest_n),
      ec |> transmute(ownership, scope = "ecoregion", ecoregion_l3,
                      measure = "management_of_forest",
                      class = "Forest management",
                      value_n = mgmt_n, denom_n = forest_n),
      cs |> left_join(st, by = "ownership") |>
        transmute(ownership, scope = "statewide", ecoregion_l3 = "statewide",
                  measure = "class_of_management", class = mgmt_class,
                  value_n = k, denom_n = mgmt_n),
      ce |> left_join(ec, by = c("ownership", "ecoregion_l3")) |>
        transmute(ownership, scope = "ecoregion", ecoregion_l3,
                  measure = "class_of_management", class = mgmt_class,
                  value_n = k, denom_n = mgmt_n),
      ec |> left_join(st |> select(ownership, state_n = mgmt_n),
                      by = "ownership") |>
        transmute(ownership, scope = "ecoregion", ecoregion_l3,
                  measure = "ecoregion_of_statewide_management",
                  class = "Forest management",
                  value_n = mgmt_n, denom_n = state_n)
    )
    r$domain <- dn
    r
  }))

  lab <- ca_fig_ecoregion(out$ecoregion_l3)
  lab[out$ecoregion_l3 == "statewide"] <- "Statewide"
  lab[out$ecoregion_l3 == "none"] <- "No ecoregion"
  lab[is.na(lab)] <- paste("EPA L3", out$ecoregion_l3[is.na(lab)])
  out$ecoregion <- lab

  out$value_km2 <- out$value_n * cell_area_km2
  out$denom_km2 <- out$denom_n * cell_area_km2
  out$pct <- ifelse(out$denom_n > 0, 100 * out$value_n / out$denom_n, NA_real_)

  out <- out[order(match(out$domain, names(doms)),
                   match(out$measure, c("management_of_forest",
                                        "class_of_management",
                                        "ecoregion_of_statewide_management")),
                   match(out$ownership, c("All", "P", "N")),
                   out$scope != "statewide", out$ecoregion_l3,
                   match(out$class, c("Forest management", FIG_CLASSES))), ]
  as.data.frame(out[, c("domain", "ownership", "scope", "ecoregion_l3",
                        "ecoregion", "measure", "class", "value_n",
                        "value_km2", "denom_n", "denom_km2", "pct")])
}


# ---------------------------------------------------------------------------
# COMBINE
# ---------------------------------------------------------------------------

if (mode == "combine") {

  cp <- vapply(CLASSES, count_part, character(1))
  mp <- vapply(CLASSES, map_part,   character(1))
  miss <- c(cp[!file.exists(cp)], mp[!file.exists(mp)])
  if (length(miss)) {
    stop("Missing task output:\n  ", paste(miss, collapse = "\n  "),
         "\nRun the array first.")
  }

  # THE COUNT TABLES
  #
  # One row per land cover class, analysis group, ecoregion, and for the forest
  # management groups silvicultural class. Figure 1A, Figure 1B, and the shares
  # are aggregations of this one table.

  cnt <- do.call(rbind, lapply(cp, function(p) {
    utils::read.csv(p, colClasses = c(ecoregion_l3 = "character",
                                      thin_class = "character"),
                    stringsAsFactors = FALSE)
  }))
  if (!"thin_class" %in% names(cnt)) {
    stop("Count parts carry no thin_class. They were written by the ",
         "pre-revision script. Rerun the array with CA_OVERWRITE=1.")
  }
  cnt$ecoregion_l3[is.na(cnt$ecoregion_l3)] <- ""
  cnt$thin_class[is.na(cnt$thin_class)] <- ""

  i <- match(cnt$analysis_group, ca_analysis_groups$group)
  cnt$status   <- ca_analysis_groups$status[i]
  cnt$arm      <- ca_analysis_groups$arm[i]
  cnt$category <- unname(ca_fig$disturbance_labels[cnt$arm])
  cnt$mgmt_class <- fig1_mgmt_class(cnt$thin_class)

  if (any(cnt$arm == "thin" & !nzchar(cnt$thin_class))) {
    stop("Forest management rows with no thin_class. Rerun the array with ",
         "CA_OVERWRITE=1.")
  }
  n_norec <- sum(cnt$n[cnt$thin_class == "no_record"])
  if (n_norec > 0) {
    ca_log("WARNING ", format(n_norec, big.mark = ","),
           " forest management pixels carry no record at the winning ",
           "intensity. The check mode will fail.")
  }

  # Ownership as the manuscript writes it. P is public protected, N is private
  # non-protected.
  cnt$ownership <- ifelse(cnt$status == "P", "P", "N")

  # Area rather than pixel count. One 30 m pixel is 900 m2.
  cell_area_km2 <- prod(readRDS(ca_grid$meta_rds)$resolution) / 1e6

  # Figure 1A and the category table aggregate over thin_class, so they are
  # unchanged from Revision 1.
  comp <- stats::aggregate(n ~ ecoregion_l3 + ownership + lulc, data = cnt,
                           FUN = sum)
  comp$area_km2 <- comp$n * cell_area_km2
  comp$ecoregion <- ca_fig_ecoregion(comp$ecoregion_l3)
  comp <- comp[order(comp$ecoregion_l3, comp$ownership, comp$lulc), ]
  utils::write.csv(comp, ca_meta("fig1_composition.csv"), row.names = FALSE)
  ca_log("Wrote meta/fig1_composition.csv  ", nrow(comp), " rows")

  dist <- stats::aggregate(n ~ ecoregion_l3 + ownership + category, data = cnt,
                           FUN = sum)
  dist$area_km2 <- dist$n * cell_area_km2
  dist$ecoregion <- ca_fig_ecoregion(dist$ecoregion_l3)
  dist <- dist[order(dist$ecoregion_l3, dist$ownership,
                     match(dist$category, ca_fig$disturbance_order)), ]
  utils::write.csv(dist, ca_meta("fig1_disturbance.csv"), row.names = FALSE)
  ca_log("Wrote meta/fig1_disturbance.csv  ", nrow(dist), " rows")

  # The full-detail table. Sorted so a rerun writes the same bytes.
  cnt$area_km2 <- cnt$n * cell_area_km2
  cnt$ecoregion <- ca_fig_ecoregion(cnt$ecoregion_l3)
  cnt <- cnt[order(cnt$lulc, cnt$analysis_group, cnt$ecoregion_l3,
                   cnt$thin_class), ]
  cnt <- cnt[, c("lulc", "analysis_group", "ecoregion_l3", "thin_class",
                 "mgmt_class", "n", "status", "arm", "category", "ownership",
                 "area_km2", "ecoregion")]
  utils::write.csv(cnt, ca_meta("fig1_group_counts.csv"), row.names = FALSE)
  ca_log("Wrote meta/fig1_group_counts.csv  ", nrow(cnt), " rows")

  sh <- class_shares(cnt, cell_area_km2)
  utils::write.csv(sh, ca_meta("fig1_class_shares.csv"), row.names = FALSE)
  ca_log("Wrote meta/fig1_class_shares.csv  ", nrow(sh), " rows")
  print(sh[sh$scope == "statewide" & sh$domain == "all_ecoregions",
           c("ownership", "measure", "class", "value_km2", "pct")],
        row.names = FALSE)

  # THE MAP
  #
  # Sum the three classes on the coarse cell and take the modal group. Ties go
  # to the first group in ca_analysis_groups order, which is deterministic and
  # affects a negligible number of cells at 990 m.

  m <- do.call(rbind, lapply(mp, function(p) {
    utils::read.csv(gzfile(p), stringsAsFactors = FALSE)
  }))
  m <- stats::aggregate(n ~ coarse + grp, data = m, FUN = sum)
  m_all <- m

  m <- m[order(m$coarse, -m$n, m$grp), ]
  m <- m[!duplicated(m$coarse), , drop = FALSE]

  gr <- readRDS(ca_grid$meta_rds)
  xmin <- gr$extent[1]
  ymax <- gr$extent[4]
  xres <- gr$resolution[1]
  yres <- gr$resolution[2]
  ncol_coarse <- as.integer(ceiling(gr$dim[["ncol"]] / FACT))

  crow <- m$coarse %/% ncol_coarse
  ccol <- m$coarse %% ncol_coarse

  out <- data.frame(
    x              = xmin + (ccol + 0.5) * FACT * xres,
    y              = ymax - (crow + 0.5) * FACT * yres,
    analysis_group = ca_analysis_groups$group[m$grp],
    n_pixels       = m$n,
    stringsAsFactors = FALSE)

  i <- match(out$analysis_group, ca_analysis_groups$group)
  out$arm       <- ca_analysis_groups$arm[i]
  out$status    <- ca_analysis_groups$status[i]
  out$stratum   <- ca_analysis_groups$stratum[i]
  out$category  <- unname(ca_fig$disturbance_labels[out$arm])

  p <- ca_meta("figS1_map.csv.gz")
  con <- gzfile(p, "w")
  utils::write.csv(out, con, row.names = FALSE)
  close(con)
  ca_log("Wrote ", p, "  ", format(nrow(out), big.mark = ","),
         " coarse cells at ", FACT * xres, " m, ",
         round(file.info(p)$size / 1e6, 1), " MB")

  # THE MAP WITH FOREST MANAGEMENT COLLAPSED, Figure S1, minor revision
  #
  # Figure S1 shows one forest management class per ownership, MP and MNP. The
  # mode is taken after T1 to T3 are merged, not by relabelling the modal group
  # above, because a cell holding T2NP and T3NP together can be modal forest
  # management while neither group alone is modal. figS1_map.csv.gz keeps the
  # analysis groups and stays comparable with Revision 1. Ties go to the first
  # class in ca_analysis_groups order, with MP and MNP in the place of T1P and
  # T1NP.
  ag <- ca_analysis_groups
  ag$fig_group <- ifelse(ag$arm == "thin", paste0("M", ag$status), ag$group)
  fig_lev <- unique(ag$fig_group)

  mc <- m_all
  mc$fg <- match(ag$fig_group[mc$grp], fig_lev)
  mc <- stats::aggregate(n ~ coarse + fg, data = mc, FUN = sum)
  mc <- mc[order(mc$coarse, -mc$n, mc$fg), ]
  mc <- mc[!duplicated(mc$coarse), , drop = FALSE]
  if (!identical(mc$coarse, m$coarse)) {
    stop("Collapsed map cells do not line up with the group map.")
  }

  outc <- data.frame(
    x         = out$x,
    y         = out$y,
    fig_group = fig_lev[mc$fg],
    n_pixels  = mc$n,
    stringsAsFactors = FALSE)
  i <- match(outc$fig_group, ag$fig_group)
  outc$arm      <- ag$arm[i]
  outc$status   <- ag$status[i]
  outc$category <- unname(ca_fig$disturbance_labels[outc$arm])
  outc$category[outc$arm == "thin"] <- "Forest management"

  relab <- ag$fig_group[match(out$analysis_group, ag$group)]
  n_moved <- sum(relab != outc$fig_group)

  p <- ca_meta("figS1_map_mgmt.csv.gz")
  con <- gzfile(p, "w")
  utils::write.csv(outc, con, row.names = FALSE)
  close(con)
  ca_log("Wrote ", p, "  ", format(nrow(outc), big.mark = ","),
         " coarse cells. Cells whose modal class changes beyond the T1-T3 ",
         "relabel: ", format(n_moved, big.mark = ","))
  print(table(fig_group = factor(outc$fig_group, levels = fig_lev)))

  # The ecoregion polygons Figure 1C draws.
  shp <- tryCatch(ca_find_input("ecoregion", ca_zone_layers$file[
    ca_zone_layers$layer == "ecoregion_l3"]), error = function(e) NA_character_)
  if (!is.na(shp)) {
    ca_log("Figure 1C polygons: ", shp,
           "\n  copy this shapefile and its sidecar files to the laptop")
  }

  ca_stamp("11a_fig1_inputs_combine")
  ca_log("Stage 11a combine complete")
  quit(save = "no")
}


# ---------------------------------------------------------------------------
# CHECK
# ---------------------------------------------------------------------------
# The checks of claude/rev2_fig1b_task.md section 5, against the Revision 1
# copies in meta/rev1_backup and the stage 9a units on /projects. Check 2, the
# stage 5a event counts, runs before stage 6 and is not repeated here.

if (mode == "check") {

  res <- list()
  rec <- function(check, pass, detail) {
    res[[length(res) + 1L]] <<- data.frame(check = check, pass = pass,
                                           detail = detail,
                                           stringsAsFactors = FALSE)
    cat(sprintf("%-52s %s  %s\n", check, if (isTRUE(pass)) "PASS" else "FAIL",
                detail))
  }
  rd <- function(p, cc = c(ecoregion_l3 = "character")) {
    if (!file.exists(p)) stop("Missing: ", p)
    d <- utils::read.csv(p, colClasses = cc, stringsAsFactors = FALSE)
    if ("ecoregion_l3" %in% names(d)) d$ecoregion_l3[is.na(d$ecoregion_l3)] <- ""
    d
  }

  new <- rd(ca_meta("fig1_group_counts.csv"),
            c(ecoregion_l3 = "character", thin_class = "character"))
  old <- rd(rev1_meta("fig1_group_counts.csv"))
  if (!"thin_class" %in% names(new)) {
    stop("meta/fig1_group_counts.csv carries no thin_class. Run combine with ",
         "the revised script first.")
  }
  new$thin_class[is.na(new$thin_class)] <- ""

  # 1. Groups by class, analysis group, and ecoregion, summed over thin_class.
  k <- c("lulc", "analysis_group", "ecoregion_l3")
  a <- stats::aggregate(n ~ lulc + analysis_group + ecoregion_l3, data = new,
                        FUN = sum)
  m1 <- merge(old[, c(k, "n")], a, by = k, all = TRUE,
              suffixes = c("_rev1", "_new"))
  bad <- is.na(m1$n_rev1) | is.na(m1$n_new) | m1$n_rev1 != m1$n_new
  rec("1 groups by class, group, ecoregion vs Rev1", !any(bad),
      sprintf("%d cells, %d differ", nrow(m1), sum(bad)))
  if (any(bad)) print(utils::head(m1[bad, ], 20), row.names = FALSE)

  # 3. Class of the matched treated pixels, 11a against 9a.
  cl <- do.call(rbind, lapply(CLASSES, function(l) {
    p <- class_part(l)
    if (!file.exists(p)) stop("Missing class part: ", p)
    d <- as.data.frame(arrow::read_parquet(p, col_select = c("pixel_id",
                                                             "thin_class")))
    d$lulc <- l
    d
  }))
  for (pr in ca_pairings$pairing[ca_pairings$arm == "thin"]) {
    up <- file.path(ca_paths$archive, "work", "did",
                    basename(ca_did_units_path(pr)))
    u <- as.data.frame(arrow::read_parquet(
      up, col_select = c("pixel_id", "lulc", "treat", "thin_class")))
    u <- u[u$treat == 1L, ]
    u$lulc <- as.character(u$lulc)
    u$thin_class <- as.character(u$thin_class)
    j <- match(paste(u$lulc, u$pixel_id), paste(cl$lulc, cl$pixel_id))
    c11 <- cl$thin_class[j]
    ndiff <- sum(is.na(c11) | u$thin_class != c11)
    print(table(units_9a = u$thin_class, fig1_11a = c11, useNA = "ifany"))
    rec(sprintf("3 %s matched treated, 11a class = 9a class", pr),
        ndiff == 0L,
        sprintf("%d treated, %d not found, %d differ. 9a thin %d, clearcut %d, neither %d",
                nrow(u), sum(is.na(j)), ndiff,
                sum(u$thin_class == "thin"), sum(u$thin_class == "clearcut"),
                sum(!u$thin_class %in% c("thin", "clearcut"))))
  }

  # 4. Thinning + Clearcut + Other = T1 + T2 + T3 in every ecoregion and
  # ownership cell, and no forest management pixel without a class.
  mg <- new[new$arm %in% "thin", ]
  bad_cls <- !mg$thin_class %in% c("thin", "clearcut", "other", "conflict")
  s_all <- stats::aggregate(n ~ ecoregion_l3 + ownership, data = mg, FUN = sum)
  s_fig <- stats::aggregate(n ~ ecoregion_l3 + ownership,
                            data = mg[mg$mgmt_class %in% FIG_CLASSES, ],
                            FUN = sum)
  m4 <- merge(s_all, s_fig, by = c("ecoregion_l3", "ownership"), all.x = TRUE,
              suffixes = c("_mgmt", "_classes"))
  ok4 <- !any(bad_cls) && all(!is.na(m4$n_classes) & m4$n_classes == m4$n_mgmt)
  rec("4 Thinning + Clearcut + Other = T1 + T2 + T3", ok4,
      sprintf("%d cells, %s pixels without a figure class", nrow(m4),
              format(sum(mg$n[bad_cls]), big.mark = ",")))
  print(stats::xtabs(n ~ thin_class + ownership, data = mg))

  # 5. Tables that aggregate over the class are unchanged from Revision 1.
  # Codes, counts, and areas are compared. The ecoregion column is a display
  # label from ca_fig$ecoregions, which was renamed after Revision 1 (code 08,
  # "Southern California Mountains" to "S. California Mountains"). 11b draws
  # its own labels from ca_fig1, so a label difference is reported, not failed.
  for (f in c("fig1_composition.csv", "fig1_disturbance.csv")) {
    x1 <- rd(ca_meta(f))
    x0 <- rd(rev1_meta(f))
    v <- setdiff(intersect(names(x1), names(x0)), "ecoregion")
    ok <- identical(names(x1), names(x0)) && nrow(x1) == nrow(x0) &&
      isTRUE(all.equal(x1[v], x0[v], check.attributes = FALSE))
    lab <- unique(paste(x0$ecoregion, "->", x1$ecoregion)[
      !is.na(x0$ecoregion) & !is.na(x1$ecoregion) & x0$ecoregion != x1$ecoregion])
    rec(paste("5", f, "= Rev1"), ok,
        sprintf("%d rows now, %d in Rev1, codes, counts, areas compared. Label changes: %s",
                nrow(x1), nrow(x0), if (length(lab)) paste(lab, collapse = "; ") else "none"))
  }
  rmap <- function(p) {
    d <- utils::read.csv(gzfile(p), stringsAsFactors = FALSE)
    d <- d[order(d$x, d$y), c("x", "y", "analysis_group", "n_pixels")]
    rownames(d) <- NULL
    d
  }
  x1 <- rmap(ca_meta("figS1_map.csv.gz"))
  x0 <- rmap(rev1_meta("figS1_map.csv.gz"))
  rec("5 figS1_map.csv.gz = Rev1",
      isTRUE(all.equal(x1, x0, check.attributes = FALSE)),
      sprintf("%d cells now, %d in Rev1", nrow(x1), nrow(x0)))

  # The Figure S1 map with forest management merged. Every cell must keep its
  # Revision 1 class, relabelled, or move into MP or MNP. Reported, not a core
  # check, since the merge is new.
  pm <- ca_meta("figS1_map_mgmt.csv.gz")
  if (file.exists(pm)) {
    xc <- utils::read.csv(gzfile(pm), stringsAsFactors = FALSE)
    xc <- xc[order(xc$x, xc$y), ]
    ag <- ca_analysis_groups
    relab <- ifelse(ag$arm == "thin", paste0("M", ag$status),
                    ag$group)[match(x0$analysis_group, ag$group)]
    same_cells <- nrow(xc) == nrow(x0) && isTRUE(all.equal(xc$x, x0$x)) &&
      isTRUE(all.equal(xc$y, x0$y))
    moved <- relab != xc$fig_group
    rec("S1 merged map, cells keep class or move to MP/MNP",
        same_cells && all(xc$fig_group[moved] %in% c("MP", "MNP")),
        sprintf("%d cells, %d move into forest management", nrow(xc),
                sum(moved)))
  }

  # The Revision 1 text values for the ecoregion shares, 35.0, 28.3, and 19.6
  # percent (Text S1, Revision 1 L444-446). Reported per domain, so the
  # denominator the text used is identified rather than assumed.
  sh <- rd(ca_meta("fig1_class_shares.csv"))
  tgt <- c("04" = 35.0, "01" = 28.3, "05" = 19.6)
  e <- sh[sh$measure == "ecoregion_of_statewide_management" &
            sh$ownership == "All" & sh$ecoregion_l3 %in% names(tgt), ]
  for (dn in unique(e$domain)) {
    ee <- e[e$domain == dn, ]
    ee <- ee[match(names(tgt), ee$ecoregion_l3), ]
    p1 <- round(ee$pct, 1)
    rec(sprintf("text Rev1 ecoregion shares 35.0/28.3/19.6, %s", dn),
        isTRUE(all(abs(p1 - tgt) < 1e-9)),
        paste(sprintf("%s %.1f", ee$ecoregion, p1), collapse = ", "))
  }

  # Two Revision 1 Text S1 values drawn from the same tables, PAs at 69.7
  # percent of forest area and undisturbed forest at 69.9 percent. Reported per
  # domain, as a second test of which denominator the text used.
  comp <- rd(ca_meta("fig1_composition.csv"))
  dist <- rd(ca_meta("fig1_disturbance.csv"))
  for (dn in c("all_ecoregions", "figure_ecoregions")) {
    ic <- if (dn == "all_ecoregions") rep(TRUE, nrow(comp)) else
      comp$ecoregion_l3 %in% names(ca_fig$ecoregions)
    id <- if (dn == "all_ecoregions") rep(TRUE, nrow(dist)) else
      dist$ecoregion_l3 %in% names(ca_fig$ecoregions)
    p_pa <- round(100 * sum(comp$n[ic & comp$ownership == "P"]) / sum(comp$n[ic]), 1)
    p_un <- round(100 * sum(dist$n[id & dist$category == "Undisturbed"]) /
                    sum(dist$n[id]), 1)
    rec(sprintf("text Rev1 Text S1 PAs 69.7, undisturbed 69.9, %s", dn),
        isTRUE(p_pa == 69.7 && p_un == 69.9),
        sprintf("PAs %.1f, undisturbed %.1f", p_pa, p_un))
  }

  r <- do.call(rbind, res)
  r$checked <- format(Sys.time(), "%Y-%m-%d %H:%M")
  utils::write.csv(r, ca_meta("fig1_checks.csv"), row.names = FALSE)
  core <- grepl("^[1345] ", r$check)
  cat("\nChecks 1, 3, 4, 5:", if (all(r$pass[core])) "ALL PASS" else "FAILED",
      "\nWrote meta/fig1_checks.csv\n")
  quit(save = "no")
}


# ---------------------------------------------------------------------------
# RUN ONE CLASS
# ---------------------------------------------------------------------------

task <- ca_task_id()
if (is.na(task) || task < 1L || task > length(CLASSES)) {
  stop("Task id must be 1 to ", length(CLASSES), ", got ", task)
}
lulc <- CLASSES[task]

ca_log("Stage 11a, task ", task, ", class ", lulc)

parts <- c(count_part(lulc), map_part(lulc), class_part(lulc))
if (all(file.exists(parts)) && !OVERWRITE) {
  ca_log("Present, not overwritten. Set CA_OVERWRITE=1 to recompute.")
  quit(save = "no")
}

gp <- ca_group_path(lulc)
tp <- ca_event_path("thin", lulc)
for (p in c(gp, tp)) {
  if (!file.exists(p)) stop("Missing input: ", p)
}
eco <- eco_source(lulc)
ca_log("  ecoregion source: ", eco$path)


# ---------------------------------------------------------------------------
# 1. SILVICULTURAL CLASS OF EVERY FOREST MANAGEMENT PIXEL
# ---------------------------------------------------------------------------
# The same join 9a restratify makes for the matched units. Records at the
# cohort year with record_class treatment_LMH, joined on pixel and year, then
# ca_thin_event_class() per pixel with the stage 6 intensity. A pixel with no
# such record comes through the left join with NA records and returns
# no_record.

m <- arrow::open_dataset(gp) |>
  dplyr::filter(analysis_group %in% MGMT_GROUPS) |>
  dplyr::select(pixel_id, analysis_group, cohort_year, stratum) |>
  dplyr::collect() |>
  as.data.frame()
for (v in names(m)) if (is.factor(m[[v]])) m[[v]] <- as.character(m[[v]])
m$pixel_id    <- as.integer(m$pixel_id)
m$cohort_year <- as.integer(m$cohort_year)
m$intensity   <- sub(" intensity$", "", m$stratum)
ids <- m$pixel_id
ca_log("  forest management pixels ", format(length(ids), big.mark = ","))

ev <- arrow::open_dataset(tp) |>
  dplyr::filter(record_class == "treatment_LMH", pixel_id %in% ids) |>
  dplyr::select(pixel_id, event_year, key_value, class_value) |>
  dplyr::collect() |>
  as.data.frame()
ev$pixel_id   <- as.integer(ev$pixel_id)
ev$event_year <- as.integer(ev$event_year)
ca_log("  treatment_LMH records on those pixels ",
       format(nrow(ev), big.mark = ","))

cls <- m |>
  dplyr::select(pixel_id, cohort_year, intensity) |>
  dplyr::left_join(ev, by = c("pixel_id", "cohort_year" = "event_year"),
                   relationship = "one-to-many") |>
  dplyr::group_by(pixel_id) |>
  dplyr::summarise(thin_class = ca_thin_event_class(
    key_value, class_value, dplyr::first(intensity)), .groups = "drop")
m$thin_class <- cls$thin_class[match(m$pixel_id, cls$pixel_id)]
rm(ev, cls); ca_gc("after class")

z <- eco$ds |>
  dplyr::filter(pixel_id %in% ids) |>
  dplyr::collect() |>
  as.data.frame()
m$ecoregion_l3 <- as.character(z$ecoregion_l3[match(m$pixel_id, z$pixel_id)])
m$ecoregion_l3[is.na(m$ecoregion_l3)] <- ""
rm(z)

print(table(group = m$analysis_group, class = m$thin_class, useNA = "ifany"))

arrow::write_parquet(
  arrow::as_arrow_table(m[, c("pixel_id", "analysis_group", "cohort_year",
                              "thin_class", "ecoregion_l3")]),
  class_part(lulc), compression = ca_io$compression)
ca_log("  wrote ", basename(class_part(lulc)))

cnt_m <- m |>
  dplyr::count(analysis_group, ecoregion_l3, thin_class) |>
  as.data.frame()
rm(m, ids); ca_gc("after management counts")


# ---------------------------------------------------------------------------
# 2. EVERY OTHER GROUP BY ECOREGION
# ---------------------------------------------------------------------------
# The join is pushed into Arrow. analysis_group is NA on every pixel the
# exclusion ledger removed, and those pixels are not on the map and not in the
# bars. Filtering before the join is what keeps this inside memory on the
# evergreen class.

ca_log("  counting the other groups by ecoregion")

cnt_o <- arrow::open_dataset(gp) |>
  dplyr::select(pixel_id, analysis_group) |>
  dplyr::filter(!is.na(analysis_group), !(analysis_group %in% MGMT_GROUPS)) |>
  dplyr::left_join(eco$ds, by = "pixel_id") |>
  dplyr::count(analysis_group, ecoregion_l3) |>
  dplyr::collect() |>
  as.data.frame()
cnt_o$ecoregion_l3 <- as.character(cnt_o$ecoregion_l3)
cnt_o$ecoregion_l3[is.na(cnt_o$ecoregion_l3)] <- ""
cnt_o$thin_class <- ""

cols <- c("analysis_group", "ecoregion_l3", "thin_class", "n")
cnt <- rbind(cnt_o[, cols], cnt_m[, cols])
cnt$lulc <- lulc
cnt <- cnt[, c("lulc", cols)]

utils::write.csv(cnt, count_part(lulc), row.names = FALSE)
ca_log("  wrote ", basename(count_part(lulc)), "  ", nrow(cnt), " rows, ",
       format(sum(cnt$n), big.mark = ","), " pixels")

ca_gc("after counts")


# ---------------------------------------------------------------------------
# 3. THE COARSE MAP
# ---------------------------------------------------------------------------
# pixel_id is the terra cell index of the frozen NLCD 2001 grid, so the row and
# column are integer division and remainder on it and the coarse cell is the
# same operation again at the coarsening factor.

ca_log("  building the coarse map")

d <- arrow::open_dataset(gp) |>
  dplyr::select(pixel_id, analysis_group) |>
  dplyr::filter(!is.na(analysis_group)) |>
  dplyr::collect() |>
  as.data.frame()

ncol_full   <- ca_grid_ncol()
ncol_coarse <- as.integer(ceiling(ncol_full / FACT))

pid  <- as.numeric(d$pixel_id) - 1
row  <- pid %/% ncol_full
col  <- pid %% ncol_full
rm(pid)

coarse <- as.integer((row %/% FACT) * ncol_coarse + (col %/% FACT))
rm(row, col)

grp <- match(as.character(d$analysis_group), ca_analysis_groups$group)
if (anyNA(grp)) {
  stop("Group codes not declared in ca_analysis_groups: ",
       paste(unique(as.character(d$analysis_group)[is.na(grp)]),
             collapse = ", "))
}
rm(d); ca_gc("after coarse index")

# A sparse tally. key stays inside integer range because the coarse grid is
# roughly 1,200 by 1,000 cells at a factor of 33 and there are sixteen groups.
NG  <- nrow(ca_analysis_groups)
key <- coarse * NG + grp
rm(coarse, grp)

cnt_vec <- tabulate(key, nbins = max(key))
rm(key); ca_gc("after tabulate")

nz <- which(cnt_vec > 0L)
mapd <- data.frame(
  coarse = (nz - 1L) %/% NG,
  grp    = ((nz - 1L) %% NG) + 1L,
  n      = cnt_vec[nz],
  stringsAsFactors = FALSE)
rm(cnt_vec, nz)

p <- map_part(lulc)
con <- gzfile(p, "w")
utils::write.csv(mapd, con, row.names = FALSE)
close(con)
ca_log("  wrote ", basename(p), "  ",
       format(nrow(mapd), big.mark = ","), " cell by group rows")

ca_stamp(sprintf("11a_fig1_inputs_%s", lulc))
ca_log("Stage 11a task ", task, " complete, class ", lulc)
