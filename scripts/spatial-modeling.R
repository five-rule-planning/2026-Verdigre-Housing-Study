## ---------------------------
##
## Script name: spatial-modeling.R
##
## Purpose of script: This script computes spatial linear models for use in Housing Study Analysis.
##
## Author: Jordan Duffin Wong
##
## Date Created: 2026-06-18
##
## Copyright (c) Jordan Duffin Wong, 2026
## Email: jordan@fiveruleplanning.com
##
## ---------------------------
##
## Notes: Made with R 4.5.1
##
## ---------------------------
##### LIBRARIES #####
library(fixest)
library(spdep)
library(spatialreg)
library(sf)
library(tidyverse)

##### CUSTOM FUNCTIONS #####
# Creating a NOT IN operator
`%notin%` <- function(x, y) !(x %in% y)

##### Loading Shapfiles #####
knox_parcels <- read_sf(
  dsn = "data/shapefiles/shp-parcel-inventory/shp-parcel-inventory.shp"
) %>%
  rename(
    "Parcel_ID" = "Prcl_ID",
    "superboundary" = "sprbndr",
    "floodplain" = "flodpln",
    "condition" = "conditn",
    "size_log_meters" = "sz_lg_m",
    "assessed_value_log" = "assss__"
  ) %>%
  filter(type == "Residential")

##### Generate Network #####
# knox_parcels_nb_q <- poly2nb(knox_parcels)
# knox_parcels_lw_q <- nb2listw(knox_parcels_nb_q, style = "W", zero.policy = TRUE)
knox_parcels_centroids <- st_centroid(knox_parcels)
knox_parcels_nb <- knox_parcels_centroids %>%
  knearneigh(k = 10) %>%
  knn2nb()
knox_parcels_lw_k_nearest <- nb2listw(knox_parcels_nb)

##### Modeling #####
### Naive Model: Value ~ floodplain
formula_naive_01 <- formula(exp(assessed_value_log) ~ floodplain)
naive_model_01 <- feols(fml = formula_naive_01, data = knox_parcels)
summary(naive_model_01)

naive_sem_01 <- spautolm(
  formula = formula_naive_01,
  data = knox_parcels,
  listw = knox_parcels_lw_k_nearest,
  family = "SAR"
)
summary(naive_sem_01)
save(naive_sem_01, file = "models/naive_sem_01.Rda")


### Naive Model 2: Value ~ floodplain | age
formula_naive_02 <- formula(
  exp(assessed_value_log) ~ floodplain +
    as.factor(decade) +
    floodplain * as.factor(decade) |
    as.factor(superboundary)
)
naive_model_02 <- feols(fml = formula_naive_02, data = knox_parcels)
summary(naive_model_02)

naive_sem_02 <- spautolm(
  formula = formula_naive_02,
  data = knox_parcels,
  listw = knox_parcels_lw_k_nearest,
  family = "SAR"
)

dict <- c(
  "exp(assessed_value_log)" = "Property Value",
  # "floodplain1" = "Floodplain",
  "as.factor(decade)1920 - 1939" = "1920 - 1939 (No Floodplain)",
  "as.factor(decade)1940 - 1959" = "1940 - 1959 (No Floodplain)",
  "as.factor(decade)1960 - 1979" = "1960 - 1979 (No Floodplain)",
  "as.factor(decade)1980 - 1999" = "1980 - 1999 (No Floodplain)",
  "as.factor(decade)2000 or later" = "2000 or later (No Floodplain)",
  "as.factor(decade)Before 1900" = "Before 1900 (No Floodplain)",
  "floodplain1:as.factor(decade)Before 1900" = "Before 1900 (Floodplain)",
  "floodplain1:as.factor(decade)1920 - 1939" = "1920 - 1939 (Floodplain)",
  "floodplain1:as.factor(decade)1940 - 1959" = "1940 - 1959 (Floodplain)",
  "floodplain1:as.factor(decade)1960 - 1979" = "1960 - 1979 (Floodplain)",
  "floodplain1:as.factor(decade)1980 - 1999" = "1980 - 1999 (Floodplain)",
  "floodplain1:as.factor(decade)2000 or later" = "2000 or later (Floodplain)"
)

order <- c(
  "1920 - 1939 (No Floodplain)",
  "1920 - 1939 (Floodplain)",

  "1940 - 1959 (No Floodplain)",
  "1960 - 1979 (No Floodplain)",
  "1980 - 1999 (No Floodplain)",
  "2000 or later (No Floodplain)",
  "1940 - 1949 (Floodplain)",
  "1960 - 1979 (Floodplain)",
  "1980 - 1999 (Floodplain)",
  "2000 or later (Floodplain)"
)

setFixest_coefplot(dict = dict)

coefplot(
  naive_model_02,
  vcov = "cluster",
  # order = keep,
  drop = c("floodplain1", "Before 1900"),
  order = c(
    "1920 - 1939",
    "1940 - 1959",
    "1960 - 1979",
    "1980 - 1999",
    "2000 or later"
  )
)

##### Garbage Can Models: Value ~ floodplain | everything
formula_gc <- formula(
  exp(assessed_value_log) ~ floodplain +
    as.factor(decade) +
    (floodplain * as.factor(decade)) +
    as.factor(condition) +
    size_log_meters |
    as.factor(superboundary)
)

gc_model_fe <- feols(fml = formula_gc, data = knox_parcels)
summary(gc_model_fe)

# png(
#   filename = "figures/floodplain_models/floodplain_model.png",
#   width = 1440,
#   height = 576
# )

coefplot(
  gc_model_fe,
  vcov = "cluster",
  # order = keep,
  drop = c("floodplain1", "Before 1900", "condition", "size_log_meters"),
  order = c(
    "1920 - 1939",
    "1940 - 1959",
    "1960 - 1979",
    "1980 - 1999",
    "2000 or later"
  ),
  main = "Effect of Floodplain on Residential Property Values",
  value.lab = "Average Residential Property Value"
)

# dev.off()

gc_model_sem <- spautolm(
  formula = formula_gc,
  data = knox_parcels,
  listw = knox_parcels_lw_k_nearest,
  family = "SAR"
)
summary(gc_model_sem)
