#!/usr/bin/env Rscript
# ============================================================
# Cache curatedOvarianData dataset object to RDS
#
# Purpose:
#   Load a dataset object from the curatedOvarianData package by
#   object name (e.g., "GSE26712_eset") and save a standardized
#   cached representation (RDS) for downstream pipeline steps.
#
# Inputs (command-line arguments):
#   1) config_path  : path to config.yml
#   2) dataset_name : key under config$datasets[[dataset_name]]
#   3) out_rds      : output .rds path to write
#
# Required config fields (config.yml datasets[[dataset_name]]):
#   - curatedod_object : name of curatedOvarianData object to load
#                        (e.g., "GSE26712_eset")
#   - source_id        : optional; if the loaded object is a
#                        platform-keyed list, select this element
#
# Outputs:
#   - out_rds : RDS containing either:
#       (i)   an ExpressionSet, or
#       (ii)  an expr/meta list (if already in cached form), or
#       (iii) a platform-keyed list containing ExpressionSets
# ============================================================

suppressPackageStartupMessages({
  library(yaml)
  library(Biobase)
  library(curatedOvarianData)
})

# ------------------------------------------------------------
# Parse arguments + config
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript cache_curatedod_object.R <config.yml> <dataset_name> <out_rds>")
}

config_path  <- args[1]
dataset_name <- args[2]
out_rds      <- args[3]

if (!file.exists(config_path)) {
  stop("[ERROR] config.yml not found: ", config_path)
}

cfg <- yaml::read_yaml(config_path)
ds  <- cfg$datasets[[dataset_name]]
if (is.null(ds)) {
  stop("[ERROR] Dataset not found in config.yml under datasets[['", dataset_name, "']].")
}

obj_name <- ds$curatedod_object
if (is.null(obj_name) || is.na(obj_name) || obj_name == "") {
  stop("[ERROR] config.yml datasets[['", dataset_name,
       "']] must include curatedod_object (e.g. 'GSE26712_eset').")
}

source_id <- ds$source_id

message("[INFO] [curatedOD] dataset_name      = ", dataset_name)
message("[INFO] [curatedOD] curatedod_object  = ", obj_name)
message("[INFO] [curatedOD] source_id         = ", ifelse(is.null(source_id), "(none)", source_id))
message("[INFO] [curatedOD] out_rds           = ", out_rds)

# ------------------------------------------------------------
# Load object from curatedOvarianData by name
# ------------------------------------------------------------
message("[LOAD] Loading curatedOvarianData object: ", obj_name)

# `data(list=...)` loads the object into the specified environment
data(list = obj_name, package = "curatedOvarianData", envir = environment())

if (!exists(obj_name, envir = environment())) {
  stop("[ERROR] curatedOvarianData object not found after loading: ", obj_name)
}

obj <- get(obj_name, envir = environment())

# ------------------------------------------------------------
# Select platform element if curatedOD object is a multi-platform list
# (e.g., TCGA or GEO datasets with multiple array platforms)
# ------------------------------------------------------------
# Some curatedOD datasets load as platform-keyed lists rather than a
# single ExpressionSet. In those cases, select the platform specified
# by `source_id` so downstream steps always receive one ExpressionSet.

if (is.list(obj) && !is.null(names(obj)) && !is.null(source_id) && source_id %in% names(obj)) {
  message("[INFO] Selecting platform element: ", source_id)
  obj <- obj[[source_id]]
} else if (is.list(obj) && !is.null(names(obj)) && !is.null(source_id) && !(source_id %in% names(obj))) {
  message("[WARN] source_id provided but not found in object names: ", source_id)
  message("[WARN] Available names: ", paste(names(obj), collapse = ", "))
}

# ------------------------------------------------------------
# Standardize + save cached representation
# ------------------------------------------------------------
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)

if (inherits(obj, "ExpressionSet")) {
  saveRDS(obj, out_rds)
  message("[SAVE] Saved ExpressionSet → ", out_rds)

} else if (is.list(obj) && !is.null(names(obj)) && all(c("expr", "meta") %in% names(obj))) {
  # Already in expr/meta cache style
  saveRDS(obj, out_rds)
  message("[SAVE] Saved expr/meta list → ", out_rds)

} else if (is.list(obj)) {
  # If list contains ExpressionSets, keep as-is (downstream loader can handle)
  has_eset <- any(vapply(obj, function(x) inherits(x, "ExpressionSet"), logical(1)))

  if (has_eset) {
    saveRDS(obj, out_rds)
    message("[SAVE] Saved platform-keyed list (contains ExpressionSets) → ", out_rds)
  } else {
    stop("[ERROR] Loaded object is a list but contains no ExpressionSet elements: ", obj_name)
  }

} else {
  stop("[ERROR] Unsupported curatedOD object type for ", obj_name, ": ", paste(class(obj), collapse = "/"))
}

message("[OK] Done.")
