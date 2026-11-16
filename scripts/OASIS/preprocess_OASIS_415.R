
# ==================================================
# 1. Directories and load original result
# ==================================================

project_dir <- "/home2/zehang/projects/knockoff_with_side_information"

out_dir <- file.path(
  project_dir,
  "data",
  "processed_data_OASIS"
)

# Read the original 416-subject result
result <- readRDS(
  file.path(out_dir, "OASIS_MR1_z90_2mm.rds")
)


# ==================================================
# 2. Exclude abnormal subject
# ==================================================

exclude_ids <- c("OAS1_0121_MR1")

# Get subject IDs
ids <- vapply(
  result$subjects,
  function(s) s$ID,
  character(1)
)

# Check excluded IDs
stopifnot(all(exclude_ids %in% ids))

# Keep the remaining subjects
keep <- !(ids %in% exclude_ids)

subjects <- result$subjects[keep]
ids <- ids[keep]

names(subjects) <- ids

cat("Excluded subjects:", exclude_ids, "\n")
cat("Remaining subjects:", length(subjects), "\n")


# ==================================================
# 3. Reconstruct common mask
# ==================================================

masks <- lapply(
  subjects,
  function(s) s$mask_2mm
)

common_mask <- Reduce(
  function(a, b) a & b,
  masks
)

# Check individual mask sizes
mask_counts <- vapply(
  subjects,
  function(s) sum(s$mask_2mm),
  numeric(1)
)

print(table(mask_counts))

# Check whether all individual masks are identical
all_masks_identical <- all(vapply(
  masks,
  function(m) identical(m, masks[[1]]),
  logical(1)
))

cat("All masks identical:", all_masks_identical, "\n")

# Final number of common voxels
p <- sum(common_mask)

cat("Final p:", p, "\n")


# ==================================================
# 4. Generate coordinates
# ==================================================

pos <- which(
  common_mask,
  arr.ind = TRUE
)

coords <- data.frame(
  coord_X = pos[, 1],
  coord_Y = pos[, 2]
)


# ==================================================
# 5. Extract values for each subject
# ==================================================

for (i in seq_along(subjects)) {
  
  subjects[[i]]$values <- as.numeric(
    subjects[[i]]$image_2mm[common_mask]
  )
}


# ==================================================
# 6. Construct X matrix
# ==================================================

X <- do.call(
  rbind,
  lapply(subjects, function(s) s$values)
)

rownames(X) <- ids
colnames(X) <- paste0("V", seq_len(p))


# ==================================================
# 7. Extract metadata
# ==================================================

metadata <- do.call(
  rbind,
  lapply(subjects, function(s) s$metadata)
)

rownames(metadata) <- NULL


# ==================================================
# 8. Check results
# ==================================================

stopifnot(nrow(X) == length(subjects))
stopifnot(ncol(X) == nrow(coords))
stopifnot(
  length(id_X) == length(id_meta),
  all(id_X == id_meta)
)
stopifnot(sum(is.na(X)) == 0)

cat("\n===== Final dataset =====\n")
cat("Number of subjects:", nrow(X), "\n")
cat("Number of features:", ncol(X), "\n")
cat("Metadata dimensions:", dim(metadata), "\n")
cat("Coordinates dimensions:", dim(coords), "\n")


# ==================================================
# 9. Save results
# ==================================================

result_415 <- list(
  subjects = subjects,
  common_mask = common_mask,
  coords = coords,
  metadata = metadata,
  excluded_ids = exclude_ids,
  parameters = result$parameters
)

saveRDS(
  result_415,
  file.path(out_dir, "OASIS_MR1_z90_2mm_415.rds")
)

saveRDS(
  X,
  file.path(out_dir, "OASIS_X_415.rds")
)

saveRDS(
  metadata,
  file.path(out_dir, "OASIS_metadata_415.rds")
)

write.csv(
  coords,
  file.path(out_dir, "OASIS_coords_415.csv"),
  row.names = FALSE
)

cat("\nAll files saved successfully!\n")
