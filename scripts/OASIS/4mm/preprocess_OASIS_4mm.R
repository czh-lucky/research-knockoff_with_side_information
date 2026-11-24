library(oro.nifti)
library(readxl)

source("utils/downsample_4mm.R")

# 项目目录
project_dir <- file.path(
  Sys.getenv("HOME"),
  "projects",
  "knockoff_with_side_information"
)

raw_dir <- file.path(
  project_dir,
  "data",
  "original_data",
  "OASIS-1"
)

xlsx_file <- file.path(
  project_dir,
  "data",
  "oasis_cross-sectional-5708aa0a98d82080.xlsx"
)

out_dir <- file.path(
  project_dir,
  "data",
  "processed_data_OASIS_4mm"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 参数
z <- 90
min_valid <- 8

# 读取 metadata
metadata_all <- as.data.frame(
  read_excel(xlsx_file, sheet = "oasis_cross-sectional")
)

meta_cols <- c(
  "ID", "M/F", "Hand", "Age",
  "Educ", "SES", "MMSE", "CDR",
  "eTIV", "nWBV", "ASF"
)

# 只保留 MR1
metadata_all <- metadata_all[
  grepl("_MR1$", metadata_all$ID),
  meta_cols,
  drop = FALSE
]

# 查找 MRI 文件
hdr_files <- list.files(
  raw_dir,
  pattern = "_MR1_mpr_n._anon_111_t88_masked_gfc\\.hdr$",
  recursive = TRUE,
  full.names = TRUE
)

# 提取 ID
ids <- sub(
  "_mpr_n._anon_111_t88_masked_gfc\\.hdr$",
  "",
  basename(hdr_files)
)

# 按 ID 排序
ord <- order(ids)
hdr_files <- hdr_files[ord]
ids <- ids[ord]

####################################
## Exclude incomplete subject
####################################

keep <- ids != "OAS1_0121_MR1"

hdr_files <- hdr_files[keep]
ids <- ids[keep]

# 按 ID 对齐 metadata
idx <- match(ids, metadata_all$ID)

stopifnot(!anyNA(idx))

metadata <- metadata_all[idx, , drop = FALSE]

cat("Number of subjects:", length(ids), "\n")

# Down Sample
n <- length(hdr_files)

subjects <- vector("list", n)

for (i in seq_len(n)) {
  
  cat("Processing:", ids[i], "(", i, "/", n, ")\n")
  
  # 读取 MRI
  img <- readANALYZE(
    tools::file_path_sans_ext(hdr_files[i])
  )
  
  # 提取 axial z = 90
  slice <- img[, , z, 1]
  
  slice <- matrix(
    as.numeric(slice),
    nrow = dim(img)[1],
    ncol = dim(img)[2]
  )
  
  # 4mm x 4mm 降采样
  ds <- downsample_2d_4mm(
    slice,
    min_valid = min_valid
  )
  
  # 保存当前受试者
  subjects[[i]] <- list(
    ID = ids[i],
    metadata = metadata[i, , drop = FALSE],
    image_4mm = ds$image,
    mask_4mm = ds$mask,
    coverage = ds$coverage
  )
  
  rm(img, slice, ds)
}

# 使用 ID 作为 list 的名称
names(subjects) <- ids


# Common Mask
common_mask <- Reduce(
  function(a, b) a & b,
  lapply(subjects, function(s) s$mask_4mm)
)

# 共同有效 voxel 数量
p <- sum(common_mask)

cat("Number of common voxels:", p, "\n")

pos <- which(common_mask, arr.ind = TRUE)

coords <- data.frame(
  coord_X = 4*pos[, 1] - 2,
  coord_Y = 4*pos[, 2] - 2
)

head(coords)
dim(coords)

for (i in seq_len(n)) {
  
  subjects[[i]]$values <-
    as.numeric(subjects[[i]]$image_4mm[common_mask])
}

result <- list(
  
  # 所有受试者
  subjects = subjects,
  
  # 共同 mask
  common_mask = common_mask,
  
  # 空间坐标
  coords = coords,
  
  # 参数记录
  parameters = list(
    z = z,
    resolution = 4,
    min_valid = min_valid
  )
)

write.csv(
  coords,
  file.path(out_dir, "OASIS_z90_415_4mm_coords.csv"),
  row.names = FALSE
)

# Construction Matrix X
# 受试者数量
n <- length(result$subjects)

# 特征数量
p <- nrow(result$coords)

# 将每个人的 values 按行拼接
X <- do.call(
  rbind,
  lapply(result$subjects, function(s) s$values)
)

# 添加行列名称
rownames(X) <- names(result$subjects)
colnames(X) <- paste0("V", seq_len(p))

metadata <- do.call(
  rbind,
  lapply(result$subjects, function(s) s$metadata)
)

rownames(metadata) <- NULL

result$X <- X
result$metadata <- metadata

stopifnot(
  nrow(X) == length(ids),
  ncol(X) == sum(common_mask),
  nrow(metadata) == nrow(X),
  all(is.finite(X)),
  identical(rownames(X), ids),
  !("OAS1_0121_MR1" %in% ids)
)

stopifnot(n == 415)

saveRDS(
  result,
  file.path(out_dir, "OASIS_MR1_z90_415_4mm.rds")
)

# 保存 X
saveRDS(
  X,
  file.path(out_dir, "OASIS_X_415_4mm.rds")
)

# 保存 metadata
saveRDS(
  metadata,
  file.path(out_dir, "OASIS_metadata_415_4mm.rds")
)

# 保存 coords
write.csv(
  result$coords,
  file.path(out_dir, "OASIS_coords_415_4mm.csv"),
  row.names = FALSE
)

cat("Finished processing OASIS 4mm data.\n")
cat("Dimensions of X:", dim(X), "\n")