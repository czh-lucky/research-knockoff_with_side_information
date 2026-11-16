
#!/usr/bin/env Rscript

# ==================================================
# 1. Read existing results
# ==================================================

settingName <- "./results/vanilla_knockoff_OASIS/amp25_n250_B10"

summary_results <- read.csv(
  file.path(settingName, "FDR_power_summary.csv")
)

# Four location groups
location_groups <- list(
  Location_1 = c(1, 2, 3),
  Location_2 = c(4, 5, 6),
  Location_3 = c(7, 8, 9),
  Location_4 = c(10, 11, 12)
)

location_labels <- c(
  Location_1 = "Center (50, 40)",
  Location_2 = "Center (31, 74)",
  Location_3 = "Center (46, 85)",
  Location_4 = "Centers (35,45) & (65,55)"
)

# One color for each location
location_colors <- c(
  Location_1 = "steelblue4",
  Location_2 = "firebrick3",
  Location_3 = "darkgreen",
  Location_4 = "purple4"
)

# Three different curve styles for radii 4, 5, 6
line_types <- c(1, 2, 3)
point_types <- c(16, 17, 15)

radius_labels <- c(
  "Radius = 4",
  "Radius = 5",
  "Radius = 6"
)


# ==================================================
# 2. Plot function
# ==================================================

plot_location <- function(
    location,
    run_ids,
    yvar,
    ylab,
    ymax,
    diagonal = FALSE) {
  
  color <- location_colors[location]
  
  filename <- file.path(
    settingName,
    paste0(yvar, "_", location, ".png")
  )
  
  png(
    filename,
    width = 1200,
    height = 900,
    res = 150
  )
  
  par(mar = c(5, 5, 4, 2))
  
  plot(
    NA,
    xlim = range(summary_results$alpha),
    ylim = c(0, ymax),
    xlab = "Target FDR level (q)",
    ylab = ylab,
    main = paste(
      ylab,
      "-",
      location_labels[location]
    ),
    cex.lab = 1.2,
    cex.main = 1.2
  )
  
  # Reference line for FDR
  if (diagonal) {
    abline(
      a = 0,
      b = 1,
      lty = 2,
      col = "gray50"
    )
  }
  
  # Three curves: radius 4, 5, 6
  for (j in seq_along(run_ids)) {
    
    d <- summary_results[
      summary_results$run_id == run_ids[j],
    ]
    
    d <- d[order(d$alpha), ]
    
    lines(
      d$alpha,
      d[[yvar]],
      col = color,
      lty = line_types[j],
      lwd = 2
    )
    
    points(
      d$alpha,
      d[[yvar]],
      col = color,
      pch = point_types[j],
      cex = 0.7
    )
  }
  
  legend(
    "topleft",
    legend = radius_labels,
    col = rep(color, 3),
    lty = line_types,
    pch = point_types,
    lwd = 2,
    cex = 1,
    bg = "white"
  )
  
  dev.off()
  
  cat("Saved:", filename, "\n")
}


# ==================================================
# 3. Generate four FDR and four Power plots
# ==================================================

for (location in names(location_groups)) {
  
  run_ids <- location_groups[[location]]
  
  # FDR
  plot_location(
    location = location,
    run_ids = run_ids,
    yvar = "FDR",
    ylab = "Empirical FDR",
    ymax = 0.4,
    diagonal = TRUE
  )
  
  # Power
  plot_location(
    location = location,
    run_ids = run_ids,
    yvar = "Power",
    ylab = "Empirical Power",
    ymax = 0.3,
    diagonal = FALSE
  )
}

cat("\nAll plots generated!\n")
