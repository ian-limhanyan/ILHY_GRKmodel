
# Toward a Genetically-Informed Resistance Kernel (GRK) for Predicting Invasive Invertebrate Spread

#### GRK framework - test simulations ####

# ==============================================================================
#  Genetic Resistant Kernel (GRK) — Simulation Framework
#  
#  Demonstrates the integrative GRK approach against three alternatives:
#    1. Naive Euclidean Gaussian kernel (ignores landscape)
#    2. Expert-opinion Resistant Kernel (arbitrary bandwidth)
#    3. IBD / FST-based kernel (sigma derived from regression slope)
#    4. GRK — empirical sigma_PO from close-kin + optimized cost distance
#
#  Produces five publication-ready figures:
#    Fig 1 — Resistance surface
#    Fig 2 — Accumulated cost distance
#    Fig 3 — GRK probability density map
#    Fig 4 — Side-by-side four-kernel comparison panel
#    Fig 5 — Dispersal probability along an east-west transect
#
#  Dependencies: terra, gdistance, raster, sp, ggplot2, patchwork,
#                viridis, dplyr, tidyr, scales
# ==============================================================================


# ------------------------------------------------------------------------------
# 0.  Package setup
# ------------------------------------------------------------------------------

setwd("C:/Users/22685670/OneDrive - Curtin/PhD-Ian-Lim/analysis/model/GRK")

required <- c("terra", "gdistance", "raster", "sp",
              "ggplot2", "patchwork", "viridis",
              "dplyr", "tidyr", "scales")

new_pkgs <- required[!required %in% installed.packages()[, "Package"]]
if (length(new_pkgs)) install.packages(new_pkgs, dependencies = TRUE)
invisible(lapply(required, library, character.only = TRUE))

set.seed(2024)


# ==============================================================================
# 1.  SIMULATION PARAMETERS
#     All tunable values live here — change these to explore different scenarios
# ==============================================================================

GRID        <- 100      # landscape dimensions (GRID x GRID cells)
SOURCE_X    <- 25       # source population — x coordinate (longitude)
SOURCE_Y    <- 50       # source population — y coordinate (latitude)

# ── True (data-generating) dispersal parameter ──────────────────────────────
SIGMA_TRUE  <- 12       # parent-offspring axial SD (landscape units)

# ── Expert-opinion bandwidth (intentionally misspecified) ────────────────────
SIGMA_EXPERT <- 25      # overestimates dispersal by ~2x

# ── IBD simulation ───────────────────────────────────────────────────────────
N_IBD_PAIRS  <- 200     # number of simulated pairwise samples
N_EFFECTIVE  <- 500     # effective population size (for IBD slope formula)
IBD_NOISE    <- 0.012   # residual scatter around IBD regression line

# ── Resistance surface features ──────────────────────────────────────────────
BARRIER_X     <- 50     # x-position of central barrier (vertical band)
BARRIER_HALF  <- 6      # half-width in cells
BARRIER_COST  <- 25     # resistance inside barrier (e.g., highway)
GAP_Y         <- 50     # y-centre of corridor gap through barrier
GAP_HALF      <- 10     # half-width of gap
GAP_COST      <- 3      # reduced (but non-zero) resistance in gap
PATCH_CX      <- 75     # secondary resistance patch — centre x
PATCH_CY      <- 72     # secondary resistance patch — centre y
PATCH_R       <- 12     # patch radius (cells)
PATCH_COST    <- 8      # resistance inside patch (e.g., urban area)


# ==============================================================================
# 2.  BUILD SYNTHETIC RESISTANCE SURFACE
# ==============================================================================

build_resistance <- function() {
  r <- matrix(1, nrow = GRID, ncol = GRID)
  
  # Central vertical barrier (road / river)
  barrier_cols <- seq(BARRIER_X - BARRIER_HALF, BARRIER_X + BARRIER_HALF)
  r[, barrier_cols] <- BARRIER_COST
  
  # Corridor gap through barrier
  gap_rows <- seq(GAP_Y - GAP_HALF, GAP_Y + GAP_HALF)
  r[gap_rows, barrier_cols] <- GAP_COST
  
  # Secondary resistance patch (circular — e.g., urban area)
  for (i in seq_len(GRID)) {
    for (j in seq_len(GRID)) {
      if (sqrt((i - PATCH_CY)^2 + (j - PATCH_CX)^2) < PATCH_R) {
        r[i, j] <- PATCH_COST
      }
    }
  }
  return(r)
}

resist_mat <- build_resistance()


# ==============================================================================
# 3.  CLOSE-KIN DISPERSAL ESTIMATION — σ_PO
#
#     Implements the KINDISPERSE decomposition:
#       σ_PO = (1 / √2) × √(σ²_1C − σ²_FS)
#
#     Under the close-kin additive variance model:
#       σ²_FS  = 2 × σ²_PO   (two parent-offspring dispersal events)
#       σ²_1C  = 4 × σ²_PO   (four parent-offspring events across cousins)
# ==============================================================================

simulate_kindisperse <- function(sigma_true, noise_sd = 5) {
  
  sigma2 <- sigma_true^2
  
  # Theoretical kinship variances
  var_FS_true <- 2 * sigma2
  var_1C_true <- 4 * sigma2
  
  # Add realistic genomic sampling noise
  var_FS_obs <- var_FS_true + rnorm(1, mean = 0, sd = noise_sd)
  var_1C_obs <- var_1C_true + rnorm(1, mean = 0, sd = noise_sd * 1.5)
  
  # Enforce the biological constraint: σ²_1C must exceed σ²_FS
  var_1C_obs <- max(var_1C_obs, var_FS_obs + 1)
  
  # KINDISPERSE formula
  sigma_PO_est <- (1 / sqrt(2)) * sqrt(var_1C_obs - var_FS_obs)
  
  list(
    sigma_PO  = sigma_PO_est,
    var_FS    = var_FS_obs,
    var_1C    = var_1C_obs,
    delta_var = var_1C_obs - var_FS_obs,
    bias      = sigma_PO_est - sigma_true
  )
}

kin  <- simulate_kindisperse(SIGMA_TRUE)
SIGMA_PO <- kin$sigma_PO

message("\n── Close-kin dispersal estimation (KINDISPERSE) ──────────────────────")
message(sprintf("  True σ_PO          : %.3f",  SIGMA_TRUE))
message(sprintf("  Estimated σ_PO     : %.3f",  SIGMA_PO))
message(sprintf("  σ²_FS (observed)   : %.3f",  kin$var_FS))
message(sprintf("  σ²_1C (observed)   : %.3f",  kin$var_1C))
message(sprintf("  Δσ²  (PO variance) : %.3f",  kin$delta_var))
message(sprintf("  Estimation bias    : %+.3f", kin$bias))


# ==============================================================================
# 4.  COMPUTE ACCUMULATED COST DISTANCE  (gdistance / Dijkstra)
#
#     Transition conductance = 1 / mean(resistance) for each cell pair.
#     8-directional movement with geographic correction for diagonals.
# ==============================================================================

compute_cost_distance <- function(resist_matrix, src_x, src_y) {
  
  # Convert matrix to RasterLayer (gdistance input)
  r_raster <- raster::raster(
    resist_matrix,
    xmn = 0, xmx = GRID,
    ymn = 0, ymx = GRID
  )
  
  # Transition object: conductance = 1 / mean resistance of adjacent pair
  tr <- gdistance::transition(
    r_raster,
    transitionFunction = function(x) 1 / mean(x),
    directions = 8
  )
  tr <- gdistance::geoCorrection(tr, type = "c")  # diagonal distance correction
  
  # Source point (x = longitude, y = latitude)
  src <- sp::SpatialPoints(cbind(src_x, src_y))
  
  # Accumulated least-cost distance surface from source
  cost_raster <- gdistance::accCost(tr, src)
  cost_mat    <- raster::as.matrix(cost_raster)
  
  list(cost_mat = cost_mat, transition = tr)
}

cd       <- compute_cost_distance(resist_mat, SOURCE_X, SOURCE_Y)
cost_mat <- cd$cost_mat

# Euclidean distance matrix from same source (for naive kernel)
euclid_mat <- outer(
  seq_len(GRID), seq_len(GRID),
  FUN = function(row, col) sqrt((row - SOURCE_Y)^2 + (col - SOURCE_X)^2)
)


# ==============================================================================
# 5.  IBD / FST-BASED SIGMA ESTIMATION
#
#     Simulates pairwise genetic differentiation under isolation-by-distance:
#       F_ST / (1 − F_ST) ≈ a + b × log(r)
#
#     The slope b is theoretically linked to dispersal:
#       b = 1 / (4 × N_e × π × σ²)
#
#     Solving for σ: σ_IBD = √( 1 / (4 × N_e × π × b̂) )
#
#     Note: This estimate reflects historical, multi-generational gene flow
#     and carries a known temporal lag — a key limitation compared to close-kin.
# ==============================================================================

simulate_IBD_sigma <- function(sigma_true, n_pairs = N_IBD_PAIRS,
                               Ne = N_EFFECTIVE, noise = IBD_NOISE) {
  
  geo_dist <- runif(n_pairs, min = 5, max = 80)
  
  b_true  <- 1 / (4 * Ne * pi * sigma_true^2)
  a_true  <- 0.02   # baseline genetic differentiation
  
  # FST/(1-FST) with realistic scatter
  fst_lin <- pmax(a_true + b_true * log(geo_dist) + rnorm(n_pairs, 0, noise), 0)
  
  # Fit IBD regression
  ibd_mod <- lm(fst_lin ~ log(geo_dist))
  b_est   <- coef(ibd_mod)["log(geo_dist)"]
  
  # Recover sigma from estimated slope
  sigma_IBD <- sqrt(1 / (4 * Ne * pi * abs(b_est)))
  
  list(
    sigma_IBD = as.numeric(sigma_IBD),
    b_true    = b_true,
    b_est     = as.numeric(b_est),
    geo_dist  = geo_dist,
    fst_lin   = fst_lin,
    model     = ibd_mod
  )
}

ibd       <- simulate_IBD_sigma(SIGMA_TRUE)
SIGMA_IBD <- ibd$sigma_IBD

message("\n── IBD / FST-based dispersal estimation ──────────────────────────────")
message(sprintf("  True σ              : %.3f", SIGMA_TRUE))
message(sprintf("  IBD-estimated σ     : %.3f", SIGMA_IBD))
message(sprintf("  True slope b        : %.6f", ibd$b_true))
message(sprintf("  Estimated slope b̂  : %.6f", ibd$b_est))


# ==============================================================================
# 6.  COMPUTE ALL FOUR DISPERSAL KERNELS
#
#     Core kernel formula (Gaussian):
#       ρ ∝ exp( −D² / (2σ²) )   where D is either Euclidean or cost distance
#
#     Kernels are normalised to [0, 1] for visual comparability.
# ==============================================================================

gaussian_kernel <- function(dist_mat, sigma) {
  rho <- exp(-dist_mat^2 / (2 * sigma^2))
  rho / max(rho, na.rm = TRUE)
}

# 1. Naive Euclidean — correct sigma, wrong distance metric
kernel_euclidean <- gaussian_kernel(euclid_mat, SIGMA_PO)

# 2. Expert-opinion RK — cost distance, but overestimated bandwidth
kernel_expert <- gaussian_kernel(cost_mat, SIGMA_EXPERT)

# 3. IBD-based — cost distance, sigma recovered from FST regression
kernel_IBD <- gaussian_kernel(cost_mat, SIGMA_IBD)

# 4. GRK — cost distance + empirical sigma_PO from close-kin
kernel_GRK <- gaussian_kernel(cost_mat, SIGMA_PO)

message("\n── Kernel bandwidths (σ) used ────────────────────────────────────────")
message(sprintf("  Euclidean kernel    : σ = %.2f  (true σ_PO, Euclidean dist)", SIGMA_PO))
message(sprintf("  Expert-opinion RK   : σ = %.2f  (assumed, overestimated)",    SIGMA_EXPERT))
message(sprintf("  IBD/FST-based       : σ = %.2f  (recovered from IBD slope)",  SIGMA_IBD))
message(sprintf("  GRK                 : σ = %.2f  (close-kin σ_PO, cost dist)", SIGMA_PO))


# ==============================================================================
# 7.  PREPARE DATA FRAMES FOR GGPLOT
# ==============================================================================

mat_to_df <- function(mat, value_col) {
  expand.grid(x = seq_len(GRID), y = seq_len(GRID)) |>
    mutate(!!value_col := as.vector(t(mat)))
}

df_resist  <- mat_to_df(resist_mat,       "resistance")
df_cost    <- mat_to_df(cost_mat,         "cost_dist")

# All four kernels in a single long data frame for faceting
MODEL_LEVELS <- c(
  "Euclidean kernel\n(ignores landscape)",
  "Expert-opinion RK\n(overestimated \u03c3)",
  "IBD/FST-based\n(\u03c3 from regression)",
  "GRK\n(\u03c3\u209a\u2092 from close-kin)"
)

df_kernels <- bind_rows(
  mat_to_df(kernel_euclidean, "density") |> mutate(model = MODEL_LEVELS[1]),
  mat_to_df(kernel_expert,    "density") |> mutate(model = MODEL_LEVELS[2]),
  mat_to_df(kernel_IBD,       "density") |> mutate(model = MODEL_LEVELS[3]),
  mat_to_df(kernel_GRK,       "density") |> mutate(model = MODEL_LEVELS[4])
) |>
  mutate(model = factor(model, levels = MODEL_LEVELS))


# ==============================================================================
# 8.  SHARED THEME & COLOUR CONSTANTS
# ==============================================================================

theme_grk <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(size = base_size + 1, face = "bold",
                                      hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle    = element_text(size = base_size - 1, hjust = 0.5,
                                      color = "grey45", margin = margin(b = 8)),
      axis.title       = element_text(size = base_size - 1),
      axis.text        = element_text(size = base_size - 2, color = "grey40"),
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 2),
      legend.key.size  = unit(0.5, "cm"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.3, color = "grey92"),
      strip.text       = element_text(size = base_size - 1, face = "bold"),
      plot.caption     = element_text(size = 7, color = "grey55", hjust = 0,
                                      margin = margin(t = 8))
    )
}

# Heatmap colour ramp (dark purple → red → cream)
HEAT_COLS <- c("#0d0221", "#3b1453", "#c84b31", "#ecb390", "#fef9c7")

# Source point annotation
SRC_DF <- data.frame(x = SOURCE_X, y = SOURCE_Y)

# Sigma annotation data frame for comparison panel
sigma_labels <- data.frame(
  model = factor(MODEL_LEVELS, levels = MODEL_LEVELS),
  label = c(
    sprintf("\u03c3 = %.1f (true)\nEuclidean dist.",        SIGMA_PO),
    sprintf("\u03c3 = %.1f (assumed)\nCost dist.",          SIGMA_EXPERT),
    sprintf("\u03c3 = %.1f (IBD est.)\nCost dist.",         round(SIGMA_IBD, 1)),
    sprintf("\u03c3\u209a\u2092 = %.1f (close-kin)\nCost dist.", round(SIGMA_PO, 1))
  ),
  x = 92, y = 8
)


# ==============================================================================
# 9.  FIGURE 1 — Resistance Surface
# ==============================================================================

fig1 <- ggplot(df_resist, aes(x = x, y = y, fill = resistance)) +
  geom_raster() +
  geom_point(data = SRC_DF, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1.2) +
  annotate("text", x = SOURCE_X + 5, y = SOURCE_Y + 5,
           label = "Source", size = 3, colour = "white", fontface = "bold") +
  annotate("text", x = BARRIER_X, y = 82,
           label = "Barrier", size = 3, colour = "white", angle = 90,
           fontface = "italic") +
  annotate("text", x = BARRIER_X, y = GAP_Y,
           label = "Corridor gap", size = 2.8, colour = "white", angle = 90) +
  annotate("text", x = PATCH_CX, y = PATCH_CY,
           label = "Patch", size = 2.8, colour = "white") +
  scale_fill_viridis_c(option = "plasma", direction = -1,
                       name = "Resistance\n(cost units)") +
  coord_fixed(expand = FALSE) +
  labs(
    title    = "A.  Optimized resistance surface",
    subtitle = "Landscape friction to movement (barrier, corridor gap, secondary patch)",
    x        = "Longitude (landscape units)",
    y        = "Latitude (landscape units)"
  ) +
  theme_grk()


# ==============================================================================
# 10.  FIGURE 2 — Accumulated Cost Distance
# ==============================================================================

fig2 <- ggplot(df_cost, aes(x = x, y = y, fill = cost_dist)) +
  geom_raster() +
  geom_point(data = SRC_DF, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1.2) +
  scale_fill_viridis_c(option = "viridis",
                       name = "Accumulated\ncost",
                       labels = scales::comma_format(accuracy = 1)) +
  coord_fixed(expand = FALSE) +
  labs(
    title    = "B.  Accumulated cost distance",
    subtitle = expression(paste("Least-cost path distance  ", italic(R[i %->% j]),
                                "  radiating from source")),
    x        = "Longitude (landscape units)",
    y        = "Latitude (landscape units)"
  ) +
  theme_grk()


# ==============================================================================
# 11.  FIGURE 3 — GRK Probability Density Map
# ==============================================================================

fig3 <- ggplot(
  mat_to_df(kernel_GRK, "density"),
  aes(x = x, y = y, fill = density)
) +
  geom_raster() +
  geom_point(data = SRC_DF, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1.2) +
  scale_fill_gradientn(
    colours = HEAT_COLS,
    name    = expression(rho ~ "(rel.)"),
    limits  = c(0, 1),
    breaks  = seq(0, 1, 0.25),
    labels  = scales::number_format(accuracy = 0.01)
  ) +
  coord_fixed(expand = FALSE) +
  labs(
    title    = "C.  Genetic Resistant Kernel — probability density",
    subtitle = bquote(rho[i %->% j] ~ " \u221d " ~
                        exp(- italic(R)[i %->% j]^2 /
                              (2 * sigma[PO]^2)) ~ 
                        " ,  " ~ sigma[PO] ~ "=" ~ .(round(SIGMA_PO, 1))),
    x        = "Longitude (landscape units)",
    y        = "Latitude (landscape units)"
  ) +
  theme_grk()


# ==============================================================================
# 12.  FIGURE 4 — Side-by-side Four-Kernel Comparison Panel
# ==============================================================================

# Replicate source point across all four facets
src_facets <- tidyr::crossing(SRC_DF, data.frame(model = MODEL_LEVELS)) |>
  mutate(model = factor(model, levels = MODEL_LEVELS))

fig4 <- ggplot(df_kernels, aes(x = x, y = y, fill = density)) +
  geom_raster() +
  geom_point(data = src_facets, aes(x = x, y = y),
             inherit.aes = FALSE, shape = 23, size = 2.2,
             fill = "white", colour = "black", stroke = 0.8) +
  geom_text(data = sigma_labels, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, size = 2.3, colour = "white",
            hjust = 1, vjust = 0, lineheight = 1.1) +
  scale_fill_gradientn(
    colours = HEAT_COLS,
    name    = expression(rho),
    limits  = c(0, 1),
    breaks  = seq(0, 1, 0.5)
  ) +
  facet_wrap(~ model, nrow = 1) +
  coord_fixed(expand = FALSE) +
  labs(
    title    = "D.  Four-model comparison of effective dispersal probability",
    subtitle = "White diamond = source population  |  Colour = relative dispersal probability \u03c1",
    x        = "Longitude (landscape units)",
    y        = "Latitude (landscape units)",
    caption  = paste0(
      "Models differ in distance metric (Euclidean vs. cost) and bandwidth \u03c3",
      " (assumed vs. IBD-derived vs. close-kin \u03c3\u209a\u2092)."
    )
  ) +
  theme_grk() +
  theme(legend.position = "right")


# ==============================================================================
# 13.  FIGURE 5 — Transect: Dispersal Probability along East-West Slice
# ==============================================================================

extract_transect <- function(mat, model_name) {
  # Row in matrix corresponding to SOURCE_Y (rows index from top in R matrices)
  row_idx <- GRID - SOURCE_Y + 1
  data.frame(
    x     = seq_len(GRID),
    rho   = mat[row_idx, ],
    model = model_name
  )
}

TRANSECT_LEVELS <- c(
  "Euclidean kernel",
  "Expert-opinion RK",
  "IBD/FST-based",
  "GRK (\u03c3\u209a\u2092 close-kin)"
)

df_transect <- bind_rows(
  extract_transect(kernel_euclidean, TRANSECT_LEVELS[1]),
  extract_transect(kernel_expert,    TRANSECT_LEVELS[2]),
  extract_transect(kernel_IBD,       TRANSECT_LEVELS[3]),
  extract_transect(kernel_GRK,       TRANSECT_LEVELS[4])
) |>
  mutate(model = factor(model, levels = TRANSECT_LEVELS))

BARRIER_LEFT  <- BARRIER_X - BARRIER_HALF
BARRIER_RIGHT <- BARRIER_X + BARRIER_HALF

fig5 <- ggplot(df_transect, aes(x = x, y = rho, colour = model, linetype = model)) +
  # Barrier shading
  annotate("rect",
           xmin = BARRIER_LEFT, xmax = BARRIER_RIGHT,
           ymin = -Inf, ymax = Inf, alpha = 0.09, fill = "#c0392b") +
  annotate("text", x = BARRIER_X, y = 0.96,
           label = "Barrier\n(+ gap at y=50)", size = 2.8,
           colour = "#c0392b", hjust = 0.5, lineheight = 1) +
  # Source line
  geom_vline(xintercept = SOURCE_X, colour = "grey50",
             linetype = "dotted", linewidth = 0.5) +
  annotate("text", x = SOURCE_X + 1.5, y = 0.96,
           label = "Source", size = 2.8, colour = "grey45", hjust = 0) +
  # Kernel lines
  geom_line(linewidth = 0.95, alpha = 0.9) +
  scale_colour_manual(
    name   = "Model",
    values = c(
      "Euclidean kernel"          = "#4e9af1",
      "Expert-opinion RK"         = "#f4a261",
      "IBD/FST-based"             = "#57cc99",
      "GRK (\u03c3\u209a\u2092 close-kin)" = "#e63946"
    )
  ) +
  scale_linetype_manual(
    name   = "Model",
    values = c(
      "Euclidean kernel"          = "dashed",
      "Expert-opinion RK"         = "dotdash",
      "IBD/FST-based"             = "longdash",
      "GRK (\u03c3\u209a\u2092 close-kin)" = "solid"
    )
  ) +
  scale_x_continuous(breaks = seq(0, GRID, 20),
                     expand = expansion(mult = 0.01)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     labels = scales::number_format(accuracy = 0.1),
                     expand = expansion(mult = 0.01)) +
  labs(
    title    = "E.  Dispersal probability along east\u2013west transect",
    subtitle = bquote("Horizontal slice at y = " ~ .(SOURCE_Y) ~
                        " through source population"),
    x        = "Longitude (landscape units)",
    y        = expression("Relative dispersal probability (" * rho * ")"),
    caption  = paste0(
      "Key comparison: the GRK (red) shows how dispersal channels through the corridor gap. ",
      "The Euclidean kernel (blue) ignores the barrier entirely. ",
      "The expert-opinion RK (orange) overestimates how far dispersal extends beyond the gap."
    )
  ) +
  theme_grk() +
  theme(
    legend.position  = c(0.88, 0.70),
    legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
    legend.key.size  = unit(0.55, "cm")
  )


# ==============================================================================
# 14.  COMBINED SUMMARY FIGURE (all five panels)
# ==============================================================================

fig_summary <- (fig1 | fig2 | fig3) /
  fig4 /
  fig5 +
  plot_annotation(
    title   = "Genetic Resistant Kernel (GRK): simulation framework",
    caption = paste0(
      "Simulation: ", GRID, "\u00d7", GRID, " grid | ",
      "source = (", SOURCE_X, ", ", SOURCE_Y, ") | ",
      "\u03c3_true = ", SIGMA_TRUE, " | ",
      "\u03c3\u209a\u2092 (close-kin) = ", round(SIGMA_PO, 2), " | ",
      "\u03c3_IBD = ", round(SIGMA_IBD, 2), " | ",
      "\u03c3_expert = ", SIGMA_EXPERT
    ),
    theme = theme_grk(base_size = 12) +
      theme(
        plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.caption = element_text(size = 7.5, colour = "grey50", hjust = 0)
      )
  ) +
  plot_layout(heights = c(1, 0.9, 0.8))


# ==============================================================================
# 15.  SAVE ALL FIGURES
# ==============================================================================

save_fig <- function(p, filename, width, height, dpi = 300) {
  ggsave(filename, plot = p, width = width, height = height,
         dpi = dpi, bg = "white")
  message(sprintf("  Saved  \u2192  %s", filename))
}

message("\n── Saving figures ────────────────────────────────────────────────────")
save_fig(fig1,        "fig1_resistance_surface.png",  width =  7,  height = 6)
save_fig(fig2,        "fig2_cost_distance.png",        width =  7,  height = 6)
save_fig(fig3,        "fig3_GRK_density.png",          width =  7,  height = 6)
save_fig(fig4,        "fig4_kernel_comparison.png",    width = 16,  height = 5)
save_fig(fig5,        "fig5_transect.png",             width = 10,  height = 5.5)
save_fig(fig_summary, "fig_GRK_full_summary.png",      width = 16,  height = 18)

message("\n── Final parameter summary ────────────────────────────────────────────")
message(sprintf("  \u03c3_true               : %.3f   (data-generating value)", SIGMA_TRUE))
message(sprintf("  \u03c3\u209a\u2092 (close-kin)      : %.3f   (KINDISPERSE estimate)", SIGMA_PO))
message(sprintf("  \u03c3_IBD               : %.3f   (recovered from IBD slope)", SIGMA_IBD))
message(sprintf("  \u03c3_expert            : %.3f   (assumed, overestimated)", SIGMA_EXPERT))
message(sprintf("  Close-kin bias       : %+.3f  (%.1f%%)",
                kin$bias, 100 * kin$bias / SIGMA_TRUE))
message(sprintf("  IBD bias             : %+.3f  (%.1f%%)",
                SIGMA_IBD - SIGMA_TRUE, 100 * (SIGMA_IBD - SIGMA_TRUE) / SIGMA_TRUE))
message("\nDone.")



