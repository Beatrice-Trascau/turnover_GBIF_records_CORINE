##----------------------------------------------------------------------------##
# PAPER 2: CORINE LAND COVER CHANGES AND TURNOVER OF GBIF BIODIVERSITY RECORDS
# 1.3_CORINE_exploration
# This script contains code which explores land cover transitions for the 
# 15km x 15km resolution
##----------------------------------------------------------------------------##

# 1. LOAD DATA -----------------------------------------------------------------

# Source libraries
library(here)
source(here("scripts", "0_setup.R"))

# Forest -> TWS
forest_tws_15km <- rast(here("data", "derived_data", 
                             "clc_status_15km_forest_tws.tif"))

# TWS -> Forest
tws_forest_15km <- rast(here("data", "derived_data", 
                             "clc_status_15km_tws_forest.tif"))

# All -> Urban
all_urban_15km <- rast(here("data", "derived_data", 
                            "clc_status_15km_all_urban_combined.tif"))

# Load Norway shapefile
norway <- vect(here("data", "derived_data", "reprojected_norway_shapefile",
                    "norway_corine_projection.shp"))

# 2. EXTRACT SUMMARY TABLES ----------------------------------------------------

## 2.1. Summary of the number of pixels in each layer --------------------------

# Frequency table for Forest -> TWS
forest_tws_freq <- freq(forest_tws_15km) |>
  mutate(transition = "Forest to TWS",
         layer_name = names(forest_tws_15km)[layer])
    
# Frequency table for TWS -> Forest
tws_forest_freq <- freq(tws_forest_15km) |>
  mutate(transition = "TWS to Forest",
         layer_name = names(tws_forest_15km)[layer])

# Frequency table for all to urban 
all_urban_freq <- freq(all_urban_15km) |>
  mutate(transition = "All to Urban", 
         layer_name = names(all_urban_15km)[layer])

# Combine all frequencies in a single dataframe
summary_15km  <- rbind(forest_tws_freq, tws_forest_freq, all_urban_freq)

# Clean up the dataframe 
summary_15km_clean <- summary_15km |>
  rename(small_pixel_number = value) |>
  mutate(area = small_pixel_number * 0.01,
         resolution = "15km") 

# Get summary table
summary_15km_table <- summary_15km_clean |>
  kable(col.names = c("layer", "small_pixel_number", "count", 
                      "transition", "layer_name", "area", "resolution")) |>
  kable_styling(bootstrap_options = c("striped", "hover"))

# Print summary
print(summary_15km_table)

## 2.2. % of 15km cells containing each target transition ----------------------

# Use a helper function to count cells with >=1 transition pixel and then the %
pct_cells_with_transition <- function(layer) {
  v <- na.omit(as.numeric(terra::values(layer)))   # cells with data (within Norway)
  tibble::tibble(n_cells  = length(v),
                 n_with   = sum(v > 0),
                 pct_with = 100 * sum(v > 0) / length(v))
}

# List of the transition layers
transition_layers <- list("Forest to TWS" = forest_tws_15km[[c(3, 7, 11)]],
                          "TWS to Forest" = tws_forest_15km[[c(3, 7, 11)]],
                          "All to Urban"  = all_urban_15km[[grep("all_to_urban", names(all_urban_15km))]])

# Use period labels in chronological order
periods <- c("2000-2006", "2006-2012", "2012-2018")

# Create an occupancy table with one row per transitions and period
occupancy_rows <- list()

for (trans in names(transition_layers)) {
  rstack <- transition_layers[[trans]]
  for (i in seq_len(3)) {
    occupancy_rows[[paste(trans, i)]] <- pct_cells_with_transition(rstack[[i]]) |>
      mutate(transition = trans, period = periods[i], .before = 1)
  }
}

# Combine everything
cell_occupancy <- bind_rows(occupancy_rows)

# Print the table
print(cell_occupancy)

## 2.2. Wide summary: per period + mean across periods -------------------------

# % of cells with the transition in each period, plus the mean of the three
# period percentages
occupancy_summary <- cell_occupancy |>
  select(transition, period, pct_with) |>
  pivot_wider(names_from = period, values_from = pct_with) |>
  mutate(`Mean (2000-2018)` = rowMeans(across(all_of(periods)))) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# Inspect the summary table
print(occupancy_summary)

# Save summary table to file
write.csv(occupancy_summary,
          here("figures", "SupplementaryTable_cell_occupancy_by_transition.csv"),
          row.names = FALSE)

# 3. MAP CHANGES ---------------------------------------------------------------

## 3.1. Convert rasters to df for plotting -------------------------------------

# Define the list of rasters to be converted
raster_list <- list("forest_tws_3" = forest_tws_15km[[3]],   # Forest -> TWS 2000-2006
                    "forest_tws_7" = forest_tws_15km[[7]],   # Forest -> TWS 2006-2012
                    "forest_tws_11" = forest_tws_15km[[11]], # Forest -> TWS 2012-2018
                    "tws_forest_3" = tws_forest_15km[[3]],   # TWS -> Forest 2000-2006
                    "tws_forest_7" = tws_forest_15km[[7]],   # TWS -> Forest 2006-2012
                    "tws_forest_11" = tws_forest_15km[[11]], # TWS -> Forest 2012-2018
                    "all_urban_2" = all_urban_15km[[2]],     # All -> Urban 2000-2006
                    "all_urban_5" = all_urban_15km[[5]],     # All -> Urban 2006-2012
                    "all_urban_8" = all_urban_15km[[8]])      # All -> Urban 2012-2018

# Define list to store dfs
raster_dfs <- list()

# Loop through rasters and create dfs
for (name in names(raster_list)){
  # Convert raster to df
  df <- as.data.frame(raster_list[[name]], xy = TRUE)
  
  # Rename third column to "value"
  names(df)[3] <- "value"
  
  # Set 0 values to NA for better map visualisation
  df$value[df$value == 0] <- NA
  
  # Calculate % relative to total possible pixels in 15km cells = 150 * 150 = 22 500
  df$percent <- (df$value / 22500) * 100
  
  # Store dfs in the list created earlier
  raster_dfs[[name]] <- df
}

# Find global min and max for unified legend scale
all_percent_values <- unlist(lapply(raster_dfs, function(df) df$percent))
min_percent <- min(all_percent_values, na.rm = TRUE)
max_percent <- max(all_percent_values, na.rm = TRUE)

# Round values up and down to 2 decimal places
min_percent_rounded <- ceiling(min_percent * 100) / 100 
max_percent_rounded <- ceiling(max_percent * 100) / 100  # Round up

# Create common scale for all plots
common_fill_scale <- scale_fill_viridis_c(option = "virdis",
                                         name = "% of grid cell\narea changed",
                                         limits = c(min_percent_rounded,
                                                    max_percent_rounded),
                                         breaks = seq(min_percent_rounded, 
                                                      max_percent_rounded, 
                                                      length.out = 5),
                                         labels = function(x) sprintf("%.2f%%", x),
                                         na.value = "white",
                                         guide = guide_colorbar(direction = "vertical",
                                                                barheight = unit(10, "lines"),
                                                                barwidth = unit(1, "lines"),
                                                                title.position = "top",
                                                                title.hjust = 0.5,
                                                                frame.colour = "black",
                                                                ticks.colour = "black"))

  
## 3.2. F -> TWS panels --------------------------------------------------------

# F -> TWS 2000-2006
p1 <- ggplot() +
  geom_tile(data = raster_dfs[["forest_tws_3"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14)) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         pad_y = unit(0.8, "cm"), 
                         style = north_arrow_fancy_orienteering) +
  annotation_scale(location = "br", width_hint = 0.35, text_cex = 1.2)

# F -> TWS 2006-2012
p2 <- ggplot() +
  geom_tile(data = raster_dfs[["forest_tws_7"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

# F -> TWS 2012-2018
p3 <- ggplot() +
  geom_tile(data = raster_dfs[["forest_tws_11"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

## 3.3. TWS -> F panels --------------------------------------------------------

# TWS -> F 2000-2006
p4 <- ggplot() +
  geom_tile(data = raster_dfs[["tws_forest_3"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

# TWS -> F 2006-2012
p5 <- ggplot() +
  geom_tile(data = raster_dfs[["tws_forest_7"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

# TWS -> F 2012-2018
p6 <- ggplot() +
  geom_tile(data = raster_dfs[["tws_forest_11"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

## 3.4. All -> Artifical Surfaces panels ---------------------------------------

# All -> AF 2000-2006
p7 <- ggplot() +
  geom_tile(data = raster_dfs[["all_urban_2"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

# All -> AF 2006-2012
p8 <- ggplot() +
  geom_tile(data = raster_dfs[["all_urban_5"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

# All -> AF 2012-2018
p9 <- ggplot() +
  geom_tile(data = raster_dfs[["all_urban_8"]], 
            aes(x = x, y = y, fill = percent)) +
  common_fill_scale +
  guides(fill = "none") +
  geom_sf(data = st_as_sf(norway), fill = NA, color = "black", linewidth = 0.2) +
  coord_sf() +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

## 3.5. Combine plots into single figure ---------------------------------------

# Swapping to patchwork
library(patchwork)

# Add panel tags (a-i) directly to each panel
p1 <- p1 + labs(tag = "a)") + theme(plot.tag = element_text(face = "bold", size = 16))
p2 <- p2 + labs(tag = "b)") + theme(plot.tag = element_text(face = "bold", size = 16))
p3 <- p3 + labs(tag = "c)") + theme(plot.tag = element_text(face = "bold", size = 16))
p4 <- p4 + labs(tag = "d)") + theme(plot.tag = element_text(face = "bold", size = 16))
p5 <- p5 + labs(tag = "e)") + theme(plot.tag = element_text(face = "bold", size = 16))
p6 <- p6 + labs(tag = "f)") + theme(plot.tag = element_text(face = "bold", size = 16))
p7 <- p7 + labs(tag = "g)") + theme(plot.tag = element_text(face = "bold", size = 16))
p8 <- p8 + labs(tag = "h)") + theme(plot.tag = element_text(face = "bold", size = 16))
p9 <- p9 + labs(tag = "i)") + theme(plot.tag = element_text(face = "bold", size = 16))

# Define the layout: 
design <- "
#ABC
DEFG
HIJK
LMNO
"

# Create helper function for the column headers with hortizontal text
make_col_header <- function(label, face = "bold", size = 7) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, fontface = face, size = size, hjust = 0.5) +
    xlim(-1, 1) +
    ylim(-1, 1) +
    coord_cartesian(clip = "off") +
    theme_void()
}

# Create helper function for the row headers wtih text at 90 degrees over two lines
make_row_header <- function(label, face = "bold", size = 7) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, fontface = face, size = size, 
             hjust = 0.5, vjust = 0.5, angle = 90) +
    xlim(-1, 1) +
    ylim(-1, 1) +
    theme_void()
}

# Make the column headers
col_2000_2006 <- make_col_header("2000\u20132006")
col_2006_2012 <- make_col_header("2006\u20132012")
col_2012_2018 <- make_col_header("2012\u20132018")

# Make the row headers
row_forest_tws <- make_row_header("Forest \u2192 Transitional\nWoodland Shrub (TWS)")
row_tws_forest <- make_row_header("Transitional Woodland\nShrub (TWS) \u2192 Forest")
row_all_urban  <- make_row_header("All Other Classes \u2192\nArtificial Structures")

# Combine everything into a single figure
final_map <- wrap_plots(col_2000_2006, col_2006_2012, col_2012_2018,
                        row_forest_tws, p1, p2, p3,
                        row_tws_forest, p4, p5, p6,
                        row_all_urban,  p7, p8, p9,
                        design = design,
                        widths = c(0.18, 1, 1, 1),
                        heights = c(0.12, 1, 1, 1))

# Check that it looks ok
final_map

# Save figure to file
ggsave(filename = here("figures", "Figure1_landcover_transitions_15km.png"),
       plot = final_map, width = 17, height = 17, dpi = 600)

ggsave(filename = here("figures", "Figure1_landcover_transitions_15km.pdf"),
       plot = final_map, width = 17, height = 17, dpi = 600)

# 4. EXPLORATORY FIGURES -------------------------------------------------------

# Calculate total area affected by each transition type per time period
transition_summary <- summary_15km_clean |>
  group_by(transition, layer_name) |>
  summarize(
    total_area_km2 = sum(area),
    .groups = 'drop'
  ) |>
  arrange(transition, layer_name)

# Print transition summary
print(transition_summary)

# Create a bar plot of transition areas by time period
transition_plot <- ggplot(transition_summary, 
                          aes(x = layer_name, y = total_area_km2, fill = transition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_viridis_d() +
  labs(x = "Time Period", y = "Total Area (km²)", 
       title = "Land Cover Transitions in Norway (15km resolution)") +
  theme_minimal() +
  theme(legend.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

# Save the transition summary plot
ggsave(filename = here("figures", "Figure2_transition_summary_15km.png"),
       plot = transition_plot, width = 10, height = 6, dpi = 300)

# END OF SCRIPT ----------------------------------------------------------------