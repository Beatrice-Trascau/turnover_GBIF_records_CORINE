##----------------------------------------------------------------------------##
# PAPER 2: CORINE LAND COVER CHANGES AND TURNOVER OF GBIF BIODIVERSITY RECORDS 
# 9_supplementary_information
# This script contains code which extracts figures and tables for supplementary
# information
##----------------------------------------------------------------------------##

# 1. SETUP ---------------------------------------------------------------------

## 1.1. Packages ---------------------------------------------------------------
library(here)
source(here("scripts", "0_setup.R"))

## 1.2. Re-run the occurrence cleaning -----------------------------------------

# Because you were silly and removed the publisher columnes 

# Load data 
load(here("data","raw_data","occurrence_redownload_4August2025.txt"))

# Remove material citation, fossil specimens, and living specimens
clean_occurrences1 <- occurrence |>
  filter(!basisOfRecord %in% c("MATERIAL_CITATION", "FOSSIL_SPECIMEN",
                               "LIVING_SPECIMEN"))

# Remove records that are not Animalia, Plantae or Fungi
clean_occurrences2 <- clean_occurrences1 |>
  filter(kingdom %in% c("Animalia", "Plantae", "Fungi"))

# Remove records with no registered species-level information
clean_occurrences3 <- clean_occurrences2 |>
  filter(specificEpithet != "")

# Remove duplicate records
clean_occurrences4 <- clean_occurrences3 |>
  distinct()

# Remove unnecessary columns and add 1 more column
clean_occurrences <- clean_occurrences4 |>
  select(gbifID, identifiedBy, basisOfRecord, occurrenceStatus,
         eventDate, year, countryCode, stateProvince, county, municipality,
         locality, decimalLatitude, decimalLongitude, 
         coordinateUncertaintyInMeters, kingdom, phylum, class, order, family,
         genus, specificEpithet, speciesKey, species, organismQuantity,
         occurrenceStatus, scientificName, eventID, parentEventID, samplingEffort,
         publisher, institutionID, collectionID, datasetID, institutionCode, 
         datasetName, ownerInstitutionCode, recordedByID) |>
  mutate(period = case_when(year %in% c(2000:2005) ~ "2000.2005",
                            year %in% c(2006:2011) ~ "2006.2011",
                            year %in% c(2012:2018) ~ "2012.2018"))

# Remove records with coord uncertainty >15000m
clean_occurrences_15km <- clean_occurrences |>
  filter(coordinateUncertaintyInMeters < 15000 &
           !is.na(coordinateUncertaintyInMeters))

# Only keep records with occurrenceStatus = "PRESENT" 
clean_occurrences_15km <- clean_occurrences_15km |>
  filter(occurrenceStatus == "PRESENT")

# Remove the previous dfs to clean up memory
remove(occurrence)
remove(clean_occurrences1)
remove(clean_occurrences2)
remove(clean_occurrences3)
remove(clean_occurrences4)
remove(clean_occurrences)

# 2. PREPARE THE RECORDS -------------------------------------------------------

## 2.1. Set up common settings -------------------------------------------------

# Define minimum number of records for publishers to be named in the table
min_records <- 20

# Define the before and after periods
period_order <- c("before_2000_2006", "after_2000_2006",
                  "before_2006_2012", "after_2006_2012",
                  "before_2012_2018", "after_2012_2018")

# Create the labels for the periods
period_labels <- c("before_2000_2006" = "1997-2000",
                   "after_2000_2006"  = "2006-2009",
                   "before_2006_2012" = "2003-2006",
                   "after_2006_2012"  = "2012-2015",
                   "before_2012_2018" = "2009-2012",
                   "after_2012_2018"  = "2018-2021")

# Shorten names for publishers
publisher_name_mapping <- c("The Norwegian Biodiversity Information Centre (NBIC)" = "NBIC",
                            "Cornell Lab of Ornithology" = "Cornell Ornithology",
                            "Norwegian Institute for Nature Research" = "NINA",
                            "University of Oslo" = "UiO",
                            "Norwegian University of Science and Technology" = "NTNU",
                            "Biolog J.B. Jordal AS" = "Biolog J.B. Jordal",
                            "Norwegian University of Life Sciences (NMBU)" = "NMBU")

## 2.2. Prepare the records for plotting ---------------------------------------

# Assign the before periods
occurrences_before <- clean_occurrences_15km |>
  filter(occurrenceStatus == "PRESENT") |>
  filter(year %in% c(1997:2000, 2003:2006, 2009:2012)) |>
  mutate(time_period = case_when(year %in% 1997:2000 ~ "before_2000_2006",
                                 year %in% 2003:2006 ~ "before_2006_2012",
                                 year %in% 2009:2012 ~ "before_2012_2018",
                                 TRUE ~ NA_character_))

# Assign the after periods
occurrences_after <- clean_occurrences_15km |>
  filter(occurrenceStatus == "PRESENT") |>
  filter(year %in% c(2006:2009, 2012:2015, 2018:2021)) |>
  mutate(time_period = case_when(year %in% 2006:2009 ~ "after_2000_2006",
                                 year %in% 2012:2015 ~ "after_2006_2012",
                                 year %in% 2018:2021 ~ "after_2012_2018",
                                 TRUE ~ NA_character_))

# Combine the two, keep only vascular plant and birds and order the periods based on the order defined above
occurrences_df_periods <- bind_rows(occurrences_before, occurrences_after) |>
  filter(!is.na(time_period)) |>
  mutate(taxon = case_when(phylum == "Tracheophyta" ~ "Vascular plants",
                           class == "Aves" ~ "Birds",
                           TRUE ~ NA_character_)) |>
  filter(!is.na(taxon)) |>
  mutate(time_period = factor(time_period, levels = period_order))

# 3. SUPPLEMENTARY FIGURE32: TOP 10 PUBLISHERS PER GROUP -----------------------

# Identify the top publishers
top_publishers <- occurrences_df_periods |>
  count(taxon, publisher, sort = TRUE) |>
  group_by(taxon) |>
  slice_head(n = 10) |>
  ungroup() |>
  select(taxon, publisher)

# Calculate proportion of each group's records per publisher and period
publisher_summary <- occurrences_df_periods |>
  # flag the records belonging to a top publisher for that group
  left_join(mutate(top_publishers, is_top = TRUE), by = c("taxon", "publisher")) |>
  # shorten the names of the top publishers and pool the rest
  mutate(publisher_group = case_when(is.na(is_top) ~ "Other",
                                     publisher == "" ~ "No name provided",
                                     publisher %in% names(publisher_name_mapping) ~
                                       publisher_name_mapping[publisher],
                                     TRUE ~ publisher)) |>
  # counts and proportions within each group and period
  group_by(taxon, time_period, publisher_group) |>
  summarise(count = n(), .groups = "drop") |>
  group_by(taxon, time_period) |>
  mutate(proportion = count / sum(count)) |>
  ungroup()

# Define colour scheme
named_publishers <- setdiff(sort(unique(publisher_summary$publisher_group)), "Other")
publisher_colours <- c(colorRampPalette(brewer.pal(11, "Spectral"))(length(named_publishers)),
                       "Other" = "#CCCCCC")
names(publisher_colours)[1:length(named_publishers)] <- named_publishers

# Create stacked barplot with one panel per occurrence group
publisher_plot <- ggplot(publisher_summary,
                         aes(x = time_period, y = proportion, fill = publisher_group)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ taxon) +
  scale_fill_manual(values = publisher_colours) +
  scale_x_discrete(labels = period_labels) +
  labs(x = "Time period", y = "Proportion", fill = "Publisher") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 12, color = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title.x = element_text(size = 14, color = "black"),
        axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 10)),
        strip.text = element_text(size = 14),
        legend.position = "bottom",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12))

# Save figure to file
ggsave(here("figures", "SupplementaryFigure32_publisher_composition_plants_birds.png"),
       publisher_plot, width = 15, height = 12, dpi = 600, bg = "white")

# 4. SUPPLEMENTARY TABLE 24: NUMBER OF RECORDS PER PUBLISHER AND PERIOD --------

# Get the publishers contributing fewer than 20 records in total
small_publishers <- occurrences_df_periods |>
  count(publisher) |>
  filter(n < min_records) |>
  pull(publisher)

# Get total records per publisher and period and pool the small publishers 
publisher_table <- occurrences_df_periods |>
  mutate(publisher = if_else(publisher %in% small_publishers, "Other", publisher)) |>
  group_by(publisher, time_period) |>
  summarise(count = n(), .groups = "drop") |>
  # total records per publisher across all periods
  group_by(publisher) |>
  mutate(total_records = sum(count)) |>
  ungroup() |>
  # one column per period, biggest contributors first
  pivot_wider(names_from = time_period, values_from = count, values_fill = 0) |>
  arrange(desc(total_records)) |>
  select(publisher, total_records,
         before_2000_2006, after_2000_2006,
         before_2006_2012, after_2006_2012,
         before_2012_2018, after_2012_2018)

# Save table to file
write.csv(publisher_table,
          here("figures", "SupplementaryTable24publisher_records_by_period.csv"))

# 5. RESPONSE VARIABLES SUPPLEMENTARY TABLE ------------------------------------

# Load teh data
# Turnover data for plants
load(here("data", "derived_data", 
          "vascular_plants_turnover_all_land_cover_climate_15km.rda"))

# Turnover data for birds
load(here("data", "derived_data", 
          "bird_turnover_all_land_cover_climate_15km.rda"))

# Quick helper to get summary statistics for each metric
metric_summary <- function(v) {
  v <- v[!is.na(v)]
  tibble::tibble(mean   = mean(v),
                 median = median(v),
                 q25 = quantile(v, 0.25),
                 q75 = quantile(v, 0.75),
                 iqr = IQR(v),
                 max = max(v),
                 sd = sd(v),
                 n = length(v))
}
# Use a helper to build the four-metric summary for one taxon
summarise_metrics <- function(df, taxon_label) {
  df <- df |> filter(!is.na(x) & !is.na(y))
  bind_rows(metric_summary(c(df$total_spp_before, df$total_spp_after)) |>
              mutate(metric = "Species richness"),
            metric_summary(log(df$total_spp_after/df$total_spp_before)) |>
              mutate(metric = "Change in species richness"),
            metric_summary(df$beta_jtu) |>
              mutate(metric = "Temporal turnover (beta_jtu)"),
            metric_summary(df$beta_jne) |>
              mutate(metric = "Nestedness (beta_jne)")) |>
    mutate(taxon = taxon_label)
}

# Build the summary for both taxa
summary_table <- bind_rows(summarise_metrics(vascular_plants_turnover_with_climate, "Vascular plants"),
                           summarise_metrics(birds_turnover_with_climate, "Birds")) |>
  mutate(across(c(mean, median, q25, q75, iqr, max, sd), ~ round(.x, 3))) |>
  select(taxon, metric, mean, median, q25, q75, iqr, max, sd, n)

# Inspect the table
print(summary_table, n = Inf)

# Save table to file
write.csv(summary_table,
          here("figures", "SupplementaryTable_response_variable_summary.csv"),
          row.names = FALSE)

# END OF SCRIPT ----------------------------------------------------------------