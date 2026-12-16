# ==============================================================================
# ANOTA-AVES: A community-annotated dataset of bird sound recordings
# from passive acoustic monitoring in Colombia
#
# Code developed by Jhan C. Carrillo-Restrepo (jhan.carrillo@audubon.org)
# Corresponding authors: santiago.ruiz@pitt.edu, jorge.velasquez@audubon.org
#
# Spatial analysis, acoustic contribution, and independent spatial screening
# ==============================================================================

# --- Libraries ----------------------------------------------------------------

library(openxlsx); library(dplyr); library(tidyr); library(sf)
library(readr); library(purrr)
library(data.table); library(ggplot2); library(scales); library(patchwork)

# --- Paths --------------------------------------------------------------------
# Input files must retain the names and relative directory structure below.

# Run from the directory containing the input files, or edit input_path.
input_path <- "."
out_path <- file.path(input_path, "outputs")
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

detections_file <- file.path(input_path, "pam_detections.csv")
shp_file <- file.path(input_path, "Piloto_EscuchaAves/Piloto_EscuchaAves_updated.shp")
species_file <- file.path(input_path, "inputs/CCRO_2026_aves_colombia.xlsx")
ebird_100km_file <- file.path(input_path, "eBird_records_active_projects_100km_bbox_effort_filtered.csv")
macaulay_file <- file.path(input_path, "Macaulay_data/All_Macaulay_metadata_Oct6.csv")
iavh_file <- file.path(input_path, "Macaulay_data/Metadata_Humboldt.csv")
xenocanto_file <- file.path(input_path, "xc_gbif_2026_10_05/Occurrence.txt")

# --- Helpers ------------------------------------------------------------------

assign_to_buffers <- function(x, buffers)
  x %>% st_as_sf(coords = c("Long", "Lat"), crs = 4326, remove = FALSE) %>%
  st_join(buffers, join = st_within, left = FALSE) %>% st_drop_geometry()

to_bool <- function(x)
  tolower(as.character(x)) %in% c("true", "1", "yes", "si", "sí")

harmonize_name <- function(x) recode(
  trimws(as.character(x)),
  "Basileuterus tristiatus" = "Basileuterus tristriatus",
  "Manacus manacus" = "Manacus vitellinus",
  "Myiothlypis chrysogaster" = "Myiothlypis chlorophrys",
  "Cyphorhinus thoracicus" = "Cyphorhinus dichrous",
  "Atlapetes tricolor" = "Atlapetes crassus",
  .default = trimws(as.character(x)))

# ==============================================================================
# LOAD ANOTA-AVES, PROJECT, AND CONSERVATION DATA
# ==============================================================================

detections <- read_csv(detections_file, show_col_types = FALSE) %>%
  filter(verifiedLabel_2 == 1) %>%
  mutate(
    scientificName = harmonize_name(scientificName),
    Lat = as.numeric(latitude), Long = as.numeric(longitude))

polygons <- st_read(shp_file, quiet = TRUE) %>%
  st_make_valid() %>% st_transform(4326)

col_species <- read.xlsx(species_file)

species_lookup <- col_species %>%
  select(Nombre2022, Nombre2026, AviList_v2025, iucn_cat_2026, nat_cat_2024,
         endemic, range_restricted, migrant, conserv_concern) %>%
  pivot_longer(c(Nombre2022, Nombre2026, AviList_v2025),
               values_to = "scientificName") %>%
  filter(!is.na(scientificName), scientificName != "") %>%
  transmute(
    scientificName = harmonize_name(scientificName),
    iucn_cat = iucn_cat_2026, nat_cat = nat_cat_2024,
    endemic = to_bool(endemic), range_restricted = to_bool(range_restricted),
    migrant = to_bool(migrant), conserv_concern = to_bool(conserv_concern)) %>%
  distinct(scientificName, .keep_all = TRUE)

pilot_species <- detections %>% distinct(scientificName)

# ==============================================================================
# ASSIGN ANOTA-AVES RECORDS TO PROJECTS
# ==============================================================================

detections_sf <- detections %>%
  filter(!is.na(Lat), !is.na(Long)) %>%
  st_as_sf(coords = c("Long", "Lat"), crs = 4326, remove = FALSE) %>%
  st_join(polygons %>% select(name), join = st_within, left = TRUE)

assigned_inside <- detections_sf %>% filter(!is.na(name))
outside <- detections_sf %>% filter(is.na(name))

if (nrow(outside) > 0) {
  outside_m <- st_transform(outside, 3116)
  polygons_m <- st_transform(polygons, 3116)
  nearest_id <- st_nearest_feature(outside_m, polygons_m)
  nearest_dist <- as.numeric(
    st_distance(outside_m, polygons_m[nearest_id, ], by_element = TRUE)) / 1000
  
  assigned_nearest <- outside %>%
    mutate(name = polygons$name[nearest_id], distance_km = nearest_dist) %>%
    filter(distance_km <= 50) %>% select(-distance_km)
  
  detections_project <- bind_rows(assigned_inside, assigned_nearest)
} else detections_project <- assigned_inside

pilot_counts <- detections_project %>% st_drop_geometry() %>%
  distinct(name, scientificName, mediaID) %>%
  count(name, scientificName, name = "pam_detections")

# ==============================================================================
# ACTIVE PROJECTS AND 5-KM BUFFERS
# ==============================================================================

polygons_active <- polygons %>%
  semi_join(pilot_counts %>% distinct(name), by = "name")

project_buffers <- polygons_active %>% st_transform(3116) %>%
  st_buffer(5000) %>% st_transform(4326) %>% select(name)

# ==============================================================================
# AVAILABLE AUDIO: MACAULAY, XENO-CANTO, IAvH
# ==============================================================================

macaulay <- fread(
  macaulay_file,
  select = c("ML Catalog Number", "Scientific Name", "Latitude", "Longitude", "Country"),
  data.table = FALSE) %>%
  transmute(
    record_id = paste0("ML_", `ML Catalog Number`), source = "Macaulay Library",
    scientificName = harmonize_name(`Scientific Name`),
    Lat = as.numeric(Latitude), Long = as.numeric(Longitude),
    country = trimws(as.character(Country)))

xenocanto <- fread(
  xenocanto_file, sep = ",",
  select = c("occurrenceID", "scientificName", "longitudeDecimal",
             "latitudeDecimal", "country"),
  quote = "\"", fill = TRUE, encoding = "UTF-8", data.table = FALSE) %>%
  transmute(
    record_id = paste0("XC_", occurrenceID), source = "Xeno-canto",
    scientificName = harmonize_name(scientificName),
    Lat = as.numeric(latitudeDecimal), Long = as.numeric(longitudeDecimal),
    country = trimws(as.character(country)))

iavh <- fread(
  iavh_file,
  select = c("Scientific Name", "Country", "Latitude", "Longitude"),
  data.table = FALSE) %>%
  transmute(
    record_id = paste0("IAvH_", row_number()), source = "IAvH",
    scientificName = harmonize_name(`Scientific Name`),
    Lat = as.numeric(Latitude), Long = as.numeric(Longitude),
    country = trimws(as.character(Country)))

available_audio_colombia <- bind_rows(macaulay, xenocanto, iavh) %>%
  filter(tolower(country) == "colombia") %>%
  drop_na(scientificName, Lat, Long) %>%
  semi_join(pilot_species, by = "scientificName") %>%
  distinct(source, record_id, .keep_all = TRUE)

available_audio_project <- available_audio_colombia %>%
  assign_to_buffers(project_buffers)

audio_counts <- available_audio_project %>%
  distinct(name, scientificName, source, record_id) %>%
  count(name, scientificName, name = "available_audio_records")

# ==============================================================================
# MASTER PROJECT × SPECIES TABLE
# ==============================================================================

coverage_by_project <- audio_counts %>%
  full_join(pilot_counts, by = c("name", "scientificName")) %>%
  left_join(species_lookup, by = "scientificName") %>%
  mutate(across(c(available_audio_records, pam_detections),
                ~ replace_na(.x, 0L)))

species_by_project <- coverage_by_project %>%
  filter(available_audio_records > 0 | pam_detections > 0) %>%
  mutate(
    pilot_no_audio = pam_detections > 0 & available_audio_records == 0,
    pilot_more_than_audio =
      pam_detections > available_audio_records & available_audio_records > 0)

# ==============================================================================
# GLOBAL SPECIES TABLE
# ==============================================================================

pilot_global <- detections_project %>% st_drop_geometry() %>%
  distinct(scientificName, mediaID) %>%
  count(scientificName, name = "pam_detections")

audio_project_global <- available_audio_project %>%
  distinct(source, record_id, scientificName) %>%
  count(scientificName, name = "available_audio_project_areas")

audio_colombia_global <- available_audio_colombia %>%
  distinct(source, record_id, scientificName) %>%
  count(scientificName, name = "available_audio_colombia")

species_global <- pilot_global %>%
  left_join(audio_project_global, by = "scientificName") %>%
  left_join(audio_colombia_global, by = "scientificName") %>%
  left_join(species_lookup, by = "scientificName") %>%
  mutate(
    across(c(available_audio_project_areas, available_audio_colombia),
           ~ replace_na(.x, 0L)),
    pilot_new_audio_coverage = available_audio_colombia == 0,
    records_after_adding_pilot = available_audio_colombia + pam_detections,
    pilot_percent_increase = if_else(
      available_audio_colombia > 0,
      100 * pam_detections / available_audio_colombia, NA_real_)
  )

# ==============================================================================
# PROJECT SUMMARY
# ==============================================================================

project_summary <- coverage_by_project %>% group_by(name) %>%
  summarise(
    available_audio_records = sum(available_audio_records),
    pilot_detections = sum(pam_detections),
    existing_audio_sp = n_distinct(scientificName[available_audio_records > 0]),
    pilot_sp = n_distinct(scientificName[pam_detections > 0]),
    conserv_pilot_sp =
      n_distinct(scientificName[pam_detections > 0 & conserv_concern %in% TRUE]),
    .groups = "drop")

# ==============================================================================
# GLOBAL SUMMARY
# ==============================================================================

global_summary <- species_global %>%
  summarise(
    pilot_sp = n_distinct(scientificName),
    conserv_pilot_sp = n_distinct(scientificName[conserv_concern %in% TRUE]),
    pilot_sp_above_100 = sum(pilot_percent_increase > 100, na.rm = TRUE),
    conserv_pilot_sp_above_100 = sum(pilot_percent_increase > 100 & conserv_concern %in% TRUE, na.rm = TRUE),
    pilot_sp_new_audio_coverage =
      n_distinct(scientificName[pilot_new_audio_coverage]),
    conserv_pilot_sp_new_audio_coverage =
      n_distinct(scientificName[pilot_new_audio_coverage & conserv_concern %in% TRUE]),
    available_audio_colombia_for_pilot_sp =
      sum(available_audio_colombia[pam_detections > 0]),
    available_audio_colombia_for_conserv_sp =
      sum(available_audio_colombia[pam_detections > 0 & conserv_concern %in% TRUE]),
    pilot_detections =
      sum(pam_detections),
    conserv_pilot_detections =
      sum(pam_detections[conserv_concern %in% TRUE]),
    pilot_detections_new_audio_coverage =
      sum(pam_detections[pilot_new_audio_coverage]),
    pilot_relative_to_existing_audio =
      100 * pilot_detections / available_audio_colombia_for_pilot_sp,
    conserv_pilot_relative_to_existing_audio =
      100 * conserv_pilot_detections / available_audio_colombia_for_conserv_sp)

# ==============================================================================
# SAVE TABLES
# ==============================================================================

write_csv(coverage_by_project, file.path(out_path, "coverage_by_project.csv"))
write_csv(species_by_project, file.path(out_path, "species_by_project.csv"))
write_csv(species_global, file.path(out_path, "species_global.csv"))
write_csv(project_summary, file.path(out_path, "project_summary.csv"))
write_csv(global_summary, file.path(out_path, "global_summary.csv"))

# ==============================================================================
# MANUSCRIPT TABLE 1 — PROJECT-LEVEL ACOUSTIC CONTRIBUTION
# ==============================================================================

# Summarise existing and additional acoustic coverage by conservation project.
manuscript_table <- coverage_by_project %>%
  group_by(name) %>%
  summarise(
    existing_sp = n_distinct(scientificName[available_audio_records > 0]),
    additional_sp = n_distinct(scientificName[pam_detections > 0 & available_audio_records == 0]),
    existing_records = sum(available_audio_records),
    additional_records = sum(pam_detections),
    conserv_existing_sp = n_distinct(scientificName[available_audio_records > 0 & conserv_concern %in% TRUE]),
    conserv_additional_sp = n_distinct(scientificName[pam_detections > 0 & available_audio_records == 0 & conserv_concern %in% TRUE]),
    conserv_existing_records = sum(available_audio_records[conserv_concern %in% TRUE]),
    conserv_additional_records = sum(pam_detections[conserv_concern %in% TRUE]),
    .groups = "drop"
  ) %>%
  arrange(desc(additional_records))

# Add totals across projects.
manuscript_table <- bind_rows(
  manuscript_table,
  manuscript_table %>% summarise(name = "Total", across(where(is.numeric), sum))
)

# Export manuscript table.
write.xlsx(manuscript_table, file.path(out_path, "manuscript_table_project_contribution.xlsx"),
           overwrite = TRUE)

# ==============================================================================
# MANUSCRIPT FIGURE 3 — ANOTA-AVES CONTRIBUTION TO ACOUSTIC COVERAGE
# ==============================================================================

# --- Panel A: conservation categories -----------------------------------------
category_summary <- species_global %>%
  mutate(`Globally threatened` = iucn_cat %in% c("VU", "EN", "CR"),
         `Nationally threatened` = nat_cat %in% c("VU", "EN", "CR"),
         Endemic = endemic %in% TRUE, `Range-restricted` = range_restricted %in% TRUE,
         Migratory = migrant %in% TRUE) %>%
  pivot_longer(c(`Globally threatened`, `Nationally threatened`, Endemic,
                 `Range-restricted`, Migratory),
               names_to = "category", values_to = "included") %>%
  filter(included) %>% group_by(category) %>%
  summarise(species = n_distinct(scientificName),
            existing_records = sum(available_audio_colombia),
            pilot_records = sum(pam_detections), .groups = "drop") %>%
  mutate(records_after_pilot = existing_records + pilot_records,
         label = paste0("+", comma(round(100 * pilot_records / existing_records)), "%"),
         label_name = paste0(category, " (", species, ")")) %>%
  arrange(existing_records) %>%
  mutate(label_name = factor(label_name, levels = label_name))

# --- Panel B: conservation-concern species with >100% contribution -------------
species_all100 <- species_global %>%
  filter(pam_detections > 0, conserv_concern %in% TRUE, pilot_percent_increase > 100) %>%
  transmute(label_name = scientificName, existing_records = available_audio_colombia,
            records_after_pilot = records_after_adding_pilot,
            label = paste0("+", comma(round(pilot_percent_increase)), "%")) %>%
  arrange(records_after_pilot) %>%
  mutate(label_name = factor(label_name, levels = label_name))

# --- Shared plotting function -------------------------------------------------
plot_colors <- c("Existing acoustic records" = "#F4C430",
                 "Including ANOTA-AVES records" = "#503294")

plot_contribution <- function(data, panel, italic = FALSE, legend = "none",
                              point_size = 3.5, text_size = 3) {
  ggplot(data, aes(y = label_name)) +
    geom_segment(aes(x = existing_records, xend = records_after_pilot, yend = label_name),
                 linewidth = .65, color = "gray80") +
    geom_point(aes(x = existing_records, fill = names(plot_colors)[1]),
               shape = 21, size = point_size, color = "black", stroke = .35) +
    geom_point(aes(x = records_after_pilot, fill = names(plot_colors)[2]),
               shape = 21, size = point_size, color = "black", stroke = .35) +
    geom_text(aes(x = records_after_pilot, label = label),
              hjust = -.30, size = text_size, fontface = "bold") +
    scale_fill_manual(values = plot_colors, breaks = names(plot_colors)) +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(.02, .15))) +
    labs(title = panel, x = "Number of acoustic records", y = NULL, fill = NULL) +
    theme_classic() +
    theme(legend.position = legend, legend.text = element_text(size = 9),
          panel.grid.major.x = element_line(color = "gray90", linewidth = .4),
          axis.text.y = element_text(size = if (italic) 8 else 9,
                                     face = if (italic) "italic" else "plain"),
          plot.title = element_text(face = "bold", size = 12))
}

# --- Combine and save ---------------------------------------------------------
p3a <- plot_contribution(category_summary, "(A)")
p3b <- plot_contribution(species_all100, "(B)", italic = TRUE,
                         legend = "bottom", point_size = 3, text_size = 2.8)
fig3 <- p3a / p3b + plot_layout(heights = c(.72, 2.25), guides = "keep")
ggsave(file.path(out_path, "fig_3_conservation_ANOTA_AVES_contribution.png"),
       fig3, width = 9, height = 7.5, dpi = 300, bg = "white")

# ============================================================================== 
# INDEPENDENT SPATIAL VALIDATION: 100-KM PROJECT BUFFERS
# ============================================================================== 

# Buffer each active project polygon by 100 km; dissolve multipart projects.
buffers_100km <- polygons_active %>% st_transform(3116) %>%
  group_by(name) %>% summarise(geometry = st_union(geometry), .groups = "drop") %>%
  st_buffer(100000) %>% st_transform(4326)

bboxes_100km <- buffers_100km %>% mutate(bbox = map(geometry, st_bbox),
                                         xmin = map_dbl(bbox, "xmin"), xmax = map_dbl(bbox, "xmax"),
                                         ymin = map_dbl(bbox, "ymin"), ymax = map_dbl(bbox, "ymax")) %>%
  st_drop_geometry() %>% select(name, xmin, xmax, ymin, ymax)

# Use the archived, effort-filtered eBird extract when available.
# Otherwise, regeneration requires authorized Snowflake access and a configured ODBC DSN.
# DISTINCT coordinates represent presence locations, not observation counts.
if (!file.exists(ebird_100km_file)) {
  con <- DBI::dbConnect(odbc::odbc(), Sys.getenv("EBIRD_DSN", "Snowflake"))
  ebird_100km <- tryCatch(map_dfr(seq_len(nrow(bboxes_100km)), function(i) {
    b <- bboxes_100km[i, ]
    message("Downloading 100-km eBird data: ", b$name)
    DBI::dbGetQuery(con, paste0(
      "SELECT DISTINCT SCIENTIFIC_NAME AS \"scientificName\", LATITUDE AS \"Lat\", LONGITUDE AS \"Long\"
       FROM PREPARED_DATA.EBIRD.rel
       WHERE COUNTRY_CODE='CO' AND OBSERVATION_DATE >= '2000-01-01'
         AND LATITUDE IS NOT NULL AND LONGITUDE IS NOT NULL
         AND DURATION_MINUTES IS NOT NULL AND DURATION_MINUTES <= 720
         AND EFFORT_DISTANCE_KM IS NOT NULL AND EFFORT_DISTANCE_KM <= 3
         AND (EXOTIC_CODE IS NULL OR EXOTIC_CODE = '')
         AND LONGITUDE BETWEEN ", b$xmin, " AND ", b$xmax,
      " AND LATITUDE BETWEEN ", b$ymin, " AND ", b$ymax))
  }), finally = DBI::dbDisconnect(con)) %>% distinct()
  write_csv(ebird_100km, ebird_100km_file)
} else ebird_100km <- read_csv(ebird_100km_file, show_col_types = FALSE)

# Combine eBird and independent audio repositories, excluding ANOTA-AVES inputs.
independent_records <- bind_rows(
  ebird_100km %>% transmute(source = "eBird", scientificName = harmonize_name(scientificName),
                            Lat = as.numeric(Lat), Long = as.numeric(Long)),
  available_audio_colombia %>% select(source, scientificName, Lat, Long)
) %>% filter(!is.na(scientificName), !grepl("sp\\.|/", scientificName),
             is.finite(Lat), is.finite(Long), between(Lat, -90, 90),
             between(Long, -180, 180)) %>%
  semi_join(pilot_species, by = "scientificName") %>% distinct()

# A record can support more than one project if the 100-km buffers overlap.
nearby_records <- assign_to_buffers(independent_records, buffers_100km) %>%
  distinct(name, scientificName, source, Lat, Long) %>%
  count(name, scientificName, source, name = "nearby_records")

# Retain every Pilot-detected project/species pair, including those without records.
review_100km <- pilot_counts %>% left_join(species_lookup, by = "scientificName") %>%
  left_join(nearby_records %>% pivot_wider(names_from = source,
                                           values_from = nearby_records, values_fill = 0, names_prefix = "records_"),
            by = c("name", "scientificName"))

for (src in c("eBird", "Macaulay Library", "Xeno-canto", "IAvH")) {
  col <- paste0("records_", src)
  if (!col %in% names(review_100km)) review_100km[[col]] <- 0L
  review_100km[[col]] <- replace_na(review_100km[[col]], 0L)
}

review_100km <- review_100km %>% mutate(
  nearby_total = rowSums(across(all_of(paste0("records_", c("eBird", "Macaulay Library", "Xeno-canto", "IAvH"))))),
  review_status = if_else(nearby_total == 0, "No nearby records found", "Nearby records found")
) %>% arrange(desc(review_status == "No nearby records found"), name, scientificName)

third_review <- review_100km %>% filter(nearby_total == 0)
review_summary <- review_100km %>% group_by(name) %>% summarise(
  pilot_species = n(), species_without_nearby_records = sum(nearby_total == 0),
  conserv_without_nearby_records = sum(nearby_total == 0 & conserv_concern %in% TRUE),
  .groups = "drop")

write_csv(review_100km, file.path(out_path, "pilot_spatial_validation_100km.csv"))
write_csv(third_review, file.path(out_path, "pilot_third_review_candidates_100km.csv"))
write_csv(review_summary, file.path(out_path, "pilot_spatial_validation_summary_100km.csv"))
