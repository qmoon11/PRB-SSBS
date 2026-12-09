# ============================================================
# Coal Fields of the Conterminous United States
# Esri World Imagery Basemap
#
# Displays:
#   - Esri World Imagery satellite basemap
#   - All USGS coal fields by predominant coal rank
#   - NCRA assessed-basin boundaries in light gray
#   - Powder River Basin outlined in red
#
# Excludes:
#   - Alaska
#   - Hawaii
#   - Canada
#   - Blue coal-province boundaries
#
# Coal-data source:
# East, J.A., 2013, Coal Fields of the Conterminous United
# States: National Coal Resource Assessment Updated Version,
# USGS Open-File Report 2012-1205.
#
# This script assumes GIS.zip has already been extracted under:
# data/usgs_coal_fields/extracted/
# ============================================================


# ------------------------------------------------------------
# 1. Install required packages
# ------------------------------------------------------------

required_packages <- c(
  "sf",
  "tigris",
  "dplyr",
  "ggplot2",
  "maptiles",
  "terra",
  "tidyterra",
  "scales"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}


# ------------------------------------------------------------
# 2. Load packages
# ------------------------------------------------------------

library(sf)
library(tigris)
library(dplyr)
library(ggplot2)
library(maptiles)
library(terra)
library(tidyterra)
library(scales)

options(tigris_use_cache = TRUE)


# ------------------------------------------------------------
# 3. Set directories
# ------------------------------------------------------------

extract_directory <- file.path(
  "data",
  "usgs_coal_fields",
  "extracted"
)

tile_directory <- file.path(
  "data",
  "map_tiles"
)

output_directory <- "output"

dir.create(
  tile_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(extract_directory)) {
  stop(
    paste0(
      "The extracted USGS GIS directory was not found:\n",
      normalizePath(
        extract_directory,
        mustWork = FALSE
      ),
      "\n\nExtract GIS.zip before running this script."
    )
  )
}


# ------------------------------------------------------------
# 4. Locate required USGS shapefiles
# ------------------------------------------------------------

all_shapefiles <- list.files(
  path = extract_directory,
  pattern = "\\.shp$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(all_shapefiles) == 0) {
  stop(
    paste0(
      "No shapefiles were found under:\n",
      normalizePath(
        extract_directory,
        mustWork = FALSE
      )
    )
  )
}


find_shapefile <- function(filename) {
  
  matches <- all_shapefiles[
    tolower(basename(all_shapefiles)) ==
      tolower(filename)
  ]
  
  if (length(matches) == 0) {
    stop(
      paste0(
        "Could not find the required shapefile:\n",
        filename,
        "\n\nAvailable shapefiles include:\n",
        paste(
          basename(all_shapefiles),
          collapse = "\n"
        )
      )
    )
  }
  
  matches[1]
}


coal_fields_file <- find_shapefile(
  "Coal_Fields.shp"
)

assessed_basins_file <- find_shapefile(
  "NCRA_Assessed Basins.shp"
)


message("Using coal-fields layer:")
message(coal_fields_file)

message("Using assessed-basins layer:")
message(assessed_basins_file)


# ------------------------------------------------------------
# 5. Read USGS spatial layers
# ------------------------------------------------------------

coal_fields <- st_read(
  coal_fields_file,
  quiet = TRUE
)

assessed_basins <- st_read(
  assessed_basins_file,
  quiet = TRUE
)


message("Coal-field columns:")
print(names(coal_fields))

message("Assessed-basin columns:")
print(names(assessed_basins))


# ------------------------------------------------------------
# 6. Assign NAD83 if CRS information is missing
# ------------------------------------------------------------

# The USGS metadata specify geographic NAD83 coordinates.
# EPSG:4269 is NAD83 longitude/latitude.

assign_usgs_crs <- function(x, layer_name) {
  
  if (is.na(st_crs(x))) {
    
    warning(
      paste0(
        layer_name,
        " has no recognized CRS. Assigning EPSG:4269 ",
        "based on the USGS metadata."
      )
    )
    
    x <- st_set_crs(
      x,
      4269
    )
  }
  
  x
}


coal_fields <- assign_usgs_crs(
  coal_fields,
  "Coal fields"
)

assessed_basins <- assign_usgs_crs(
  assessed_basins,
  "Assessed basins"
)


# ------------------------------------------------------------
# 7. Repair and clean geometries
# ------------------------------------------------------------

coal_fields <- coal_fields |>
  st_make_valid()

assessed_basins <- assessed_basins |>
  st_make_valid()


coal_fields <- coal_fields[
  !st_is_empty(coal_fields),
]

assessed_basins <- assessed_basins[
  !st_is_empty(assessed_basins),
]


# ------------------------------------------------------------
# 8. Identify the coal-rank attribute
# ------------------------------------------------------------

coal_attributes <- st_drop_geometry(
  coal_fields
)


rank_search_pattern <- paste(
  c(
    "anthracite",
    "bituminous",
    "subbituminous",
    "sub-bituminous",
    "lignite",
    "coal present",
    "coal potential",
    "minimal",
    "no coal"
  ),
  collapse = "|"
)


rank_scores <- vapply(
  names(coal_attributes),
  function(column_name) {
    
    values <- as.character(
      coal_attributes[[column_name]]
    )
    
    sum(
      grepl(
        rank_search_pattern,
        values,
        ignore.case = TRUE
      ),
      na.rm = TRUE
    )
  },
  numeric(1)
)


if (length(rank_scores) == 0 ||
    max(rank_scores) == 0) {
  
  stop(
    paste0(
      "The coal-rank attribute could not be identified.\n",
      "Available attributes are:\n",
      paste(
        names(coal_attributes),
        collapse = ", "
      )
    )
  )
}


rank_column <- names(
  which.max(rank_scores)
)


message(
  "Coal-rank field selected: ",
  rank_column
)


message("Original coal-rank values:")

print(
  sort(
    unique(
      as.character(
        coal_fields[[rank_column]]
      )
    )
  )
)


# ------------------------------------------------------------
# 9. Standardize coal-rank categories
# ------------------------------------------------------------

original_rank <- trimws(
  as.character(
    coal_fields[[rank_column]]
  )
)

original_rank_lower <- tolower(
  original_rank
)


coal_fields$coal_rank <- case_when(
  
  grepl(
    "anthracite",
    original_rank_lower
  ) ~ "Anthracite",
  
  grepl(
    "low.?volatile.*bituminous",
    original_rank_lower
  ) ~ "Low-volatile bituminous",
  
  grepl(
    "medium|high.?volatile",
    original_rank_lower
  ) ~ "Medium- and high-volatile bituminous",
  
  grepl(
    "sub.?bituminous",
    original_rank_lower
  ) ~ "Subbituminous",
  
  grepl(
    "lignite",
    original_rank_lower
  ) ~ "Lignite",
  
  grepl(
    "minimal|no coal",
    original_rank_lower
  ) ~ "Minimal or no coal present",
  
  grepl(
    "unknown",
    original_rank_lower
  ) ~ "Unknown coal potential",
  
  grepl(
    "coal present",
    original_rank_lower
  ) ~ "Coal present",
  
  grepl(
    "bituminous",
    original_rank_lower
  ) ~ "Medium- and high-volatile bituminous",
  
  TRUE ~ original_rank
)


coal_rank_order <- c(
  "Anthracite",
  "Low-volatile bituminous",
  "Medium- and high-volatile bituminous",
  "Subbituminous",
  "Lignite",
  "Minimal or no coal present",
  "Unknown coal potential",
  "Coal present"
)


unexpected_categories <- setdiff(
  unique(coal_fields$coal_rank),
  coal_rank_order
)


unexpected_categories <- unexpected_categories[
  !is.na(unexpected_categories) &
    unexpected_categories != ""
]


coal_rank_levels <- c(
  coal_rank_order,
  unexpected_categories
)


coal_fields$coal_rank <- factor(
  coal_fields$coal_rank,
  levels = coal_rank_levels
)


message("Standardized coal-rank categories:")

print(
  table(
    coal_fields$coal_rank,
    useNA = "ifany"
  )
)


# ------------------------------------------------------------
# 10. Identify the Powder River Basin
# ------------------------------------------------------------

# This reference point is near Gillette, Wyoming.
# Coordinate order is longitude, latitude.

powder_river_reference <- st_sfc(
  st_point(
    c(-105.50, 44.30)
  ),
  crs = 4326
)


powder_river_reference <- st_transform(
  powder_river_reference,
  st_crs(assessed_basins)
)


powder_river_hits <- st_intersects(
  powder_river_reference,
  assessed_basins
)[[1]]


if (length(powder_river_hits) == 0) {
  stop(
    paste(
      "No assessed-basin polygon contains the reference point",
      "near Gillette, Wyoming."
    )
  )
}


message(
  "Powder River candidate feature(s): ",
  paste(
    powder_river_hits,
    collapse = ", "
  )
)


powder_river_feature <- assessed_basins[
  powder_river_hits,
]


message("Selected Powder River feature attributes:")

print(
  st_drop_geometry(
    powder_river_feature
  )
)


# ------------------------------------------------------------
# 11. Isolate the polygon containing the reference point
# ------------------------------------------------------------

# An assessed-basin feature can potentially contain disconnected
# polygon pieces. Split the feature and retain the polygon that
# contains the Gillette reference point.

powder_river_parts <- suppressWarnings(
  st_cast(
    powder_river_feature,
    "POLYGON"
  )
)


powder_part_hits <- st_intersects(
  powder_river_reference,
  powder_river_parts
)[[1]]


if (length(powder_part_hits) > 0) {
  
  powder_river_basin <- powder_river_parts[
    powder_part_hits,
  ]
  
} else {
  
  powder_river_basin <- powder_river_feature
}


powder_river_basin <- powder_river_basin |>
  summarise(
    basin_name = "Powder River Basin",
    .groups = "drop"
  ) |>
  st_make_valid()


powder_river_basin <- powder_river_basin[
  !st_is_empty(powder_river_basin),
]


# ------------------------------------------------------------
# 12. Define the conterminous-U.S. extent
# ------------------------------------------------------------

# These bounds include the lower 48 states.
# The Esri tile server may return a small area beyond the bounds
# because imagery is delivered in rectangular map tiles.

conus_extent <- st_as_sfc(
  st_bbox(
    c(
      xmin = -125.0,
      ymin = 24.0,
      xmax = -66.5,
      ymax = 50.0
    ),
    crs = st_crs(4326)
  )
)


# ------------------------------------------------------------
# 13. Download Esri World Imagery
# ------------------------------------------------------------

# Zoom 5 provides a reasonable national overview without
# downloading a very large number of tiles.
#
# Increase to zoom = 6 for more detail, but expect a larger
# and slower download.

message("Downloading Esri World Imagery tiles...")

conus_satellite <- maptiles::get_tiles(
  x = conus_extent,
  provider = "Esri.WorldImagery",
  zoom = 5,
  crop = TRUE,
  project = FALSE,
  cachedir = tile_directory
)


if (is.null(conus_satellite)) {
  stop(
    "The Esri World Imagery tiles could not be downloaded."
  )
}


message("Satellite raster:")
print(conus_satellite)


# ------------------------------------------------------------
# 14. Obtain the imagery coordinate reference system
# ------------------------------------------------------------

# With project = FALSE, web map tiles should remain in
# Web Mercator, normally EPSG:3857.

raster_crs_text <- terra::crs(
  conus_satellite,
  proj = TRUE
)


map_crs <- st_crs(
  raster_crs_text
)


if (is.na(map_crs)) {
  
  warning(
    paste(
      "The tile CRS could not be parsed automatically.",
      "Using Web Mercator (EPSG:3857)."
    )
  )
  
  map_crs <- st_crs(3857)
}


message("Map coordinate reference system:")
print(map_crs)


# ------------------------------------------------------------
# 15. Transform coal layers to the basemap CRS
# ------------------------------------------------------------

coal_fields_map <- coal_fields |>
  st_transform(map_crs)


assessed_basins_map <- assessed_basins |>
  st_transform(map_crs)


powder_river_basin_map <- powder_river_basin |>
  st_transform(map_crs)


coal_fields_map <- coal_fields_map[
  !st_is_empty(coal_fields_map),
]

assessed_basins_map <- assessed_basins_map[
  !st_is_empty(assessed_basins_map),
]

powder_river_basin_map <- powder_river_basin_map[
  !st_is_empty(powder_river_basin_map),
]


# ------------------------------------------------------------
# 16. Download conterminous-U.S. state boundaries
# ------------------------------------------------------------

message("Retrieving conterminous-U.S. state boundaries...")


conus_states <- tigris::states(
  cb = TRUE,
  resolution = "20m",
  year = 2024
) |>
  filter(
    !STUSPS %in% c(
      "AK",
      "HI",
      "PR",
      "VI",
      "GU",
      "MP",
      "AS"
    )
  ) |>
  st_make_valid() |>
  st_transform(map_crs)


conus_states <- conus_states[
  !st_is_empty(conus_states),
]


# ------------------------------------------------------------
# 17. Create projected display limits
# ------------------------------------------------------------

conus_window <- conus_extent |>
  st_transform(map_crs) |>
  st_bbox()


# ------------------------------------------------------------
# 18. Define coal-rank colors
# ------------------------------------------------------------

# Anthracite is charcoal rather than red.
# Red is reserved for the Powder River Basin outline.

coal_colors <- c(
  "Anthracite" = "#303030",
  "Low-volatile bituminous" = "#45BCE5",
  "Medium- and high-volatile bituminous" = "#FFA500",
  "Subbituminous" = "#00C800",
  "Lignite" = "#FFF200",
  "Minimal or no coal present" = "#54EF82",
  "Unknown coal potential" = "#F3A6CB",
  "Coal present" = "#7B00DE"
)


# Assign gray to any unexpected attribute categories
if (length(unexpected_categories) > 0) {
  
  additional_colors <- rep(
    "#808080",
    length(unexpected_categories)
  )
  
  names(additional_colors) <- unexpected_categories
  
  coal_colors <- c(
    coal_colors,
    additional_colors
  )
}


# ------------------------------------------------------------
# 19. Build the map
# ------------------------------------------------------------

full_us_map <- ggplot() +
  
  # Esri World Imagery basemap
  tidyterra::geom_spatraster_rgb(
    data = conus_satellite,
    r = 1,
    g = 2,
    b = 3,
    maxcell = 5000000
  ) +
  
  # Slight white tint inside the contiguous United States
  # to improve the visibility of colored coal polygons
  geom_sf(
    data = conus_states,
    fill = scales::alpha(
      "white",
      0.08
    ),
    color = NA
  ) +
  
  # All conterminous-U.S. coal-field polygons
  geom_sf(
    data = coal_fields_map,
    aes(fill = coal_rank),
    color = NA,
    alpha = 0.76
  ) +
  
  # NCRA assessed-basin boundaries
  geom_sf(
    data = assessed_basins_map,
    fill = NA,
    color = "#E6E6E6",
    linewidth = 0.4
  ) +
  
  # State boundaries
  geom_sf(
    data = conus_states,
    fill = NA,
    color = "white",
    linewidth = 0.4
  ) +
  
  # Powder River Basin boundary
  geom_sf(
    data = powder_river_basin_map,
    fill = NA,
    color = "#FF2020",
    linewidth = 1.7
  ) +
  
  scale_fill_manual(
    name = "Predominant coal rank",
    values = coal_colors,
    drop = TRUE,
    na.value = "#BDBDBD"
  ) +
  
  coord_sf(
    crs = map_crs,
    xlim = c(
      conus_window["xmin"],
      conus_window["xmax"]
    ),
    ylim = c(
      conus_window["ymin"],
      conus_window["ymax"]
    ),
    expand = FALSE,
    datum = NA
  ) +
  
  labs(
    title = "Coal Fields of the Conterminous United States",
    subtitle = paste(
      "Coal fields are colored by predominant rank;",
      "the Powder River Basin is outlined in red"
    ),
    caption = paste0(
      "Coal fields and assessment areas: East, J.A. (2013), ",
      "USGS Open-File Report 2012-1205.\n",
      "State boundaries: U.S. Census Bureau. ",
      "Basemap: Esri World Imagery. ",
      "Imagery attribution: Esri and contributing providers."
    )
  ) +
  
  theme_void() +
  
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10.5,
      color = "gray25",
      hjust = 0.5
    ),
    plot.caption = element_text(
      size = 7.5,
      color = "gray35",
      hjust = 0
    ),
    legend.position = "bottom",
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.90
      ),
      color = NA
    ),
    legend.key = element_rect(
      fill = "white",
      color = NA
    ),
    legend.title = element_text(
      size = 10,
      face = "bold"
    ),
    legend.text = element_text(
      size = 8
    ),
    legend.key.width = grid::unit(
      1.3,
      "cm"
    ),
    plot.margin = margin(
      t = 15,
      r = 15,
      b = 15,
      l = 15
    )
  ) +
  
  guides(
    fill = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(
        alpha = 1
      )
    )
  )


# ------------------------------------------------------------
# 20. Save the map as a PDF
# ------------------------------------------------------------

output_file <- file.path(
  output_directory,
  "conterminous_us_coal_fields_esri_imagery.pdf"
)

ggsave(
  filename = output_file,
  plot = full_us_map,
  device = cairo_pdf,
  width = 14,
  height = 8.5,
  units = "in",
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

message(
  "PDF saved to: ",
  normalizePath(
    output_file,
    mustWork = FALSE
  )
)

# Display the map
print(full_us_map)

