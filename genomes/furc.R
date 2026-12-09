# ================================================================
# PACKAGES
# ================================================================

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(scatterpie)
library(patchwork)

# ================================================================
# PATHS
# ================================================================

work_dir <- "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies"

tree_file <- file.path(
  work_dir,
  "Plectosphaerellaceae_multilocus_iqtree.rooted.nwk"
)

taxonomy_file <- file.path(
  work_dir,
  "Furc_taxonomic_mapping.csv"
)

output_pdf <- file.path(
  work_dir,
  "Plectosphaerellaceae_FULL_TREE_HABITATS.pdf"
)

output_mapping <- file.path(
  work_dir,
  "Plectosphaerellaceae_tree_metadata.tsv"
)

output_tips <- file.path(
  work_dir,
  "Plectosphaerellaceae_all_tree_tips.tsv"
)

output_tip_names <- file.path(
  work_dir,
  "Plectosphaerellaceae_all_tip_names.txt"
)

output_unmatched <- file.path(
  work_dir,
  "Plectosphaerellaceae_unmatched.tsv"
)

output_bootstraps <- file.path(
  work_dir,
  "Plectosphaerellaceae_bootstraps.tsv"
)

output_fractions <- file.path(
  work_dir,
  "Plectosphaerellaceae_taxon_habitat_fractions.tsv"
)

output_extras <- file.path(
  work_dir,
  "Plectosphaerellaceae_unnamed_columns.tsv"
)

output_boxes <- file.path(
  work_dir,
  "Plectosphaerellaceae_display_boxes.tsv"
)

# ================================================================
# SETTINGS
#
# No collapsed clades or excluded tips.
# Original root and branch lengths retained.
# Genus, family, and habitats come from metadata.
# No special focal marker or focal legend.
# ================================================================

# Use "UTF-8" if exported explicitly as CSV UTF-8.
csv_encoding <- "windows-1252"

allowed_habitats <- c(
  "Terrestrial",
  "Marine",
  "Aquatic",
  "Subsurface",
  "This study",
  "Mixed",
  "Unknown"
)

habitat_colors <- c(
  "Terrestrial" = "#2E7D32",
  "Marine" = "#0057B8",
  "Aquatic" = "#00A6A6",
  "Subsurface" = "#8B5A2B",
  "This study" = "#D7191C",
  "Mixed" = "#984EA3",
  "Unknown" = "#8C8C8C"
)

# ================================================================
# HELPERS
# ================================================================

write_tsv <- function(data, path) {
  write.table(
    data,
    path,
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    na = ""
  )
}

format_tip <- function(label) {
  label |>
    str_replace("_sp_", " sp. ") |>
    str_replace_all("_", " ")
}

format_bootstrap <- function(value) {
  if (is.na(value) || trimws(value) == "") {
    return(NA_character_)
  }
  
  pieces <- strsplit(
    trimws(value),
    "/",
    fixed = TRUE
  )[[1]]
  
  formatted <- vapply(
    pieces,
    function(piece) {
      number <- suppressWarnings(
        as.numeric(trimws(piece))
      )
      
      if (!is.na(number)) {
        sprintf("%.0f", number)
      } else {
        trimws(piece)
      }
    },
    character(1)
  )
  
  paste(formatted, collapse = "/")
}

standardize_header <- function(header) {
  key <- tolower(trimws(header))
  
  case_when(
    key %in% c("tip name", "full tip name", "tree_tip") ~ "Tip Name",
    key == "genus" ~ "genus",
    key == "species" ~ "species",
    key == "family" ~ "family",
    key %in% c("habitat", "habitat type") ~ "Habitat",
    key %in% c("habitat other", "habitat notes") ~ "Habitat Other",
    key %in% c("short citation", "citation") ~ "Short citation",
    TRUE ~ header
  )
}

# ================================================================
# READ TREE
# ================================================================

if (!file.exists(tree_file)) {
  stop("Tree not found: ", tree_file)
}

tree <- ape::read.tree(tree_file)

if (!inherits(tree, "phylo")) {
  stop("Expected exactly one phylogenetic tree.")
}

if (anyDuplicated(tree$tip.label)) {
  stop("Duplicate tree tip labels.")
}

if (is.null(tree$edge.length)) {
  stop("The tree must contain branch lengths.")
}

message("Tree tips: ", Ntip(tree))

writeLines(
  sort(tree$tip.label),
  output_tip_names,
  useBytes = TRUE
)

# ================================================================
# KEEP ONLY THE REQUESTED DISPLAYED TIP RANGE
#
# Inclusive range:
# Plectosphaerella_oratosquillae
# through Brunneochlamydosporium_nepalense
#
# Use the same ggtree ordering as the original figure.
# Prune before metadata joins, boxes, and habitat calculations.
# Original Newick file is not modified.
# ================================================================

range_endpoints <- c(
  "Plectosphaerella_oratosquillae",
  "Brunneochlamydosporium_nepalense"
)

missing_endpoints <- setdiff(
  range_endpoints,
  tree$tip.label
)

if (length(missing_endpoints) > 0) {
  stop(
    "Requested range endpoints missing from tree: ",
    paste(missing_endpoints, collapse = ", ")
  )
}

# Get the original figure's vertical tip order.
range_plot <- ggtree(
  tree,
  layout = "rectangular"
)

original_tip_positions <- range_plot$data |>
  filter(isTip) |>
  select(
    tree_tip = label,
    y
  )

endpoint_positions <- original_tip_positions |>
  filter(tree_tip %in% range_endpoints)

range_ymin <- min(endpoint_positions$y)
range_ymax <- max(endpoint_positions$y)

retained_tip_positions <- original_tip_positions |>
  filter(
    y >= range_ymin,
    y <= range_ymax
  ) |>
  arrange(desc(y))

retained_tips <- retained_tip_positions$tree_tip

removed_tips <- setdiff(
  tree$tip.label,
  retained_tips
)

tree <- ape::keep.tip(
  tree,
  tip = retained_tips
)

message(
  "Retained tips in requested range: ",
  Ntip(tree)
)

message(
  "Removed tips outside requested range: ",
  length(removed_tips)
)

print(
  retained_tip_positions |>
    select(tree_tip),
  n = Inf
)

# Optional record of the retained range.
write.table(
  retained_tip_positions,
  file.path(
    work_dir,
    "Furc_retained_tip_range.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

# ================================================================
# READ METADATA CSV
#
# Read the header as a regular row to preserve extra CSV fields.
# Extra fields are not automatically merged into notes or citations.
# ================================================================

if (!file.exists(taxonomy_file)) {
  stop(
    "Metadata not found: ",
    taxonomy_file,
    "\nTree tip names were saved to: ",
    output_tip_names
  )
}

mapping_import <- read.csv(
  taxonomy_file,
  header = FALSE,
  sep = ",",
  quote = "\"",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = "character",
  fileEncoding = csv_encoding,
  na.strings = c("", "NA"),
  fill = TRUE,
  row.names = NULL
)

if (nrow(mapping_import) < 2) {
  stop("Metadata must contain a header and data records.")
}

csv_headers <- as.character(
  unlist(mapping_import[1, ], use.names = FALSE)
)

csv_headers[is.na(csv_headers)] <- ""

mapping_raw <- mapping_import[-1, , drop = FALSE]

names(mapping_raw) <- trimws(
  sub("^\ufeff", "", csv_headers)
)

rownames(mapping_raw) <- NULL

message("Metadata records read: ", nrow(mapping_raw))

# ================================================================
# HANDLE UNNAMED COLUMNS
# ================================================================

blank_header <- is.na(names(mapping_raw)) |
  trimws(names(mapping_raw)) == ""

if (any(blank_header)) {
  positions <- which(blank_header)
  
  populated <- vapply(
    positions,
    function(i) {
      values <- mapping_raw[[i]]
      any(!is.na(values) & trimws(values) != "")
    },
    logical(1)
  )
  
  extra_names <- character(0)
  
  for (i in positions[populated]) {
    new_name <- paste0("Unnamed_column_", i)
    
    while (new_name %in% names(mapping_raw)) {
      new_name <- paste0(new_name, "_extra")
    }
    
    names(mapping_raw)[i] <- new_name
    extra_names <- c(extra_names, new_name)
  }
  
  empty_positions <- positions[!populated]
  
  if (length(empty_positions) > 0) {
    mapping_raw <- mapping_raw[
      ,
      -empty_positions,
      drop = FALSE
    ]
  }
  
  if (length(extra_names) > 0) {
    write_tsv(
      data.frame(
        csv_data_row = seq_len(nrow(mapping_raw)),
        mapping_raw[, extra_names, drop = FALSE],
        check.names = FALSE
      ),
      output_extras
    )
    
    warning(
      "Populated unnamed columns preserved in: ",
      output_extras,
      ". Inspect for fields split by unquoted commas. ",
      "These extra columns are not used in calculations.",
      call. = FALSE
    )
  }
}

names(mapping_raw) <- standardize_header(names(mapping_raw))

if (anyDuplicated(names(mapping_raw))) {
  stop("Duplicate metadata headers after standardization.")
}

required_columns <- c(
  "Tip Name",
  "genus",
  "species",
  "family",
  "Habitat",
  "Habitat Other",
  "Short citation"
)

missing_columns <- setdiff(
  required_columns,
  names(mapping_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# ================================================================
# PROCESS METADATA
#
# No family or habitat is inferred from the tree filename.
# ================================================================

taxonomy_mapping <- mapping_raw |>
  transmute(
    tree_tip = trimws(`Tip Name`),
    genus = trimws(genus),
    species = trimws(species),
    family = trimws(family),
    habitat_original = trimws(Habitat),
    habitat_notes = trimws(`Habitat Other`),
    short_citation = trimws(`Short citation`)
  ) |>
  mutate(
    across(everything(), ~ na_if(.x, "")),
    habitat = case_when(
      habitat_original == "Freshwater aquatic" ~ "Aquatic",
      habitat_original == "Subterranean" ~ "Subsurface",
      is.na(habitat_original) ~ "Unknown",
      TRUE ~ habitat_original
    )
  ) |>
  filter(!is.na(tree_tip))

if (nrow(taxonomy_mapping) == 0) {
  stop("No metadata records were parsed.")
}

duplicate_tips <- taxonomy_mapping |>
  count(tree_tip) |>
  filter(n > 1)

if (nrow(duplicate_tips) > 0) {
  stop(
    "Duplicate metadata tip names: ",
    paste(duplicate_tips$tree_tip, collapse = ", ")
  )
}

invalid_habitats <- setdiff(
  unique(taxonomy_mapping$habitat),
  allowed_habitats
)

if (length(invalid_habitats) > 0) {
  stop(
    "Unsupported habitat values: ",
    paste(invalid_habitats, collapse = ", ")
  )
}

# ================================================================
# MATCH METADATA TO TREE
#
# Missing metadata is reported, not fabricated.
# Missing genus falls back to the tip prefix for display.
# Missing family is Unassigned.
# Missing habitat is Unknown.
# ================================================================

tip_metadata <- tibble(tree_tip = tree$tip.label) |>
  left_join(
    taxonomy_mapping |>
      mutate(metadata_matched = TRUE),
    by = "tree_tip"
  ) |>
  mutate(
    metadata_matched = coalesce(metadata_matched, FALSE),
    genus = coalesce(
      genus,
      str_extract(tree_tip, "^[^_]+")
    ),
    family = coalesce(family, "Unassigned"),
    habitat = factor(
      coalesce(habitat, "Unknown"),
      levels = allowed_habitats
    ),
    display_name = vapply(
      tree_tip,
      format_tip,
      character(1)
    )
  )

unmatched <- tip_metadata |>
  filter(!metadata_matched)

write_tsv(unmatched, output_unmatched)

if (nrow(unmatched) > 0) {
  warning(
    nrow(unmatched),
    " tree tips have no matching metadata. ",
    "They remain in the tree with Unknown habitat ",
    "and Unassigned family. See: ",
    output_unmatched,
    call. = FALSE
  )
  
  print(
    unmatched |>
      select(tree_tip, genus, family, habitat),
    n = Inf
  )
}

unassigned_families <- tip_metadata |>
  filter(family == "Unassigned")

if (nrow(unassigned_families) > 0) {
  warning(
    "Family remains Unassigned for ",
    nrow(unassigned_families),
    " tips.",
    call. = FALSE
  )
}

write_tsv(tip_metadata, output_mapping)

all_tip_list <- tip_metadata |>
  arrange(family, genus, tree_tip)

write_tsv(all_tip_list, output_tips)

message("Complete tip metadata:")
print(all_tip_list, n = Inf, width = Inf)

message("Habitat counts:")
print(
  tip_metadata |> count(habitat, .drop = FALSE),
  n = Inf
)

used_habitats <- allowed_habitats[
  allowed_habitats %in% as.character(tip_metadata$habitat)
]

# ================================================================
# BUILD FULL TREE
#
# No collapsing, pruning, or rerooting.
# ================================================================

base_tree <- ggtree(
  tree,
  layout = "rectangular"
)

tree_data <- base_tree$data

label_tip_data <- tree_data |>
  filter(
    isTip,
    is.finite(x),
    is.finite(y)
  ) |>
  left_join(
    tip_metadata,
    by = c("label" = "tree_tip")
  )

if (nrow(label_tip_data) != Ntip(tree)) {
  stop("Not all tips have valid plotting coordinates.")
}

tree_depth <- max(tree_data$x, na.rm = TRUE)
tip_offset <- max(tree_depth * 0.015, 0.003)
box_padding <- max(tree_depth * 0.02, 0.005)

# Heading columns to the right of tip names.
tip_label_space <- max(tree_depth * 0.55, 0.25)
genus_heading_x <- tree_depth + tip_label_space
family_heading_x <- genus_heading_x +
  max(tree_depth * 0.35, 0.2)

# ================================================================
# GENUS AND FAMILY BOX COLORS
# ================================================================

genus_names <- sort(unique(tip_metadata$genus))
family_names <- sort(unique(tip_metadata$family))

genus_colors <- setNames(
  grDevices::hcl.colors(
    length(genus_names),
    palette = "Dark 3"
  ),
  genus_names
)

family_colors <- setNames(
  grDevices::hcl.colors(
    length(family_names),
    palette = "Dark 3"
  ),
  family_names
)

if ("Unassigned" %in% family_names) {
  family_colors["Unassigned"] <- "#8C8C8C"
}

# ================================================================
# CONTIGUOUS GENUS AND FAMILY BOXES
#
# Repeated headings indicate separate displayed tip runs.
# They do not establish taxonomic subdivisions or monophyly.
# ================================================================

ordered_tips <- label_tip_data |>
  arrange(y) |>
  mutate(
    genus_run = cumsum(
      row_number() == 1L |
        genus != lag(genus, default = first(genus)) |
        family != lag(family, default = first(family))
    ),
    family_run = cumsum(
      row_number() == 1L |
        family != lag(family, default = first(family))
    )
  )

genus_boxes <- ordered_tips |>
  group_by(genus_run, genus, family) |>
  summarise(
    number_of_tips = n(),
    xmin = 0,
    xmax = max(x) + box_padding,
    ymin = min(y) - 0.40,
    ymax = max(y) + 0.40,
    .groups = "drop"
  ) |>
  mutate(
    heading = paste0("Genus ", genus),
    heading_x = genus_heading_x,
    heading_y = (ymin + ymax) / 2
  )

family_boxes <- ordered_tips |>
  group_by(family_run, family) |>
  summarise(
    number_of_tips = n(),
    xmin = -box_padding,
    xmax = max(x) + 2 * box_padding,
    ymin = min(y) - 0.48,
    ymax = max(y) + 0.48,
    .groups = "drop"
  ) |>
  mutate(
    heading = paste0("Family ", family),
    heading_x = family_heading_x,
    heading_y = (ymin + ymax) / 2
  )

write_tsv(
  bind_rows(
    genus_boxes |>
      transmute(
        rank = "Genus",
        name = genus,
        number_of_tips,
        xmin,
        xmax,
        ymin,
        ymax
      ),
    family_boxes |>
      transmute(
        rank = "Family",
        name = family,
        number_of_tips,
        xmin,
        xmax,
        ymin,
        ymax
      )
  ),
  output_boxes
)

# ================================================================
# TREE SEGMENTS
# ================================================================

branches <- tree_data |>
  filter(node != parent) |>
  left_join(
    tree_data |>
      select(
        parent = node,
        parent_x = x,
        parent_y = y
      ),
    by = "parent"
  )

# ================================================================
# DRAW BOXES FIRST, THEN TREE
# ================================================================

p_tree <- ggplot()

for (family_i in family_names) {
  p_tree <- p_tree +
    geom_rect(
      data = family_boxes |> filter(family == family_i),
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      fill = family_colors[[family_i]],
      color = family_colors[[family_i]],
      alpha = 0.025,
      linewidth = 1,
      show.legend = FALSE
    )
}

for (genus_i in genus_names) {
  p_tree <- p_tree +
    geom_rect(
      data = genus_boxes |> filter(genus == genus_i),
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      fill = genus_colors[[genus_i]],
      color = genus_colors[[genus_i]],
      alpha = 0.06,
      linewidth = 0.65,
      show.legend = FALSE
    )
}

p_tree <- p_tree +
  geom_segment(
    data = branches,
    aes(
      x = parent_x,
      xend = x,
      y = y,
      yend = y
    ),
    linewidth = 0.35,
    color = "black"
  ) +
  geom_segment(
    data = branches,
    aes(
      x = parent_x,
      xend = parent_x,
      y = parent_y,
      yend = y
    ),
    linewidth = 0.35,
    color = "black"
  )

# ================================================================
# EVERY TIP COLORED BY METADATA HABITAT
# ================================================================

p_tree <- p_tree +
  geom_text(
    data = label_tip_data,
    aes(
      x = x + tip_offset,
      y = y,
      label = display_name,
      color = habitat
    ),
    hjust = 0,
    vjust = 0.5,
    size = 3.1,
    fontface = "italic",
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = habitat_colors,
    limits = allowed_habitats,
    guide = "none"
  )

# ================================================================
# GENUS AND FAMILY HEADINGS
# ================================================================

for (genus_i in genus_names) {
  p_tree <- p_tree +
    geom_text(
      data = genus_boxes |> filter(genus == genus_i),
      aes(
        x = heading_x,
        y = heading_y,
        label = heading
      ),
      hjust = 0,
      size = 2.8,
      fontface = "bold",
      color = genus_colors[[genus_i]]
    )
}

for (family_i in family_names) {
  p_tree <- p_tree +
    geom_text(
      data = family_boxes |> filter(family == family_i),
      aes(
        x = heading_x,
        y = heading_y,
        label = heading
      ),
      hjust = 0,
      size = 3.1,
      fontface = "bold",
      color = family_colors[[family_i]]
    )
}

# ================================================================
# ALL AVAILABLE BOOTSTRAPS WITHOUT DECIMAL PLACES
#
# Original support labels are retained in the exported table.
# Values are not re-estimated.
# ================================================================

bootstrap_data <- tree_data |>
  filter(!isTip) |>
  transmute(
    node,
    x,
    y,
    original_support = as.character(label),
    support_label = vapply(
      as.character(label),
      format_bootstrap,
      character(1)
    )
  ) |>
  filter(
    !is.na(support_label),
    support_label != ""
  )

write_tsv(bootstrap_data, output_bootstraps)

p_tree <- p_tree +
  geom_text(
    data = bootstrap_data,
    aes(
      x = x,
      y = y,
      label = support_label
    ),
    hjust = 1.1,
    vjust = -0.45,
    size = 2.2,
    color = "black"
  )

# ================================================================
# HABITAT FRACTIONS BY FAMILY AND GENUS
#
# All tips counted.
# Different isolate tips count separately.
# Unknown and Mixed remain separate categories.
# Unassigned family is reported as its own group.
# ================================================================

taxon_membership <- bind_rows(
  tip_metadata |>
    transmute(
      taxon_rank = "Family",
      taxon_name = family,
      tree_tip,
      habitat
    ),
  tip_metadata |>
    transmute(
      taxon_rank = "Genus",
      taxon_name = genus,
      tree_tip,
      habitat
    )
)

habitat_fractions <- taxon_membership |>
  count(
    taxon_rank,
    taxon_name,
    habitat,
    name = "n"
  ) |>
  group_by(taxon_rank, taxon_name) |>
  complete(
    habitat = factor(
      allowed_habitats,
      levels = allowed_habitats
    ),
    fill = list(n = 0L)
  ) |>
  mutate(
    total = sum(n),
    fraction = n / total
  ) |>
  ungroup()

write_tsv(habitat_fractions, output_fractions)

taxon_order <- c(
  paste0("Family: ", family_names),
  paste0("Genus: ", genus_names)
)

pie_data <- habitat_fractions |>
  select(
    taxon_rank,
    taxon_name,
    habitat,
    total,
    fraction
  ) |>
  pivot_wider(
    names_from = habitat,
    values_from = fraction,
    values_fill = 0
  ) |>
  mutate(
    display_name = paste0(taxon_rank, ": ", taxon_name),
    display_name = factor(
      display_name,
      levels = rev(taxon_order)
    )
  ) |>
  arrange(display_name) |>
  mutate(
    x = 1,
    y = row_number(),
    radius = 0.31
  )

# ================================================================
# HABITAT CIRCLE PANEL
# ================================================================

p_pies <- ggplot(pie_data) +
  geom_scatterpie(
    aes(x = x, y = y, r = radius),
    cols = allowed_habitats,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      x = 1.45,
      y = y,
      label = paste0(
        as.character(display_name),
        " (n = ",
        total,
        ")"
      )
    ),
    hjust = 0,
    size = 3.2,
    fontface = "bold"
  ) +
  scale_fill_manual(
    name = "Habitat",
    values = habitat_colors,
    limits = allowed_habitats,
    breaks = used_habitats,
    drop = FALSE
  ) +
  coord_fixed(
    xlim = c(0.5, 7),
    ylim = c(0.3, nrow(pie_data) + 0.7),
    clip = "off"
  ) +
  labs(
    title = "Habitat composition by family and genus"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(
      size = 15,
      face = "bold"
    ),
    legend.position = "bottom",
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    legend.text = element_text(size = 11),
    plot.margin = margin(25, 25, 25, 25)
  )

# ================================================================
# SCALE BAR AND TREE RANGE
# ================================================================

scale_y <- min(family_boxes$ymin) - 2
scale_width <- 0.1
scale_x <- 0.02

p_tree <- p_tree +
  annotate(
    "segment",
    x = scale_x,
    xend = scale_x + scale_width,
    y = scale_y,
    yend = scale_y,
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = scale_x + scale_width / 2,
    y = scale_y + 0.65,
    label = "0.1",
    size = 4
  ) +
  coord_cartesian(
    xlim = c(
      -2 * box_padding,
      family_heading_x + max(tree_depth * 0.45, 0.3)
    ),
    ylim = c(
      scale_y - 1,
      max(family_boxes$ymax) + 1
    ),
    clip = "off"
  ) +
  labs(
    title = "Plectosphaerellaceae multilocus phylogeny",
    subtitle = paste(
      "All tips expanded; genus and family boxes;",
      "habitats and taxonomy from metadata"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_classic() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    plot.title = element_text(
      size = 17,
      face = "bold"
    ),
    plot.subtitle = element_text(size = 10),
    legend.position = "none",
    plot.margin = margin(25, 40, 25, 25)
  )

# ================================================================
# COMBINE AND SAVE
#
# Existing output files are overwritten.
# Input Newick and CSV files are not modified.
# ================================================================

final_plot <- (
  p_tree +
    p_pies +
    plot_layout(
      widths = c(3, 1.2),
      guides = "collect"
    )
) &
  theme(legend.position = "bottom")

plot_height <- max(
  16,
  Ntip(tree) * 0.23,
  nrow(pie_data) * 0.40
)

print(final_plot)

ggsave(
  filename = output_pdf,
  plot = final_plot,
  width = 32,
  height = plot_height,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

message("Saved PDF: ", normalizePath(output_pdf))
message("Saved metadata: ", output_mapping)
message("Saved all tips: ", output_tips)
message("Saved tip names: ", output_tip_names)
message("Saved unmatched tips: ", output_unmatched)
message("Saved bootstraps: ", output_bootstraps)
message("Saved habitat fractions: ", output_fractions)
message("Saved display boxes: ", output_boxes)

# Optional viewers:
# View(mapping_raw)
# View(all_tip_list)
# View(genus_boxes)
# View(family_boxes)
# View(habitat_fractions)