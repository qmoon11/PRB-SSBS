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

tree_file <- file.path(work_dir, "Scedosporium_multilocus_iqtree.rooted.nwk")

taxonomy_file <- file.path(
  work_dir,
  "Scedosporium_taxonomic_mapping.csv"
)

output_pdf <- file.path(
  work_dir,
  "Scedosporium_FULL_TREE_HABITATS.pdf"
)

output_mapping <- file.path(
  work_dir,
  "Scedosporium_tree_metadata.tsv"
)

output_tips <- file.path(
  work_dir,
  "Scedosporium_all_tree_tips.tsv"
)

output_tip_names <- file.path(
  work_dir,
  "Scedosporium_all_tip_names.txt"
)

output_unmatched <- file.path(
  work_dir,
  "Scedosporium_unmatched.tsv"
)

output_bootstraps <- file.path(
  work_dir,
  "Scedosporium_bootstraps.tsv"
)

output_fractions <- file.path(
  work_dir,
  "Scedosporium_taxon_habitat_fractions.tsv"
)

output_extras <- file.path(
  work_dir,
  "Scedosporium_unnamed_columns.tsv"
)

# ================================================================
# SETTINGS
#
# No triangles or collapsed clades.
# All tips remain in the tree and calculations.
# Original root and topology are retained.
# Every tip, including UM1744, uses its metadata habitat.
# No focal marker or focal legend is drawn.
# ================================================================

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

genus_colors <- c(
  "Scedosporium" = "#0072B2",
  "Parascedosporium" = "#009E73",
  "Petriella" = "#D55E00",
  "Lomentospora" = "#6A3D9A"
)

family_color <- "#005F73"

family_mapping <- tribble(
  ~genus, ~family,
  "Scedosporium", "Microascaceae",
  "Parascedosporium", "Microascaceae",
  "Petriella", "Microascaceae",
  "Lomentospora", "Microascaceae"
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

format_tip <- function(label) {
  label |>
    str_replace(
      "^Scedosporium_sp_",
      "Scedosporium sp. "
    ) |>
    str_replace_all("_", " ")
}

# ================================================================
# READ TREE
# ================================================================

if (!file.exists(tree_file)) {
  stop("Tree not found: ", tree_file)
}

if (!file.exists(taxonomy_file)) {
  stop("Metadata not found: ", taxonomy_file)
}

tree <- ape::read.tree(tree_file)

if (!inherits(tree, "phylo")) {
  stop("Expected exactly one phylogenetic tree.")
}

if (anyDuplicated(tree$tip.label)) {
  stop("Duplicate tree tip labels.")
}

if (is.null(tree$edge.length)) {
  stop("Branch lengths are required.")
}

message("Tree tips: ", Ntip(tree))

# ================================================================
# READ CSV WITH POSSIBLE EXTRA FIELDS
#
# Read the header as a regular row first.
# Preserve extra fields for inspection.
# This does not repair fields split by unquoted commas.
# ================================================================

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
  stop("The CSV must contain a header and data records.")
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

message("CSV records read: ", nrow(mapping_raw))

# ================================================================
# HANDLE UNNAMED COLUMNS
#
# Remove empty unnamed columns.
# Preserve populated unnamed columns and export them.
# Extra columns are not used in the analysis.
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
  
  populated_positions <- positions[populated]
  empty_positions <- positions[!populated]
  extra_names <- character(0)
  
  for (i in populated_positions) {
    new_name <- paste0("Unnamed_column_", i)
    
    while (new_name %in% names(mapping_raw)) {
      new_name <- paste0(new_name, "_extra")
    }
    
    names(mapping_raw)[i] <- new_name
    extra_names <- c(extra_names, new_name)
  }
  
  if (length(empty_positions) > 0) {
    mapping_raw <- mapping_raw[
      ,
      -empty_positions,
      drop = FALSE
    ]
  }
  
  if (length(extra_names) > 0) {
    extra_data <- data.frame(
      csv_data_row = seq_len(nrow(mapping_raw)),
      mapping_raw[, extra_names, drop = FALSE],
      check.names = FALSE
    )
    
    write_tsv(extra_data, output_extras)
    
    warning(
      "Populated unnamed columns preserved in: ",
      output_extras,
      ". Inspect for notes or citations split by unquoted commas. ",
      "Extra columns are not used in the analysis.",
      call. = FALSE
    )
  }
}

if (anyDuplicated(names(mapping_raw))) {
  stop("Duplicate metadata headers.")
}

required_columns <- c(
  "Tip Name",
  "genus",
  "species",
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
    "Missing columns: ",
    paste(missing_columns, collapse = ", "),
    "\nCheck the CSV delimiter and header."
  )
}

# ================================================================
# PROCESS HABITAT METADATA
#
# No special habitat assignment for UM1744.
# Use the habitat supplied in the CSV for every tip.
# ================================================================

taxonomy_mapping <- mapping_raw |>
  transmute(
    tree_tip = trimws(`Tip Name`),
    metadata_genus = trimws(genus),
    species = trimws(species),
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

if (anyDuplicated(taxonomy_mapping$tree_tip)) {
  stop("Duplicate tips in metadata.")
}

invalid_habitats <- setdiff(
  unique(taxonomy_mapping$habitat),
  allowed_habitats
)

if (length(invalid_habitats) > 0) {
  stop(
    "Unsupported habitats: ",
    paste(invalid_habitats, collapse = ", ")
  )
}

# ================================================================
# MATCH METADATA TO TREE
#
# Tip prefixes define plotted genus groups.
# Habitat comes only from metadata.
# Missing habitats remain Unknown.
# ================================================================

tip_metadata <- tibble(tree_tip = tree$tip.label) |>
  left_join(
    taxonomy_mapping |>
      mutate(metadata_matched = TRUE),
    by = "tree_tip"
  ) |>
  mutate(
    metadata_matched = coalesce(metadata_matched, FALSE),
    genus = str_extract(tree_tip, "^[^_]+"),
    habitat = factor(
      coalesce(habitat, "Unknown"),
      levels = allowed_habitats
    ),
    display_name = vapply(
      tree_tip,
      format_tip,
      character(1)
    )
  ) |>
  left_join(family_mapping, by = "genus")

if (anyNA(tip_metadata$family)) {
  stop("A tree genus has no family assignment.")
}

genus_mismatches <- tip_metadata |>
  filter(
    !is.na(metadata_genus),
    metadata_genus != genus
  )

if (nrow(genus_mismatches) > 0) {
  warning(
    "Metadata genus differs from tip prefix for: ",
    paste(genus_mismatches$tree_tip, collapse = ", "),
    call. = FALSE
  )
}

unmatched <- tip_metadata |>
  filter(!metadata_matched)

write_tsv(unmatched, output_unmatched)

if (nrow(unmatched) > 0) {
  warning(
    "Unmatched tips assigned Unknown habitat: ",
    paste(unmatched$tree_tip, collapse = ", "),
    call. = FALSE
  )
}

write_tsv(tip_metadata, output_mapping)

message("Habitat counts:")
print(
  tip_metadata |>
    count(habitat, .drop = FALSE),
  n = Inf
)

# Show only habitat categories actually present in the legend.
used_habitats <- allowed_habitats[
  allowed_habitats %in% as.character(tip_metadata$habitat)
]

# ================================================================
# COMPLETE TIP LIST
# ================================================================

all_tip_list <- tip_metadata |>
  arrange(family, genus, tree_tip)

write_tsv(all_tip_list, output_tips)

writeLines(
  all_tip_list$tree_tip,
  output_tip_names,
  useBytes = TRUE
)

message("All tree tips:")
print(all_tip_list, n = Inf, width = Inf)

# ================================================================
# BUILD FULL TREE — NO COLLAPSING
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
  stop("Not all tree tips have plotting coordinates.")
}

tree_depth <- max(tree_data$x, na.rm = TRUE)
tip_offset <- max(tree_depth * 0.015, 0.003)
box_padding <- max(tree_depth * 0.025, 0.005)
label_space <- max(tree_depth * 0.9, 0.2)

# ================================================================
# GENUS BOXES FOR CONTIGUOUS TIP RUNS
#
# Repeated genus headings indicate separate displayed runs,
# not formal taxonomic subdivisions.
# ================================================================

ordered_tips <- label_tip_data |>
  arrange(y) |>
  mutate(
    new_genus_run = row_number() == 1L |
      genus != lag(genus, default = first(genus)),
    genus_run = cumsum(new_genus_run)
  )

genus_boxes <- ordered_tips |>
  group_by(genus_run, genus) |>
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
    heading_x = xmax + tip_offset + label_space,
    heading_y = (ymin + ymax) / 2
  )

# ================================================================
# FAMILY BOX
# ================================================================

family_box <- tibble(
  family = "Microascaceae",
  xmin = -box_padding,
  xmax = max(label_tip_data$x) + 2 * box_padding,
  ymin = min(label_tip_data$y) - 0.75,
  ymax = max(label_tip_data$y) + 0.75
)

family_heading <- tibble(
  x = family_box$xmin,
  y = family_box$ymax + 0.75,
  label = "Family Microascaceae"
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
# DRAW FAMILY BOX, GENUS BOXES, AND TREE
# ================================================================

p_tree <- ggplot() +
  geom_rect(
    data = family_box,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = family_color,
    color = family_color,
    alpha = 0.025,
    linewidth = 1
  )

for (genus_i in unique(genus_boxes$genus)) {
  p_tree <- p_tree +
    geom_rect(
      data = genus_boxes |>
        filter(genus == genus_i),
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      fill = genus_colors[[genus_i]],
      color = genus_colors[[genus_i]],
      alpha = 0.06,
      linewidth = 0.7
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
    linewidth = 0.4,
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
    linewidth = 0.4,
    color = "black"
  )

# ================================================================
# EVERY TIP LABEL, COLORED BY ITS METADATA HABITAT
#
# No special focal marker or focal legend.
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
    size = 3.5,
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

for (genus_i in unique(genus_boxes$genus)) {
  p_tree <- p_tree +
    geom_label(
      data = genus_boxes |>
        filter(genus == genus_i),
      aes(
        x = heading_x,
        y = heading_y,
        label = heading
      ),
      hjust = 0,
      size = 3.3,
      fontface = "bold",
      color = genus_colors[[genus_i]],
      fill = "white",
      label.size = 0
    )
}

p_tree <- p_tree +
  geom_label(
    data = family_heading,
    aes(x = x, y = y, label = label),
    hjust = 0,
    size = 4,
    fontface = "bold",
    color = family_color,
    fill = "white",
    label.size = 0
  )

# ================================================================
# ALL BOOTSTRAPS WITHOUT DECIMAL PLACES
#
# Original values exported.
# Numeric values rounded to whole numbers for plotting.
# Support values are not recalculated.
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
    size = 2.6,
    color = "black"
  )

# ================================================================
# HABITAT FRACTIONS BY FAMILY AND GENUS
#
# All tips counted using their metadata habitats.
# Different isolates count separately.
# Unknown and Mixed remain in the denominator.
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
  "Family: Microascaceae",
  "Genus: Scedosporium",
  "Genus: Parascedosporium",
  "Genus: Petriella",
  "Genus: Lomentospora"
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
#
# Legend shows only habitat categories actually present.
# No separate focal-strain legend.
# ================================================================

p_pies <- ggplot(pie_data) +
  geom_scatterpie(
    aes(x = x, y = y, r = radius),
    cols = allowed_habitats,
    color = "black",
    linewidth = 0.35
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
    size = 3.8,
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
    xlim = c(0.5, 6),
    ylim = c(0.3, nrow(pie_data) + 0.7),
    clip = "off"
  ) +
  labs(
    title = "Habitat composition by family and genus"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 15, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    plot.margin = margin(25, 25, 25, 25)
  )

# ================================================================
# SCALE BAR AND TREE RANGE
# ================================================================

scale_y <- family_box$ymin - 2

p_tree <- p_tree +
  annotate(
    "segment",
    x = 0.01,
    xend = 0.06,
    y = scale_y,
    yend = scale_y,
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = 0.035,
    y = scale_y + 0.55,
    label = "0.05",
    size = 4
  )

tree_xmax <- max(
  genus_boxes$heading_x,
  family_box$xmax
) + max(tree_depth * 0.65, 0.2)

p_tree <- p_tree +
  coord_cartesian(
    xlim = c(
      -2 * box_padding,
      tree_xmax
    ),
    ylim = c(
      scale_y - 1,
      family_heading$y + 1
    ),
    clip = "off"
  ) +
  labs(
    title = "Scedosporium phylogeny",
    subtitle = paste(
      "All tips expanded; genus and family boxes;",
      "metadata habitats; whole-number support labels"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_classic() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 11, color = "black"),
    legend.position = "none",
    plot.title = element_text(size = 17, face = "bold"),
    plot.subtitle = element_text(size = 10),
    plot.margin = margin(25, 40, 25, 25)
  )

# ================================================================
# COMBINE AND SAVE
#
# Existing outputs are overwritten.
# Input Newick and CSV files are not modified.
# ================================================================

final_plot <- (
  p_tree +
    p_pies +
    plot_layout(
      widths = c(2.4, 1),
      guides = "collect"
    )
) &
  theme(legend.position = "bottom")

print(final_plot)

ggsave(
  filename = output_pdf,
  plot = final_plot,
  width = 26,
  height = 12,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

message("Saved PDF: ", normalizePath(output_pdf))
message("Saved metadata: ", output_mapping)
message("Saved complete tip list: ", output_tips)
message("Saved plain-text tip names: ", output_tip_names)
message("Saved unmatched tips: ", output_unmatched)
message("Saved bootstrap labels: ", output_bootstraps)
message("Saved habitat fractions: ", output_fractions)

# Optional viewers:
# View(mapping_raw)
# View(all_tip_list)
# View(genus_boxes)
# View(habitat_fractions)