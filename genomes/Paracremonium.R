# ================================================================
# PACKAGES
# ================================================================

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(scatterpie)
library(patchwork)

# ================================================================
# PATHS
#
# Save the supplied Newick and metadata under these filenames.
# Change these paths if your actual filenames differ.
# ================================================================

work_dir <- "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies"

tree_file <- file.path(work_dir, "Paracremonium_multilocus_iqtree.rooted.nwk")

taxonomy_file <- file.path(
  work_dir,
  "Paracremonium_taxonomic_mapping.csv"
)

output_pdf <- file.path(
  work_dir,
  "Paracremonium_MAPPING_FINAL.pdf"
)

output_mapping <- file.path(
  work_dir,
  "Paracremonium_tree_taxonomy.tsv"
)

output_unmatched <- file.path(
  work_dir,
  "Paracremonium_unmatched_mapping.tsv"
)

output_habitats <- file.path(
  work_dir,
  "Paracremonium_habitats.tsv"
)

output_groups <- file.path(
  work_dir,
  "Paracremonium_collapsed_groups.tsv"
)

output_group_tips <- file.path(
  work_dir,
  "Paracremonium_collapsed_group_tips.tsv"
)

output_fractions <- file.path(
  work_dir,
  "Paracremonium_taxon_habitat_fractions.tsv"
)

output_bootstraps <- file.path(
  work_dir,
  "Paracremonium_all_bootstrap_labels.tsv"
)

# ================================================================
# SETTINGS
# ================================================================

focal_tip <- "Paracremonium_sp_UM1742"

# No tips are excluded by default.
excluded_tips <- character(0)

# Use the encoding appropriate for your saved CSV.
# If exported explicitly as CSV UTF-8, change this to "UTF-8".
csv_encoding <- "windows-1252"

allowed_habitats <- c(
  "Terrestrial",
  "Marine",
  "Aquatic",
  "Subsurface",
  "This study",
  "Unknown"
)

habitat_colors <- c(
  "Terrestrial" = "#2E7D32",
  "Marine" = "#0057B8",
  "Aquatic" = "#00A6A6",
  "Subsurface" = "#8B5A2B",
  "This study" = "#D7191C",
  "Unknown" = "#8C8C8C"
)

write_tsv <- function(data, path) {
  write.table(
    data,
    path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

# ================================================================
# INPUT CHECKS AND TREE
# ================================================================

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file)
}

if (!file.exists(taxonomy_file)) {
  stop("Metadata CSV not found: ", taxonomy_file)
}

tree <- ape::read.tree(tree_file)

if (!inherits(tree, "phylo")) {
  stop("The Newick file must contain exactly one tree.")
}

if (anyDuplicated(tree$tip.label)) {
  stop("Duplicate tree tip labels.")
}

if (focal_tip %in% excluded_tips) {
  stop("The focal tip cannot be excluded.")
}

tips_to_drop <- intersect(excluded_tips, tree$tip.label)

if (length(tips_to_drop) > 0) {
  tree <- ape::drop.tip(tree, tips_to_drop)
}

if (!(focal_tip %in% tree$tip.label)) {
  stop("Focal tip absent from tree: ", focal_tip)
}

message("Retained tree tips: ", Ntip(tree))

# ================================================================
# READ METADATA CSV
# ================================================================

mapping_raw <- read.csv(
  taxonomy_file,
  header = TRUE,
  sep = ",",
  quote = "\"",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = "character",
  fileEncoding = csv_encoding,
  na.strings = c("", "NA"),
  fill = FALSE
)

names(mapping_raw) <- trimws(
  sub("^\ufeff", "", names(mapping_raw))
)

# Remove empty unnamed columns, such as a trailing CSV column.
blank_header <- is.na(names(mapping_raw)) |
  trimws(names(mapping_raw)) == ""

if (any(blank_header)) {
  unnamed_columns <- which(blank_header)
  
  contains_data <- vapply(
    unnamed_columns,
    function(i) {
      values <- as.character(mapping_raw[[i]])
      any(!is.na(values) & trimws(values) != "")
    },
    logical(1)
  )
  
  if (any(contains_data)) {
    stop(
      "Unnamed CSV columns contain data. Column positions: ",
      paste(unnamed_columns[contains_data], collapse = ", ")
    )
  }
  
  mapping_raw <- mapping_raw[, !blank_header, drop = FALSE]
}

if (anyDuplicated(names(mapping_raw))) {
  stop("Duplicate metadata column headers.")
}

required_columns <- c(
  "Subtree",
  "Full tip name",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus",
  "Species",
  "Other",
  "Habitat",
  "Habitat Other",
  "Source"
)

missing_columns <- setdiff(required_columns, names(mapping_raw))

if (length(missing_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# ================================================================
# PROCESS METADATA
#
# Preserve original habitat labels and provenance.
# Habitat Other describes the habitat but does not override Habitat.
# ================================================================

taxonomy_mapping <- mapping_raw |>
  transmute(
    subtree = trimws(Subtree),
    tree_tip = trimws(`Full tip name`),
    phylum = trimws(Phylum),
    class = trimws(Class),
    order = trimws(Order),
    family = trimws(Family),
    genus = trimws(Genus),
    species = trimws(Species),
    other = trimws(Other),
    habitat_original = trimws(Habitat),
    habitat_notes = trimws(`Habitat Other`),
    source = trimws(Source)
  ) |>
  mutate(across(everything(), ~ na_if(.x, ""))) |>
  filter(
    !is.na(tree_tip),
    subtree == focal_tip,
    !(tree_tip %in% excluded_tips)
  ) |>
  mutate(
    habitat = case_when(
      habitat_original == "Freshwater aquatic" ~ "Aquatic",
      habitat_original == "Subterranean" ~ "Subsurface",
      is.na(habitat_original) ~ "Unknown",
      TRUE ~ habitat_original
    )
  )

if (nrow(taxonomy_mapping) == 0) {
  stop("No metadata records found for subtree: ", focal_tip)
}

duplicates <- taxonomy_mapping |>
  count(tree_tip) |>
  filter(n > 1)

if (nrow(duplicates) > 0) {
  stop(
    "Duplicate metadata tips: ",
    paste(duplicates$tree_tip, collapse = ", ")
  )
}

incomplete <- taxonomy_mapping |>
  filter(
    is.na(family) |
      is.na(genus) |
      is.na(species)
  )

if (nrow(incomplete) > 0) {
  stop(
    "Missing family, genus, or species for: ",
    paste(incomplete$tree_tip, collapse = ", ")
  )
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

tip_taxonomy <- tibble(tree_tip = tree$tip.label) |>
  left_join(taxonomy_mapping, by = "tree_tip")

unmatched_tips <- tip_taxonomy |>
  filter(is.na(genus) | is.na(family))

write_tsv(unmatched_tips, output_unmatched)

if (nrow(unmatched_tips) > 0) {
  warning(
    "Unmatched tree tips: ",
    paste(unmatched_tips$tree_tip, collapse = ", "),
    call. = FALSE
  )
}

tip_taxonomy <- tip_taxonomy |>
  mutate(habitat = coalesce(habitat, "Unknown"))

write_tsv(tip_taxonomy, output_mapping)

habitat_data <- tip_taxonomy |>
  transmute(
    full_tip_name = tree_tip,
    species,
    habitat = factor(habitat, levels = allowed_habitats),
    habitat_original,
    habitat_notes,
    source
  )

write_tsv(habitat_data, output_habitats)

message("Habitat counts:")
print(habitat_data |> count(habitat, .drop = FALSE))

# ================================================================
# TREE HELPERS
# ================================================================

children_of <- function(phy, node) {
  phy$edge[phy$edge[, 1] == node, 2]
}

descendant_nodes <- function(phy, node) {
  nodes <- node
  queue <- node
  
  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]
    
    children <- children_of(phy, current)
    nodes <- c(nodes, children)
    queue <- c(queue, children[children > Ntip(phy)])
  }
  
  unique(nodes)
}

descendant_tip_labels <- function(phy, node) {
  nodes <- descendant_nodes(phy, node)
  phy$tip.label[sort(nodes[nodes <= Ntip(phy)])]
}

shared_value <- function(values) {
  if (
    length(values) == 0 ||
    anyNA(values) ||
    any(values == "")
  ) {
    return(NA_character_)
  }
  
  values <- unique(values)
  
  if (length(values) == 1) values[[1]] else NA_character_
}

parent_lookup <- setNames(tree$edge[, 1], tree$edge[, 2])

is_descendant_node <- function(descendant, ancestor) {
  current <- descendant
  
  while (as.character(current) %in% names(parent_lookup)) {
    current <- unname(parent_lookup[as.character(current)])
    
    if (current == ancestor) {
      return(TRUE)
    }
  }
  
  FALSE
}

# ================================================================
# FOCAL TAXONOMY
# ================================================================

focal_taxonomy <- tip_taxonomy |>
  filter(tree_tip == focal_tip)

if (
  nrow(focal_taxonomy) != 1 ||
  is.na(focal_taxonomy$genus) ||
  is.na(focal_taxonomy$family)
) {
  stop("Focal taxonomy is missing.")
}

focal_genus <- focal_taxonomy$genus[1]
focal_family <- focal_taxonomy$family[1]

focal_genus_tips <- tip_taxonomy |>
  filter(genus == focal_genus) |>
  pull(tree_tip)

focal_family_tips <- tip_taxonomy |>
  filter(family == focal_family) |>
  pull(tree_tip)

message("Focal placement: ", focal_family, " / ", focal_genus)

# ================================================================
# NODE TAXONOMY
# ================================================================

internal_nodes <- seq.int(
  Ntip(tree) + 1,
  Ntip(tree) + tree$Nnode
)

node_taxonomy <- map_dfr(
  internal_nodes,
  function(node_i) {
    tips <- descendant_tip_labels(tree, node_i)
    
    metadata <- tip_taxonomy |>
      filter(tree_tip %in% tips)
    
    tibble(
      node = node_i,
      number_of_tips = length(tips),
      contains_focal_genus = any(tips %in% focal_genus_tips),
      family = shared_value(metadata$family),
      genus = shared_value(metadata$genus)
    )
  }
)

# ================================================================
# BUILD FULL TREE — NO COLLAPSING
# ================================================================

p_tree <- ggtree(
  tree,
  layout = "rectangular"
)

uncollapsed_data <- p_tree$data
plot_data <- p_tree$data

# Empty collapse table keeps downstream code compatible.
collapse_table <- tibble(
  node = integer(),
  number_of_tips = integer(),
  contains_focal_genus = logical(),
  family = character(),
  genus = character(),
  collapse_rank = character(),
  collapse_name = character(),
  rank_priority = integer(),
  copy_number = integer(),
  copy_total = integer(),
  suffix = character(),
  label = character(),
  fill_color = character()
)

write_tsv(collapse_table, output_groups)
# ================================================================
# EXPORT ALL TRIANGLE MEMBERSHIP
# ================================================================

group_membership <- tibble(
  collapsed_group = character(),
  collapsed_node = integer(),
  tree_tip = character()
)

if (nrow(collapse_table) > 0) {
  group_membership <- map_dfr(
    seq_len(nrow(collapse_table)),
    function(i) {
      tibble(
        collapsed_group = collapse_table$label[i],
        collapsed_node = collapse_table$node[i],
        tree_tip = descendant_tip_labels(
          tree,
          collapse_table$node[i]
        )
      )
    }
  )
}

group_tip_details <- group_membership |>
  left_join(tip_taxonomy, by = "tree_tip") |>
  arrange(collapsed_group, tree_tip)

write_tsv(group_tip_details, output_group_tips)

# ================================================================
# ALL UNCOLLAPSED TIP LABELS
# ================================================================

collapsed_tips <- unique(group_membership$tree_tip)

format_tip <- function(label) {
  if (label == focal_tip) {
    return("Paracremonium sp. UM1742")
  }
  
  str_replace_all(label, "_", " ")
}

label_tip_data <- plot_data |>
  filter(
    isTip,
    is.finite(x),
    is.finite(y),
    !(label %in% collapsed_tips)
  ) |>
  mutate(
    display_label = vapply(label, format_tip, character(1)),
    is_focal_genus = label %in% focal_genus_tips
  ) |>
  left_join(
    habitat_data,
    by = c("label" = "full_tip_name")
  )

if (!(focal_tip %in% label_tip_data$label)) {
  stop("Focal tip is not visible.")
}

# ================================================================
# TRIANGLE POSITIONS
# ================================================================

uncollapsed_tips <- uncollapsed_data |>
  filter(isTip)

triangle_data <- map_dfr(
  seq_len(nrow(collapse_table)),
  function(i) {
    tips <- descendant_tip_labels(tree, collapse_table$node[i])
    
    rows <- uncollapsed_tips |>
      filter(label %in% tips)
    
    tibble(
      node = collapse_table$node[i],
      y_min = min(rows$y),
      y_max = max(rows$y),
      y_mid = (min(rows$y) + max(rows$y)) / 2,
      x_right = max(rows$x),
      label_x = max(rows$x) + 0.012
    )
  }
)

if (nrow(collapse_table) == 0) {
  triangle_data <- tibble(
    node = integer(),
    y_min = double(),
    y_max = double(),
    y_mid = double(),
    x_right = double(),
    label_x = double()
  )
}

triangle_data <- triangle_data |>
  left_join(collapse_table, by = "node")

# ================================================================
# HABITAT FRACTIONS BY FAMILY AND GENUS
# ================================================================

taxon_membership <- bind_rows(
  tip_taxonomy |>
    filter(!is.na(family)) |>
    transmute(
      taxon_rank = "Family",
      taxon_name = family,
      full_tip_name = tree_tip
    ),
  tip_taxonomy |>
    filter(!is.na(genus)) |>
    transmute(
      taxon_rank = "Genus",
      taxon_name = genus,
      full_tip_name = tree_tip
    )
) |>
  distinct()

taxon_habitat_counts <- taxon_membership |>
  left_join(
    habitat_data |> select(full_tip_name, habitat),
    by = "full_tip_name"
  ) |>
  count(taxon_rank, taxon_name, habitat, name = "n") |>
  group_by(taxon_rank, taxon_name) |>
  complete(
    habitat = factor(allowed_habitats, levels = allowed_habitats),
    fill = list(n = 0L)
  ) |>
  mutate(
    total = sum(n),
    fraction = n / total
  ) |>
  ungroup()

write_tsv(taxon_habitat_counts, output_fractions)

pie_data <- taxon_habitat_counts |>
  select(taxon_rank, taxon_name, habitat, total, fraction) |>
  pivot_wider(
    names_from = habitat,
    values_from = fraction,
    values_fill = 0
  )

other_genera <- sort(setdiff(
  unique(na.omit(tip_taxonomy$genus)),
  focal_genus
))

other_families <- sort(setdiff(
  unique(na.omit(tip_taxonomy$family)),
  focal_family
))

taxon_order <- c(
  paste0("Family: ", focal_family),
  paste0("Genus: ", focal_genus),
  paste0("Genus: ", other_genera),
  paste0("Family: ", other_families)
)

pie_data <- pie_data |>
  mutate(
    display_name = paste0(taxon_rank, ": ", taxon_name),
    display_name = factor(display_name, levels = rev(taxon_order))
  ) |>
  arrange(display_name) |>
  mutate(
    x = 1,
    y = row_number(),
    radius = 0.31
  )

# ================================================================
# FOCAL GENUS AND FAMILY RECTANGLES
#
# These show vertical taxon ranges, not necessarily pure clades.
# Nectria novae-zealandiae remains a Nectria tip even where it
# occurs among Paracremonium branches in the supplied topology.
# ================================================================

genus_rows <- uncollapsed_tips |>
  filter(label %in% focal_genus_tips)

family_rows <- uncollapsed_tips |>
  filter(label %in% focal_family_tips)

rectangles <- tibble(
  rank = c("Family", "Genus"),
  xmin = c(
    0,
    max(0, min(genus_rows$x) - 0.015)
  ),
  xmax = c(
    max(family_rows$x) + 0.02,
    max(genus_rows$x) + 0.02
  ),
  ymin = c(
    min(family_rows$y) - 0.6,
    min(genus_rows$y) - 0.45
  ),
  ymax = c(
    max(family_rows$y) + 0.6,
    max(genus_rows$y) + 0.45
  )
)

p_tree <- p_tree +
  geom_rect(
    data = rectangles |> filter(rank == "Family"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#005F73",
    color = "#005F73",
    alpha = 0.07,
    linewidth = 0.8
  ) +
  geom_rect(
    data = rectangles |> filter(rank == "Genus"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#E76F51",
    color = "#E76F51",
    alpha = 0.1,
    linewidth = 0.8
  )

layer_count <- length(p_tree$layers)
rect_layers <- c(layer_count - 1, layer_count)

p_tree$layers <- c(
  p_tree$layers[rect_layers],
  p_tree$layers[-rect_layers]
)

# ================================================================
# TIP LABELS, GROUP LABELS, AND FOCAL MARKER
# ================================================================

p_tree <- p_tree +
  geom_text(
    data = label_tip_data,
    aes(
      x = x + 0.008,
      y = y,
      label = display_label,
      color = habitat
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.5,
    fontface = "italic",
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = habitat_colors,
    limits = allowed_habitats,
    guide = "none"
  ) +
  geom_label(
    data = triangle_data,
    aes(x = label_x, y = y_mid, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.4,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0
  ) +
  geom_point(
    data = label_tip_data |> filter(label == focal_tip),
    aes(x = x, y = y),
    inherit.aes = FALSE,
    shape = 21,
    size = 4.8,
    stroke = 1,
    fill = habitat_colors[["This study"]],
    color = "black"
  )

# Place headings left of their respective rectangles.
rectangle_headings <- rectangles |>
  mutate(
    x = xmin - 0.008,
    y = (ymin + ymax) / 2,
    label = if_else(
      rank == "Family",
      paste0("Family ", focal_family),
      paste0("Genus ", focal_genus)
    )
  )

p_tree <- p_tree +
  geom_label(
    data = rectangle_headings,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1,
    size = 3.5,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0
  )

# ================================================================
# ALL BOOTSTRAP LABELS WITHOUT DECIMAL PLACES
#
# All original labels are exported.
# Only visible internal nodes, including triangle roots, are plotted.
# Support inside a triangle cannot be individually displayed.
# ================================================================

format_bootstrap <- function(value) {
  if (is.na(value) || trimws(value) == "") {
    return(NA_character_)
  }
  
  pieces <- strsplit(trimws(value), "/", fixed = TRUE)[[1]]
  
  formatted <- vapply(
    pieces,
    function(piece) {
      number <- suppressWarnings(as.numeric(trimws(piece)))
      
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

hidden_internal_nodes <- unique(
  unlist(
    lapply(
      collapse_table$node,
      function(node_i) {
        nodes <- descendant_nodes(tree, node_i)
        nodes[nodes > Ntip(tree) & nodes != node_i]
      }
    ),
    use.names = FALSE
  )
)

all_bootstraps <- uncollapsed_data |>
  filter(!isTip) |>
  transmute(
    node,
    original_support = as.character(label),
    support_label = vapply(
      as.character(label),
      format_bootstrap,
      character(1)
    ),
    hidden_in_triangle = node %in% hidden_internal_nodes
  ) |>
  filter(!is.na(support_label), support_label != "")

write_tsv(all_bootstraps, output_bootstraps)

bootstrap_data <- plot_data |>
  filter(
    !isTip,
    is.finite(x),
    is.finite(y),
    !(node %in% hidden_internal_nodes)
  ) |>
  select(node, x, y) |>
  left_join(all_bootstraps, by = "node") |>
  filter(!is.na(support_label), support_label != "")

p_tree <- p_tree +
  geom_text(
    data = bootstrap_data,
    aes(x = x, y = y, label = support_label),
    inherit.aes = FALSE,
    hjust = 1.08,
    vjust = -0.42,
    size = 2.6,
    color = "black"
  )

# ================================================================
# SCALE BAR AND TREE RANGE
# ================================================================

scale_bar_y <- min(uncollapsed_tips$y) - 3

p_tree <- p_tree +
  geom_treescale(
    x = 0.02,
    y = scale_bar_y,
    width = 0.1,
    fontsize = 4,
    linesize = 1
  )

tree_xmax <- max(
  plot_data$x,
  label_tip_data$x + 0.24,
  triangle_data$label_x + 0.22,
  na.rm = TRUE
)

p_tree <- p_tree +
  coord_cartesian(
    xlim = c(-0.08, tree_xmax),
    ylim = c(
      scale_bar_y - 1,
      max(uncollapsed_tips$y) + 2
    ),
    clip = "off"
  ) +
  theme_tree2() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 11, color = "black"),
    plot.margin = margin(25, 70, 25, 100)
  )

# ================================================================
# PIE PANEL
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
      x = 1.48,
      y = y,
      label = paste0(
        as.character(display_name),
        " (n = ", total, ")"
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
    breaks = allowed_habitats,
    drop = FALSE
  ) +
  coord_fixed(
    xlim = c(0.5, 6),
    ylim = c(0.3, nrow(pie_data) + 0.7),
    clip = "off"
  ) +
  labs(title = "Habitat composition by family and genus") +
  theme_void() +
  theme(
    plot.title = element_text(size = 15, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    plot.margin = margin(25, 25, 25, 25)
  )

# ================================================================
# COMBINE AND SAVE
#
# Existing output files are overwritten.
# Input CSV and Newick files are not modified.
# ================================================================

final_plot <- (
  p_tree +
    p_pies +
    plot_layout(
      widths = c(1.8, 1.15),
      guides = "collect"
    )
) &
  theme(legend.position = "right")

print(final_plot)

ggsave(
  filename = output_pdf,
  plot = final_plot,
  width = 24,
  height = 16,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

message("Saved PDF: ", normalizePath(output_pdf))
message("Saved mapping: ", output_mapping)
message("Saved unmatched tips: ", output_unmatched)
message("Saved habitats: ", output_habitats)
message("Saved collapsed groups: ", output_groups)
message("Saved triangle membership: ", output_group_tips)
message("Saved habitat fractions: ", output_fractions)
message("Saved all bootstrap labels: ", output_bootstraps)

# To inspect triangle membership interactively:
# View(group_tip_details)