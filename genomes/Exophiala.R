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
  "Exophiala_multilocus_iqtree.rooted.nwk"
)

taxonomy_file <- file.path(
  work_dir,
  "Exophiala_taxonomic_mapping.csv"
)

output_pdf <- file.path(work_dir, "Exophiala_TREE_HABITATS.pdf")
output_mapping <- file.path(work_dir, "Exophiala_tree_metadata.tsv")
output_unmatched <- file.path(work_dir, "Exophiala_unmatched_metadata.tsv")
output_tips <- file.path(work_dir, "Exophiala_all_tree_tips.tsv")
output_tip_names <- file.path(work_dir, "Exophiala_all_tree_tip_names.txt")
output_bootstraps <- file.path(work_dir, "Exophiala_all_bootstrap_labels.tsv")
output_fractions <- file.path(work_dir, "Exophiala_genus_habitat_fractions.tsv")
output_groups <- file.path(work_dir, "Exophiala_collapsed_groups.tsv")
output_group_tips <- file.path(work_dir, "Exophiala_collapsed_group_tips.tsv")

output_extra_columns <- file.path(
  work_dir,
  "Exophiala_populated_unnamed_metadata_columns.tsv"
)

# ================================================================
# SETTINGS
#
# Exophiala expanded and enclosed in a genus box.
# Cyphellophora represented by one triangle and a genus box.
# Triangle height is one third of the original tip span.
# One habitat-composition circle per genus.
# All tree tips are included in calculations.
# ================================================================

focal_tip <- "Exophiala_mansonii_UM1755"

# Change to "UTF-8" if the CSV was exported as CSV UTF-8.
csv_encoding <- "windows-1252"

triangle_height_fraction <- 1 / 3
triangle_color <- "#D55E00"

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

# ================================================================
# READ ORIGINAL TREE
# ================================================================

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file)
}

if (!file.exists(taxonomy_file)) {
  stop("Metadata CSV not found: ", taxonomy_file)
}

original_tree <- ape::read.tree(tree_file)

if (!inherits(original_tree, "phylo")) {
  stop("The Newick file must contain exactly one tree.")
}

if (anyDuplicated(original_tree$tip.label)) {
  stop("Duplicate tree tip labels.")
}

if (!(focal_tip %in% original_tree$tip.label)) {
  stop("Focal tip not found: ", focal_tip)
}

if (is.null(original_tree$edge.length)) {
  stop("Tree has no branch lengths.")
}

tree <- original_tree

message("Tree tips: ", Ntip(tree))

# ================================================================
# EXPORT EVERY ORIGINAL BOOTSTRAP LABEL
#
# Preserves original labels, including root-associated labels
# that may be removed or relocated during rerooting.
# ================================================================

original_node_labels <- original_tree$node.label

if (is.null(original_node_labels)) {
  original_node_labels <- rep(NA_character_, original_tree$Nnode)
}

original_bootstraps <- tibble(
  original_node = seq.int(
    Ntip(original_tree) + 1,
    Ntip(original_tree) + original_tree$Nnode
  ),
  original_support = as.character(original_node_labels)
) |>
  mutate(
    support_label = vapply(
      original_support,
      format_bootstrap,
      character(1)
    )
  ) |>
  filter(!is.na(support_label), support_label != "")

write_tsv(original_bootstraps, output_bootstraps)

# ================================================================
# READ METADATA CSV
#
# Required headers:
# Tip Name, genus, species, Habitat, Habitat Other, Short citation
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

message("CSV data rows read: ", nrow(mapping_raw))

# ================================================================
# HANDLE UNNAMED CSV COLUMNS
#
# Remove empty unnamed columns.
# Preserve populated unnamed columns and export them for inspection.
# Extra columns are not used in habitat calculations.
# ================================================================

blank_header <- is.na(names(mapping_raw)) |
  trimws(names(mapping_raw)) == ""

extra_column_names <- character(0)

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
  
  populated_columns <- unnamed_columns[contains_data]
  empty_columns <- unnamed_columns[!contains_data]
  
  for (i in populated_columns) {
    temporary_name <- paste0("Unnamed_column_", i)
    
    while (temporary_name %in% names(mapping_raw)) {
      temporary_name <- paste0(temporary_name, "_extra")
    }
    
    names(mapping_raw)[i] <- temporary_name
    extra_column_names <- c(extra_column_names, temporary_name)
  }
  
  if (length(empty_columns) > 0) {
    mapping_raw <- mapping_raw[, -empty_columns, drop = FALSE]
  }
  
  if (length(populated_columns) > 0) {
    extra_columns <- data.frame(
      csv_data_row = seq_len(nrow(mapping_raw)),
      mapping_raw[, extra_column_names, drop = FALSE],
      check.names = FALSE
    )
    
    write_tsv(extra_columns, output_extra_columns)
    
    warning(
      "Populated unnamed columns preserved in: ",
      output_extra_columns,
      ". Inspect for fields split by unquoted commas. ",
      "Extra columns are not used in calculations.",
      call. = FALSE
    )
  }
}

if (anyDuplicated(names(mapping_raw))) {
  stop("Duplicate metadata column headers.")
}

required_columns <- c(
  "Tip Name",
  "genus",
  "species",
  "Habitat",
  "Habitat Other",
  "Short citation"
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
# ================================================================

taxonomy_mapping <- mapping_raw |>
  transmute(
    tree_tip = trimws(`Tip Name`),
    genus = trimws(genus),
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

duplicate_tips <- taxonomy_mapping |>
  count(tree_tip) |>
  filter(n > 1)

if (nrow(duplicate_tips) > 0) {
  stop(
    "Duplicate metadata tips: ",
    paste(duplicate_tips$tree_tip, collapse = ", ")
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

# ================================================================
# MATCH METADATA TO TREE
#
# Tip prefixes define display groups.
# Metadata determines habitat, notes, and citations.
# ================================================================

tip_metadata <- tibble(tree_tip = tree$tip.label) |>
  left_join(
    taxonomy_mapping |> mutate(metadata_matched = TRUE),
    by = "tree_tip"
  )

unmatched_tips <- tip_metadata |>
  filter(is.na(metadata_matched))

write_tsv(unmatched_tips, output_unmatched)

if (nrow(unmatched_tips) > 0) {
  warning(
    "Unmatched tips receive Unknown habitat: ",
    paste(unmatched_tips$tree_tip, collapse = ", "),
    call. = FALSE
  )
}

tip_metadata <- tip_metadata |>
  mutate(
    metadata_matched = coalesce(metadata_matched, FALSE),
    habitat = coalesce(habitat, "Unknown"),
    metadata_genus = genus,
    genus = str_extract(tree_tip, "^[^_]+"),
    display_name = str_replace_all(tree_tip, "_", " "),
    is_focal = tree_tip == focal_tip
  )

genus_mismatches <- tip_metadata |>
  filter(!is.na(metadata_genus), metadata_genus != genus)

if (nrow(genus_mismatches) > 0) {
  warning(
    "Metadata genus differs from tip prefix for: ",
    paste(genus_mismatches$tree_tip, collapse = ", "),
    ". Review the CSV.",
    call. = FALSE
  )
}

unexpected_genera <- setdiff(
  unique(tip_metadata$genus),
  c("Exophiala", "Cyphellophora")
)

if (length(unexpected_genera) > 0) {
  stop(
    "Unexpected tip prefixes: ",
    paste(unexpected_genera, collapse = ", ")
  )
}

focal_metadata <- tip_metadata |> filter(is_focal)

if (
  !focal_metadata$metadata_matched[1] ||
  focal_metadata$habitat[1] != "This study"
) {
  stop(
    "The focal tip requires a metadata record with ",
    "Habitat = 'This study'."
  )
}

tip_metadata <- tip_metadata |>
  mutate(habitat = factor(habitat, levels = allowed_habitats))

write_tsv(tip_metadata, output_mapping)

message("Habitat counts:")
print(tip_metadata |> count(habitat, .drop = FALSE), n = Inf)

# ================================================================
# COMPLETE TIP LIST
# ================================================================

all_tip_list <- tip_metadata |>
  select(
    tree_tip,
    display_name,
    genus,
    species,
    habitat,
    habitat_notes,
    short_citation,
    metadata_matched
  ) |>
  arrange(genus, tree_tip)

print(all_tip_list, n = Inf, width = Inf)

write_tsv(all_tip_list, output_tips)

writeLines(
  all_tip_list$tree_tip,
  output_tip_names,
  useBytes = TRUE
)

# ================================================================
# UNROOT AND REROOT FOR ONE CYPHELLOPHORA CLADE
#
# Display-root choice only.
# Does not re-estimate unrooted topology or bootstrap support.
# Original Newick file is not modified.
# ================================================================

exophiala_tips <- tree$tip.label[
  startsWith(tree$tip.label, "Exophiala_")
]

cyphellophora_tips <- tree$tip.label[
  startsWith(tree$tip.label, "Cyphellophora_")
]

if (
  length(exophiala_tips) < 2 ||
  length(cyphellophora_tips) < 2
) {
  stop("Both genera require at least two tree tips.")
}

if (ape::is.rooted(tree)) {
  tree <- ape::unroot(tree, collapse.singles = TRUE)
}

tree <- ape::root(
  tree,
  outgroup = exophiala_tips,
  resolve.root = TRUE,
  edgelabel = TRUE
)

collapse_node <- ape::getMRCA(
  tree,
  match(cyphellophora_tips, tree$tip.label)
)

collapse_descendants <- descendant_tip_labels(tree, collapse_node)

if (!setequal(collapse_descendants, cyphellophora_tips)) {
  stop(
    "Rerooting did not yield a pure Cyphellophora clade. ",
    "The script will not hide Exophiala inside the triangle."
  )
}

collapse_label <- paste0(
  "Genus: Cyphellophora (n = ",
  length(cyphellophora_tips),
  ")"
)

collapse_table <- tibble(
  node = collapse_node,
  collapse_rank = "Genus",
  collapse_name = "Cyphellophora",
  number_of_tips = length(cyphellophora_tips),
  triangle_height_fraction = triangle_height_fraction,
  label = collapse_label
)

write_tsv(collapse_table, output_groups)

group_tip_details <- tip_metadata |>
  filter(tree_tip %in% collapse_descendants) |>
  mutate(collapsed_group = collapse_label) |>
  select(collapsed_group, everything()) |>
  arrange(tree_tip)

write_tsv(group_tip_details, output_group_tips)

# ================================================================
# BUILD TREE COORDINATES
#
# Hide descendants of the Cyphellophora clade in the figure only.
# Draw an explicit triangle at one-third height.
# ================================================================

base_tree <- ggtree(tree, layout = "rectangular")
uncollapsed_data <- base_tree$data

collapse_nodes <- descendant_nodes(tree, collapse_node)
hidden_nodes <- setdiff(collapse_nodes, collapse_node)

triangle_tip_rows <- uncollapsed_data |>
  filter(isTip, label %in% collapse_descendants)

collapse_node_row <- uncollapsed_data |>
  filter(node == collapse_node)

triangle_y_mid <- collapse_node_row$y[1]
triangle_x_left <- collapse_node_row$x[1]
triangle_x_right <- max(triangle_tip_rows$x)

original_triangle_height <- max(triangle_tip_rows$y) -
  min(triangle_tip_rows$y)

triangle_half_height <- original_triangle_height *
  triangle_height_fraction / 2

triangle_polygon <- tibble(
  x = c(
    triangle_x_left,
    triangle_x_right,
    triangle_x_right
  ),
  y = c(
    triangle_y_mid,
    triangle_y_mid - triangle_half_height,
    triangle_y_mid + triangle_half_height
  )
)

visible_data <- uncollapsed_data |>
  filter(!(node %in% hidden_nodes))

parent_coordinates <- uncollapsed_data |>
  select(
    parent = node,
    parent_x = x,
    parent_y = y
  )

branch_data <- visible_data |>
  filter(node != parent) |>
  left_join(parent_coordinates, by = "parent")

tree_depth <- max(uncollapsed_data$x, na.rm = TRUE)
tip_offset <- max(tree_depth * 0.015, 0.003)
box_x_padding <- max(tree_depth, 0.01) * 0.025

# ================================================================
# GENUS BOXES
#
# Exophiala box surrounds the expanded genus branch range.
# Cyphellophora box surrounds the reduced-height triangle.
# ================================================================

exophiala_plot_tips <- visible_data |>
  filter(isTip, label %in% exophiala_tips)

exophiala_mrca <- ape::getMRCA(
  tree,
  match(exophiala_tips, tree$tip.label)
)

exophiala_root_row <- uncollapsed_data |>
  filter(node == exophiala_mrca)

genus_boxes <- tibble(
  genus = c("Exophiala", "Cyphellophora"),
  xmin = c(
    max(0, exophiala_root_row$x[1] - box_x_padding),
    max(0, triangle_x_left - box_x_padding)
  ),
  xmax = c(
    max(exophiala_plot_tips$x) + box_x_padding,
    triangle_x_right + box_x_padding
  ),
  ymin = c(
    min(exophiala_plot_tips$y) - 0.65,
    min(triangle_polygon$y) - 0.65
  ),
  ymax = c(
    max(exophiala_plot_tips$y) + 0.65,
    max(triangle_polygon$y) + 0.65
  )
)

genus_box_labels <- genus_boxes |>
  mutate(
    label_x = xmin + box_x_padding / 2,
    label_y = ymax + 0.8,
    heading = paste0("Genus ", genus)
  )

# ================================================================
# DRAW BOXES FIRST, THEN TREE AND TRIANGLE
# ================================================================

p_tree <- ggplot() +
  geom_rect(
    data = genus_boxes |> filter(genus == "Exophiala"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#005F73",
    color = "#005F73",
    alpha = 0.07,
    linewidth = 0.9,
    show.legend = FALSE
  ) +
  geom_rect(
    data = genus_boxes |> filter(genus == "Cyphellophora"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#D55E00",
    color = "#D55E00",
    alpha = 0.07,
    linewidth = 0.9,
    show.legend = FALSE
  ) +
  geom_segment(
    data = branch_data,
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
    data = branch_data,
    aes(
      x = parent_x,
      xend = parent_x,
      y = parent_y,
      yend = y
    ),
    linewidth = 0.35,
    color = "black"
  ) +
  geom_polygon(
    data = triangle_polygon,
    aes(x = x, y = y),
    fill = triangle_color,
    color = triangle_color,
    alpha = 0.78,
    linewidth = 0.5
  )

# ================================================================
# LABEL EVERY EXOPHIALA TIP
# ================================================================

label_tip_data <- visible_data |>
  filter(isTip) |>
  left_join(tip_metadata, by = c("label" = "tree_tip"))

if (!(focal_tip %in% label_tip_data$label)) {
  stop("Focal tip is not visible.")
}

if (nrow(label_tip_data) != length(exophiala_tips)) {
  stop("Not all Exophiala tips remain visible.")
}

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
  ) +
  geom_point(
    data = label_tip_data |> filter(is_focal),
    aes(x = x, y = y),
    shape = 21,
    size = 4.5,
    stroke = 0.9,
    fill = habitat_colors[["This study"]],
    color = "black",
    show.legend = FALSE
  ) +
  annotate(
    "label",
    x = triangle_x_right + tip_offset,
    y = triangle_y_mid,
    label = collapse_label,
    hjust = 0,
    size = 3.5,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0
  ) +
  geom_label(
    data = genus_box_labels,
    aes(
      x = label_x,
      y = label_y,
      label = heading
    ),
    hjust = 0,
    size = 3.6,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0,
    show.legend = FALSE
  )

# ================================================================
# ALL VISIBLE BOOTSTRAPS WITHOUT DECIMAL PLACES
#
# Supports hidden inside the triangle remain in the original export.
# Rerooting may remove or relocate root-associated support labels.
# ================================================================

bootstrap_data <- visible_data |>
  filter(!isTip) |>
  mutate(
    support_label = vapply(
      as.character(label),
      format_bootstrap,
      character(1)
    )
  ) |>
  filter(!is.na(support_label), support_label != "")

p_tree <- p_tree +
  geom_text(
    data = bootstrap_data,
    aes(x = x, y = y, label = support_label),
    hjust = 1.08,
    vjust = -0.45,
    size = 2.2,
    color = "black"
  )

# ================================================================
# HABITAT FRACTIONS BY GENUS
#
# All original tree tips are included.
# Triangle size and boxes do not affect the calculations.
# Mixed, Unknown, and This study remain separate categories.
# ================================================================

habitat_fractions <- tip_metadata |>
  count(genus, habitat, name = "n") |>
  group_by(genus) |>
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

pie_data <- habitat_fractions |>
  select(genus, habitat, total, fraction) |>
  pivot_wider(
    names_from = habitat,
    values_from = fraction,
    values_fill = 0
  ) |>
  arrange(desc(genus == "Exophiala"), genus) |>
  mutate(
    x = 1,
    y = rev(seq_len(n())),
    radius = 0.31
  )

# ================================================================
# SCALE BAR AND PLOT RANGE
# ================================================================

visible_ymin <- min(
  label_tip_data$y,
  triangle_polygon$y,
  genus_boxes$ymin
)

visible_ymax <- max(
  label_tip_data$y,
  triangle_polygon$y,
  genus_boxes$ymax,
  genus_box_labels$label_y
)

scale_bar_y <- visible_ymin - 3
scale_bar_x <- 0.02
scale_bar_width <- 0.1

p_tree <- p_tree +
  annotate(
    "segment",
    x = scale_bar_x,
    xend = scale_bar_x + scale_bar_width,
    y = scale_bar_y,
    yend = scale_bar_y,
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = scale_bar_x + scale_bar_width / 2,
    y = scale_bar_y + 0.8,
    label = "0.1",
    size = 4
  )

label_space <- max(tree_depth * 0.65, 0.2)

tree_xmax <- max(
  label_tip_data$x + tip_offset,
  triangle_x_right + tip_offset,
  genus_boxes$xmax
) + label_space

p_tree <- p_tree +
  coord_cartesian(
    xlim = c(-0.02, tree_xmax),
    ylim = c(scale_bar_y - 1, visible_ymax + 2),
    clip = "off"
  ) +
  labs(
    title = "Exophiala phylogeny",
    subtitle = paste(
      "Genus boxes; Cyphellophora triangle at one-third height;",
      "tip colors from habitat metadata"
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
    plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 11),
    legend.position = "none",
    plot.margin = margin(25, 50, 25, 25)
  )

# ================================================================
# ONE HABITAT CIRCLE PER GENUS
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
        "Genus: ", genus,
        " (n = ", total, ")"
      )
    ),
    hjust = 0,
    size = 4,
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
    xlim = c(0.5, 5.5),
    ylim = c(0.3, nrow(pie_data) + 0.7),
    clip = "off"
  ) +
  labs(
    title = "Habitat composition by genus",
    subtitle = "All tree tips included in calculations"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 10),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    plot.margin = margin(25, 25, 25, 25)
  )

# ================================================================
# COMBINE AND SAVE
#
# Existing outputs are overwritten.
# Original Newick and CSV files are not modified.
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

plot_height <- max(14, nrow(label_tip_data) * 0.22)

print(final_plot)

ggsave(
  filename = output_pdf,
  plot = final_plot,
  width = 24,
  height = plot_height,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

message("Saved PDF: ", normalizePath(output_pdf))
message("Saved metadata: ", output_mapping)
message("Saved unmatched tips: ", output_unmatched)
message("Saved complete tip list: ", output_tips)
message("Saved plain-text tip names: ", output_tip_names)
message("Saved original bootstrap labels: ", output_bootstraps)
message("Saved habitat fractions: ", output_fractions)
message("Saved collapsed group: ", output_groups)
message("Saved triangle membership: ", output_group_tips)

# Optional viewers:
# View(all_tip_list)
# View(group_tip_details)
# View(habitat_fractions)
# View(mapping_raw)