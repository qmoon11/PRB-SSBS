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
library(grid)
library(scatterpie)
library(patchwork)

# ================================================================
# PATHS
# ================================================================

work_dir <- "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies"

tree_file <- file.path(work_dir, "Penicillium_section.nwk")
taxonomy_file <- file.path(work_dir, "Penicillium_taxonomic_mapping.csv")

output_pdf <- file.path(
  work_dir, "Penicillium_section_MAPPING_FINAL.pdf"
)
output_mapping <- file.path(
  work_dir, "Penicillium_tree_taxonomy_from_mapping.tsv"
)
output_unmatched <- file.path(
  work_dir, "Penicillium_tree_unmatched_mapping.tsv"
)
output_habitats <- file.path(
  work_dir, "Penicillium_manual_habitats.tsv"
)
output_groups <- file.path(
  work_dir, "Penicillium_collapsed_groups_MAPPING.tsv"
)
output_fractions <- file.path(
  work_dir, "Penicillium_taxon_habitat_fractions_MAPPING.tsv"
)
output_selected_group_tips <- file.path(
  work_dir, "Penicillium_selected_collapsed_group_tips.tsv"
)

# ================================================================
# FOCAL TIP, EXCLUDED TIPS, AND GROUPS TO INSPECT
# ================================================================

focal_tip <- "Penicillium_sp_UM1743"

excluded_tips <- c(
  "Penicillium_coffeatum",
  "Penicillium_vasconiae",
  "Penicillium_hainanense",
  "Penicillium_rolfsii",
  "Penicillium_bissettii",
  "Penicillium_angustiporcatum"
)

requested_groups <- c(
  "Series: Javanica (n = 2)",
  "Series: Dalearum D (n = 2)",
  "Series: Dalearum C (n = 7)"
)

# ================================================================
# HABITAT SETTINGS
# ================================================================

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

# ================================================================
# INPUT CHECKS
# ================================================================

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file)
}

if (!file.exists(taxonomy_file)) {
  stop("Taxonomic mapping file not found: ", taxonomy_file)
}

if (focal_tip %in% excluded_tips) {
  stop("The focal tip cannot also be an excluded tip.")
}

# ================================================================
# READ TREE AND REMOVE EXCLUDED TIPS
#
# Original Newick file is not modified.
# Pruning occurs before every downstream analysis.
# ================================================================

tree <- ape::read.tree(tree_file)

if (!inherits(tree, "phylo")) {
  stop("The tree file must contain exactly one phylogenetic tree.")
}

if (anyDuplicated(tree$tip.label)) {
  stop("The tree contains duplicate tip labels.")
}

message("Original tree tips: ", Ntip(tree))

tips_to_drop <- intersect(excluded_tips, tree$tip.label)
excluded_not_present <- setdiff(excluded_tips, tree$tip.label)

if (length(tips_to_drop) > 0) {
  tree <- ape::drop.tip(tree, tip = tips_to_drop)
  
  message(
    "Removed tree tips: ",
    paste(tips_to_drop, collapse = ", ")
  )
}

if (length(excluded_not_present) > 0) {
  message(
    "Requested exclusions already absent: ",
    paste(excluded_not_present, collapse = ", ")
  )
}

if (any(excluded_tips %in% tree$tip.label)) {
  stop("One or more excluded tips remain in the tree.")
}

if (!(focal_tip %in% tree$tip.label)) {
  stop("Focal tip not found in tree: ", focal_tip)
}

message("Tree tips after exclusions: ", Ntip(tree))

# ================================================================
# READ CSV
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
  fileEncoding = "windows-1252",
  na.strings = c("", "NA"),
  fill = FALSE
)

names(mapping_raw) <- trimws(
  sub("^\ufeff", "", names(mapping_raw))
)

message("CSV data rows read: ", nrow(mapping_raw))

# ================================================================
# REMOVE EMPTY UNNAMED CSV COLUMNS
#
# Does not remove mapping rows or modify the original CSV.
# Stops if an unnamed column contains data.
# ================================================================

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
      "Unnamed CSV columns contain data. Correct the CSV headers. ",
      "Column positions: ",
      paste(unnamed_columns[contains_data], collapse = ", ")
    )
  }
  
  mapping_raw <- mapping_raw[, !blank_header, drop = FALSE]
  
  message(
    "Removed ",
    length(unnamed_columns),
    " empty unnamed CSV column(s)."
  )
}

if (anyDuplicated(names(mapping_raw))) {
  stop("The CSV contains duplicate column headers.")
}

# ================================================================
# VALIDATE AND PROCESS TAXONOMIC MAPPING
#
# No Gracilenta override is applied.
# All excluded tips are removed from the in-memory mapping.
# ================================================================

required_columns <- c(
  "Full tip name",
  "Genus",
  "Subgenus",
  "Section",
  "Series",
  "Species",
  "Habitat type",
  "Habitat notes"
)

missing_columns <- setdiff(required_columns, names(mapping_raw))

if (length(missing_columns) > 0) {
  stop(
    "Missing required mapping columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

taxonomy_mapping <- mapping_raw |>
  transmute(
    tree_tip = trimws(`Full tip name`),
    genus = trimws(Genus),
    subgenus = trimws(Subgenus),
    section = trimws(Section),
    series = trimws(Series),
    species = trimws(Species),
    habitat = trimws(`Habitat type`),
    habitat_notes = trimws(`Habitat notes`)
  ) |>
  mutate(across(everything(), ~ na_if(.x, ""))) |>
  filter(
    !is.na(tree_tip),
    !(tree_tip %in% excluded_tips)
  )

if (nrow(taxonomy_mapping) == 0) {
  stop("No mapping records remain after exclusions.")
}

duplicate_tips <- taxonomy_mapping |>
  count(tree_tip, name = "records") |>
  filter(records > 1)

if (nrow(duplicate_tips) > 0) {
  stop(
    "Duplicate full tip names in mapping: ",
    paste(duplicate_tips$tree_tip, collapse = ", ")
  )
}

incomplete_mapping <- taxonomy_mapping |>
  filter(
    is.na(genus) |
      is.na(subgenus) |
      is.na(section) |
      is.na(series) |
      is.na(species) |
      is.na(habitat)
  )

if (nrow(incomplete_mapping) > 0) {
  stop(
    "Required taxonomy or habitat values missing for: ",
    paste(incomplete_mapping$tree_tip, collapse = ", ")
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

message(
  "Mapping records retained after exclusions: ",
  nrow(taxonomy_mapping)
)

# ================================================================
# JOIN MAPPING TO PRUNED TREE
# ================================================================

tip_taxonomy <- tibble(tree_tip = tree$tip.label) |>
  left_join(taxonomy_mapping, by = "tree_tip")

unmatched_tips <- tip_taxonomy |>
  filter(
    is.na(subgenus) |
      is.na(section) |
      is.na(series)
  )

write.table(
  unmatched_tips,
  output_unmatched,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

if (nrow(unmatched_tips) > 0) {
  warning(
    nrow(unmatched_tips),
    " tree tips are unmatched. Their habitat is Unknown; ",
    "taxonomy remains unassigned. See: ",
    output_unmatched,
    call. = FALSE
  )
}

tip_taxonomy <- tip_taxonomy |>
  mutate(habitat = coalesce(habitat, "Unknown"))

write.table(
  tip_taxonomy,
  output_mapping,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

message(
  "Mapped tree tips: ",
  sum(!is.na(tip_taxonomy$series)),
  " / ",
  nrow(tip_taxonomy)
)

mapping_only_tips <- setdiff(
  taxonomy_mapping$tree_tip,
  tree$tip.label
)

if (length(mapping_only_tips) > 0) {
  message(
    "Remaining mapping records absent from tree: ",
    length(mapping_only_tips),
    ". Excluded from tree-based habitat fractions."
  )
}

# ================================================================
# HABITAT TABLE
# ================================================================

habitat_data <- tip_taxonomy |>
  transmute(
    full_tip_name = tree_tip,
    species = species,
    habitat = factor(habitat, levels = allowed_habitats),
    habitat_notes = habitat_notes
  )

write.table(
  habitat_data,
  output_habitats,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

message("Habitat assignments after exclusions:")
print(habitat_data |> count(habitat, .drop = FALSE))

# ================================================================
# TREE HELPERS
# ================================================================

children_of <- function(phy, node) {
  phy$edge[phy$edge[, 1] == node, 2]
}

descendant_tip_numbers <- function(phy, node) {
  if (node <= Ntip(phy)) {
    return(node)
  }
  
  tips <- integer(0)
  queue <- node
  
  while (length(queue) > 0) {
    current <- queue[1]
    queue <- queue[-1]
    
    children <- children_of(phy, current)
    
    tips <- c(tips, children[children <= Ntip(phy)])
    queue <- c(queue, children[children > Ntip(phy)])
  }
  
  sort(unique(tips))
}

descendant_tip_labels <- function(phy, node) {
  phy$tip.label[descendant_tip_numbers(phy, node)]
}

shared_value <- function(values) {
  if (
    length(values) == 0 ||
    anyNA(values) ||
    any(trimws(values) == "")
  ) {
    return(NA_character_)
  }
  
  values <- unique(values)
  
  if (length(values) == 1) {
    values[[1]]
  } else {
    NA_character_
  }
}

parent_lookup <- setNames(
  tree$edge[, 1],
  tree$edge[, 2]
)

is_descendant_node <- function(
    possible_descendant,
    possible_ancestor
) {
  current <- possible_descendant
  
  while (as.character(current) %in% names(parent_lookup)) {
    current <- unname(parent_lookup[as.character(current)])
    
    if (current == possible_ancestor) {
      return(TRUE)
    }
  }
  
  FALSE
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

# ================================================================
# FOCAL TAXONOMY
# ================================================================

focal_taxonomy <- tip_taxonomy |>
  filter(tree_tip == focal_tip)

if (
  nrow(focal_taxonomy) != 1 ||
  is.na(focal_taxonomy$subgenus) ||
  is.na(focal_taxonomy$section) ||
  is.na(focal_taxonomy$series)
) {
  stop("Focal taxonomy is absent from mapping.")
}

focal_subgenus <- focal_taxonomy$subgenus[1]
focal_section <- focal_taxonomy$section[1]
focal_series <- focal_taxonomy$series[1]

message(
  "Focal placement: ",
  focal_subgenus, " / ", focal_section, " / ", focal_series
)

focal_series_tips <- tip_taxonomy |>
  filter(
    subgenus == focal_subgenus,
    section == focal_section,
    series == focal_series
  ) |>
  pull(tree_tip)

focal_section_tips <- tip_taxonomy |>
  filter(
    subgenus == focal_subgenus,
    section == focal_section
  ) |>
  pull(tree_tip)

# ================================================================
# NODE TAXONOMY
# ================================================================

n_tips <- Ntip(tree)

summarize_node <- function(node_number) {
  descendants <- descendant_tip_labels(tree, node_number)
  
  metadata <- tip_taxonomy |>
    filter(tree_tip %in% descendants)
  
  tibble(
    node = node_number,
    number_of_tips = length(descendants),
    contains_focal_series = any(
      descendants %in% focal_series_tips
    ),
    subgenus = shared_value(metadata$subgenus),
    section = shared_value(metadata$section),
    series = shared_value(metadata$series)
  )
}

internal_nodes <- seq.int(
  n_tips + 1,
  n_tips + tree$Nnode
)

node_taxonomy <- map_dfr(internal_nodes, summarize_node)

# ================================================================
# PURE NON-FOCAL SERIES CLADES
# ================================================================

series_candidates <- node_taxonomy |>
  filter(
    !contains_focal_series,
    number_of_tips >= 2,
    !is.na(subgenus),
    !is.na(section),
    !is.na(series),
    series != focal_series
  ) |>
  mutate(
    collapse_rank = "Series",
    collapse_name = series
  ) |>
  arrange(desc(number_of_tips))

selected_series_nodes <- integer(0)

for (node_i in series_candidates$node) {
  nested <- any(
    vapply(
      selected_series_nodes,
      function(selected_node) {
        is_descendant_node(node_i, selected_node)
      },
      logical(1)
    )
  )
  
  if (!nested) {
    selected_series_nodes <- c(selected_series_nodes, node_i)
  }
}

series_collapses <- series_candidates |>
  filter(node %in% selected_series_nodes)

# ================================================================
# PURE NON-FOCAL SECTION CLADES
# ================================================================

section_candidates <- node_taxonomy |>
  filter(
    !contains_focal_series,
    number_of_tips >= 2,
    !is.na(subgenus),
    !is.na(section),
    section != focal_section
  ) |>
  mutate(
    collapse_rank = "Section",
    collapse_name = section
  ) |>
  arrange(desc(number_of_tips))

selected_section_nodes <- integer(0)

for (node_i in section_candidates$node) {
  nested <- any(
    vapply(
      selected_section_nodes,
      function(selected_node) {
        is_descendant_node(node_i, selected_node)
      },
      logical(1)
    )
  )
  
  if (!nested) {
    selected_section_nodes <- c(selected_section_nodes, node_i)
  }
}

section_collapses <- section_candidates |>
  filter(node %in% selected_section_nodes)

# ================================================================
# NON-OVERLAPPING COLLAPSE SELECTION
# ================================================================

series_collapses <- series_collapses |>
  filter(
    !vapply(
      node,
      function(series_node) {
        any(
          vapply(
            section_collapses$node,
            function(section_node) {
              series_node == section_node ||
                is_descendant_node(series_node, section_node)
            },
            logical(1)
          )
        )
      },
      logical(1)
    )
  )

collapse_table <- bind_rows(
  section_collapses,
  series_collapses
) |>
  distinct(node, .keep_all = TRUE)

if (nrow(collapse_table) == 0) {
  stop("No non-focal taxonomic clades were selected.")
}

# ================================================================
# COLLAPSE LABELS
# ================================================================

collapse_table <- collapse_table |>
  arrange(collapse_name, node) |>
  group_by(collapse_name, collapse_rank) |>
  mutate(
    copy_number = row_number(),
    copy_total = n()
  ) |>
  ungroup() |>
  mutate(
    suffix = if_else(
      copy_total > 1,
      paste0(
        " ",
        if_else(
          copy_number <= 26L,
          LETTERS[pmin(copy_number, 26L)],
          as.character(copy_number)
        )
      ),
      ""
    ),
    label = paste0(
      collapse_rank, ": ", collapse_name, suffix,
      " (n = ", number_of_tips, ")"
    ),
    fill_color = if_else(
      collapse_rank == "Series",
      "#0072B2",
      "#D55E00"
    )
  )

# ================================================================
# BUILD TREE AND COLLAPSE
# ================================================================

p_tree <- ggtree(tree, layout = "rectangular")
uncollapsed_data <- p_tree$data

successful <- logical(nrow(collapse_table))

for (i in seq_len(nrow(collapse_table))) {
  node_i <- collapse_table$node[i]
  
  node_row <- p_tree$data |>
    filter(node == node_i)
  
  if (
    nrow(node_row) == 0 ||
    all(is.na(node_row$x))
  ) {
    warning(
      "Skipping unavailable collapse node: ",
      node_i,
      call. = FALSE
    )
    next
  }
  
  attempted_plot <- try(
    ggtree::collapse(
      p_tree,
      node = node_i,
      mode = "max",
      clade_name = collapse_table$label[i],
      color = collapse_table$fill_color[i],
      fill = collapse_table$fill_color[i],
      alpha = 0.78
    ),
    silent = TRUE
  )
  
  if (!inherits(attempted_plot, "try-error")) {
    p_tree <- attempted_plot
    successful[i] <- TRUE
  } else {
    warning(
      "Collapse failed for node ",
      node_i, ": ", as.character(attempted_plot),
      call. = FALSE
    )
  }
}

collapse_table <- collapse_table[successful, , drop = FALSE]

write.table(
  collapse_table,
  output_groups,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

if (nrow(collapse_table) == 0) {
  stop("No clades collapsed successfully.")
}

plot_data <- p_tree$data

# ================================================================
# LIST TIPS IN REQUESTED COLLAPSED TRIANGLES
#
# Letter suffixes may change when the tree or mapping changes.
# ================================================================

selected_groups <- collapse_table |>
  filter(label %in% requested_groups)

missing_requested_groups <- setdiff(
  requested_groups,
  selected_groups$label
)

if (length(missing_requested_groups) > 0) {
  warning(
    "Requested triangle labels not found in this run: ",
    paste(missing_requested_groups, collapse = "; "),
    ". Check collapse_table for current labels.",
    call. = FALSE
  )
}

group_tip_membership <- tibble(
  collapsed_group = character(),
  collapsed_node = integer(),
  tree_tip = character()
)

if (nrow(selected_groups) > 0) {
  group_tip_membership <- purrr::map_dfr(
    seq_len(nrow(selected_groups)),
    function(i) {
      tibble(
        collapsed_group = selected_groups$label[i],
        collapsed_node = selected_groups$node[i],
        tree_tip = descendant_tip_labels(
          tree,
          selected_groups$node[i]
        )
      )
    }
  )
}

group_tip_details <- group_tip_membership |>
  left_join(tip_taxonomy, by = "tree_tip") |>
  select(
    collapsed_group,
    collapsed_node,
    tree_tip,
    species,
    subgenus,
    section,
    series,
    habitat,
    habitat_notes
  ) |>
  arrange(collapsed_group, tree_tip)

message("Tips in requested collapsed triangles:")
print(group_tip_details, n = Inf, width = Inf)

write.table(
  group_tip_details,
  output_selected_group_tips,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

if (interactive()) {
  View(
    group_tip_details,
    title = "Selected collapsed triangle tips"
  )
}

# ================================================================
# LABEL ALL UNCOLLAPSED TIPS
# ================================================================

collapsed_tip_labels <- unique(
  unlist(
    lapply(
      collapse_table$node,
      function(node_i) {
        descendant_tip_labels(tree, node_i)
      }
    ),
    use.names = FALSE
  )
)

format_tip <- function(label) {
  if (label == focal_tip) {
    return(label)
  }
  
  if (str_detect(label, "^Penicillium_sp[._]")) {
    return(
      label |>
        str_replace(
          "^Penicillium_sp[._]*",
          "Penicillium sp. "
        ) |>
        str_replace_all("_", " ")
    )
  }
  
  str_replace_all(label, "_", " ")
}

label_tip_data <- plot_data |>
  filter(
    isTip,
    is.finite(x),
    is.finite(y),
    !(label %in% collapsed_tip_labels)
  ) |>
  mutate(
    display_label = vapply(label, format_tip, character(1)),
    is_focal_series = label %in% focal_series_tips
  ) |>
  left_join(
    habitat_data,
    by = c("label" = "full_tip_name")
  ) |>
  mutate(
    habitat = factor(
      coalesce(as.character(habitat), "Unknown"),
      levels = allowed_habitats
    )
  )

if (nrow(label_tip_data) == 0) {
  stop("No uncollapsed tree tips remain visible.")
}

if (!(focal_tip %in% label_tip_data$label)) {
  stop("The focal tip is not visible in the plotted tree.")
}

message("Uncollapsed tree tips labeled: ", nrow(label_tip_data))

# ================================================================
# TRIANGLE POSITIONS
# ================================================================

uncollapsed_tips <- uncollapsed_data |>
  filter(isTip) |>
  select(
    tip_label = label,
    tip_x = x,
    tip_y = y
  )

triangle_data <- collapse_table |>
  rowwise() |>
  mutate(
    descendants = list(descendant_tip_labels(tree, node)),
    y_min = {
      rows <- uncollapsed_tips |>
        filter(
          tip_label %in% unlist(descendants, use.names = FALSE)
        )
      min(rows$tip_y, na.rm = TRUE)
    },
    y_max = {
      rows <- uncollapsed_tips |>
        filter(
          tip_label %in% unlist(descendants, use.names = FALSE)
        )
      max(rows$tip_y, na.rm = TRUE)
    },
    y_mid = (y_min + y_max) / 2,
    x_right = {
      rows <- uncollapsed_tips |>
        filter(
          tip_label %in% unlist(descendants, use.names = FALSE)
        )
      max(rows$tip_x, na.rm = TRUE)
    }
  ) |>
  ungroup() |>
  mutate(label_x = x_right + 0.025)

# ================================================================
# HABITAT FRACTIONS BY SECTION AND SERIES
#
# Only retained tree tips are counted.
# Different isolates count separately.
# Pies describe entire mapped taxa, not individual triangles.
# ================================================================

taxon_membership <- bind_rows(
  tip_taxonomy |>
    filter(!is.na(section)) |>
    transmute(
      taxon_rank = "Section",
      taxon_name = section,
      full_tip_name = tree_tip
    ),
  tip_taxonomy |>
    filter(!is.na(series)) |>
    transmute(
      taxon_rank = "Series",
      taxon_name = series,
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
    habitat = factor(
      allowed_habitats,
      levels = allowed_habitats
    ),
    fill = list(n = 0L)
  ) |>
  mutate(
    total = sum(n),
    fraction = if_else(total > 0, n / total, 0)
  ) |>
  ungroup()

write.table(
  taxon_habitat_counts,
  output_fractions,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)

pie_data <- taxon_habitat_counts |>
  select(taxon_rank, taxon_name, habitat, fraction, total) |>
  pivot_wider(
    names_from = habitat,
    values_from = fraction,
    values_fill = 0
  )

for (habitat_name in allowed_habitats) {
  if (!(habitat_name %in% names(pie_data))) {
    pie_data[[habitat_name]] <- 0
  }
}

represented_series <- tip_taxonomy |>
  filter(!is.na(series), series != focal_series) |>
  distinct(series) |>
  arrange(series) |>
  pull(series)

represented_sections <- tip_taxonomy |>
  filter(!is.na(section), section != focal_section) |>
  distinct(section) |>
  arrange(section) |>
  pull(section)

taxon_order <- unique(
  c(
    paste0("Section: ", focal_section),
    paste0("Series: ", focal_series),
    paste0("Series: ", represented_series),
    paste0("Section: ", represented_sections)
  )
)

pie_data <- pie_data |>
  mutate(display_name = paste0(taxon_rank, ": ", taxon_name)) |>
  filter(display_name %in% taxon_order) |>
  mutate(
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
# TREE RECTANGLES
#
# Rectangles show taxon vertical ranges, not necessarily pure clades.
# ================================================================

focal_series_plot_tips <- label_tip_data |>
  filter(is_focal_series)

focal_series_ymin <- min(focal_series_plot_tips$y) - 0.45
focal_series_ymax <- max(focal_series_plot_tips$y) + 0.45
focal_series_xmin <- min(focal_series_plot_tips$x)
focal_series_xmax <- max(focal_series_plot_tips$x)

focal_section_triangles <- triangle_data |>
  filter(
    collapse_rank == "Series",
    subgenus == focal_subgenus,
    section == focal_section
  )

focal_section_plot_tips <- label_tip_data |>
  filter(label %in% focal_section_tips)

focal_section_ymin <- min(
  c(
    focal_series_ymin,
    focal_section_plot_tips$y,
    focal_section_triangles$y_min
  ),
  na.rm = TRUE
) - 0.15

focal_section_ymax <- max(
  c(
    focal_series_ymax,
    focal_section_plot_tips$y,
    focal_section_triangles$y_max
  ),
  na.rm = TRUE
) + 0.15

focal_section_xmax <- max(
  c(
    focal_series_xmax,
    focal_section_plot_tips$x,
    focal_section_triangles$x_right
  ),
  na.rm = TRUE
)

rectangles <- tibble(
  rank = c("Section", "Series"),
  xmin = c(0, max(0, focal_series_xmin - 0.012)),
  xmax = c(
    focal_section_xmax + 0.035,
    focal_series_xmax + 0.025
  ),
  ymin = c(focal_section_ymin, focal_series_ymin),
  ymax = c(focal_section_ymax, focal_series_ymax)
)

# ================================================================
# ADD RECTANGLES BEHIND THE TREE
# ================================================================

p_tree <- p_tree +
  geom_rect(
    data = rectangles |> filter(rank == "Section"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#005F73",
    color = "#005F73",
    alpha = 0.07,
    linewidth = 0.9,
    show.legend = FALSE
  ) +
  geom_rect(
    data = rectangles |> filter(rank == "Series"),
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "#E76F51",
    color = "#E76F51",
    alpha = 0.11,
    linewidth = 0.9,
    show.legend = FALSE
  )

layer_count <- length(p_tree$layers)
rectangle_layer_numbers <- c(layer_count - 1, layer_count)

p_tree$layers <- c(
  p_tree$layers[rectangle_layer_numbers],
  p_tree$layers[-rectangle_layer_numbers]
)

# ================================================================
# ALL UNCOLLAPSED TIP LABELS
# ================================================================

p_tree <- p_tree +
  geom_text(
    data = label_tip_data |> filter(!is_focal_series),
    aes(
      x = x + 0.012,
      y = y,
      label = display_label,
      color = habitat
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    size = 2.8,
    fontface = "italic",
    show.legend = FALSE
  ) +
  geom_text(
    data = label_tip_data |> filter(is_focal_series),
    aes(
      x = x + 0.012,
      y = y,
      label = display_label,
      color = habitat
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    size = 3.3,
    fontface = "italic",
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = habitat_colors,
    limits = allowed_habitats,
    drop = FALSE,
    guide = "none"
  )

# ================================================================
# RECTANGLE LABELS
# ================================================================

p_tree <- p_tree +
  geom_label(
    data = tibble(
      x = rectangles$xmin[rectangles$rank == "Section"] + 0.004,
      y = focal_section_ymax - 0.18,
      label = paste0("Section ", focal_section)
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.8,
    fontface = "bold",
    color = "#005F73",
    fill = "white",
    label.size = 0,
    show.legend = FALSE
  ) +
  geom_label(
    data = tibble(
      x = rectangles$xmin[rectangles$rank == "Series"] + 0.004,
      y = focal_series_ymax - 0.75,
      label = paste0("Series ", focal_series)
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.8,
    fontface = "bold",
    color = "#B33F24",
    fill = "white",
    label.size = 0,
    show.legend = FALSE
  )

# ================================================================
# FOCAL MARKER
# ================================================================

focal_data <- label_tip_data |> filter(label == focal_tip)

if (nrow(focal_data) == 1) {
  p_tree <- p_tree +
    geom_point(
      data = focal_data,
      aes(x = x, y = y),
      inherit.aes = FALSE,
      shape = 21,
      size = 4.8,
      stroke = 1,
      fill = unname(habitat_colors["This study"]),
      color = "black",
      show.legend = FALSE
    )
}

# ================================================================
# COLLAPSED GROUP LABELS
# ================================================================

p_tree <- p_tree +
  geom_label(
    data = triangle_data,
    aes(x = label_x, y = y_mid, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3,
    fontface = "bold",
    color = "black",
    fill = "white",
    label.size = 0,
    show.legend = FALSE
  )

# ================================================================
# ALL VISIBLE BOOTSTRAP VALUES WITHOUT DECIMAL PLACES
#
# Use original internal-node labels rather than collapse labels.
# Support values are retained from the Newick, not recalculated.
# Nodes hidden inside triangles cannot be labeled individually.
# ================================================================

format_bootstrap <- function(value) {
  if (is.na(value) || trimws(value) == "") {
    return(NA_character_)
  }
  
  # Support combined labels such as "95.00/100.00".
  pieces <- strsplit(
    trimws(value),
    "/",
    fixed = TRUE
  )[[1]]
  
  formatted <- vapply(
    pieces,
    function(piece) {
      piece <- trimws(piece)
      numeric_value <- suppressWarnings(as.numeric(piece))
      
      if (!is.na(numeric_value)) {
        sprintf("%.0f", numeric_value)
      } else {
        piece
      }
    },
    character(1)
  )
  
  paste(formatted, collapse = "/")
}

# Internal nodes hidden beneath successfully collapsed triangles.
hidden_internal_nodes <- unique(
  unlist(
    lapply(
      collapse_table$node,
      function(node_i) {
        nodes <- descendant_nodes(tree, node_i)
        
        nodes[
          nodes > Ntip(tree) &
            nodes != node_i
        ]
      }
    ),
    use.names = FALSE
  )
)

# Preserve original support labels before collapse replaced any labels.
original_support <- uncollapsed_data |>
  filter(!isTip) |>
  transmute(
    node,
    original_support = as.character(label)
  )

bootstrap_data <- plot_data |>
  filter(
    !isTip,
    is.finite(x),
    is.finite(y),
    !(node %in% hidden_internal_nodes)
  ) |>
  select(node, x, y) |>
  left_join(
    original_support,
    by = "node"
  ) |>
  mutate(
    support_label = vapply(
      original_support,
      format_bootstrap,
      character(1)
    )
  ) |>
  filter(
    !is.na(support_label),
    support_label != ""
  )

p_tree <- p_tree +
  geom_text(
    data = bootstrap_data,
    aes(
      x = x,
      y = y,
      label = support_label
    ),
    inherit.aes = FALSE,
    hjust = 1.08,
    vjust = -0.42,
    size = 2.4,
    color = "black",
    show.legend = FALSE
  )

# ================================================================
# SCALE BAR BELOW TREE
# ================================================================

scale_bar_y <- min(uncollapsed_data$y, na.rm = TRUE) - 3

p_tree <- p_tree +
  geom_treescale(
    x = 0.02,
    y = scale_bar_y,
    width = 0.1,
    fontsize = 4.2,
    linesize = 1
  )

# ================================================================
# TREE RANGE
# ================================================================

tree_xmax <- max(
  plot_data$x,
  label_tip_data$x + 0.40,
  triangle_data$label_x + 0.28,
  rectangles$xmax + 0.02,
  na.rm = TRUE
)

p_tree <- p_tree +
  coord_cartesian(
    xlim = c(-0.02, tree_xmax),
    ylim = c(
      scale_bar_y - 1,
      max(uncollapsed_data$y, na.rm = TRUE) + 2
    ),
    clip = "off"
  ) +
  theme_tree2() +
  theme(
    axis.text.x = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 13),
    legend.position = "none",
    plot.margin = margin(25, 130, 25, 25)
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
    xlim = c(0.5, 6),
    ylim = c(0.3, nrow(pie_data) + 0.7),
    clip = "off"
  ) +
  labs(title = "Habitat composition by section and series") +
  theme_void() +
  theme(
    plot.title = element_text(size = 17, face = "bold", hjust = 0),
    legend.position = "right",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    plot.margin = margin(35, 30, 35, 30)
  )

# ================================================================
# FINAL EXCLUSION CHECK
# ================================================================

if (
  any(excluded_tips %in% tree$tip.label) ||
  any(excluded_tips %in% taxonomy_mapping$tree_tip) ||
  any(excluded_tips %in% tip_taxonomy$tree_tip) ||
  any(excluded_tips %in% habitat_data$full_tip_name) ||
  any(excluded_tips %in% taxon_membership$full_tip_name) ||
  any(excluded_tips %in% label_tip_data$label) ||
  any(excluded_tips %in% group_tip_details$tree_tip)
) {
  stop("An excluded tip remains in tree or analysis data.")
}

# ================================================================
# COMBINE AND SAVE
#
# Existing output files at these paths will be overwritten.
# Original CSV and Newick files are not modified.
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
  width = 27,
  height = 20,
  units = "in",
  device = "pdf",
  limitsize = FALSE
)

if (!file.exists(output_pdf)) {
  stop("PDF was not created: ", output_pdf)
}

message("Saved plot: ", normalizePath(output_pdf))
message("Saved tree mapping: ", output_mapping)
message("Saved unmatched tips: ", output_unmatched)
message("Saved mapped habitats: ", output_habitats)
message("Saved collapsed groups: ", output_groups)
message("Saved habitat fractions: ", output_fractions)
message("Saved selected triangle tips: ", output_selected_group_tips)