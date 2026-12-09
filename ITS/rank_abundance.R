# ============================================================
# THREE-PANEL OTU RANK–ABUNDANCE FIGURE
#
# Panels:
#   Replicate 1
#   Replicate 2
#   Pooled replicates 1 + 2
#
# Point color: phylum
# Labels: three most abundant OTUs per panel
#
# Taxon labels use the most specific available assignment:
#   species > genus > family > order > class > phylum
#
# Relative abundance represents sequencing reads, not organism
# abundance. Zero-count OTUs are excluded from each panel.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "readr",
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggrepel"
)

missing_packages <- packages[
  !vapply(
    packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)


# ============================================================
# 2. SELECT FILES
# ============================================================

message("Select the OTU abundance table.")
otu_file <- file.choose()

message("Select the taxonomy CSV file.")
taxonomy_file <- file.choose()

output_directory <- file.path(
  dirname(otu_file),
  "rank_abundance_results"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

sample_1_column <- "Shadmani_1_ITS"
sample_2_column <- "Shadmani_2_ITS"


# ============================================================
# 3. LOAD TABLES
# ============================================================

otu_raw <- readr::read_delim(
  otu_file,
  delim = NULL,
  col_types = cols(.default = col_character()),
  name_repair = "minimal",
  trim_ws = TRUE,
  show_col_types = FALSE
)

taxonomy_raw <- readr::read_csv(
  taxonomy_file,
  col_types = cols(.default = col_character()),
  name_repair = "minimal",
  trim_ws = TRUE,
  show_col_types = FALSE
)

clean_header <- function(x) {
  trimws(sub("^\ufeff", "", x))
}

names(otu_raw) <- clean_header(names(otu_raw))

names(taxonomy_raw) <- tolower(
  clean_header(names(taxonomy_raw))
)

if (
  anyDuplicated(names(otu_raw)) ||
  anyDuplicated(names(taxonomy_raw))
) {
  stop("Duplicate column names found in an input table.")
}

id_candidates <- c(
  "OUT_ID",
  "OTU_ID",
  "OTU",
  "ASV_ID",
  "Feature ID"
)

id_matches <- intersect(
  id_candidates,
  names(otu_raw)
)

if (length(id_matches) == 0) {
  stop(
    "No OTU ID column found. Available columns: ",
    paste(names(otu_raw), collapse = ", ")
  )
}

otu_id_column <- id_matches[1]

required_otu_columns <- c(
  otu_id_column,
  sample_1_column,
  sample_2_column
)

if (!all(required_otu_columns %in% names(otu_raw))) {
  stop(
    "Missing OTU columns: ",
    paste(
      setdiff(required_otu_columns, names(otu_raw)),
      collapse = ", "
    )
  )
}

if (!all(c("qseqid", "phylum") %in% names(taxonomy_raw))) {
  stop(
    "Taxonomy CSV must contain qseqid and phylum. Found: ",
    paste(names(taxonomy_raw), collapse = ", ")
  )
}


# ============================================================
# 4. VALIDATE AND AGGREGATE OTU COUNTS
# ============================================================

parse_counts <- function(x, column_name) {
  
  values <- suppressWarnings(
    as.numeric(trimws(x))
  )
  
  if (
    any(!is.finite(values)) ||
    any(values < 0) ||
    any(abs(values - round(values)) > 1e-8)
  ) {
    stop(
      column_name,
      " contains missing, invalid, negative, or noninteger counts."
    )
  }
  
  values
}

otu_counts <- tibble(
  OTU_ID = trimws(otu_raw[[otu_id_column]]),
  
  sample_1_count = parse_counts(
    otu_raw[[sample_1_column]],
    sample_1_column
  ),
  
  sample_2_count = parse_counts(
    otu_raw[[sample_2_column]],
    sample_2_column
  )
)

if (any(is.na(otu_counts$OTU_ID) | otu_counts$OTU_ID == "")) {
  stop("Missing or empty OTU identifiers found.")
}

if (anyDuplicated(otu_counts$OTU_ID)) {
  warning("Duplicate OTU IDs found; counts will be summed.")
}

otu_counts <- otu_counts %>%
  group_by(OTU_ID) %>%
  summarise(
    sample_1_count = sum(sample_1_count),
    sample_2_count = sum(sample_2_count),
    .groups = "drop"
  ) %>%
  mutate(
    pooled_count = sample_1_count + sample_2_count
  )

if (
  sum(otu_counts$sample_1_count) == 0 ||
  sum(otu_counts$sample_2_count) == 0
) {
  stop("Each replicate must contain at least one positive count.")
}


# ============================================================
# 5. CLEAN TAXONOMY
# ============================================================

taxonomic_ranks <- c(
  "kingdom",
  "phylum",
  "class",
  "order",
  "family",
  "genus",
  "species"
)

# Missing optional ranks are allowed.
for (rank_name in taxonomic_ranks) {
  if (!rank_name %in% names(taxonomy_raw)) {
    taxonomy_raw[[rank_name]] <- NA_character_
  }
}

clean_taxon <- function(x) {
  
  x <- trimws(as.character(x))
  
  invalid <- is.na(x) |
    tolower(x) %in% c(
      "",
      "na",
      "n/a",
      "unclassified",
      "unknown",
      "unassigned",
      "unidentified",
      "not assigned",
      "-"
    )
  
  x[invalid] <- NA_character_
  x
}

taxonomy <- taxonomy_raw %>%
  transmute(
    OTU_ID = trimws(qseqid),
    across(all_of(taxonomic_ranks), clean_taxon)
  ) %>%
  filter(
    !is.na(OTU_ID),
    OTU_ID != ""
  ) %>%
  distinct()

# Stop if duplicate identifiers have contradictory assignments.
taxonomy_conflicts <- taxonomy %>%
  group_by(OTU_ID) %>%
  summarise(
    across(
      all_of(taxonomic_ranks),
      ~ n_distinct(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  filter(
    if_any(
      all_of(taxonomic_ranks),
      ~ .x > 1
    )
  )

if (nrow(taxonomy_conflicts) > 0) {
  print(taxonomy_conflicts)
  
  stop(
    "Conflicting taxonomy assignments found for duplicate OTU IDs."
  )
}

# Consolidate nonconflicting duplicate taxonomy records.
first_known <- function(x) {
  known <- x[!is.na(x)]
  
  if (length(known) == 0) {
    NA_character_
  } else {
    known[1]
  }
}

taxonomy <- taxonomy %>%
  group_by(OTU_ID) %>%
  summarise(
    across(all_of(taxonomic_ranks), first_known),
    .groups = "drop"
  ) %>%
  mutate(
    taxon_name = coalesce(
      species,
      genus,
      family,
      order,
      class,
      phylum,
      kingdom,
      "Unclassified"
    ),
    
    taxon_rank = case_when(
      !is.na(species) ~ "species",
      !is.na(genus) ~ "genus",
      !is.na(family) ~ "family",
      !is.na(order) ~ "order",
      !is.na(class) ~ "class",
      !is.na(phylum) ~ "phylum",
      !is.na(kingdom) ~ "kingdom",
      TRUE ~ "unclassified"
    ),
    
    # Show when the label is only a higher-rank assignment.
    taxon_label = case_when(
      taxon_rank == "species" ~ taxon_name,
      taxon_rank == "genus" ~ paste0(taxon_name, " sp."),
      taxon_rank == "unclassified" ~ "Unclassified",
      TRUE ~ paste0(taxon_name, " [", taxon_rank, "]")
    ),
    
    phylum = replace_na(phylum, "Unclassified")
  )


# ============================================================
# 6. JOIN COUNTS AND TAXONOMY
# ============================================================

unmatched_otus <- otu_counts %>%
  anti_join(taxonomy, by = "OTU_ID")

joined_counts <- otu_counts %>%
  left_join(taxonomy, by = "OTU_ID") %>%
  mutate(
    phylum = replace_na(phylum, "Unclassified"),
    taxon_label = replace_na(taxon_label, "Unclassified"),
    taxon_rank = replace_na(taxon_rank, "unclassified")
  )

cat(
  "\nOTUs in count table: ", nrow(otu_counts),
  "\nOTUs without matching taxonomy: ", nrow(unmatched_otus),
  "\n",
  sep = ""
)


# ============================================================
# 7. INDEPENDENT RANK–ABUNDANCE CURVES
# ============================================================

sample_levels <- c(
  "Replicate 1",
  "Replicate 2",
  "Pooled"
)

rank_data <- joined_counts %>%
  pivot_longer(
    cols = c(
      sample_1_count,
      sample_2_count,
      pooled_count
    ),
    names_to = "sample",
    values_to = "read_count"
  ) %>%
  mutate(
    sample = recode(
      sample,
      sample_1_count = "Replicate 1",
      sample_2_count = "Replicate 2",
      pooled_count = "Pooled"
    ),
    
    sample = factor(
      sample,
      levels = sample_levels
    )
  ) %>%
  filter(read_count > 0) %>%
  group_by(sample) %>%
  arrange(
    desc(read_count),
    OTU_ID,
    .by_group = TRUE
  ) %>%
  mutate(
    rank = row_number(),
    total_reads = sum(read_count),
    relative_abundance = read_count / total_reads,
    abundance_percent = 100 * relative_abundance
  ) %>%
  ungroup()

sample_summary <- rank_data %>%
  group_by(sample) %>%
  summarise(
    total_reads = first(total_reads),
    observed_OTUs = n(),
    .groups = "drop"
  )

print(sample_summary)


# ============================================================
# LABEL THE FIVE MOST ABUNDANT OTUs PER PANEL
# ============================================================

top_taxa <- rank_data %>%
  group_by(sample) %>%
  slice_min(
    order_by = rank,
    n = 5,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    plot_label = paste0(
      taxon_label,
      "\n",
      formatC(
        abundance_percent,
        format = "f",
        digits = 1
      ),
      "%"
    )
  ) %>%
  group_by(sample, taxon_label) %>%
  mutate(
    plot_label = if_else(
      n() > 1,
      paste0(
        plot_label,
        "\nOTU ",
        substr(OTU_ID, 1, 8)
      ),
      plot_label
    )
  ) %>%
  ungroup()

# ============================================================
# 9. PHYLUM COLORS
# ============================================================

phylum_levels <- sort(unique(rank_data$phylum))

phylum_colors <- setNames(
  grDevices::hcl.colors(
    length(phylum_levels),
    palette = "Dark 3"
  ),
  phylum_levels
)

if ("Ascomycota" %in% phylum_levels) {
  phylum_colors["Ascomycota"] <- "#8C6D4F"
}

if ("Basidiomycota" %in% phylum_levels) {
  phylum_colors["Basidiomycota"] <- "#397FA1"
}

if ("Unclassified" %in% phylum_levels) {
  phylum_colors["Unclassified"] <- "#454545"
}


# ============================================================
# 10. THREE-PANEL PLOT
#
# Logarithmic y axis; common scales across panels.
# ============================================================

maximum_rank <- max(rank_data$rank)

label_nudge <- max(
  1,
  maximum_rank * 0.08
)

plot_caption <- paste(
  "OTUs are ranked independently within each panel.",
  "Pooled abundance is calculated from summed replicate counts before normalization.",
  "Points are colored by phylum; labels identify the three most abundant OTUs",
  "using the most specific available taxonomic assignment.",
  "Zero-count OTUs are excluded. Ties are resolved by OTU ID.",
  "Relative ITS read abundance does not directly measure organism abundance."
)

rank_abundance_plot <- ggplot(
  rank_data,
  aes(
    x = rank,
    y = relative_abundance
  )
) +
  geom_line(
    aes(group = sample),
    color = "#777777",
    linewidth = 0.55
  ) +
  geom_point(
    aes(color = phylum),
    size = 2.0,
    alpha = 0.85
  ) +
  ggrepel::geom_label_repel(
    data = top_taxa,
    aes(
      label = plot_label,
      color = phylum
    ),
    size = 3.4,
    fill = "white",
    fontface = "bold",
    box.padding = 0.5,
    point.padding = 0.3,
    nudge_x = label_nudge,
    direction = "both",
    min.segment.length = 0,
    segment.color = "#666666",
    max.overlaps = Inf,
    max.time = 3,
    seed = 42,
    show.legend = FALSE
  ) +
  facet_wrap(
    vars(sample),
    nrow = 1,
    scales = "fixed"
  ) +
  scale_color_manual(
    values = phylum_colors,
    name = "Phylum"
  ) +
  scale_y_log10(
    labels = scales::label_percent(),
    expand = expansion(mult = c(0.06, 0.25))
  ) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = c(0.02, 0.12))
  ) +
  labs(
    title = "Fungal OTU rank–abundance distributions",
    subtitle = "Replicate 1, Replicate 2, and pooled replicates",
    x = "OTU abundance rank",
    y = "Relative read abundance (log scale)",
    caption = paste(
      strwrap(plot_caption, width = 160),
      collapse = "\n"
    )
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_rect(
      fill = "#F3F3F3",
      color = "#777777",
      linewidth = 0.4
    ),
    strip.text = element_text(
      face = "bold",
      size = 14
    ),
    plot.title = element_text(
      face = "bold",
      size = 19
    ),
    plot.subtitle = element_text(size = 12),
    plot.caption = element_text(
      hjust = 0,
      size = 9
    ),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    panel.spacing = grid::unit(1.2, "lines"),
    plot.margin = margin(12, 15, 12, 12)
  )

print(rank_abundance_plot)


# ============================================================
# 11. PRINT TOP THREE OTUs PER PANEL
# ============================================================

cat("\nTOP THREE OTUs PER PANEL\n")

print(
  top_taxa %>%
    select(
      sample,
      rank,
      OTU_ID,
      taxon_label,
      phylum,
      read_count,
      abundance_percent
    ),
  n = Inf,
  width = Inf
)


# ============================================================
# 12. SAVE FIGURE AND SUPPORTING TABLES
# ============================================================

png_file <- file.path(
  output_directory,
  "OTU_rank_abundance_three_panels.png"
)

pdf_file <- file.path(
  output_directory,
  "OTU_rank_abundance_three_panels.pdf"
)

rds_file <- file.path(
  output_directory,
  "OTU_rank_abundance_three_panels.rds"
)

ggsave(
  filename = png_file,
  plot = rank_abundance_plot,
  width = 18,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = pdf_file,
  plot = rank_abundance_plot,
  width = 18,
  height = 7,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

saveRDS(rank_abundance_plot, rds_file)

write_tsv(
  rank_data,
  file.path(
    output_directory,
    "OTU_rank_abundance_values.tsv"
  )
)

write_tsv(
  top_taxa,
  file.path(
    output_directory,
    "top_three_OTUs_per_panel.tsv"
  )
)

write_tsv(
  sample_summary,
  file.path(
    output_directory,
    "sample_read_counts_and_OTU_richness.tsv"
  )
)

write_tsv(
  unmatched_otus,
  file.path(
    output_directory,
    "OTUs_without_matching_taxonomy.tsv"
  )
)

cat(
  "\nOutputs saved to:\n",
  normalizePath(output_directory),
  "\n"
)

output_files <- c(png_file, pdf_file, rds_file)

print(
  data.frame(
    file = output_files,
    exists = file.exists(output_files),
    size_bytes = file.info(output_files)$size
  )
)