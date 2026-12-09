# ================================================================
# Load packages
# ================================================================

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tibble)
library(grid)

# ================================================================
# Input and output paths
# ================================================================

tree_file <- paste0(
  "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies/",
  "All_pezizo_genomes.nwk"
)

output_pdf <- paste0(
  "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies/",
  "fungal_tree_taxonomic_clades.pdf"
)

output_table <- paste0(
  "/Users/quinnmoon/Downloads/PRB_SSBS/Phylogenies/",
  "fungal_tip_taxonomy.tsv"
)

# ================================================================
# Read the original Newick tree
# ================================================================

tree <- read.tree(tree_file)

# ================================================================
# Taxonomy table
# ================================================================

taxonomy <- tribble(
  ~full_tip_name, ~phylum, ~class, ~order, ~family,
  ~genus, ~species, ~accession,
  
  "Acremonium_sp_UM1754",
  "Ascomycota", "Sordariomycetes", "Hypocreales",
  "Bionectriaceae", "Acremonium", "sp.", "UM1754",
  
  "Furcasterigmium_furcatum_JCM_9210",
  "Ascomycota", "Sordariomycetes", "Hypocreales",
  "Bionectriaceae", "Furcasterigmium", "furcatum", "JCM 9210",
  
  "Plectosphaerella_cucumerina_MPI-CAGE-AT-0016",
  "Ascomycota", "Sordariomycetes", "Glomerellales",
  "Plectosphaerellaceae", "Plectosphaerella", "cucumerina",
  "MPI-CAGE-AT-0016",
  
  "Verticillium_dahliae_MPI-CAGE-AT-0001",
  "Ascomycota", "Sordariomycetes", "Glomerellales",
  "Plectosphaerellaceae", "Verticillium", "dahliae",
  "MPI-CAGE-AT-0001",
  
  "Colletotrichum_higginsianum_IMI_349063",
  "Ascomycota", "Sordariomycetes", "Glomerellales",
  "Glomerellaceae", "Colletotrichum", "higginsianum",
  "IMI 349063",
  
  "Paracremonium_sp_UM1742",
  "Ascomycota", "Sordariomycetes", "Hypocreales",
  "Nectriaceae", "Paracremonium", "sp.", "UM1742",
  
  "Cosmospora_coccinea_CBS_341.70",
  "Ascomycota", "Sordariomycetes", "Hypocreales",
  "Nectriaceae", "Cosmospora", "coccinea", "CBS 341.70",
  
  "Trichoderma_reesei_QM6a",
  "Ascomycota", "Sordariomycetes", "Hypocreales",
  "Hypocreaceae", "Trichoderma", "reesei", "QM6a",
  
  "Scedosporium_sp_UM1744",
  "Ascomycota", "Sordariomycetes", "Microascales",
  "Microascaceae", "Scedosporium", "sp.", "UM1744",
  
  "Scedosporium_minutisporum_MUT_6113",
  "Ascomycota", "Sordariomycetes", "Microascales",
  "Microascaceae", "Scedosporium", "minutisporum", "MUT 6113",
  
  "Scedosporium_apiospermum_IHEM_14462",
  "Ascomycota", "Sordariomycetes", "Microascales",
  "Microascaceae", "Scedosporium", "apiospermum", "IHEM 14462",
  
  "Lomentospora_prolificans_90853",
  "Ascomycota", "Sordariomycetes", "Microascales",
  "Microascaceae", "Lomentospora", "prolificans", "90853",
  
  "Penicillium_sp_UM1743",
  "Ascomycota", "Eurotiomycetes", "Eurotiales",
  "Aspergillaceae", "Penicillium", "sp.", "UM1743",
  
  "Penicillium_janthinellum_NRRL_35451",
  "Ascomycota", "Eurotiomycetes", "Eurotiales",
  "Aspergillaceae", "Penicillium", "janthinellum", "NRRL 35451",
  
  "Penicillium_rubens_Wisconsin54-1255",
  "Ascomycota", "Eurotiomycetes", "Eurotiales",
  "Aspergillaceae", "Penicillium", "rubens", "Wisconsin54-1255",
  
  "Aspergillus_nidulans_FGSC_A4",
  "Ascomycota", "Eurotiomycetes", "Eurotiales",
  "Aspergillaceae", "Aspergillus", "nidulans", "FGSC A4",
  
  "Talaromyces_marneffei_ATCC_18224",
  "Ascomycota", "Eurotiomycetes", "Eurotiales",
  "Trichocomaceae", "Talaromyces", "marneffei", "ATCC 18224",
  
  "Exophiala_mansonii_UM1755",
  "Ascomycota", "Eurotiomycetes", "Chaetothyriales",
  "Herpotrichiellaceae", "Exophiala", "mansonii", "UM1755",
  
  "Exophiala_mesophila_CBS_402.95",
  "Ascomycota", "Eurotiomycetes", "Chaetothyriales",
  "Herpotrichiellaceae", "Exophiala", "mesophila", "CBS 402.95",
  
  "Exophiala_dermatitidis_NIH_UT8656",
  "Ascomycota", "Eurotiomycetes", "Chaetothyriales",
  "Herpotrichiellaceae", "Exophiala", "dermatitidis", "NIH UT8656",
  
  "Cladophialophora_carrionii_CBS_160.54",
  "Ascomycota", "Eurotiomycetes", "Chaetothyriales",
  "Herpotrichiellaceae", "Cladophialophora", "carrionii",
  "CBS 160.54",
  
  "Botrytis_cinerea_B05.10",
  "Ascomycota", "Leotiomycetes", "Helotiales",
  "Sclerotiniaceae", "Botrytis", "cinerea", "B05.10"
)

# ================================================================
# Create display labels
#
# All labels become "Genus species", except Penicillium_sp_UM1743,
# which remains exactly as written.
# ================================================================

taxonomy <- taxonomy |>
  mutate(
    display_label = if_else(
      full_tip_name == "Penicillium_sp_UM1743",
      "Penicillium_sp_UM1743",
      paste(genus, species)
    )
  )

# ================================================================
# Validate metadata against the tree
# ================================================================

tree_tips_missing_from_taxonomy <- setdiff(
  tree$tip.label,
  taxonomy$full_tip_name
)

taxonomy_labels_missing_from_tree <- setdiff(
  taxonomy$full_tip_name,
  tree$tip.label
)

if (length(tree_tips_missing_from_taxonomy) > 0) {
  message(
    "Tree tips missing from taxonomy:\n",
    paste(tree_tips_missing_from_taxonomy, collapse = "\n")
  )
}

if (length(taxonomy_labels_missing_from_tree) > 0) {
  message(
    "Taxonomy labels missing from tree:\n",
    paste(taxonomy_labels_missing_from_tree, collapse = "\n")
  )
}

if (
  length(tree_tips_missing_from_taxonomy) > 0 ||
  length(taxonomy_labels_missing_from_tree) > 0
) {
  stop("Tree and taxonomy labels do not match.")
}

# ================================================================
# Write the Excel-ready taxonomy table
# ================================================================

taxonomy_export <- taxonomy |>
  select(
    `Full tip name` = full_tip_name,
    Phylum = phylum,
    Class = class,
    Order = order,
    Family = family,
    Genus = genus,
    Species = species,
    Accession = accession
  )

write.table(
  taxonomy_export,
  file = output_table,
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE,
  na = ""
)

# ================================================================
# Create the base tree
# ================================================================

base_tree <- ggtree(
  tree,
  layout = "rectangular",
  size = 1.1,
  color = "black"
)

# Obtain tip coordinates from ggtree.
tip_positions <- base_tree$data |>
  filter(isTip) |>
  select(
    full_tip_name = label,
    x,
    y
  )

# Join taxonomy to plotting coordinates.
tax_plot <- taxonomy |>
  left_join(
    tip_positions,
    by = "full_tip_name"
  )

if (any(is.na(tax_plot$x)) || any(is.na(tax_plot$y))) {
  stop("One or more tips did not receive plotting coordinates.")
}

# Maximum branch-length position.
tree_xmax <- max(
  base_tree$data$x,
  na.rm = TRUE
)

# ================================================================
# Construct phylum, class, and order bands
# ================================================================

make_band <- function(data, rank, start_fraction, end_fraction) {
  data |>
    group_by(.data[[rank]]) |>
    summarise(
      taxon = first(.data[[rank]]),
      minimum_tip_x = min(x),
      ymin = min(y) - 0.48,
      ymax = max(y) + 0.48,
      .groups = "drop"
    ) |>
    mutate(
      rank = rank,
      xmin = pmax(
        0,
        minimum_tip_x - start_fraction * tree_xmax
      ),
      xmax = tree_xmax + end_fraction * tree_xmax,
      fill_key = paste(rank, taxon, sep = ": ")
    )
}

bands <- bind_rows(
  make_band(
    tax_plot,
    rank = "phylum",
    start_fraction = 1.00,
    end_fraction = 0.04
  ),
  make_band(
    tax_plot,
    rank = "class",
    start_fraction = 0.72,
    end_fraction = 0.03
  ),
  make_band(
    tax_plot,
    rank = "order",
    start_fraction = 0.45,
    end_fraction = 0.02
  )
)

# ================================================================
# Saturated taxonomic colors
# ================================================================

band_colors <- c(
  "phylum: Ascomycota" = "#F2C14E",
  
  "class: Sordariomycetes" = "#2A9D8F",
  "class: Eurotiomycetes" = "#457B9D",
  "class: Leotiomycetes" = "#D81B60",
  
  "order: Hypocreales" = "#009E73",
  "order: Glomerellales" = "#D55E00",
  "order: Microascales" = "#E69F00",
  "order: Eurotiales" = "#0072B2",
  "order: Chaetothyriales" = "#7B2CBF",
  "order: Helotiales" = "#CC0066"
)

# Legend order.
legend_breaks <- c(
  "phylum: Ascomycota",
  
  "class: Sordariomycetes",
  "class: Eurotiomycetes",
  "class: Leotiomycetes",
  
  "order: Hypocreales",
  "order: Glomerellales",
  "order: Microascales",
  "order: Eurotiales",
  "order: Chaetothyriales",
  "order: Helotiales"
)

# ================================================================
# Build the plot
# ================================================================

p <- base_tree

# Phylum background.
p <- p +
  geom_rect(
    data = bands |>
      filter(rank == "phylum"),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = fill_key
    ),
    inherit.aes = FALSE,
    alpha = 0.05,
    color = NA
  )

# Class backgrounds.
p <- p +
  geom_rect(
    data = bands |>
      filter(rank == "class"),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = fill_key
    ),
    inherit.aes = FALSE,
    alpha = 0.10,
    color = NA
  )

# Order backgrounds.
p <- p +
  geom_rect(
    data = bands |>
      filter(rank == "order"),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = fill_key
    ),
    inherit.aes = FALSE,
    alpha = 0.18,
    color = NA
  )

# Redraw every original branch above the colored backgrounds.
p <- p +
  geom_tree(
    color = "black",
    linewidth = 1.1
  )

# Retain all original internal node/bootstrap values.
p <- p +
  geom_text2(
    aes(
      subset = !isTip &
        !is.na(label) &
        label != "",
      label = label
    ),
    hjust = 1.12,
    vjust = -0.55,
    size = 4.8,
    fontface = "bold",
    color = "black"
  )

# Add shortened tip labels.
p <- p +
  geom_text(
    data = tax_plot,
    aes(
      x = x + 0.025,
      y = y,
      label = display_label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 5.4,
    fontface = "italic",
    color = "black"
  )

# Mark UM tips with black circles.
um_tip_positions <- tax_plot |>
  filter(
    grepl("UM[0-9]+", full_tip_name)
  )

p <- p +
  geom_point(
    data = um_tip_positions,
    aes(
      x = x,
      y = y
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 4.5,
    stroke = 0.8,
    color = "black",
    fill = "black"
  )

# Add a branch-length scale bar of exactly 0.1.
p <- p +
  geom_treescale(
    x = 0.02,
    y = 0.35,
    width = 0.1,
    fontsize = 5.2,
    linesize = 1.2
  )

# Add and retain the complete legend.
p <- p +
  scale_fill_manual(
    name = "Taxonomic background",
    values = band_colors,
    breaks = legend_breaks,
    drop = FALSE,
    guide = guide_legend(
      title.position = "top",
      title.hjust = 0,
      keywidth = unit(1.0, "cm"),
      keyheight = unit(0.72, "cm"),
      override.aes = list(alpha = 0.55)
    )
  )

# ================================================================
# Final formatting
# ================================================================

p <- p +
  coord_cartesian(
    xlim = c(
      -0.03,
      tree_xmax + 0.90
    ),
    clip = "off"
  ) +
  theme_tree2() +
  theme(
    axis.text.x = element_text(
      size = 14,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 15,
      color = "black"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 17,
      face = "bold"
    ),
    legend.text = element_text(
      size = 14
    ),
    legend.spacing.y = unit(
      0.15,
      "cm"
    ),
    plot.margin = margin(
      t = 25,
      r = 100,
      b = 30,
      l = 30
    )
  )

# Display the plot in an interactive R session.
print(p)

# ================================================================
# Save with base R's PDF device
# ================================================================

if (!dir.exists(dirname(output_pdf))) {
  stop(
    "Output directory does not exist: ",
    dirname(output_pdf)
  )
}

pdf(
  file = output_pdf,
  width = 24,
  height = 15,
  onefile = TRUE,
  useDingbats = FALSE
)

print(p)

dev.off()

# ================================================================
# Verify outputs
# ================================================================

if (!file.exists(output_pdf)) {
  stop("PDF was not created: ", output_pdf)
}

if (!file.exists(output_table)) {
  stop("Taxonomy table was not created: ", output_table)
}

message(
  "Saved PDF: ",
  normalizePath(output_pdf)
)

message(
  "PDF size: ",
  file.info(output_pdf)$size,
  " bytes"
)

message(
  "Saved taxonomy table: ",
  normalizePath(output_table)
)