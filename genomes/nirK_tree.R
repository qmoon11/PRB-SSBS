# ============================================================
# FINAL TREE + SINGLE DOMAIN TRACK PER PROTEIN
#
# Changes:
#   Double all font sizes
#   Collapse overlapping hits with the same CDD accession
#   One domain track per protein
#   Retain branch lengths, support labels, and scale bar
#   Remove tips without InterProScan records
#   No DeepTMHMM
#
# Overlapping same-accession intervals are merged for DISPLAY.
# Original coordinates remain available in the evidence TSV.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c("data.table", "ggplot2", "patchwork", "ape")

missing_packages <- packages[
  !vapply(
    packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages)) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

if (!requireNamespace("ggtree", quietly = TRUE)) {
  stop("ggtree must be installed before running this script.")
}

library(data.table)
library(ggplot2)
library(patchwork)
library(ape)

is.waive <- function(x) inherits(x, "waiver")


# ============================================================
# 2. FILES AND FONT SETTINGS
# ============================================================

base_directory <- paste0(
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes/",
  "denit/nirK_final_curated"
)

tree_file <- file.path(
  base_directory,
  "final_nirK_candidate_tree.treefile"
)

sequence_file <- file.path(
  base_directory,
  "final_references_plus_candidates.faa"
)

output_directory <- file.path(
  base_directory,
  "final_single_track_double_text"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(tree_file)) {
  message("Select the final IQ-TREE .treefile.")
  tree_file <- file.choose()
}

if (!file.exists(sequence_file)) {
  message("Select the UNALIGNED final protein FASTA.")
  sequence_file <- file.choose()
}

message("Select the downloaded InterProScan TSV.")
interpro_file <- file.choose()

font_multiplier <- 2

tip_font <- 3.0 * font_multiplier
support_font <- 2.5 * font_multiplier
domain_font <- 3.0 * font_multiplier
length_font <- 2.8 * font_multiplier
status_font <- 2.4 * font_multiplier

panel_title_font <- 14 * font_multiplier
subtitle_font <- 10 * font_multiplier
figure_title_font <- 18 * font_multiplier
legend_font <- 9 * font_multiplier
caption_font <- 8.5 * font_multiplier
scale_font <- 3 * font_multiplier

scale_bar_length <- 0.5


# ============================================================
# 3. NAME MAPPING
# ============================================================

canonical_id <- function(x) {
  
  x <- sub("^>", "", trimws(as.character(x)))
  x <- sub("\\s.*$", "", x)
  
  mapping <- c(
    AC4KHB_004046 = "Par_candidate",
    AC4KHC_001224 = "Pen_candidate",
    AC4KG9_005482 = "Sce_candidate_1",
    AC4KG9_010397 = "Sce_candidate_2",
    AC4KHA_009621 = "Fur_competing_candidate",
    AC4KHD_003436 = "Exo_competing_candidate",
    
    VERIFIED_Fusarium_oxysporum = "Foxy_reference",
    KAH7205318 = "Foxy_reference",
    
    VERIFIED_Penicillium_rubens = "Prub_reference",
    XP_002564428 = "Prub_reference",
    
    OUTGROUP_LACCASE_Aspergillus_nidulans =
      "Aspergillus_laccase",
    CAA36787 = "Aspergillus_laccase",
    
    OUTGROUP_LACCASE_Neurospora_crassa =
      "Neurospora_laccase",
    AAA33591 = "Neurospora_laccase"
  )
  
  answer <- x
  
  for (token in names(mapping)) {
    answer[grepl(token, x, fixed = TRUE)] <-
      unname(mapping[token])
  }
  
  answer
}

display_lookup <- c(
  Foxy_reference = "Fusarium oxysporum [reference]",
  Prub_reference = "Penicillium rubens [reference]",
  Par_candidate = "Par: AC4KHB_004046-T1",
  Pen_candidate = "Pen: AC4KHC_001224-T1",
  Sce_candidate_1 = "Sce: AC4KG9_005482-T1",
  Sce_candidate_2 = "Sce: AC4KG9_010397-T1",
  Fur_competing_candidate = "Fur: AC4KHA_009621-T1",
  Exo_competing_candidate = "Exo: AC4KHD_003436-T1",
  Aspergillus_laccase = "Aspergillus nidulans [laccase outgroup]",
  Neurospora_laccase = "Neurospora crassa [laccase outgroup]"
)


# ============================================================
# 4. READ FASTA LENGTHS
# ============================================================

read_fasta_lengths <- function(path) {
  
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  
  headers <- which(startsWith(lines, ">"))
  
  if (!length(headers)) stop("No FASTA headers found.")
  
  ends <- c(headers[-1] - 1L, length(lines))
  parts <- list()
  
  for (i in seq_along(headers)) {
    
    header <- sub("^>", "", lines[headers[i]])
    
    sequence <- if (headers[i] + 1L <= ends[i]) {
      paste(lines[(headers[i] + 1L):ends[i]], collapse = "")
    } else {
      ""
    }
    
    sequence <- toupper(gsub("\\s+", "", sequence))
    sequence <- sub("\\*$", "", sequence)
    
    if (!nzchar(sequence)) stop("Empty sequence: ", header)
    
    if (grepl("-", sequence, fixed = TRUE)) {
      stop("Use the UNALIGNED FASTA, not the alignment.")
    }
    
    parts <- append(parts, list(
      data.table(
        canonical = canonical_id(header),
        fasta_header = header,
        protein_length = nchar(sequence)
      )
    ))
  }
  
  rbindlist(parts)
}

protein_lengths <- read_fasta_lengths(sequence_file)

if (anyDuplicated(protein_lengths$canonical)) {
  stop("Duplicate canonical IDs in the protein FASTA.")
}


# ============================================================
# 5. READ INTERPROSCAN TSV
# ============================================================

domains <- fread(
  interpro_file,
  header = FALSE,
  sep = "\t",
  fill = TRUE,
  colClasses = "character",
  na.strings = c("", "NA", "-")
)

if (ncol(domains) < 13) {
  stop("Expected at least 13 InterProScan TSV columns.")
}

standard_names <- c(
  "sequence_id", "sequence_md5", "reported_length",
  "analysis", "signature_accession", "signature_description",
  "start", "end", "score", "match_status", "run_date",
  "InterPro_accession", "InterPro_description",
  "GO_terms", "pathways"
)

n_names <- min(ncol(domains), length(standard_names))

setnames(
  domains,
  names(domains)[seq_len(n_names)],
  standard_names[seq_len(n_names)]
)

domains[, canonical := canonical_id(sequence_id)]

for (field in c("reported_length", "start", "end")) {
  set(
    domains,
    j = field,
    value = suppressWarnings(
      as.numeric(getElement(domains, field))
    )
  )
}

domains[
  is.na(signature_description),
  signature_description := ""
]

domains[
  is.na(InterPro_description),
  InterPro_description := ""
]

fwrite(
  domains,
  file.path(output_directory, "all_original_InterPro_evidence.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 6. PRUNE TREE FOR DISPLAY
# ============================================================

original_tree <- read.tree(tree_file)

if (is.null(original_tree$edge.length)) {
  stop("Selected tree has no branch lengths.")
}

tip_mapping <- data.table(
  tree_tip = original_tree$tip.label,
  canonical = canonical_id(original_tree$tip.label)
)

if (anyDuplicated(tip_mapping$canonical)) {
  stop("Multiple tree tips map to the same canonical protein.")
}

tip_mapping[, has_InterPro :=
              canonical %in% domains$canonical
]

removed_tips <- tip_mapping[has_InterPro == FALSE]

retained_tips <- tip_mapping[
  has_InterPro == TRUE,
  tree_tip
]

if (length(retained_tips) < 3) {
  stop("Fewer than three tips have InterProScan records.")
}

tree <- keep.tip(original_tree, retained_tips)

fwrite(
  removed_tips,
  file.path(output_directory, "removed_tree_tips.tsv"),
  sep = "\t"
)

write.tree(
  tree,
  file = file.path(output_directory, "display_pruned_tree.nwk")
)


# ============================================================
# 7. TREE LAYOUT AND LABELS
# ============================================================

tree_base <- ggtree::ggtree(
  tree,
  layout = "rectangular",
  size = 0.7
)

tips <- as.data.table(tree_base$data)[
  isTip == TRUE,
  .(
    tree_tip = label,
    canonical = canonical_id(label),
    row_y = y
  )
]

tips <- merge(
  tips,
  protein_lengths[, .(canonical, protein_length)],
  by = "canonical",
  all.x = TRUE
)

if (anyNA(tips$protein_length)) {
  stop("A retained tip does not match the unaligned FASTA.")
}

tips[, display_label := unname(display_lookup[canonical])]

tips[
  is.na(display_label),
  display_label := gsub("_", " ", tree_tip)
]

extract_token <- function(x, pattern) {
  p <- regexpr(pattern, x)
  if (p[1] < 0) return("")
  regmatches(x, p)
}

for (i in which(grepl("^CAND_", tips$tree_tip))) {
  
  identity_token <- extract_token(
    tips$tree_tip[i], "PID_[0-9]+p[0-9]+pct"
  )
  
  coverage_token <- extract_token(
    tips$tree_tip[i], "Qcov_[0-9]+pct"
  )
  
  if (nzchar(identity_token)) {
    
    identity <- sub(
      "pct$", "", sub("^PID_", "", identity_token)
    )
    
    identity <- gsub("p", ".", identity, fixed = TRUE)
    
    coverage <- sub(
      "pct$", "", sub("^Qcov_", "", coverage_token)
    )
    
    tips$display_label[i] <- paste0(
      tips$display_label[i],
      "\n",
      identity,
      "% identity",
      if (nzchar(coverage)) {
        paste0("; ", coverage, "% query coverage")
      } else {
        ""
      }
    )
  }
}

setorder(tips, row_y)

y_limits <- c(-0.35, length(tree$tip.label) + 0.6)


# ============================================================
# 8. SELECT DOMAIN-SPECIFIC CDD HITS
# ============================================================

cdd <- unique(
  domains[
    tolower(analysis) == "cdd",
    .(
      canonical,
      signature_accession,
      signature_description,
      InterPro_description,
      start,
      end,
      reported_length
    )
  ]
)

cdd[, description := paste(
  signature_description,
  InterPro_description
)]

requested_ids <- c("cd04208", "cd11020")

selected <- cdd[
  signature_accession %in% requested_ids |
    grepl(
      "first cupredoxin|second cupredoxin|third cupredoxin|cupredoxin domain",
      description,
      ignore.case = TRUE
    )
]

selected <- merge(
  selected,
  tips[, .(canonical, row_y, protein_length)],
  by = "canonical",
  all = FALSE
)

if (!nrow(selected)) {
  stop("No requested/domain-specific CDD records found.")
}

if (nrow(selected[
  is.na(start) | is.na(end) |
  start < 1 | end < start | end > protein_length
])) {
  stop("Invalid domain coordinates.")
}

if (nrow(selected[
  !is.na(reported_length) &
  reported_length != protein_length
])) {
  stop("InterProScan and FASTA protein lengths differ.")
}

fwrite(
  selected,
  file.path(output_directory, "selected_original_domain_hits.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 9. COLLAPSE OVERLAPPING SAME-ACCESSION HITS
#
# One overlapping region for a given protein/accession becomes
# one displayed rectangle.
#
# Distinct nonoverlapping occurrences are retained.
# Merged boundaries are DISPLAY summaries, not new HMM calls.
# ============================================================

setorder(
  selected,
  canonical,
  signature_accession,
  start,
  end
)

merged_parts <- list()

groups <- unique(
  selected[, .(canonical, signature_accession)]
)

for (i in seq_len(nrow(groups))) {
  
  protein_now <- groups$canonical[i]
  accession_now <- groups$signature_accession[i]
  
  records <- selected[
    canonical == protein_now &
      signature_accession == accession_now
  ]
  
  setorder(records, start, end)
  
  current_start <- records$start[1]
  current_end <- records$end[1]
  member_indices <- 1L
  
  save_region <- function(s, e, members) {
    
    data.table(
      canonical = protein_now,
      signature_accession = accession_now,
      start = s,
      end = e,
      original_hit_count = length(members),
      original_intervals = paste(
        paste0(
          records$start[members], "-", records$end[members]
        ),
        collapse = "; "
      ),
      description = paste(
        unique(records$description[members]),
        collapse = "; "
      )
    )
  }
  
  if (nrow(records) > 1) {
    
    for (j in 2:nrow(records)) {
      
      if (records$start[j] <= current_end) {
        
        current_end <- max(current_end, records$end[j])
        member_indices <- c(member_indices, j)
        
      } else {
        
        merged_parts <- append(
          merged_parts,
          list(save_region(
            current_start, current_end, member_indices
          ))
        )
        
        current_start <- records$start[j]
        current_end <- records$end[j]
        member_indices <- j
      }
    }
  }
  
  merged_parts <- append(
    merged_parts,
    list(save_region(
      current_start, current_end, member_indices
    ))
  )
}

display_domains <- rbindlist(merged_parts)

display_domains <- merge(
  display_domains,
  tips[, .(canonical, row_y, protein_length)],
  by = "canonical",
  all.x = TRUE
)

display_domains[, domain_group := fcase(
  signature_accession == "cd04208", "cd04208",
  signature_accession == "cd11020", "cd11020",
  
  grepl("fet3|ferroxidase", description, ignore.case = TRUE),
  "Fet3-associated",
  
  grepl("laccase", description, ignore.case = TRUE),
  "Laccase-associated",
  
  default = "Other cupredoxin domain"
)]

display_domains[, block_label := fifelse(
  signature_accession %in% requested_ids,
  signature_accession,
  ""
)]

# Requested domains are drawn last so their labels remain clear.
display_domains[, draw_priority := fifelse(
  signature_accession %in% requested_ids, 2L, 1L
)]

setorder(display_domains, draw_priority, canonical, start)

# Warn about remaining overlaps between DIFFERENT accessions.
# They are not merged because they may represent different calls.
overlap_warnings <- list()

for (protein_now in unique(display_domains$canonical)) {
  
  rows <- display_domains[canonical == protein_now]
  
  if (nrow(rows) > 1) {
    
    pairs <- combn(seq_len(nrow(rows)), 2)
    
    for (j in seq_len(ncol(pairs))) {
      
      a <- pairs[1, j]
      b <- pairs[2, j]
      
      if (
        rows$signature_accession[a] != rows$signature_accession[b] &&
        max(rows$start[a], rows$start[b]) <=
        min(rows$end[a], rows$end[b])
      ) {
        overlap_warnings <- append(
          overlap_warnings,
          list(data.table(
            canonical = protein_now,
            accession_1 = rows$signature_accession[a],
            accession_2 = rows$signature_accession[b]
          ))
        )
      }
    }
  }
}

if (length(overlap_warnings)) {
  warning(
    "Some different CDD accessions overlap. ",
    "Review cross_accession_overlap_warnings.tsv."
  )
  
  fwrite(
    rbindlist(overlap_warnings),
    file.path(
      output_directory,
      "cross_accession_overlap_warnings.tsv"
    ),
    sep = "\t"
  )
}

fwrite(
  display_domains,
  file.path(output_directory, "merged_display_domain_evidence.tsv"),
  sep = "\t",
  na = "NA"
)

tips[, has_domains := canonical %in% display_domains$canonical]

fwrite(
  tips,
  file.path(output_directory, "displayed_tip_key.tsv"),
  sep = "\t"
)


# ============================================================
# 10. TREE PANEL: SCALE AND SUPPORT RETAINED
# ============================================================

tree_plot <- tree_base

tree_plot$data$display_label <- tips$display_label[
  match(tree_plot$data$label, tips$tree_tip)
]

support_data <- as.data.frame(tree_base$data)

support_data <- support_data[
  !support_data$isTip &
    !is.na(support_data$label) &
    nzchar(support_data$label),
  ,
  drop = FALSE
]

tree_width <- max(tree_base$data$x, na.rm = TRUE)

tree_plot <- tree_plot +
  ggtree::geom_tiplab(
    aes(label = display_label),
    align = TRUE,
    linetype = "dotted",
    offset = max(0.01, tree_width * 0.015),
    size = tip_font
  ) +
  geom_text(
    data = support_data,
    aes(x = x, y = y, label = label),
    hjust = 1.05,
    vjust = -0.45,
    size = support_font,
    color = "#333333",
    inherit.aes = FALSE
  ) +
  ggtree::geom_treescale(
    x = 0,
    y = 0.0,
    width = scale_bar_length,
    fontsize = scale_font,
    linesize = 0.6
  ) +
  scale_y_continuous(
    limits = y_limits,
    expand = c(0, 0)
  ) +
  ggtree::theme_tree() +
  coord_cartesian(clip = "off") +
  labs(
    title = "Protein phylogeny",
    subtitle = "Node labels: SH-aLRT / ultrafast bootstrap"
  ) +
  theme(
    plot.title = element_text(
      face = "bold", size = panel_title_font
    ),
    plot.subtitle = element_text(size = subtitle_font),
    plot.margin = margin(10, 340, 10, 10)
  )


# ============================================================
# 11. ONE DOMAIN TRACK PER PROTEIN
# ============================================================

domain_colors <- c(
  cd04208 = "#718A4A",
  cd11020 = "#A7B77E",
  "Fet3-associated" = "#5B8FA8",
  "Laccase-associated" = "#B58A52",
  "Other cupredoxin domain" = "#BBBBBB"
)

domain_legend <- c(
  cd04208 = paste0(
    "cd04208: Cupredoxin domain 1 of\n",
    "Copper-containing nitrite reductase"
  ),
  
  cd11020 = paste0(
    "cd11020: Cupredoxin domain 2 of\n",
    "Copper-containing nitrite reductase"
  ),
  
  "Fet3-associated" = "Fet3-associated cupredoxin domain",
  "Laccase-associated" = "Laccase-associated cupredoxin domain",
  "Other cupredoxin domain" = "Other cupredoxin-domain annotation"
)

active_groups <- names(domain_colors)[
  names(domain_colors) %in% unique(display_domains$domain_group)
]

# All rectangles share the protein's row_y: no duplicate lanes.
domain_height <- 0.28

architecture_plot <- ggplot() +
  geom_segment(
    data = as.data.frame(tips),
    aes(
      x = 1, xend = protein_length,
      y = row_y, yend = row_y
    ),
    color = "#555555",
    linewidth = 0.8
  ) +
  geom_rect(
    data = as.data.frame(display_domains),
    aes(
      xmin = start, xmax = end,
      ymin = row_y - domain_height / 2,
      ymax = row_y + domain_height / 2,
      fill = domain_group
    ),
    color = "#333333",
    linewidth = 0.35
  ) +
  geom_text(
    data = as.data.frame(
      display_domains[block_label != ""]
    ),
    aes(
      x = (start + end) / 2,
      y = row_y,
      label = block_label
    ),
    size = domain_font,
    color = "black"
  ) +
  geom_text(
    data = as.data.frame(tips),
    aes(
      x = protein_length + 12,
      y = row_y,
      label = paste0(protein_length, " aa")
    ),
    hjust = 0,
    size = length_font
  ) +
  geom_text(
    data = as.data.frame(tips[has_domains == FALSE]),
    aes(
      x = 1,
      y = row_y - 0.25,
      label = "No selected CDD domain reported"
    ),
    hjust = 0,
    size = status_font,
    color = "#555555"
  ) +
  scale_fill_manual(
    values = domain_colors,
    breaks = active_groups,
    labels = unname(domain_legend[active_groups]),
    name = NULL
  ) +
  scale_y_continuous(
    limits = y_limits,
    breaks = NULL,
    expand = c(0, 0)
  ) +
  scale_x_continuous(
    limits = c(0, max(tips$protein_length) + 110),
    breaks = scales::breaks_pretty(n = 5),
    expand = c(0, 0)
  ) +
  labs(
    title = "InterProScan domain architecture",
    subtitle = "One domain track per protein",
    x = "Amino-acid position",
    y = NULL
  ) +
  theme_minimal(base_size = 12 * font_multiplier) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.ticks.y = element_blank(),
    
    axis.text.x = element_text(size = 12 * font_multiplier),
    axis.title.x = element_text(size = 12 * font_multiplier),
    
    plot.title = element_text(
      face = "bold", size = panel_title_font
    ),
    
    plot.subtitle = element_text(size = subtitle_font),
    
    legend.position = "bottom",
    legend.text = element_text(size = legend_font),
    legend.key.height = grid::unit(0.8, "cm"),
    
    plot.margin = margin(10, 15, 10, 5)
  ) +
  guides(
    fill = guide_legend(ncol = 1, byrow = TRUE)
  )


# ============================================================
# 12. COMBINE
# ============================================================

caption <- paste(
  "Branch lengths represent expected substitutions per site;",
  paste0("the scale bar denotes ", scale_bar_length, "."),
  "Node labels show SH-aLRT (%) / ultrafast bootstrap (%).",
  "The original tree was pruned for display to retain proteins with",
  "InterProScan records; support values were not recalculated.",
  "All domain rectangles lie on one track per protein.",
  "Overlapping hits with the same CDD accession were merged for display;",
  "original and merged coordinates are exported separately.",
  "Distinct nonoverlapping domain occurrences were retained.",
  "Reference designations follow the supplied assignments.",
  "Sequence/domain similarity does not demonstrate catalytic activity."
)

final_plot <- wrap_plots(
  tree_plot,
  architecture_plot,
  nrow = 1,
  widths = c(1.3, 1)
) +
  plot_annotation(
    title =
      "Phylogenetic and domain evidence for candidate fungal copper nitrite reductases",
    
    caption = paste(
      strwrap(caption, width = 165),
      collapse = "\n"
    ),
    
    theme = theme(
      plot.title = element_text(
        face = "bold", size = figure_title_font
      ),
      plot.caption = element_text(
        hjust = 0, size = caption_font
      )
    )
  )

print(final_plot)


# ============================================================
# 13. EXPORT
#
# Larger page provides space for doubled fonts.
# ============================================================

figure_height <- max(
  12,
  4 + length(tree$tip.label) * 0.85
)

pdf_file <- file.path(
  output_directory,
  "final_tree_single_track_DOUBLE_TEXT.pdf"
)

png_file <- file.path(
  output_directory,
  "final_tree_single_track_DOUBLE_TEXT.png"
)

rds_file <- file.path(
  output_directory,
  "final_tree_single_track_DOUBLE_TEXT.rds"
)

ggsave(
  filename = pdf_file,
  plot = final_plot,
  width = 30,
  height = figure_height,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = final_plot,
  width = 30,
  height = figure_height,
  units = "in",
  dpi = 150,
  bg = "white"
)

saveRDS(final_plot, rds_file)

print(data.frame(
  file = c(pdf_file, png_file, rds_file),
  exists = file.exists(c(pdf_file, png_file, rds_file)),
  bytes = file.info(c(pdf_file, png_file, rds_file))$size
))

cat(
  "\nOutputs saved in:\n",
  normalizePath(output_directory),
  "\n"
)