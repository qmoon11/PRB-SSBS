# ============================================================
# HYDROCARBON / XENOBIOTIC PATHWAY ANNOTATIONS IN FIVE FUNGI
#
# Counts distinct proteins associated with selected KEGG maps.
#
# Interpretation:
#   Positive count = pathway-associated annotations recovered
#   0 = no association recovered from available annotations
#   NA = genome annotations or pathway mapping unavailable
#
# These counts do NOT establish complete degradation pathways,
# hydrocarbon utilization, expression, or activity.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "data.table",
  "stringr",
  "ggplot2",
  "httr2"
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

library(data.table)
library(stringr)
library(ggplot2)
library(httr2)


# ============================================================
# 2. FILES
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

annotation_file <- file.path(
  project_directory,
  "confidence_aware_fungal_process_analysis",
  "integrated_protein_confidence_evidence.tsv"
)

output_directory <- file.path(
  project_directory,
  "hydrocarbon_xenobiotic_pathway_analysis"
)

cache_directory <- file.path(
  output_directory,
  "KEGG_mapping_cache"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  cache_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(annotation_file)) {
  stop("Annotation file not found: ", annotation_file)
}

use_combined_text <- TRUE


# ============================================================
# 3. ISOLATE KEY
# ============================================================

isolate_key <- data.table(
  genome = c("Para", "Exo", "Sced", "Pen", "Acr"),
  
  isolate = c(
    "UM1742",
    "UM1755",
    "UM1744",
    "UM1743",
    "UM1754"
  ),
  
  display_name = c(
    "Paracremonium UM1742",
    "Exophiala UM1755",
    "Scedosporium UM1744",
    "Penicillium UM1743",
    "Acremonium UM1754"
  )
)


# ============================================================
# 4. PATHWAYS
# ============================================================

pathways <- data.table(
  pathway_id = c(
    "00625",
    "00361",
    "00362",
    "00627",
    "00364",
    "00623",
    "00930",
    "00907",
    "00626",
    "00643",
    "00791",
    "00621",
    "00622",
    "00642",
    "00624",
    "00980",
    "00072"
  ),
  
  pathway = c(
    "Chloroalkane and chloroalkene degradation",
    "Chlorocyclohexane and chlorobenzene degradation",
    "Benzoate degradation",
    "Aminobenzoate degradation",
    "Fluorobenzoate degradation",
    "Toluene degradation",
    "Caprolactam degradation",
    "Pinene, camphor and geraniol degradation",
    "Naphthalene degradation",
    "Styrene degradation",
    "Atrazine degradation",
    "Dioxin degradation",
    "Xylene degradation",
    "Ethylbenzene degradation",
    "Polycyclic aromatic hydrocarbon degradation",
    "Xenobiotic metabolism by cytochrome P450",
    "Synthesis and degradation of ketone bodies"
  )
)

pathways[, pathway_order := seq_len(.N)]


# ============================================================
# 5. LOAD RELEVANT ANNOTATION FIELDS
# ============================================================

header <- names(
  data.table::fread(
    annotation_file,
    nrows = 0
  )
)

if (!all(c("genome", "protein_id") %in% header)) {
  stop("Required columns genome and protein_id are missing.")
}

annotation_columns <- grep(
  "kegg|orthology|(^|_)ko($|_)|pathway",
  header,
  value = TRUE,
  ignore.case = TRUE
)

if (
  use_combined_text &&
  "combined_text" %in% header
) {
  annotation_columns <- unique(
    c(annotation_columns, "combined_text")
  )
}

annotation_columns <- setdiff(
  annotation_columns,
  c("genome", "protein_id")
)

if (length(annotation_columns) == 0) {
  stop("No KO/pathway annotation fields were found.")
}

cat("\nFields searched for exact identifiers:\n")
print(annotation_columns)

annotation <- data.table::fread(
  annotation_file,
  select = unique(
    c("genome", "protein_id", annotation_columns)
  ),
  na.strings = c("", "NA"),
  showProgress = TRUE
)

annotation[, genome := as.character(genome)]
annotation[, protein_id := as.character(protein_id)]

annotation <- annotation[
  genome %in% isolate_key$genome
]

missing_genomes <- setdiff(
  isolate_key$genome,
  unique(annotation$genome)
)

if (length(missing_genomes) > 0) {
  stop(
    "Missing genomes: ",
    paste(missing_genomes, collapse = ", ")
  )
}


# ============================================================
# 6. EXTRACT KO, PATHWAY, AND EC IDENTIFIERS
# ============================================================

ko_parts <- list()
pathway_parts <- list()
ec_parts <- list()

for (column_now in annotation_columns) {
  
  message(
    Sys.time(),
    " — extracting identifiers from ",
    column_now
  )
  
  values <- as.character(
    getElement(annotation, column_now)
  )
  
  values[is.na(values)] <- ""
  
  # Exact KO identifiers.
  ko_lists <- stringr::str_extract_all(
    values,
    "(?<![A-Za-z0-9])K[0-9]{5}(?![0-9])"
  )
  
  ko_lengths <- lengths(ko_lists)
  
  if (sum(ko_lengths) > 0) {
    
    ko_parts <- append(
      ko_parts,
      list(
        data.table(
          genome = rep(
            annotation$genome,
            ko_lengths
          ),
          protein_id = rep(
            annotation$protein_id,
            ko_lengths
          ),
          ko = unlist(
            ko_lists,
            use.names = FALSE
          ),
          source_column = column_now
        )
      )
    )
  }
  
  # Explicit prefixed KEGG pathway IDs.
  pathway_lists <- stringr::str_extract_all(
    values,
    paste0(
      "(?<![A-Za-z0-9])",
      "(?:map|ko|[a-z]{2,4})",
      "[0-9]{5}(?![0-9])"
    )
  )
  
  pathway_lengths <- lengths(pathway_lists)
  
  if (sum(pathway_lengths) > 0) {
    
    pathway_parts <- append(
      pathway_parts,
      list(
        data.table(
          genome = rep(
            annotation$genome,
            pathway_lengths
          ),
          protein_id = rep(
            annotation$protein_id,
            pathway_lengths
          ),
          pathway_id = sub(
            "^[a-z]+",
            "",
            unlist(
              pathway_lists,
              use.names = FALSE
            )
          ),
          source_column = column_now
        )
      )
    )
  }
  
  # EC numbers: coverage statistics only.
  ec_lists <- stringr::str_extract_all(
    values,
    paste0(
      "(?<![0-9.])",
      "[1-7]\\.[0-9-]+\\.[0-9-]+\\.[0-9-]+",
      "(?![0-9.])"
    )
  )
  
  ec_lengths <- lengths(ec_lists)
  
  if (sum(ec_lengths) > 0) {
    
    ec_parts <- append(
      ec_parts,
      list(
        data.table(
          genome = rep(
            annotation$genome,
            ec_lengths
          ),
          protein_id = rep(
            annotation$protein_id,
            ec_lengths
          ),
          ec = unlist(
            ec_lists,
            use.names = FALSE
          )
        )
      )
    )
  }
  
  rm(values, ko_lists, pathway_lists, ec_lists)
  invisible(gc())
}

ko_table <- if (length(ko_parts) > 0) {
  unique(rbindlist(ko_parts))
} else {
  data.table(
    genome = character(),
    protein_id = character(),
    ko = character(),
    source_column = character()
  )
}

pathway_table <- if (length(pathway_parts) > 0) {
  unique(rbindlist(pathway_parts))
} else {
  data.table(
    genome = character(),
    protein_id = character(),
    pathway_id = character(),
    source_column = character()
  )
}

ec_table <- if (length(ec_parts) > 0) {
  unique(rbindlist(ec_parts))
} else {
  data.table(
    genome = character(),
    protein_id = character(),
    ec = character()
  )
}

rm(ko_parts, pathway_parts, ec_parts)
invisible(gc())


# ============================================================
# 7. ANNOTATION COVERAGE
#
# Denominator: proteins represented in this annotation table.
# ============================================================

coverage <- copy(isolate_key)

coverage[, proteins_in_table := vapply(
  genome,
  function(g) {
    uniqueN(annotation[genome == g, protein_id])
  },
  integer(1)
)]

coverage[, proteins_with_KO := vapply(
  genome,
  function(g) {
    uniqueN(ko_table[genome == g, protein_id])
  },
  integer(1)
)]

coverage[, proteins_with_pathway := vapply(
  genome,
  function(g) {
    uniqueN(pathway_table[genome == g, protein_id])
  },
  integer(1)
)]

coverage[, proteins_with_EC := vapply(
  genome,
  function(g) {
    uniqueN(ec_table[genome == g, protein_id])
  },
  integer(1)
)]

coverage[, KO_percent_of_table :=
           100 * proteins_with_KO / proteins_in_table
]

coverage[, EC_percent_of_table :=
           100 * proteins_with_EC / proteins_in_table
]

coverage[, assessable :=
           proteins_with_KO > 0 |
           proteins_with_pathway > 0
]

cat("\nANNOTATION COVERAGE\n")
print(coverage)

fwrite(
  coverage,
  file.path(output_directory, "annotation_coverage.tsv"),
  sep = "\t"
)


# ============================================================
# 8. FETCH KEGG KO-TO-PATHWAY MAPPINGS
#
# Sends public pathway IDs only; no genome data are uploaded.
# Valid cached mappings are reused.
# ============================================================

extract_kos <- function(text) {
  unique(
    unlist(
      stringr::str_extract_all(
        text,
        "K[0-9]{5}"
      ),
      use.names = FALSE
    )
  )
}

fetch_pathway_kos <- function(pathway_id) {
  
  cache_file <- file.path(
    cache_directory,
    paste0(
      "map",
      pathway_id,
      "_KO_links.txt"
    )
  )
  
  if (file.exists(cache_file)) {
    
    cached_lines <- readLines(
      cache_file,
      warn = FALSE
    )
    
    cached_kos <- extract_kos(cached_lines)
    
    if (length(cached_kos) > 0) {
      
      return(
        list(
          mapping = data.table(
            pathway_id = pathway_id,
            ko = cached_kos
          ),
          status = data.table(
            pathway_id = pathway_id,
            mapping_available = TRUE,
            download_status = "Valid cached mapping",
            KO_count = length(cached_kos)
          )
        )
      )
    }
  }
  
  failure_messages <- character()
  
  for (prefix in c("map", "ko")) {
    
    identifier <- paste0(prefix, pathway_id)
    
    message(
      "Downloading KEGG links for ",
      identifier
    )
    
    response <- tryCatch(
      httr2::request(
        paste0(
          "https://rest.kegg.jp/link/ko/",
          identifier
        )
      ) |>
        httr2::req_timeout(seconds = 30) |>
        httr2::req_perform(),
      
      error = function(e) e
    )
    
    if (inherits(response, "error")) {
      
      failure_messages <- c(
        failure_messages,
        paste0(
          identifier,
          ": ",
          conditionMessage(response)
        )
      )
      
      next
    }
    
    body <- httr2::resp_body_string(response)
    kos <- extract_kos(body)
    
    if (length(kos) == 0) {
      
      failure_messages <- c(
        failure_messages,
        paste0(
          identifier,
          ": no KO links returned"
        )
      )
      
      next
    }
    
    writeLines(
      strsplit(body, "\n", fixed = TRUE)[[1]],
      cache_file
    )
    
    Sys.sleep(0.4)
    
    return(
      list(
        mapping = data.table(
          pathway_id = pathway_id,
          ko = kos
        ),
        status = data.table(
          pathway_id = pathway_id,
          mapping_available = TRUE,
          download_status = paste0(
            "Downloaded using ",
            identifier
          ),
          KO_count = length(kos)
        )
      )
    )
  }
  
  warning(
    "Mapping unavailable for pathway ",
    pathway_id,
    "; affected KO-based cells will be NA."
  )
  
  list(
    mapping = data.table(
      pathway_id = character(),
      ko = character()
    ),
    status = data.table(
      pathway_id = pathway_id,
      mapping_available = FALSE,
      download_status = paste(
        failure_messages,
        collapse = " | "
      ),
      KO_count = 0L
    )
  )
}

mapping_results <- lapply(
  pathways$pathway_id,
  fetch_pathway_kos
)

pathway_ko_reference <- rbindlist(
  lapply(
    mapping_results,
    function(x) getElement(x, "mapping")
  )
)

mapping_status <- rbindlist(
  lapply(
    mapping_results,
    function(x) getElement(x, "status")
  )
)

mapping_status <- merge(
  mapping_status,
  pathways,
  by = "pathway_id",
  all.x = TRUE
)

setorder(mapping_status, pathway_order)

cat("\nKEGG MAPPING STATUS\n")

print(
  mapping_status[
    ,
    .(
      pathway_id,
      pathway,
      mapping_available,
      KO_count,
      download_status
    )
  ]
)

fwrite(
  pathway_ko_reference,
  file.path(
    output_directory,
    "KEGG_pathway_KO_reference.tsv"
  ),
  sep = "\t"
)

fwrite(
  mapping_status,
  file.path(
    output_directory,
    "KEGG_mapping_download_status.tsv"
  ),
  sep = "\t"
)

if (
  nrow(pathway_ko_reference) == 0 &&
  !any(pathway_table$pathway_id %in% pathways$pathway_id)
) {
  stop(
    "No usable KEGG mappings or explicit target-pathway ",
    "assignments are available."
  )
}


# ============================================================
# 9. MAP PROTEINS TO PATHWAYS
# ============================================================

ko_matches <- merge(
  ko_table,
  pathway_ko_reference,
  by = "ko",
  allow.cartesian = TRUE
)

ko_matches <- ko_matches[
  ,
  .(
    genome,
    protein_id,
    pathway_id,
    evidence_type = "KO-to-pathway mapping",
    identifier = ko,
    source_column
  )
]

direct_matches <- pathway_table[
  pathway_id %in% pathways$pathway_id,
  .(
    genome,
    protein_id,
    pathway_id,
    evidence_type = "Explicit pathway annotation",
    identifier = paste0("map", pathway_id),
    source_column
  )
]

all_matches <- unique(
  rbindlist(
    list(ko_matches, direct_matches),
    use.names = TRUE
  )
)

all_matches <- merge(
  all_matches,
  pathways[, .(pathway_id, pathway)],
  by = "pathway_id",
  all.x = TRUE
)

all_matches <- merge(
  all_matches,
  isolate_key,
  by = "genome",
  all.x = TRUE
)

fwrite(
  all_matches,
  file.path(
    output_directory,
    "hydrocarbon_pathway_matched_proteins.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 10. COMPLETE GENOME-BY-PATHWAY RESULTS
# ============================================================

observed_counts <- all_matches[
  ,
  .(
    matching_proteins = uniqueN(protein_id)
  ),
  by = .(genome, pathway_id)
]

results <- CJ(
  genome = isolate_key$genome,
  pathway_id = pathways$pathway_id,
  unique = TRUE
)

results <- merge(
  results,
  observed_counts,
  by = c("genome", "pathway_id"),
  all.x = TRUE
)

results <- merge(
  results,
  coverage,
  by = "genome",
  all.x = TRUE
)

results <- merge(
  results,
  mapping_status[
    ,
    .(
      pathway_id,
      pathway,
      pathway_order,
      mapping_available
    )
  ],
  by = "pathway_id",
  all.x = TRUE
)

results[, full_assessment :=
          assessable == TRUE &
          mapping_available == TRUE
]

# Zero only when evidence and mapping are available.
results[
  full_assessment == TRUE &
    is.na(matching_proteins),
  matching_proteins := 0L
]

# Preserve positive direct annotations when KO mapping failed.
results[, partial_count :=
          assessable == TRUE &
          mapping_available == FALSE &
          !is.na(matching_proteins) &
          matching_proteins > 0L
]

# Corrected explicit data.table filter.
results[
  assessable == FALSE,
  matching_proteins := NA_integer_
]

results[, status := fcase(
  assessable == FALSE,
  "Genome KO/pathway annotations unavailable",
  
  partial_count == TRUE,
  "Positive explicit annotation; KO mapping unavailable",
  
  mapping_available == FALSE,
  "KEGG pathway mapping unavailable",
  
  matching_proteins > 0L,
  "Pathway-associated annotations recovered",
  
  default =
    "No association recovered from available annotations"
)]

results[, proteins_per_1000 :=
          1000 * matching_proteins / proteins_in_table
]

results[, genome_order :=
          match(genome, isolate_key$genome)
]

setorder(
  results,
  pathway_order,
  genome_order
)

fwrite(
  results,
  file.path(
    output_directory,
    "hydrocarbon_pathway_counts_long.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 11. EXCEL-COMPATIBLE COUNT TABLE
# ============================================================

results[, Excel_value := fifelse(
  is.na(matching_proteins),
  "NA",
  paste0(
    matching_proteins,
    fifelse(partial_count == TRUE, "*", "")
  )
)]

wide_counts <- dcast(
  results,
  pathway_id + pathway ~ genome,
  value.var = "Excel_value"
)

setcolorder(
  wide_counts,
  c(
    "pathway_id",
    "pathway",
    isolate_key$genome
  )
)

wide_counts[, pathway_order :=
              match(pathway_id, pathways$pathway_id)
]

setorder(wide_counts, pathway_order)

wide_counts[, pathway_order := NULL]

cat("\nPATHWAY-ASSOCIATED PROTEIN COUNTS\n")
print(wide_counts)

fwrite(
  wide_counts,
  file.path(
    output_directory,
    "hydrocarbon_pathway_counts_Excel.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 12. HEATMAP
# ============================================================

plot_data <- as.data.frame(results)

plot_data$fungus <- factor(
  plot_data$display_name,
  levels = isolate_key$display_name
)

plot_data$pathway <- factor(
  plot_data$pathway,
  levels = rev(pathways$pathway)
)

plot_data$cell_label <- ifelse(
  is.na(plot_data$matching_proteins),
  "NA",
  paste0(
    plot_data$matching_proteins,
    ifelse(plot_data$partial_count, "*", "")
  )
)

plot_data$log_count <- log1p(
  plot_data$matching_proteins
)

finite_counts <- plot_data$log_count[
  is.finite(plot_data$log_count)
]

maximum_log_count <- if (length(finite_counts) > 0) {
  max(finite_counts)
} else {
  0
}

plot_data$label_color <- ifelse(
  !is.na(plot_data$log_count) &
    plot_data$log_count > 0.55 * maximum_log_count,
  "white",
  "black"
)

caption_text <- paste(
  "Numbers report distinct proteins associated with each KEGG map;",
  "a protein can contribute to multiple maps.",
  "NA indicates unavailable genome annotations or pathway mapping.",
  "0 indicates no association recovered from available annotations.",
  "* indicates a positive explicit pathway annotation with unavailable",
  "KO mapping; its count may be incomplete.",
  "Shared enzymes can map to degradation pathways, so counts do not",
  "establish pathway completeness or hydrocarbon utilization.",
  "Ketone-body metabolism is a separate comparison."
)

caption_text <- paste(
  strwrap(caption_text, width = 125),
  collapse = "\n"
)

hydrocarbon_plot <- ggplot(
  plot_data,
  aes(
    x = fungus,
    y = pathway,
    fill = log_count
  )
) +
  geom_tile(
    width = 0.95,
    height = 0.90,
    color = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(
      label = cell_label,
      color = label_color
    ),
    size = 4
  ) +
  scale_color_identity() +
  scale_fill_gradient(
    low = "#F1E9DA",
    high = "#556B2F",
    na.value = "#BDBDBD",
    name = "log(1 + protein count)"
  ) +
  labs(
    title =
      "Hydrocarbon and xenobiotic pathway-associated genes",
    subtitle =
      "Distinct annotated proteins mapped to KEGG pathways",
    x = NULL,
    y = NULL,
    caption = caption_text
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      size = 11
    ),
    axis.text.y = element_text(size = 11),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(
      hjust = 0,
      size = 9
    ),
    legend.position = "right",
    plot.margin = margin(12, 15, 12, 12)
  )

print(hydrocarbon_plot)


# ============================================================
# 13. SAVE FIGURE
# ============================================================

png_file <- file.path(
  output_directory,
  "hydrocarbon_xenobiotic_pathway_genes.png"
)

pdf_file <- file.path(
  output_directory,
  "hydrocarbon_xenobiotic_pathway_genes.pdf"
)

rds_file <- file.path(
  output_directory,
  "hydrocarbon_xenobiotic_pathway_genes.rds"
)

ggsave(
  filename = png_file,
  plot = hydrocarbon_plot,
  width = 13,
  height = 12,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = pdf_file,
  plot = hydrocarbon_plot,
  width = 13,
  height = 12,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

saveRDS(hydrocarbon_plot, rds_file)


# ============================================================
# 14. DIAGNOSTICS AND OUTPUT STATUS
# ============================================================

cat("\nGENOMES WITHOUT USABLE KO/PATHWAY ANNOTATIONS:\n")

print(
  coverage[
    assessable == FALSE,
    .(
      genome,
      display_name,
      proteins_with_KO,
      proteins_with_pathway
    )
  ]
)

cat("\nPATHWAYS WITH UNAVAILABLE KEGG MAPPINGS:\n")

print(
  mapping_status[
    mapping_available == FALSE,
    .(
      pathway_id,
      pathway,
      download_status
    )
  ]
)

output_files <- c(
  png_file,
  pdf_file,
  rds_file
)

print(
  data.frame(
    file = normalizePath(
      output_files,
      mustWork = FALSE
    ),
    exists = file.exists(output_files),
    bytes = file.info(output_files)$size
  )
)

cat(
  "\nAll outputs saved in:\n",
  normalizePath(output_directory),
  "\n"
)

message(
  Sys.time(),
  " — hydrocarbon/xenobiotic pathway analysis complete"
)

######Make Supplement
# ============================================================
# PHYLOGENY + PATHWAY EVIDENCE MATRIX
#
# Rows: fungal isolates
# Columns: degradation pathways
# Cells: all distinct protein IDs contributing to each count
#
# Required objects from original gene-to-KO workflow:
#   matched_proteins
#   results
#   pathways
#   inputs
#   project_directory
#   output_directory
#
# No annotation searches or KEGG downloads are rerun.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(data.table)
library(ggplot2)
library(ape)
library(patchwork)

if (!requireNamespace("ggtree", quietly = TRUE)) {
  stop("ggtree must be installed before running this block.")
}

is.waive <- function(x) {
  inherits(x, "waiver")
}


# ============================================================
# 2. VALIDATE INPUT OBJECTS
# ============================================================

required_objects <- c(
  "matched_proteins",
  "results",
  "pathways",
  "inputs",
  "project_directory",
  "output_directory"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0) {
  stop(
    "Missing objects: ",
    paste(missing_objects, collapse = ", "),
    "\nRun the original gene-to-KO pathway workflow first."
  )
}

matches <- copy(as.data.table(matched_proteins))
counts <- copy(as.data.table(results))
pathway_reference <- copy(as.data.table(pathways))

required_match_columns <- c(
  "genome",
  "pathway_id",
  "protein_id",
  "ko"
)

if (!all(required_match_columns %in% names(matches))) {
  stop(
    "matched_proteins must contain: ",
    paste(required_match_columns, collapse = ", ")
  )
}

if (!"mapping_available" %in% names(counts)) {
  stop("results must contain mapping_available.")
}


# ============================================================
# 3. OUTPUT SETTINGS
# ============================================================

matrix_directory <- file.path(
  output_directory,
  "protein_ID_evidence_matrix"
)

dir.create(
  matrix_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

# Text inside cells is intentionally small because IDs are long.
protein_text_size <- 1.8

# Put each protein identifier on a separate line.
ids_per_line <- 1L


# ============================================================
# 4. ISOLATE KEY
# ============================================================

genome_key <- data.table(
  genome = c("Para", "Exo", "Sced", "Pen", "Acr"),
  
  isolate = c(
    "UM1742", "UM1755", "UM1744", "UM1743", "UM1754"
  ),
  
  display_name = c(
    "Paracremonium\nUM1742",
    "Exophiala\nUM1755",
    "Scedosporium\nUM1744",
    "Penicillium\nUM1743",
    "Acremonium\nUM1754"
  )
)


# ============================================================
# 5. READ AND PRUNE PHYLOGENY
# ============================================================

tree_file <- file.path(
  project_directory,
  "All_isolates_pezizomycotina_genome.rooted.nwk"
)

if (!file.exists(tree_file)) {
  stop("Tree file not found: ", tree_file)
}

extract_um_id <- function(label) {
  
  normalized <- toupper(
    gsub("[._ -]+", "", label)
  )
  
  position <- regexpr(
    "UM(1742|1755|1744|1743|1754)(?![0-9])",
    normalized,
    perl = TRUE
  )
  
  if (position[1] < 0) {
    return(NA_character_)
  }
  
  regmatches(normalized, position)
}

full_tree <- ape::read.tree(tree_file)

tip_mapping <- data.table(
  original_tip = full_tree$tip.label,
  isolate = vapply(
    full_tree$tip.label,
    extract_um_id,
    character(1)
  )
)

tip_mapping <- tip_mapping[
  isolate %in% genome_key$isolate
]

tip_check <- tip_mapping[, .N, by = isolate]

if (
  !setequal(tip_check$isolate, genome_key$isolate) ||
  any(tip_check$N != 1)
) {
  print(tip_check)
  stop("Expected exactly one tree tip per isolate.")
}

pruned_tree <- ape::keep.tip(
  full_tree,
  tip_mapping$original_tip
)

tip_lookup <- setNames(
  tip_mapping$isolate,
  tip_mapping$original_tip
)

pruned_tree$tip.label <- unname(
  tip_lookup[pruned_tree$tip.label]
)

pruned_tree <- ape::ladderize(
  pruned_tree,
  right = FALSE
)

tree_base <- ggtree::ggtree(
  pruned_tree,
  layout = "rectangular",
  branch.length = "none"
)

tree_rows <- as.data.table(tree_base$data)[
  isTip == TRUE,
  .(
    isolate = label,
    row_y = y
  )
]

tree_rows <- merge(
  tree_rows,
  genome_key,
  by = "isolate",
  all.x = TRUE
)

setorder(tree_rows, row_y)

y_limits <- c(
  0.5,
  nrow(genome_key) + 0.5
)


# ============================================================
# 6. BUILD CELL CONTENTS FROM MATCHED PROTEINS
#
# The count is based on distinct protein IDs, not KO assignments.
# ============================================================

unique_proteins <- unique(
  matches[, .(
    genome,
    pathway_id,
    protein_id
  )]
)

format_ids <- function(ids) {
  
  ids <- sort(unique(ids))
  
  if (length(ids) == 0) {
    return("")
  }
  
  line_groups <- ceiling(
    seq_along(ids) / ids_per_line
  )
  
  lines <- vapply(
    split(ids, line_groups),
    function(x) paste(x, collapse = "; "),
    character(1)
  )
  
  paste(lines, collapse = "\n")
}

cell_evidence <- unique_proteins[
  ,
  .(
    protein_count = uniqueN(protein_id),
    protein_IDs = paste(
      sort(unique(protein_id)),
      collapse = "; "
    ),
    protein_ID_lines = format_ids(protein_id)
  ),
  by = .(
    genome,
    pathway_id
  )
]

# One row per pathway, preserving the requested grouping.
pathway_reference <- unique(
  pathway_reference[
    ,
    .(
      pathway_id,
      group,
      pathway_label
    )
  ]
)

pathway_reference[, pathway_order := seq_len(.N)]

cell_table <- CJ(
  genome = genome_key$genome,
  pathway_id = pathway_reference$pathway_id,
  unique = TRUE
)

cell_table <- merge(
  cell_table,
  cell_evidence,
  by = c("genome", "pathway_id"),
  all.x = TRUE
)

cell_table <- merge(
  cell_table,
  unique(
    counts[, .(
      genome,
      pathway_id,
      mapping_available
    )]
  ),
  by = c("genome", "pathway_id"),
  all.x = TRUE
)

cell_table <- merge(
  cell_table,
  pathway_reference,
  by = "pathway_id",
  all.x = TRUE
)

cell_table <- merge(
  cell_table,
  tree_rows[
    ,
    .(
      genome,
      isolate,
      display_name,
      row_y
    )
  ],
  by = "genome",
  all.x = TRUE
)

cell_table[
  mapping_available == TRUE & is.na(protein_count),
  `:=`(
    protein_count = 0L,
    protein_IDs = "",
    protein_ID_lines = ""
  )
]

cell_table[, cell_status := fcase(
  is.na(mapping_available) | mapping_available == FALSE,
  "Mapping unavailable",
  
  protein_count > 0,
  "Protein annotations recovered",
  
  default = "No mapped proteins"
)]

cell_table[, cell_label := fcase(
  cell_status == "Mapping unavailable",
  "NA\nMapping unavailable",
  
  protein_count == 0,
  "0\nNo mapped proteins",
  
  default = paste0(
    "n = ",
    protein_count,
    "\n",
    protein_ID_lines
  )
)]

cell_table[, pathway_column := factor(
  pathway_label,
  levels = pathway_reference$pathway_label
)]

cell_table[, group := factor(
  group,
  levels = unique(pathway_reference$group)
)]


# ============================================================
# 7. VERIFY COUNTS AGAINST THE ORIGINAL BAR DATA
# ============================================================

count_check <- merge(
  cell_table[
    ,
    .(
      genome,
      pathway_id,
      protein_count,
      mapping_available
    )
  ],
  counts[
    ,
    .(
      genome,
      pathway_id,
      original_bar_count = matching_proteins
    )
  ],
  by = c("genome", "pathway_id"),
  all.x = TRUE
)

discrepancies <- count_check[
  mapping_available == TRUE &
    !is.na(original_bar_count) &
    protein_count != original_bar_count
]

if (nrow(discrepancies) > 0) {
  print(discrepancies)
  
  stop(
    "Protein IDs do not reproduce the original bar counts. ",
    "Check that matched_proteins and results came from the same run."
  )
}


# ============================================================
# 8. EXPORT EVIDENCE TABLES FOR EXCEL
# ============================================================

setorder(
  cell_table,
  pathway_order,
  row_y
)

fwrite(
  cell_table[
    ,
    .(
      group,
      pathway_id,
      pathway_label,
      genome,
      isolate,
      protein_count,
      protein_IDs,
      cell_status
    )
  ],
  file.path(
    matrix_directory,
    "pathway_protein_IDs_long.tsv"
  ),
  sep = "\t",
  na = "NA"
)

excel_matrix <- dcast(
  cell_table,
  group + pathway_id + pathway_label ~ genome,
  value.var = "cell_label"
)

setcolorder(
  excel_matrix,
  c(
    "group",
    "pathway_id",
    "pathway_label",
    tree_rows$genome
  )
)

fwrite(
  excel_matrix,
  file.path(
    matrix_directory,
    "pathway_protein_IDs_matrix_Excel.tsv"
  ),
  sep = "\t",
  na = "NA"
)

# Preserve protein-to-KO evidence separately.
fwrite(
  unique(
    matches[, .(
      genome,
      pathway_id,
      protein_id,
      ko
    )]
  ),
  file.path(
    matrix_directory,
    "pathway_protein_KO_evidence.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 9. COMPACT PHYLOGENY
# ============================================================

tree_plot <- tree_base +
  ggtree::geom_tiplab(
    align = FALSE,
    size = 3.2,
    offset = 0.05
  ) +
  scale_y_continuous(
    limits = y_limits,
    expand = c(0, 0)
  ) +
  ggtree::theme_tree() +
  coord_cartesian(clip = "off") +
  labs(title = "Phylogeny") +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    plot.margin = margin(5, 35, 5, 5)
  )

# Display genus and isolate in the matrix's row labels.
row_labels <- tree_rows$display_name


# ============================================================
# 10. EVIDENCE MATRIX
#
# Pale fills improve readability of long protein-ID lists.
# ============================================================

matrix_plot <- ggplot(
  as.data.frame(cell_table),
  aes(
    x = pathway_column,
    y = row_y,
    fill = cell_status
  )
) +
  geom_tile(
    width = 0.98,
    height = 0.96,
    color = "#777777",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = cell_label,
      color = cell_status
    ),
    size = protein_text_size,
    lineheight = 0.93
  ) +
  facet_grid(
    cols = vars(group),
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(
    values = c(
      "Protein annotations recovered" = "#E5DCCB",
      "No mapped proteins" = "#FFFFFF",
      "Mapping unavailable" = "#3D3D3D"
    ),
    name = "Evidence"
  ) +
  scale_color_manual(
    values = c(
      "Protein annotations recovered" = "#161616",
      "No mapped proteins" = "#555555",
      "Mapping unavailable" = "#FFFFFF"
    ),
    guide = "none"
  ) +
  scale_x_discrete(
    drop = TRUE,
    position = "top",
    labels = function(x) {
      vapply(
        x,
        function(label) {
          paste(
            strwrap(label, width = 20),
            collapse = "\n"
          )
        },
        character(1)
      )
    },
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = y_limits,
    breaks = tree_rows$row_y,
    labels = row_labels,
    expand = c(0, 0)
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      face = "bold",
      size = 9,
      lineheight = 0.95
    ),
    axis.text.y = element_text(
      size = 10,
      face = "italic"
    ),
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    panel.spacing.x = grid::unit(0.35, "in"),
    legend.position = "bottom",
    plot.margin = margin(5, 5, 5, 5)
  )


# ============================================================
# 11. ASSEMBLE TREE + MATRIX
# ============================================================

protein_evidence_plot <- patchwork::wrap_plots(
  tree_plot,
  matrix_plot,
  nrow = 1,
  widths = c(1.1, 15)
) +
  patchwork::plot_annotation(
    title =
      "Pathway-associated protein evidence across five fungal isolates",
    subtitle =
      "Rows are isolates; columns are degradation pathways; cells list all contributing protein IDs",
    caption = paste(
      strwrap(
        paste(
          "Protein IDs are taken from the original gene-to-KO assignments",
          "and their KEGG pathway mappings.",
          "Each distinct protein is listed once within a pathway;",
          "the same protein may occur in multiple pathway columns.",
          "Counts in cell headers reproduce the original bar counts.",
          "No mapped proteins does not prove biological absence.",
          "Pathway association does not establish complete degradation",
          "pathways, substrate utilization, or activity under anoxia."
        ),
        width = 170
      ),
      collapse = "\n"
    ),
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 19
      ),
      plot.subtitle = element_text(size = 12),
      plot.caption = element_text(
        size = 9,
        hjust = 0
      )
    )
  )

print(protein_evidence_plot)


# ============================================================
# 12. SIZE THE EXPORT TO FIT ALL PROTEIN IDS
#
# All five rows need enough space for the longest cell.
# ============================================================

maximum_proteins <- max(
  cell_table$protein_count,
  na.rm = TRUE
)

if (!is.finite(maximum_proteins)) {
  maximum_proteins <- 0
}

maximum_lines <- ceiling(
  maximum_proteins / ids_per_line
) + 1

text_points <- protein_text_size * 72.27 / 25.4

row_height_inches <- max(
  0.8,
  maximum_lines * text_points / 72 * 1.15
)

figure_height <- 3 + 5 * row_height_inches

figure_width <- max(
  24,
  3 + nrow(pathway_reference) * 1.7
)

cat(
  "\nLargest cell contains ",
  maximum_proteins,
  " protein IDs.\nExport size: ",
  round(figure_width, 1),
  " × ",
  round(figure_height, 1),
  " inches.\n",
  sep = ""
)

pdf_file <- file.path(
  matrix_directory,
  "phylogeny_pathway_protein_ID_matrix.pdf"
)

png_file <- file.path(
  matrix_directory,
  "phylogeny_pathway_protein_ID_matrix.png"
)

rds_file <- file.path(
  matrix_directory,
  "phylogeny_pathway_protein_ID_matrix.rds"
)

ggsave(
  filename = pdf_file,
  plot = protein_evidence_plot,
  width = figure_width,
  height = figure_height,
  units = "in",
  device = grDevices::pdf,
  limitsize = FALSE,
  bg = "white"
)

# Moderate PNG resolution limits memory use for this large figure.
ggsave(
  filename = png_file,
  plot = protein_evidence_plot,
  width = figure_width,
  height = figure_height,
  units = "in",
  dpi = 120,
  limitsize = FALSE,
  bg = "white"
)

saveRDS(
  protein_evidence_plot,
  rds_file
)

print(
  data.frame(
    file = c(pdf_file, png_file, rds_file),
    exists = file.exists(c(pdf_file, png_file, rds_file)),
    bytes = file.info(c(pdf_file, png_file, rds_file))$size
  )
)