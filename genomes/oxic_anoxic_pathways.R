# ============================================================
# RAW eggNOG -> RESPIRATION AND ANAEROBIC COMPONENT FIGURE
#
# Columns:
#   Para | Pen | Scedo | Acr | Exo
#
# Sections:
#   A. Aerobic respiratory machinery: candidate protein counts
#   B. Candidate anaerobic routes: recovered/listed components
#
# Reads original eggNOG files from the input manifest.
# Does NOT read previous component-count or module-summary files.
# Does NOT infer complete respiratory complexes from single hits.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c("data.table", "ggplot2", "patchwork")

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

library(data.table)
library(ggplot2)
library(patchwork)


# ============================================================
# 2. PATHS
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

manifest_file <- file.path(
  project_directory,
  "integrated_functional_figures",
  "functional_annotation_input_manifest.tsv"
)

output_directory <- file.path(
  project_directory,
  "respiration_fermentation_FROM_RAW"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file)
}

genome_order <- c("Para", "Pen", "Sced", "Acr", "Exo")

column_labels <- c(
  Para = "Para",
  Pen = "Pen",
  Sced = "Scedo",
  Acr = "Acr",
  Exo = "Exo"
)

normalize_genome <- function(x) {
  x <- trimws(as.character(x))
  
  x[tolower(x) %in% c(
    "sced", "scedo", "scedosporium"
  )] <- "Sced"
  
  x
}


# ============================================================
# 3. LOCATE ORIGINAL FILES
# ============================================================

manifest <- fread(
  manifest_file,
  colClasses = "character"
)

if (!all(c("genome", "eggNOG_file") %in% names(manifest))) {
  stop("Manifest must contain genome and eggNOG_file.")
}

manifest[, genome := normalize_genome(genome)]

sources <- unique(
  manifest[
    genome %in% genome_order,
    .(genome, eggNOG_file)
  ]
)

if (
  !setequal(sources$genome, genome_order) ||
  anyDuplicated(sources$genome)
) {
  print(sources)
  stop("Expected one original eggNOG file per isolate.")
}

if (any(!file.exists(sources$eggNOG_file))) {
  stop(
    "Original files missing:\n",
    paste(
      sources$eggNOG_file[
        !file.exists(sources$eggNOG_file)
      ],
      collapse = "\n"
    )
  )
}

print(sources)


# ============================================================
# 4. RAW FILE READER
# ============================================================

read_eggnog <- function(path) {
  
  first_lines <- readLines(
    path,
    n = 150,
    warn = FALSE
  )
  
  header_rows <- which(
    grepl("^#?query\t", first_lines, ignore.case = TRUE)
  )
  
  if (!length(header_rows)) {
    stop("No #query header found in: ", path)
  }
  
  header_row <- header_rows[1]
  
  header_names <- strsplit(
    first_lines[header_row],
    "\t",
    fixed = TRUE
  )[[1]]
  
  header_names <- trimws(
    sub("^#", "", header_names)
  )
  
  wanted <- c(
    "query",
    "Preferred_name",
    "Description",
    "description",
    "KEGG_ko",
    "EC",
    "PFAMs"
  )
  
  annotation <- fread(
    path,
    skip = header_row - 1L,
    sep = "\t",
    header = TRUE,
    select = which(header_names %in% wanted),
    colClasses = "character",
    fill = TRUE,
    na.strings = c("", "NA", "-")
  )
  
  names(annotation) <- trimws(
    sub("^#", "", names(annotation))
  )
  
  annotation <- annotation[
    !is.na(query) &
      query != "" &
      !grepl("^#", query)
  ]
  
  annotation
}


# ============================================================
# 5. COMPONENT SEARCH REFERENCE
#
# Respiratory rows are candidate subunit/function screens.
# They are NOT completeness tests.
#
# Separate gene symbols from broad functional descriptions.
# Generic domains alone are not used as proof of a complex.
# ============================================================

reference <- data.table(
  component_id = c(
    "complex_I",
    "complex_II",
    "complex_III",
    "complex_IV",
    "complex_V",
    "pdc",
    "adh",
    "ldh",
    "niaD",
    "niiA",
    "acylating_aldh",
    "acs",
    "acetate_kinase"
  ),
  
  label = c(
    "Complex I: NADH-dehydrogenase candidates",
    "Complex II: succinate-dehydrogenase candidates",
    "Complex III: cytochrome bc1 candidates",
    "Complex IV: cytochrome c-oxidase candidates",
    "Complex V: mitochondrial ATP-synthase candidates",
    "Pyruvate decarboxylase",
    "Alcohol dehydrogenase",
    "NAD-dependent lactate dehydrogenase",
    "Assimilatory nitrate reductase",
    "NAD(P)H-dependent nitrite reductase",
    "CoA-acylating aldehyde dehydrogenase",
    "Acetyl-CoA synthetase",
    "Acetate kinase"
  ),
  
  # Exact codes are used only for selected enzyme components.
  KO = c(
    "", "", "", "", "",
    "K01568",
    "K00001",
    "K00016",
    "K10534",
    "",
    "",
    "K01895",
    ""
  ),
  
  EC = c(
    "", "", "", "", "",
    "4.1.1.1",
    "1.1.1.1",
    "1.1.1.27;1.1.1.28",
    "1.7.1.1;1.7.1.3",
    "1.7.1.4",
    "1.2.1.4;1.2.1.10",
    "6.2.1.1",
    "2.7.2.1"
  ),
  
  name_pattern = c(
    paste0(
      "NADH dehydrogenase.*mitochond|",
      "mitochond.*NADH dehydrogenase|",
      "NADH:ubiquinone oxidoreductase|",
      "NADH-ubiquinone oxidoreductase|",
      "\\bNDUF[A-Z0-9]+\\b"
    ),
    
    "succinate dehydrogenase|\\bSDH[1-4]\\b",
    
    paste0(
      "cytochrome bc1|",
      "ubiquinol.cytochrome.c reductase|",
      "ubiquinol.cytochrome.c oxidoreductase|",
      "\\bQCR[1-9]\\b|\\bCOR[12]\\b|\\bRIP1\\b"
    ),
    
    "cytochrome c oxidase|\\bCOX[1-9][A-Z0-9]*\\b",
    
    paste0(
      "mitochond.*ATP synthase|",
      "ATP synthase.*mitochond|",
      "F-type.*ATP.*eukaryot|",
      "\\bATP[123456789]\\b|\\bATP1[456789]\\b|",
      "\\bATP2[0123]\\b"
    ),
    
    "pyruvate decarboxylase|\\bPDC[0-9]*\\b",
    
    "alcohol dehydrogenase|\\bADH[0-9]*\\b|\\bALCC\\b",
    
    paste0(
      "L-lactate dehydrogenase|",
      "D-lactate dehydrogenase|",
      "NAD-dependent lactate dehydrogenase|\\bLDH1?\\b"
    ),
    
    "assimilatory nitrate reductase|\\bNIAD\\b|\\bNIA1\\b",
    
    paste0(
      "assimilatory nitrite reductase|",
      "NAD\\(P\\)H-dependent nitrite reductase|",
      "NADPH-dependent nitrite reductase|",
      "NADH-dependent nitrite reductase|",
      "\\bNIIA\\b|\\bNII1\\b"
    ),
    
    paste0(
      "CoA-acylating aldehyde dehydrogenase|",
      "acetaldehyde dehydrogenase \\(acylating\\)|",
      "aldehyde dehydrogenase \\(acylating\\)"
    ),
    
    "acetyl.CoA synthetase|\\bFACA\\b|\\bACS[12]\\b",
    
    "acetate kinase|\\bACKA\\b"
  )
)


# ============================================================
# 6. MATCHING HELPERS
# ============================================================

split_codes <- function(x) {
  if (!nzchar(x)) return(character())
  
  trimws(
    strsplit(x, ";", fixed = TRUE)[[1]]
  )
}

match_identifiers <- function(values, codes, ec = FALSE) {
  
  hit <- rep(FALSE, length(values))
  
  for (code in codes) {
    
    if (ec) {
      escaped <- paste(
        strsplit(code, ".", fixed = TRUE)[[1]],
        collapse = "\\."
      )
      
      pattern <- paste0(
        "(?<![0-9.])",
        escaped,
        "(?![0-9.])"
      )
      
    } else {
      
      pattern <- paste0(
        "(?<![A-Za-z0-9])",
        code,
        "(?![A-Za-z0-9])"
      )
    }
    
    hit <- hit | grepl(
      pattern,
      values,
      perl = TRUE
    )
  }
  
  hit
}


# ============================================================
# 7. SEARCH RAW ANNOTATIONS
# ============================================================

count_parts <- list()
match_parts <- list()
coverage_parts <- list()

for (source_index in seq_len(nrow(sources))) {
  
  genome_now <- sources$genome[source_index]
  path_now <- sources$eggNOG_file[source_index]
  
  message("\nReading original annotations: ", genome_now)
  
  annotation <- read_eggnog(path_now)
  
  text_fields <- intersect(
    c("Preferred_name", "Description", "description"),
    names(annotation)
  )
  
  ko_values <- if ("KEGG_ko" %in% names(annotation)) {
    annotation$KEGG_ko
  } else {
    rep("", nrow(annotation))
  }
  
  ec_values <- if ("EC" %in% names(annotation)) {
    annotation$EC
  } else {
    rep("", nrow(annotation))
  }
  
  ko_values[is.na(ko_values)] <- ""
  ec_values[is.na(ec_values)] <- ""
  
  has_names <- FALSE
  
  for (field_now in text_fields) {
    values <- getElement(annotation, field_now)
    if (any(!is.na(values) & nzchar(values))) {
      has_names <- TRUE
    }
  }
  
  coverage_parts <- append(
    coverage_parts,
    list(
      data.table(
        genome = genome_now,
        proteins = uniqueN(annotation$query),
        KO_annotated_proteins = uniqueN(
          annotation$query[
            grepl("K[0-9]{5}", ko_values)
          ]
        ),
        text_fields = paste(text_fields, collapse = "; "),
        original_file = path_now
      )
    )
  )
  
  for (target_index in seq_len(nrow(reference))) {
    
    target <- reference[target_index]
    
    ko_codes <- split_codes(target$KO)
    ec_codes <- split_codes(target$EC)
    
    ko_hit <- match_identifiers(
      ko_values,
      ko_codes
    )
    
    ec_hit <- match_identifiers(
      ec_values,
      ec_codes,
      ec = TRUE
    )
    
    text_hit <- rep(FALSE, nrow(annotation))
    matched_name <- rep("", nrow(annotation))
    
    for (field_now in text_fields) {
      
      values <- as.character(
        getElement(annotation, field_now)
      )
      
      values[is.na(values)] <- ""
      
      field_hit <- grepl(
        target$name_pattern,
        values,
        ignore.case = TRUE,
        perl = TRUE
      )
      
      first_hit <- field_hit & !text_hit
      matched_name[first_hit] <- values[first_hit]
      
      text_hit <- text_hit | field_hit
    }
    
    hit <- ko_hit | ec_hit | text_hit
    
    assessable <- has_names ||
      (
        length(ko_codes) > 0 &&
          any(grepl("K[0-9]{5}", ko_values))
      ) ||
      (
        length(ec_codes) > 0 &&
          any(nzchar(ec_values))
      )
    
    count_parts <- append(
      count_parts,
      list(
        data.table(
          genome = genome_now,
          component_id = target$component_id,
          matching_proteins = if (assessable) {
            uniqueN(annotation$query[hit])
          } else {
            NA_integer_
          },
          assessable = assessable
        )
      )
    )
    
    if (any(hit)) {
      match_parts <- append(
        match_parts,
        list(
          data.table(
            genome = genome_now,
            component_id = target$component_id,
            protein_id = annotation$query[hit],
            KO = ko_values[hit],
            EC = ec_values[hit],
            matched_name = matched_name[hit],
            KO_hit = ko_hit[hit],
            EC_hit = ec_hit[hit],
            text_hit = text_hit[hit],
            original_file = path_now
          )
        )
      )
    }
  }
  
  rm(annotation)
  invisible(gc())
}

component_counts <- rbindlist(count_parts)

component_matches <- if (length(match_parts)) {
  unique(rbindlist(match_parts))
} else {
  data.table(
    genome = character(),
    component_id = character(),
    protein_id = character()
  )
}

coverage <- rbindlist(coverage_parts)

fwrite(
  coverage,
  file.path(output_directory, "raw_annotation_coverage.tsv"),
  sep = "\t"
)

fwrite(
  component_counts,
  file.path(output_directory, "raw_component_counts.tsv"),
  sep = "\t"
)

fwrite(
  component_matches,
  file.path(output_directory, "raw_component_matches.tsv"),
  sep = "\t"
)

fwrite(
  reference,
  file.path(output_directory, "search_reference.tsv"),
  sep = "\t"
)

cat("\nRAW COMPONENT COUNTS\n")

print(
  dcast(
    component_counts,
    component_id ~ genome,
    value.var = "matching_proteins"
  )
)


# ============================================================
# 8. AEROBIC RESPIRATORY COMPONENT TABLE
#
# Presence is NOT called complete.
# Counts show matching candidate proteins.
# ============================================================

respiratory_ids <- c(
  "complex_I",
  "complex_II",
  "complex_III",
  "complex_IV",
  "complex_V"
)

respiration <- component_counts[
  component_id %in% respiratory_ids
]

respiration <- merge(
  respiration,
  reference[, .(component_id, label)],
  by = "component_id",
  all.x = TRUE
)

respiration[, status := fcase(
  is.na(matching_proteins),
  "Not assessed",
  
  matching_proteins > 0,
  "Respiratory candidates recovered",
  
  default = "Not recovered in screen"
)]

respiration[, cell_label := fifelse(
  is.na(matching_proteins),
  "NA",
  fifelse(
    matching_proteins > 0,
    paste0("n=", matching_proteins),
    "ND"
  )
)]


# ============================================================
# 9. ANAEROBIC ROUTE CHECKLISTS
#
# Evaluates component recovery directly from this raw-file run.
# ============================================================

route_reference <- data.table(
  route_id = c(
    "alcohol",
    "lactate",
    "nitrate_ammonium",
    "ethanol_acetate"
  ),
  
  label = c(
    "Alcohol fermentation candidates: PDC + ADH",
    "Lactate fermentation candidate: NAD-dependent LDH",
    "Nitrate-to-ammonium candidates: niaD + niiA",
    "Ethanol-to-acetate coupling candidates"
  )
)

get_component_state <- function(g, id) {
  
  row <- component_counts[
    genome == g & component_id == id
  ]
  
  if (nrow(row) != 1 || is.na(row$matching_proteins[1])) {
    return(NA)
  }
  
  row$matching_proteins[1] > 0
}

get_alternative_state <- function(states) {
  
  if (any(states == TRUE, na.rm = TRUE)) {
    return(TRUE)
  }
  
  if (anyNA(states)) {
    return(NA)
  }
  
  FALSE
}

route_parts <- list()
route_audit_parts <- list()

for (g in genome_order) {
  
  for (route_id_now in route_reference$route_id) {
    
    states <- switch(
      route_id_now,
      
      alcohol = c(
        PDC = get_component_state(g, "pdc"),
        ADH = get_component_state(g, "adh")
      ),
      
      lactate = c(
        LDH = get_component_state(g, "ldh")
      ),
      
      nitrate_ammonium = c(
        niaD = get_component_state(g, "niaD"),
        niiA = get_component_state(g, "niiA")
      ),
      
      ethanol_acetate = c(
        ADH = get_component_state(g, "adh"),
        acylating_ALDH = get_component_state(
          g, "acylating_aldh"
        ),
        acetate_route_candidate = get_alternative_state(
          c(
            get_component_state(g, "acs"),
            get_component_state(g, "acetate_kinase")
          )
        )
      )
    )
    
    recovered <- sum(states == TRUE, na.rm = TRUE)
    listed <- length(states)
    
    status <- if (anyNA(states)) {
      "Not assessed"
    } else if (all(states)) {
      "All listed candidates recovered"
    } else if (recovered > 0) {
      "Partial candidate support"
    } else {
      "No listed candidates recovered"
    }
    
    route_parts <- append(
      route_parts,
      list(
        data.table(
          genome = g,
          route_id = route_id_now,
          recovered = recovered,
          listed = listed,
          status = status,
          cell_label = if (status == "Not assessed") {
            "NA"
          } else {
            paste0(recovered, "/", listed)
          }
        )
      )
    )
    
    route_audit_parts <- append(
      route_audit_parts,
      list(
        data.table(
          genome = g,
          route_id = route_id_now,
          component = names(states),
          recovered = as.logical(states)
        )
      )
    )
  }
}

routes <- rbindlist(route_parts)

routes <- merge(
  routes,
  route_reference,
  by = "route_id",
  all.x = TRUE
)

route_audit <- rbindlist(route_audit_parts)

fwrite(
  routes,
  file.path(output_directory, "anaerobic_route_support.tsv"),
  sep = "\t"
)

fwrite(
  route_audit,
  file.path(output_directory, "anaerobic_route_audit.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 10. PLOTTING HELPER
# ============================================================

make_grid <- function(
    data,
    row_order,
    colors,
    title,
    subtitle
) {
  
  plot_data <- as.data.frame(data)
  
  plot_data$genome <- factor(
    plot_data$genome,
    levels = genome_order
  )
  
  plot_data$label <- factor(
    plot_data$label,
    levels = rev(row_order)
  )
  
  plot_data$text_color <- ifelse(
    plot_data$status %in% c(
      "Respiratory candidates recovered",
      "All listed candidates recovered",
      "Not assessed"
    ),
    "white",
    "#222222"
  )
  
  active_statuses <- names(colors)[
    names(colors) %in% unique(plot_data$status)
  ]
  
  ggplot(
    plot_data,
    aes(
      x = genome,
      y = label,
      fill = status
    )
  ) +
    geom_tile(
      width = 0.96,
      height = 0.90,
      color = "white"
    ) +
    geom_text(
      aes(
        label = cell_label,
        color = text_color
      ),
      size = 4.2,
      fontface = "bold"
    ) +
    scale_color_identity() +
    scale_fill_manual(
      values = colors,
      breaks = active_statuses,
      name = NULL
    ) +
    scale_x_discrete(
      limits = genome_order,
      labels = column_labels,
      position = "top",
      drop = FALSE,
      expand = c(0, 0)
    ) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(
        face = "bold",
        size = 13
      ),
      axis.text.y = element_text(
        color = "black",
        size = 11
      ),
      plot.title = element_text(
        face = "bold",
        size = 16
      ),
      plot.subtitle = element_text(size = 10),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      plot.margin = margin(10, 12, 10, 12)
    ) +
    guides(
      fill = guide_legend(
        nrow = 2,
        byrow = TRUE
      )
    )
}


# ============================================================
# 11. CREATE FIGURE
# ============================================================

respiration_plot <- make_grid(
  respiration,
  
  row_order = reference[
    component_id %in% respiratory_ids,
    label
  ],
  
  colors = c(
    "Respiratory candidates recovered" = "#397FA1",
    "Not recovered in screen" = "#E4DAC7",
    "Not assessed" = "#3D3D3D"
  ),
  
  title = "A. Aerobic respiratory machinery",
  
  subtitle = paste(
    "n = distinct annotated candidate proteins;",
    "not a respiratory-complex completeness assessment"
  )
)

anaerobic_plot <- make_grid(
  routes,
  
  row_order = route_reference$label,
  
  colors = c(
    "All listed candidates recovered" = "#556B2F",
    "Partial candidate support" = "#B58A52",
    "No listed candidates recovered" = "#E4DAC7",
    "Not assessed" = "#3D3D3D"
  ),
  
  title = "B. Candidate routes supporting anaerobic metabolism",
  
  subtitle = paste(
    "Cells show recovered/listed candidate groups;",
    "not validated pathway completeness"
  )
)

caption <- paste(
  "Para = Paracremonium UM1742; Pen = Penicillium UM1743;",
  "Scedo = Scedosporium UM1744; Acr = Acremonium UM1754;",
  "Exo = Exophiala UM1755.",
  "Results were rebuilt from original eggNOG annotations.",
  "ND means not recovered by this screen, not confirmed absence.",
  "Respiratory subunits encoded in mitochondrial genomes may be missing",
  "from nuclear-proteome annotation files.",
  "niaD/niiA recovery does not distinguish assimilation from ammonia fermentation.",
  "The ethanol-to-acetate checklist contains ADH, CoA-acylating ALDH,",
  "and ACS or acetate kinase; it does not establish ATP-generating ACS reversal",
  "or a complete alternative acetate pathway.",
  "All positive assignments require protein-level review;",
  "genomic recovery does not establish physiological flux."
)

figure <- wrap_plots(
  respiration_plot,
  anaerobic_plot,
  ncol = 1,
  heights = c(1.15, 1)
) +
  plot_annotation(
    title =
      "Respiratory machinery and candidate anaerobic routes in five fungi",
    
    caption = paste(
      strwrap(caption, width = 145),
      collapse = "\n"
    ),
    
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 19
      ),
      plot.caption = element_text(
        hjust = 0,
        size = 9
      )
    )
  )

print(figure)


# ============================================================
# 12. EXPORT
# ============================================================

pdf_file <- file.path(
  output_directory,
  "respiration_fermentation_FROM_RAW.pdf"
)

png_file <- file.path(
  output_directory,
  "respiration_fermentation_FROM_RAW.png"
)

rds_file <- file.path(
  output_directory,
  "respiration_fermentation_FROM_RAW.rds"
)

ggsave(
  pdf_file,
  figure,
  width = 16,
  height = 11,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

ggsave(
  png_file,
  figure,
  width = 16,
  height = 11,
  units = "in",
  dpi = 250,
  bg = "white"
)

saveRDS(figure, rds_file)

print(
  data.frame(
    file = c(pdf_file, png_file, rds_file),
    exists = file.exists(c(pdf_file, png_file, rds_file)),
    bytes = file.info(c(pdf_file, png_file, rds_file))$size
  )
)

cat(
  "\nResults saved in:\n",
  normalizePath(output_directory),
  "\n"
)

##### Evidence TSV
# ============================================================
# EXPORT ISOLATE-BY-CATEGORY PROTEIN EVIDENCE TSV
#
# Required objects from the raw-file workflow:
#   component_matches
#   component_counts
#   output_directory
#
# Outputs:
#   respiration_fermentation_evidence_by_isolate.tsv
#   respiration_fermentation_protein_evidence_long.tsv
#
# Column order:
#   Para | Pen | Scedo | Acr | Exo
# ============================================================

library(data.table)


# ============================================================
# 1. VALIDATE INPUT OBJECTS
# ============================================================

required_objects <- c(
  "component_matches",
  "component_counts",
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
    "\nRun the raw-file respiration/fermentation script first."
  )
}

matches <- copy(as.data.table(component_matches))
counts <- copy(as.data.table(component_counts))

required_match_columns <- c(
  "genome",
  "component_id",
  "protein_id"
)

if (!all(required_match_columns %in% names(matches))) {
  stop(
    "component_matches lacks: ",
    paste(
      setdiff(required_match_columns, names(matches)),
      collapse = ", "
    )
  )
}

# Add optional annotation fields if absent.
for (field in c("matched_name", "KO", "EC")) {
  if (!field %in% names(matches)) {
    matches[, (field) := ""]
  }
}

normalize_genome <- function(x) {
  x <- trimws(as.character(x))
  
  x[tolower(x) %in% c(
    "sced", "scedo", "scedosporium"
  )] <- "Sced"
  
  x
}

matches[, genome := normalize_genome(genome)]
counts[, genome := normalize_genome(genome)]

genome_order <- c("Para", "Pen", "Sced", "Acr", "Exo")


# ============================================================
# 2. FIGURE CATEGORIES AND THEIR COMPONENTS
# ============================================================

category_components <- data.table(
  section = c(
    rep("Aerobic respiratory machinery", 5),
    rep("Candidate anaerobic routes", 9)
  ),
  
  category = c(
    "Complex I: NADH-dehydrogenase candidates",
    "Complex II: succinate-dehydrogenase candidates",
    "Complex III: cytochrome bc1 candidates",
    "Complex IV: cytochrome c-oxidase candidates",
    "Complex V: mitochondrial ATP-synthase candidates",
    
    rep("Alcohol fermentation candidates", 2),
    "Lactate fermentation candidate",
    rep("Nitrate-to-ammonium candidates", 2),
    rep("Ethanol-to-acetate coupling candidates", 4)
  ),
  
  component_id = c(
    "complex_I",
    "complex_II",
    "complex_III",
    "complex_IV",
    "complex_V",
    "pdc",
    "adh",
    "ldh",
    "niaD",
    "niiA",
    "adh",
    "acylating_aldh",
    "acs",
    "acetate_kinase"
  ),
  
  component_label = c(
    "Complex I candidates",
    "Complex II candidates",
    "Complex III candidates",
    "Complex IV candidates",
    "Complex V candidates",
    "PDC",
    "ADH",
    "LDH",
    "niaD / nitrate reductase",
    "niiA / nitrite reductase",
    "ADH",
    "CoA-acylating ALDH",
    "FacA / ACS",
    "Acetate kinase"
  )
)

category_components[, component_order := seq_len(.N)]

category_order <- unique(category_components$category)


# ============================================================
# 3. CLEAN ANNOTATION FIELDS
# ============================================================

clean_field <- function(x) {
  
  x <- as.character(x)
  x[is.na(x)] <- ""
  
  # Keep each protein's description on a single line.
  x <- gsub("[\t\r\n]+", " ", x)
  trimws(x)
}

for (field in c(
  "genome",
  "component_id",
  "protein_id",
  "matched_name",
  "KO",
  "EC"
)) {
  set(
    matches,
    j = field,
    value = clean_field(getElement(matches, field))
  )
}

# Merge multiple annotations for the same protein/component.
combine_known <- function(x) {
  values <- sort(unique(x[nzchar(x)]))
  paste(values, collapse = "; ")
}

protein_evidence <- matches[
  ,
  .(
    annotation_name = combine_known(matched_name),
    KO = combine_known(KO),
    EC = combine_known(EC)
  ),
  by = .(
    genome,
    component_id,
    protein_id
  )
]

protein_evidence[, protein_description := paste0(
  protein_id,
  " | name: ",
  fifelse(
    nzchar(annotation_name),
    annotation_name,
    "not recorded by the search"
  ),
  fifelse(
    nzchar(KO),
    paste0(" | KO: ", KO),
    ""
  ),
  fifelse(
    nzchar(EC),
    paste0(" | EC: ", EC),
    ""
  )
)]


# ============================================================
# 4. BUILD CATEGORY-COMPONENT-GENOME EVIDENCE
# ============================================================

long_evidence <- merge(
  category_components,
  protein_evidence,
  by = "component_id",
  allow.cartesian = TRUE
)

setorder(
  long_evidence,
  component_order,
  genome,
  protein_id
)

# Check count consistency before exporting.
observed_counts <- protein_evidence[
  ,
  .(
    audit_count = uniqueN(protein_id)
  ),
  by = .(genome, component_id)
]

count_check <- merge(
  counts[, .(
    genome,
    component_id,
    matching_proteins
  )],
  observed_counts,
  by = c("genome", "component_id"),
  all.x = TRUE
)

count_check[
  is.na(audit_count),
  audit_count := 0L
]

discrepancies <- count_check[
  !is.na(matching_proteins) &
    matching_proteins != audit_count
]

if (nrow(discrepancies) > 0) {
  print(discrepancies)
  
  stop(
    "The protein evidence does not reproduce the component counts. ",
    "Ensure both objects came from the same raw-file run."
  )
}


# ============================================================
# 5. CREATE ONE EVIDENCE CELL PER CATEGORY AND ISOLATE
# ============================================================

category_key <- unique(
  category_components[, .(section, category)]
)

cell_rows <- list()

for (category_now in category_order) {
  
  components_now <- category_components[
    category == category_now
  ]
  
  setorder(components_now, component_order)
  
  section_now <- category_key[
    category == category_now,
    section
  ][1]
  
  for (genome_now in genome_order) {
    
    category_proteins <- long_evidence[
      category == category_now &
        genome == genome_now
    ]
    
    distinct_category_count <- uniqueN(
      category_proteins$protein_id
    )
    
    component_blocks <- character()
    fully_assessed <- TRUE
    
    for (component_now in components_now$component_id) {
      
      label_now <- components_now[
        component_id == component_now,
        component_label
      ][1]
      
      count_record <- counts[
        genome == genome_now &
          component_id == component_now
      ]
      
      evidence_now <- protein_evidence[
        genome == genome_now &
          component_id == component_now
      ]
      
      setorder(evidence_now, protein_id)
      
      assessed <- nrow(count_record) == 1 &&
        !is.na(count_record$matching_proteins[1])
      
      if (!assessed) {
        
        fully_assessed <- FALSE
        
        block <- paste0(
          label_now,
          ": not assessed"
        )
        
      } else if (nrow(evidence_now) == 0) {
        
        block <- paste0(
          label_now,
          ": n=0; no proteins recovered in screen"
        )
        
      } else {
        
        block <- paste0(
          label_now,
          ": n=",
          uniqueN(evidence_now$protein_id),
          "\n",
          paste(
            evidence_now$protein_description,
            collapse = "\n"
          )
        )
      }
      
      component_blocks <- c(
        component_blocks,
        block
      )
    }
    
    header <- if (fully_assessed) {
      
      paste0(
        "Total distinct proteins called: ",
        distinct_category_count
      )
      
    } else {
      
      paste0(
        "Distinct proteins recovered: ",
        distinct_category_count,
        "; category has unassessed components"
      )
    }
    
    cell_rows <- append(
      cell_rows,
      list(
        data.table(
          section = section_now,
          category = category_now,
          genome = genome_now,
          distinct_proteins = distinct_category_count,
          fully_assessed = fully_assessed,
          evidence = paste(
            c(header, component_blocks),
            collapse = "\n\n"
          )
        )
      )
    )
  }
}

cell_evidence <- rbindlist(cell_rows)


# ============================================================
# 6. WIDE TABLE: ONE COLUMN PER ISOLATE
# ============================================================

wide_evidence <- dcast(
  cell_evidence,
  section + category ~ genome,
  value.var = "evidence"
)

setcolorder(
  wide_evidence,
  c(
    "section",
    "category",
    "Para",
    "Pen",
    "Sced",
    "Acr",
    "Exo"
  )
)

setnames(
  wide_evidence,
  "Sced",
  "Scedo"
)

wide_evidence[, category_order :=
                match(category, category_order)
]

setorder(wide_evidence, category_order)
wide_evidence[, category_order := NULL]


# ============================================================
# 7. WRITE TSV FILES
#
# Quoted cells preserve multiline protein lists during import.
# ============================================================

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

wide_file <- file.path(
  output_directory,
  "respiration_fermentation_evidence_by_isolate.tsv"
)

long_file <- file.path(
  output_directory,
  "respiration_fermentation_protein_evidence_long.tsv"
)

cell_file <- file.path(
  output_directory,
  "respiration_fermentation_category_counts.tsv"
)

fwrite(
  wide_evidence,
  wide_file,
  sep = "\t",
  quote = TRUE,
  na = "NA"
)

fwrite(
  long_evidence,
  long_file,
  sep = "\t",
  quote = TRUE,
  na = "NA"
)

fwrite(
  cell_evidence[
    ,
    .(
      section,
      category,
      genome,
      distinct_proteins,
      fully_assessed
    )
  ],
  cell_file,
  sep = "\t",
  na = "NA"
)

cat(
  "\nEvidence table saved to:\n",
  normalizePath(wide_file),
  "\n",
  sep = ""
)

print(
  data.frame(
    file = c(wide_file, long_file, cell_file),
    exists = file.exists(c(wide_file, long_file, cell_file)),
    bytes = file.info(c(wide_file, long_file, cell_file))$size
  )
)