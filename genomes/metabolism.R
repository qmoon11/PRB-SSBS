# ============================================================
# RESPIRATORY COMPLEXES I-V + SIX ANAEROBIC PATHWAY ROWS
#
# Columns:
#   Para | Pen | Scedo | Acr | Exo
#
# Section A:
#   Each respiratory complex uses its own reported KEGG module.
#
# Section B:
#   Glycolysis uses M00001.
#   Other rows summarize candidate functional groups.
#
# Inputs:
#   Original parsed KEGG Mapper module-completeness table
#   Expanded anaerobic-toolkit component_counts.tsv
#
# This rebuilds the figure from saved analysis results.
# It does not rerun raw annotation searches.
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
# 2. FILES
# ============================================================

project <- "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

module_file <- file.path(
  project,
  "eggnog",
  "KEGG_outputs",
  "all_genomes_KEGG_module_completeness.tsv"
)

component_file <- file.path(
  project,
  "respiration_anaerobic_toolkit_UPDATED",
  "component_counts.tsv"
)

out <- file.path(
  project,
  "respiratory_complexes_and_six_anaerobic_routes"
)

dir.create(out, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(module_file)) {
  message("Select the KEGG Mapper module-completeness TSV.")
  module_file <- file.choose()
}

if (!file.exists(component_file)) {
  message(
    "Select the expanded toolkit component_counts.tsv ",
    "containing genome, id, and count."
  )
  component_file <- file.choose()
}

genomes <- c("Para", "Pen", "Sced", "Acr", "Exo")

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
# 3. READ ORIGINAL KEGG MAPPER RESULTS
# ============================================================

modules <- fread(
  module_file,
  na.strings = c("", "NA")
)

required_module_columns <- c(
  "genome",
  "module_id",
  "module_name",
  "blocks_present",
  "blocks_required"
)

if (!all(required_module_columns %in% names(modules))) {
  stop(
    "Module table lacks: ",
    paste(
      setdiff(required_module_columns, names(modules)),
      collapse = ", "
    )
  )
}

modules[, genome := normalize_genome(genome)]
modules[, module_id := as.character(module_id)]
modules[, module_name := as.character(module_name)]

modules <- modules[genome %in% genomes]

for (field in c("blocks_present", "blocks_required")) {
  set(
    modules,
    j = field,
    value = suppressWarnings(
      as.numeric(getElement(modules, field))
    )
  )
}

modules <- unique(
  modules[
    ,
    .(
      genome,
      module_id,
      module_name,
      blocks_present,
      blocks_required
    )
  ]
)

conflicting_records <- modules[
  ,
  .N,
  by = .(genome, module_id)
][N > 1]

if (nrow(conflicting_records)) {
  print(conflicting_records)
  stop("Conflicting module records require review.")
}


# ============================================================
# 4. SELECT ONE KEGG MODULE PER RESPIRATORY COMPLEX
#
# Selection uses actual reported names.
#
# Optional override:
# Fill module_override with a VERIFIED module ID if automatic
# selection finds multiple variants.
#
# No missing module is assigned an invented completeness score.
# ============================================================

complex_reference <- data.table(
  complex_id = c("I", "II", "III", "IV", "V"),
  
  complex_name = c(
    "Complex I: mitochondrial NADH dehydrogenase",
    "Complex II: succinate dehydrogenase",
    "Complex III: cytochrome bc1 complex",
    "Complex IV: cytochrome c oxidase",
    "Complex V: mitochondrial ATP synthase"
  ),
  
  pattern = c(
    paste0(
      "NADH dehydrogenase.*mitochond|",
      "mitochond.*NADH dehydrogenase"
    ),
    
    "succinate dehydrogenase",
    
    paste0(
      "cytochrome bc1|",
      "ubiquinol.cytochrome.c reductase|",
      "ubiquinol.cytochrome.c oxidoreductase"
    ),
    
    "cytochrome c oxidase",
    
    paste0(
      "F-type ATPase.*eukaryot|",
      "ATP synthase.*mitochond|",
      "mitochond.*ATP synthase"
    )
  ),
  
  module_override = rep(NA_character_, 5)
)

complex_parts <- list()
selection_parts <- list()

for (i in seq_len(nrow(complex_reference))) {
  
  current <- complex_reference[i]
  
  if (
    !is.na(current$module_override) &&
    nzchar(current$module_override)
  ) {
    
    selected <- modules[
      module_id == current$module_override
    ]
    
    selected_module_id <- current$module_override
    
  } else {
    
    selected <- modules[
      grepl(
        current$pattern,
        module_name,
        ignore.case = TRUE
      ) &
        !grepl(
          "prokaryot|bacteri|archaea",
          module_name,
          ignore.case = TRUE
        )
    ]
    
    selected_ids <- unique(selected$module_id)
    
    if (length(selected_ids) > 1) {
      
      fwrite(
        selected,
        file.path(
          out,
          paste0(
            "REVIEW_complex_",
            current$complex_id,
            "_module_variants.tsv"
          )
        ),
        sep = "\t"
      )
      
      stop(
        "Multiple modules matched Complex ",
        current$complex_id,
        ". Review the exported variants, then set ",
        "module_override in complex_reference."
      )
    }
    
    selected_module_id <- if (length(selected_ids)) {
      selected_ids[1]
    } else {
      NA_character_
    }
  }
  
  module_display <- if (is.na(selected_module_id)) {
    "Module not identified in input"
  } else {
    selected_module_id
  }
  
  grid <- merge(
    data.table(genome = genomes),
    
    selected[
      ,
      .(
        genome,
        module_id,
        blocks_present,
        blocks_required
      )
    ],
    
    by = "genome",
    all.x = TRUE
  )
  
  if (anyDuplicated(grid$genome)) {
    stop("More than one call per genome for Complex ", current$complex_id)
  }
  
  grid[, `:=`(
    complex_id = current$complex_id,
    complex_name = current$complex_name,
    row_label = paste0(
      current$complex_name,
      "\n(",
      module_display,
      ")"
    )
  )]
  
  grid[, status := fcase(
    is.na(blocks_present) | is.na(blocks_required),
    "Not assessed",
    
    blocks_required <= 0,
    "Not assessed",
    
    blocks_present == blocks_required,
    "Complete KEGG module",
    
    blocks_present == 0,
    "No reported blocks detected",
    
    default = "Partial KEGG module"
  )]
  
  grid[, cell_label := fifelse(
    status == "Not assessed",
    "NA",
    paste0(blocks_present, "/", blocks_required)
  )]
  
  complex_parts <- append(complex_parts, list(grid))
  
  selection_parts <- append(
    selection_parts,
    list(
      data.table(
        complex = current$complex_name,
        module_id = selected_module_id,
        
        reported_module_name = if (nrow(selected)) {
          selected$module_name[1]
        } else {
          NA_character_
        }
      )
    )
  )
}

aerobic <- rbindlist(complex_parts, fill = TRUE)
module_selection <- rbindlist(selection_parts)

cat("\nRESPIRATORY MODULES SELECTED\n")
print(module_selection)

fwrite(
  module_selection,
  file.path(out, "respiratory_module_selection.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  aerobic,
  file.path(out, "respiratory_complex_module_status.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 5. LOAD ANAEROBIC COMPONENT COUNTS
# ============================================================

components <- fread(
  component_file,
  na.strings = c("", "NA")
)

if (!all(c("genome", "id", "count") %in% names(components))) {
  stop("Component table must contain genome, id, and count.")
}

components[, genome := normalize_genome(genome)]
components[, id := trimws(as.character(id))]
components[, count := suppressWarnings(as.numeric(count))]

components <- components[genome %in% genomes]

duplicates <- components[
  ,
  .N,
  by = .(genome, id)
][N > 1]

if (nrow(duplicates)) {
  print(duplicates)
  stop("Duplicate component records require review.")
}

required_ids <- c(
  "pdc", "adh", "ldh", "gpd", "gpp",
  "nia", "nii", "ald", "ack"
)

missing_ids <- setdiff(required_ids, components$id)

if (length(missing_ids)) {
  stop(
    "Component table lacks: ",
    paste(missing_ids, collapse = ", "),
    "\nUse the expanded toolkit component search."
  )
}

fwrite(
  components,
  file.path(out, "original_component_calls.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 6. REVIEWED NirK AND P450nor CALLS
#
# Positive/negative refers to the reviewed sequence searches.
# Negative does not establish biological absence.
# ============================================================

reviewed_nor <- data.table(
  genome = genomes,
  id = "nor",
  count = c(1, 0, 1, 0, 0),
  
  protein_IDs = c(
    "AC4KHB_003483-T1",
    "",
    "AC4KG9_005446-T1",
    "",
    ""
  ),
  
  evidence_source = "Reviewed P450nor sequence search"
)

reviewed_nirk <- data.table(
  genome = genomes,
  id = "nirk",
  count = c(1, 1, 2, 0, 0),
  
  protein_IDs = c(
    "AC4KHB_004046-T1",
    "AC4KHC_001224-T1",
    "AC4KG9_005482-T1; AC4KG9_010397-T1",
    "",
    ""
  ),
  
  evidence_source = "Reviewed NirK sequence/domain comparison"
)

reviewed <- rbindlist(
  list(reviewed_nor, reviewed_nirk)
)

fwrite(
  reviewed,
  file.path(out, "reviewed_NirK_P450nor_calls.tsv"),
  sep = "\t"
)

components <- components[!id %in% c("nor", "nirk")]

components <- rbindlist(
  list(components, reviewed),
  fill = TRUE
)


# ============================================================
# 7. CUSTOM ANAEROBIC ROUTES AND GENE LABELS
# ============================================================

routes <- list(
  "Ethanol fermentation" = c("pdc", "adh"),
  
  "Lactate fermentation" = c("ldh"),
  
  "Glycerol production / redox balancing" = c("gpd", "gpp"),
  
  "Ammonium fermentation candidates" =
    c("nia", "nii", "adh", "ald", "ack"),
  
  "Denitrification candidates" =
    c("nia;nar", "nirk", "nor")
)

anaerobic_labels <- c(
  "Glycolysis" =
    "Glycolysis\n(M00001)",
  
  "Ethanol fermentation" =
    "Ethanol fermentation\n(PDC-family; ADH-family)",
  
  "Lactate fermentation" =
    paste0(
      "Lactate fermentation\n",
      "(NAD-dependent LDH; LDH1/LDH2/LDH3 names)"
    ),
  
  "Glycerol production / redox balancing" =
    paste0(
      "Glycerol production / redox balancing\n",
      "(GPD1/GPD2; GPP1/RHR2; GPP2/HOR2)"
    ),
  
  "Ammonium fermentation candidates" =
    paste0(
      "Ammonium fermentation candidates\n",
      "(niaD; niiA; ADH; CoA-acylating ALDH; ackA)"
    ),
  
  "Denitrification candidates" =
    paste0(
      "Denitrification candidates\n",
      "(niaD or dNar/NarG/NapA candidates; nirK; CYP55/P450nor)"
    )
)

block_state <- function(g, block) {
  
  ids <- strsplit(block, ";", fixed = TRUE)[[1]]
  
  records <- components[
    genome == g & id %in% ids
  ]
  
  if (any(records$count > 0, na.rm = TRUE)) {
    return(TRUE)
  }
  
  if (
    nrow(records) != length(ids) ||
    anyNA(records$count)
  ) {
    return(NA)
  }
  
  FALSE
}

route_parts <- list()
audit_parts <- list()

for (g in genomes) {
  
  for (route_name in names(routes)) {
    
    blocks <- getElement(routes, route_name)
    
    states <- vapply(
      blocks,
      function(block) block_state(g, block),
      logical(1)
    )
    
    recovered <- sum(states == TRUE, na.rm = TRUE)
    required <- length(states)
    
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
          pathway = route_name,
          recovered = recovered,
          required = required,
          status = status,
          
          cell_label = if (status == "Not assessed") {
            "NA"
          } else {
            paste0(recovered, "/", required)
          },
          
          missing_or_unassessed = paste(
            blocks[is.na(states) | states == FALSE],
            collapse = "; "
          )
        )
      )
    )
    
    audit_parts <- append(
      audit_parts,
      list(
        data.table(
          genome = g,
          pathway = route_name,
          functional_group = blocks,
          recovered = states
        )
      )
    )
  }
}

anaerobic <- rbindlist(route_parts)
route_audit <- rbindlist(audit_parts)


# ============================================================
# 8. GLYCOLYSIS KEGG MODULE
# ============================================================

glycolysis <- unique(
  modules[
    module_id == "M00001",
    .(
      genome,
      recovered = blocks_present,
      required = blocks_required
    )
  ]
)

if (anyDuplicated(glycolysis$genome)) {
  stop("Conflicting M00001 records.")
}

glycolysis <- merge(
  data.table(genome = genomes),
  glycolysis,
  by = "genome",
  all.x = TRUE
)

glycolysis[, status := fcase(
  is.na(recovered) | is.na(required),
  "Not assessed",
  
  required <= 0,
  "Not assessed",
  
  recovered == required,
  "Complete KEGG module",
  
  recovered == 0,
  "No reported blocks detected",
  
  default = "Partial KEGG module"
)]

glycolysis[, `:=`(
  pathway = "Glycolysis",
  cell_label = fifelse(
    status == "Not assessed",
    "NA",
    paste0(recovered, "/", required)
  ),
  missing_or_unassessed = ""
)]

anaerobic <- rbindlist(
  list(glycolysis, anaerobic),
  fill = TRUE
)

anaerobic_order <- c(
  "Glycolysis",
  "Ethanol fermentation",
  "Lactate fermentation",
  "Glycerol production / redox balancing",
  "Ammonium fermentation candidates",
  "Denitrification candidates"
)

anaerobic[, row_label := unname(
  anaerobic_labels[pathway]
)]

anaerobic[, pathway_order := match(pathway, anaerobic_order)]
anaerobic[, genome_order := match(genome, genomes)]

setorder(anaerobic, pathway_order, genome_order)

fwrite(
  anaerobic,
  file.path(out, "six_anaerobic_route_status.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  route_audit,
  file.path(out, "anaerobic_component_audit.tsv"),
  sep = "\t",
  na = "NA"
)


# ============================================================
# 9. PLOT FUNCTION: TOUCHING ROWS WITH WHITE DIVIDERS
# ============================================================

make_grid <- function(
    data,
    row_order,
    colors,
    title,
    subtitle
) {
  
  d <- as.data.frame(data)
  
  d$genome <- factor(d$genome, levels = genomes)
  d$row_label <- factor(d$row_label, levels = rev(row_order))
  
  d$text_color <- ifelse(
    d$status %in% c(
      "Complete KEGG module",
      "All listed candidates recovered",
      "Not assessed"
    ),
    "white",
    "#222222"
  )
  
  active_statuses <- names(colors)[
    names(colors) %in% unique(d$status)
  ]
  
  p <- ggplot(
    d,
    aes(
      x = genome,
      y = row_label,
      fill = status
    )
  ) +
    geom_tile(
      width = 0.94,
      height = 1,
      color = NA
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
      limits = genomes,
      labels = column_labels,
      position = "top",
      drop = FALSE,
      expand = expansion(add = 0.5)
    ) +
    scale_y_discrete(
      expand = expansion(add = 0.5)
    ) +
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
        size = 10.5,
        lineheight = 1.05
      ),
      
      plot.title = element_text(
        face = "bold",
        size = 16
      ),
      
      plot.subtitle = element_text(size = 10),
      
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      
      plot.margin = margin(8, 10, 8, 10)
    ) +
    guides(
      fill = guide_legend(
        nrow = 2,
        byrow = TRUE
      )
    )
  
  dividers <- expand.grid(
    column = seq_along(genomes),
    boundary = seq_len(length(row_order) - 1) + 0.5
  )
  
  p +
    geom_segment(
      data = dividers,
      aes(
        x = column - 0.47,
        xend = column + 0.47,
        y = boundary,
        yend = boundary
      ),
      inherit.aes = FALSE,
      color = "white",
      linewidth = 0.6
    )
}


# ============================================================
# 10. CREATE BOTH SECTIONS
# ============================================================

aerobic_colors <- c(
  "Complete KEGG module" = "#397FA1",
  "Partial KEGG module" = "#9DBDCF",
  "No reported blocks detected" = "#E4DAC7",
  "Not assessed" = "#3D3D3D"
)

anaerobic_colors <- c(
  "Complete KEGG module" = "#397FA1",
  "Partial KEGG module" = "#9DBDCF",
  "No reported blocks detected" = "#E4DAC7",
  "All listed candidates recovered" = "#556B2F",
  "Partial candidate support" = "#B58A52",
  "No listed candidates recovered" = "#E4DAC7",
  "Not assessed" = "#3D3D3D"
)

aerobic_row_order <- vapply(
  complex_reference$complex_id,
  function(id) {
    unique(aerobic[complex_id == id, row_label])[1]
  },
  character(1)
)

anaerobic_row_order <- unname(
  anaerobic_labels[anaerobic_order]
)

aerobic_plot <- make_grid(
  aerobic,
  aerobic_row_order,
  aerobic_colors,
  "A. Aerobic respiratory machinery",
  "Each row shows detected/required blocks for its own KEGG module"
)

anaerobic_plot <- make_grid(
  anaerobic,
  anaerobic_row_order,
  anaerobic_colors,
  "B. Candidate anaerobic metabolic routes",
  "Glycolysis uses module evidence; other rows use candidate functional groups"
)


# ============================================================
# 11. COMBINE
# ============================================================

caption <- paste(
  "Column order: Para, Pen, Scedo, Acr, Exo.",
  "Aerobic complexes and glycolysis show KEGG Mapper-reported",
  "detected/required module blocks.",
  "A missing reported module remains NA, not biological absence.",
  "Other anaerobic rows show recovered/listed candidate functional groups.",
  "Gene names beneath custom rows are search targets or alternatives;",
  "all named paralogs are not mandatory.",
  "Reviewed P450nor calls are positive in Para and Sced.",
  "NirK includes separately reviewed sequence/domain candidates.",
  "niaD/niiA do not distinguish assimilation from ammonia fermentation.",
  "The acetate checklist does not establish ATP-producing ACS reversal",
  "or complete ethanol-to-acetate energy coupling.",
  "Genomic evidence does not establish expression or physiological activity."
)

figure <- wrap_plots(
  aerobic_plot,
  plot_spacer(),
  anaerobic_plot,
  ncol = 1,
  heights = c(5, 0.15, 6)
) +
  plot_annotation(
    title =
      "Respiratory KEGG modules and candidate anaerobic routes in five fungi",
    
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
  out,
  "respiratory_complexes_and_anaerobic_routes.pdf"
)

png_file <- file.path(
  out,
  "respiratory_complexes_and_anaerobic_routes.png"
)

rds_file <- file.path(
  out,
  "respiratory_complexes_and_anaerobic_routes.rds"
)

ggsave(
  filename = pdf_file,
  plot = figure,
  width = 16,
  height = 12,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

ggsave(
  filename = png_file,
  plot = figure,
  width = 16,
  height = 12,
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

cat("\nOutputs saved in:\n", normalizePath(out), "\n")