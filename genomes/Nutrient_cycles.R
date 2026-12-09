============================================================
  # COMPLETE UPDATED NUTRIENT FIGURE — PDF ONLY
  #
  # Requires existing:
  #   nodes, reactions, evidence, cells, output_directory
  #
  # Nitrite-transporter annotation results:
  #   NitA:       Exo
  #   NrtA/CrnA:  Exo, Sce, Pen, Fur
  #   NrtB:       no named matches
  #
  # No environmental source / decomposition boxes.
  # No urate / urea branch.
  # No gradients.
  # Colored evidence boxes stay near reaction arrows.
  #
  # Other function evidence is preserved from existing cells.
  # ============================================================

library(data.table)
library(ggplot2)
library(patchwork)

required <- c(
  "nodes", "reactions", "evidence", "cells",
  "output_directory"
)

missing <- required[
  !vapply(required, exists, logical(1), inherits = TRUE)
]

if (length(missing)) {
  stop(
    "Missing existing figure objects: ",
    paste(missing, collapse = ", ")
  )
}

old_nodes <- copy(as.data.table(nodes))
old_reactions <- copy(as.data.table(reactions))
old_evidence <- copy(as.data.table(evidence))
old_cells <- copy(as.data.table(cells))

genomes <- c("Para", "Exo", "Sced", "Pen", "Acr")

abbreviations <- c(
  Para = "Par",
  Exo = "Exo",
  Sced = "Sce",
  Pen = "Pen",
  Acr = "Fur"
)

# ------------------------------------------------------------
# 1. PRESERVE EXISTING EVIDENCE
# ------------------------------------------------------------

calls <- unique(
  old_cells[, .(element, id, genome, present)]
)

reference <- unique(
  old_evidence[, .(element, id, broad, genes)]
)

if (nrow(calls[, .N, by = .(element, id, genome)][N > 1])) {
  stop("Conflicting existing presence calls.")
}

if (nrow(reference[, .N, by = .(element, id)][N > 1])) {
  stop("Conflicting existing function labels.")
}

# ------------------------------------------------------------
# 2. INCORPORATE THE REPORTED TRANSPORTER SEARCH RESULTS
#
# Distinct calls for NitA and NrtA/CrnA.
# Do not merge NitA evidence with the nitrilase ID 'nit'.
# ------------------------------------------------------------

transport_calls <- CJ(
  element = "N",
  id = c("nita", "nrta"),
  genome = genomes
)

transport_calls[, present := FALSE]

transport_calls[
  id == "nita" & genome == "Exo",
  present := TRUE
]

transport_calls[
  id == "nrta" &
    genome %in% c("Exo", "Sced", "Pen", "Acr"),
  present := TRUE
]

calls <- calls[
  !(element == "N" & id %in% c("nrt", "nita", "nrta"))
]

calls <- rbindlist(
  list(calls, transport_calls),
  use.names = TRUE
)

reference <- reference[
  !(element == "N" & id %in% c("nrt", "nita", "nrta"))
]

reference <- rbindlist(
  list(
    reference,
    data.table(
      element = "N",
      id = c("nita", "nrta"),
      broad = c("NO2- uptake", "NO3-/NO2- uptake"),
      genes = c(
        "NitA-like annotation candidates",
        "NrtA/CrnA-like annotation candidates"
      )
    )
  ),
  use.names = TRUE
)

# NrtB is omitted because no named matches were recovered.

# ------------------------------------------------------------
# 3. COMPOUND LAYOUTS
# ------------------------------------------------------------

node <- function(e, id, label, x, y) {
  data.table(
    element = e,
    node = id,
    label = label,
    x = x,
    y = y
  )
}

plot_nodes <- rbindlist(list(
  # Nitrogen
  node("N", "no3_e", "Extracellular NO3-", 0.18, 0.92),
  node("N", "no2_e", "Extracellular NO2-", 0.66, 0.92),
  node("N", "nh4_e", "Extracellular NH4+", 1.16, 0.92),
  node("N", "nitrate_i", "Intracellular NO3-", 0.36, 0.65),
  node("N", "nitrite", "Intracellular NO2-", 0.68, 0.65),
  node("N", "no", "NO", 1.00, 0.65),
  node("N", "n2o", "N2O", 1.24, 0.65),
  node("N", "nitrile", "Nitrile", 0.40, 0.36),
  node("N", "ammonium", "Intracellular NH4+", 0.68, 0.36),
  node("N", "gln", "Glutamine", 0.36, 0.09),
  node("N", "glu", "Glutamate", 0.08, 0.09),
  
  # Phosphorus
  node("P", "esters", "Organic phosphate\nesters", 0.18, 0.85),
  node("P", "phytate", "Phytate", 0.67, 0.85),
  node("P", "pie", "Extracellular\northophosphate (Pi)", 0.59, 0.50),
  node("P", "pii", "Intracellular\nphosphate (Pi)", 1.13, 0.50),
  node("P", "poly", "Vacuolar\npolyphosphate", 0.60, 0.12),
  
  # Sulfur
  node("S", "esters", "Organic sulfate\nesters", 0.10, 0.85),
  node("S", "so4e", "Extracellular SO4(2-)", 0.45, 0.85),
  node("S", "so4i", "Intracellular SO4(2-)", 0.82, 0.85),
  node("S", "aps", "APS", 1.21, 0.85),
  node("S", "paps", "PAPS", 1.21, 0.51),
  node("S", "sulfite", "SO3(2-)", 0.87, 0.51),
  node("S", "sulfide", "Sulfide / H2S", 0.52, 0.51),
  node("S", "cys", "Cysteine", 0.18, 0.51),
  node("S", "ggc", "Gamma-glutamylcysteine", 0.25, 0.12),
  node("S", "gsh", "Glutathione", 0.02, 0.12),
  node("S", "hcy", "Homocysteine", 0.62, 0.21),
  node("S", "met", "Methionine", 1.00, 0.21),
  
  # Iron
  node("Fe", "precursor", "Siderophore\nprecursors", 0.12, 0.83),
  node("Fe", "siderophore", "Siderophore", 0.49, 0.83),
  node("Fe", "fe3", "Accessible Fe(III)", 0.86, 0.83),
  node("Fe", "fe2", "Fe(II)", 1.23, 0.83),
  node("Fe", "oxidized", "FET3-associated\noxidation", 1.23, 0.48),
  node("Fe", "chelate", "Extracellular\nFe(III)-siderophore", 0.30, 0.45),
  node("Fe", "iron", "Intracellular iron", 0.83, 0.12)
))

# Short aliases used in some preceding scripts.
alias_map <- c(
  precursor = "precursors",
  cys = "cysteine",
  hcy = "homocysteine",
  met = "methionine"
)

# ------------------------------------------------------------
# 4. REACTION LAYOUTS
#
# lx/ly = gene-label and evidence-strip positions.
# route = explicit angular routing where needed.
# ------------------------------------------------------------

edge <- function(
    e, from, to, id, lx, ly,
    route = "straight", oxygen = FALSE, both = FALSE
) {
  data.table(
    element = e, from = from, to = to, id = id,
    lx = lx, ly = ly,
    route = route,
    oxygen = oxygen,
    both = both
  )
}

plot_edges <- rbindlist(list(
  # Nitrogen
  edge("N", "no3_e", "nitrate_i", "nrta", 0.17, 0.77),
  edge("N", "no2_e", "nitrite", "nita", 0.80, 0.83),
  edge("N", "no2_e", "nitrite", "nrta", 0.48, 0.83, "nitrite_left"),
  edge("N", "nitrate_i", "nitrite", "nr", 0.48, 0.57),
  edge("N", "nitrite", "no", "nirk", 0.89, 0.73),
  edge("N", "no", "n2o", "pnor", 1.19, 0.73),
  edge("N", "nh4_e", "ammonium", "amt", 1.19, 0.39, "right"),
  edge("N", "nitrite", "ammonium", "nir", 0.83, 0.49),
  edge("N", "nitrile", "ammonium", "nit", 0.39, 0.45),
  edge("N", "ammonium", "gln", "gs", 0.43, 0.23),
  edge("N", "gln", "glu", "gogat", 0.16, 0.21),
  edge("N", "ammonium", "glu", "gdh", 0.87, 0.14, "bottom", both = TRUE),
  
  # Phosphorus
  edge("P", "esters", "pie", "acid", 0.31, 0.73),
  edge("P", "esters", "pie", "alk", 0.20, 0.43, "left"),
  edge("P", "phytate", "pie", "phy", 0.81, 0.70),
  edge("P", "pie", "pii", "pit", 1.05, 0.68),
  edge("P", "pii", "poly", "vtc", 1.06, 0.26),
  edge("P", "poly", "pii", "ppx", 0.38, 0.22, "poly_left"),
  edge("P", "poly", "pii", "ppn", 0.85, 0.40, "poly_upper"),
  
  # Sulfur
  edge("S", "esters", "so4e", "ary", 0.25, 0.96),
  edge("S", "so4e", "so4i", "sul", 0.63, 0.96),
  edge("S", "so4i", "aps", "met3", 1.06, 0.96),
  edge("S", "aps", "paps", "met14", 1.35, 0.68),
  edge("S", "paps", "sulfite", "met16", 1.03, 0.61),
  edge("S", "sulfite", "sulfide", "sir", 0.70, 0.61),
  edge("S", "sulfide", "cys", "cys", 0.34, 0.61),
  edge("S", "sulfide", "hcy", "met17", 0.74, 0.36),
  edge("S", "hcy", "met", "met6", 1.04, 0.11),
  edge("S", "cys", "ggc", "gsh1", 0.28, 0.34),
  edge("S", "ggc", "gsh", "gsh2", 0.02, 0.24),
  
  # Iron
  edge("Fe", "precursor", "siderophore", "sid", 0.30, 0.95, oxygen = TRUE),
  edge("Fe", "fe3", "fe2", "fre", 1.03, 0.95),
  edge("Fe", "fe2", "oxidized", "fet", 1.36, 0.66, oxygen = TRUE),
  edge("Fe", "oxidized", "iron", "ftr", 1.13, 0.27),
  edge("Fe", "chelate", "iron", "sit", 0.48, 0.28)
))

# Contextual siderophore chelation, without presence calls.
context_edges <- data.table(
  element = "Fe",
  from = "siderophore",
  to = "chelate",
  route = "straight"
)

# ------------------------------------------------------------
# 5. VALIDATE EVIDENCE COVERAGE
# ------------------------------------------------------------

needed <- unique(plot_edges[, .(element, id)])

missing_calls <- needed[
  !unique(calls[, .(element, id)]),
  on = .(element, id)
]

missing_labels <- needed[
  !reference,
  on = .(element, id)
]

if (nrow(missing_calls) || nrow(missing_labels)) {
  print(missing_calls)
  print(missing_labels)
  stop(
    "Existing evidence lacks a required function. ",
    "No missing calls were inferred."
  )
}

support <- calls[
  ,
  .(any_recovered = any(present == TRUE, na.rm = TRUE)),
  by = .(element, id)
]

plot_edges <- merge(
  plot_edges,
  support,
  by = c("element", "id"),
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------
# 6. BOX SIZES
# ------------------------------------------------------------

compound_font <- 4.0
gene_font <- 3.2

plot_nodes[, nlines := lengths(strsplit(label, "\n", fixed = TRUE))]

plot_nodes[, longest := vapply(
  strsplit(label, "\n", fixed = TRUE),
  function(z) max(nchar(z)),
  numeric(1)
)]

plot_nodes[, width := pmax(0.075, 0.0080 * longest + 0.028)]
plot_nodes[, height := 0.028 * nlines + 0.025]

# Prevent the lower sulfur pair from overlapping.
plot_nodes[
  element == "S" & node == "ggc",
  `:=`(x = 0.33, width = 0.25)
]

plot_nodes[
  element == "S" & node == "gsh",
  x := -0.03
]

plot_nodes[, `:=`(
  xmin = x - width / 2,
  xmax = x + width / 2,
  ymin = y - height / 2,
  ymax = y + height / 2
)]

# ------------------------------------------------------------
# 7. ANGULAR PATHS CLIPPED OUTSIDE BOXES
# ------------------------------------------------------------

make_path <- function(d) {
  
  src <- plot_nodes[element == d$element & node == d$from]
  dst <- plot_nodes[element == d$element & node == d$to]
  
  if (nrow(src) != 1L || nrow(dst) != 1L) {
    stop("Missing endpoint: ", d$from, " -> ", d$to)
  }
  
  route <- d$route
  
  vertices <- switch(
    route,
    right = data.table(
      x = c(src$x, 1.41, 1.41, dst$x),
      y = c(src$y, src$y, dst$y, dst$y)
    ),
    bottom = data.table(
      x = c(src$x, src$x, dst$x, dst$x),
      y = c(src$y, -0.015, -0.015, dst$y)
    ),
    nitrite_left = data.table(
      x = c(src$x, src$x - 0.13, src$x - 0.13, dst$x),
      y = c(src$y, src$y, dst$y + 0.09, dst$y + 0.09)
    ),
    left = data.table(
      x = c(src$x, src$x, dst$x),
      y = c(src$y, dst$y, dst$y)
    ),
    poly_left = data.table(
      x = c(src$x, src$x - 0.12, src$x - 0.12, dst$x),
      y = c(src$y, src$y, dst$y - 0.07, dst$y - 0.07)
    ),
    poly_upper = data.table(
      x = c(src$x, src$x, dst$x, dst$x),
      y = c(src$y, dst$y + 0.08, dst$y + 0.08, dst$y)
    ),
    data.table(
      x = c(src$x, dst$x),
      y = c(src$y, dst$y)
    )
  )
  
  # Ensure every route terminates at the destination center.
  if (
    tail(vertices$x, 1) != dst$x ||
    tail(vertices$y, 1) != dst$y
  ) {
    vertices <- rbind(
      vertices,
      data.table(x = dst$x, y = dst$y)
    )
  }
  
  path <- rbindlist(
    lapply(seq_len(nrow(vertices) - 1L), function(i) {
      data.table(
        x = seq(vertices$x[i], vertices$x[i + 1L], length.out = 200),
        y = seq(vertices$y[i], vertices$y[i + 1L], length.out = 200)
      )
    })
  )
  
  path <- path[c(TRUE, diff(x) != 0 | diff(y) != 0)]
  
  gap <- 0.008
  
  inside_src <- with(
    path,
    x >= src$xmin - gap & x <= src$xmax + gap &
      y >= src$ymin - gap & y <= src$ymax + gap
  )
  
  inside_dst <- with(
    path,
    x >= dst$xmin - gap & x <= dst$xmax + gap &
      y >= dst$ymin - gap & y <= dst$ymax + gap
  )
  
  starts <- which(!inside_src)
  if (!length(starts)) stop("No arrow space at ", d$from)
  
  start <- starts[1]
  ends <- which(inside_dst & seq_len(nrow(path)) > start)
  
  if (!length(ends) || ends[1] - 1L <= start) {
    stop("Overlapping endpoint boxes: ", d$from, " -> ", d$to)
  }
  
  path[start:(ends[1] - 1L)]
}

# ------------------------------------------------------------
# 8. NEARBY GENE LABELS AND COLORED BOXES
# ------------------------------------------------------------

wrap_text <- function(x, width = 31) {
  paste(strwrap(x, width = width), collapse = "\n")
}

label_data <- unique(
  plot_edges[, .(element, id, lx, ly)]
)

label_data <- merge(
  label_data,
  reference,
  by = c("element", "id"),
  all.x = TRUE
)

label_data[, text := mapply(
  function(e, id, broad, genes) {
    if (e == "N" && id == "gs") {
      wrap_text(paste0("(", genes, ")"))
    } else {
      paste(
        wrap_text(broad),
        wrap_text(paste0("(", genes, ")")),
        sep = "\n"
      )
    }
  },
  element, id, broad, genes,
  USE.NAMES = FALSE
)]

# NrtA/CrnA has two uptake arrows, each displaying the same calls.
key_cells <- merge(
  label_data[, .(element, id, lx, ly)],
  calls,
  by = c("element", "id"),
  allow.cartesian = TRUE
)

key_cells[, index := match(genome, genomes)]
key_cells[, xmin := lx - 0.075 + (index - 1L) * 0.030]
key_cells[, xmax := xmin + 0.030]
key_cells[, ymin := ly - 0.060]
key_cells[, ymax := ymin + 0.028]
key_cells[, xmid := (xmin + xmax) / 2]
key_cells[, abbreviation := unname(abbreviations[genome])]

key_cells[, fill := fcase(
  is.na(present), "#555555",
  present == TRUE, "#3F248C",
  default = "#FFFFFF"
)]

element_colors <- c(
  N = "#A95F46",
  P = "#357C4C",
  S = "#A87908",
  Fe = "#805680"
)

# ------------------------------------------------------------
# 9. DRAW PANELS
# ------------------------------------------------------------

make_panel <- function(e, title) {
  
  nd <- plot_nodes[element == e]
  ed <- plot_edges[element == e]
  ld <- label_data[element == e]
  kc <- key_cells[element == e]
  ce <- context_edges[element == e]
  
  p <- ggplot()
  
  for (i in seq_len(nrow(ce))) {
    p <- p + geom_path(
      data = as.data.frame(make_path(ce[i])),
      aes(x, y),
      color = "#666666",
      linewidth = 0.9,
      linetype = "longdash",
      lineend = "butt",
      linejoin = "mitre",
      arrow = grid::arrow(
        type = "closed",
        length = grid::unit(4, "mm"),
        angle = 20
      )
    )
  }
  
  for (i in seq_len(nrow(ed))) {
    d <- ed[i]
    
    p <- p + geom_path(
      data = as.data.frame(make_path(d)),
      aes(x, y),
      color = if (isTRUE(d$oxygen)) {
        "#B03045"
      } else {
        unname(element_colors[e])
      },
      linewidth = 1.7,
      linetype = if (isTRUE(d$any_recovered)) "solid" else "longdash",
      lineend = "butt",
      linejoin = "mitre",
      arrow = grid::arrow(
        type = "closed",
        ends = if (isTRUE(d$both)) "both" else "last",
        length = grid::unit(4.5, "mm"),
        angle = 20
      )
    )
  }
  
  p +
    geom_rect(
      data = as.data.frame(nd),
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "#F5D4C5",
      color = "#333333",
      linewidth = 0.6
    ) +
    geom_text(
      data = as.data.frame(nd),
      aes(x, y, label = label),
      size = compound_font,
      color = "black",
      lineheight = 1.0
    ) +
    geom_label(
      data = as.data.frame(ld),
      aes(lx, ly + 0.025, label = text),
      size = gene_font,
      color = "black",
      fill = "white",
      linewidth = 0,
      lineheight = 1.0,
      label.padding = grid::unit(0.06, "lines")
    ) +
    geom_rect(
      data = as.data.frame(kc),
      aes(
        xmin = xmin, xmax = xmax,
        ymin = ymin, ymax = ymax,
        fill = fill
      ),
      color = "#777777",
      linewidth = 0.4
    ) +
    geom_text(
      data = as.data.frame(kc),
      aes(xmid, ymax + 0.013, label = abbreviation),
      size = 2.5,
      fontface = "bold",
      color = "black"
    ) +
    scale_fill_identity() +
    coord_cartesian(
      xlim = c(-0.18, 1.53),
      ylim = c(-0.09, 1.08),
      clip = "off"
    ) +
    labs(title = title) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 25),
      plot.margin = margin(20, 35, 20, 35)
    )
}

panel_N <- make_panel("N", "A. Nitrogen")
panel_P <- make_panel("P", "B. Phosphorus")
panel_S <- make_panel("S", "C. Sulfur")
panel_Fe <- make_panel("Fe", "D. Iron")

# ------------------------------------------------------------
# 10. FIGURE CAPTION
# ------------------------------------------------------------

figure_caption <- paste(
  "Candidate fungal nutrient uptake and conversion pathways.",
  "Panels show nitrogen, phosphorus, sulfur, and iron substrates",
  "and transformations associated with screened fungal functions.",
  "Five-box order is Par, Exo, Sce, Pen, Fur:",
  "Paracremonium binnewijzendii, Exophiala mansonii,",
  "Scedosporium minutisporum, Penicillium brasilianum,",
  "and Furcasterigmium furcatum.",
  "Purple indicates candidate recovery, white no match recovered,",
  "and charcoal insufficient evidence.",
  "Solid arrows indicate at least one candidate recovered;",
  "dashed colored arrows indicate none recovered.",
  "Red marks oxygen-dependent reactions or routes.",
  "NitA-like annotations were recovered only in Exo;",
  "NrtA/CrnA-like annotations were recovered in Exo, Sce, Pen, and Fur.",
  "NitA and NrtA/CrnA are displayed separately:",
  "the latter is associated with candidate nitrate/nitrite transport.",
  "No named NrtB annotation was recovered.",
  "These transporter results reflect annotation-name searches,",
  "not experimentally validated orthology or substrate specificity.",
  "NirK and CYP55/P450nor evidence is retained from the existing",
  "reviewed candidate calls.",
  "Gray dashed connections indicate contextual chelation rather than",
  "a separately screened enzymatic conversion.",
  "Substrate occurrence and bioavailability were not established",
  "by this figure. Candidate recovery does not demonstrate",
  "complete pathways, physiological flux, or energy conservation."
)

# ------------------------------------------------------------
# 11. COMBINE AND EXPORT PDF ONLY
# ------------------------------------------------------------

combined_figure <- wrap_plots(
  panel_N, panel_P, panel_S, panel_Fe,
  ncol = 2
) +
  plot_annotation(
    title = "Fungal nutrient uptake and conversion",
    subtitle = "Raw compounds and screened fungal reactions",
    caption = paste(
      strwrap(figure_caption, width = 175),
      collapse = "\n"
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 31),
      plot.subtitle = element_text(size = 19),
      plot.caption = element_text(
        hjust = 0,
        size = 13,
        lineheight = 1.08
      )
    )
  )

pdf_directory <- file.path(
  output_directory,
  "UPDATED_NITRITE_TRANSPORT"
)

dir.create(
  pdf_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

pdf_file <- file.path(
  pdf_directory,
  "fungal_nutrients_UPDATED_NITRITE_TRANSPORT.pdf"
)

ggsave(
  filename = pdf_file,
  plot = combined_figure,
  device = grDevices::pdf,
  width = 30,
  height = 23,
  units = "in",
  bg = "white",
  useDingbats = FALSE
)

if (
  !file.exists(pdf_file) ||
  is.na(file.info(pdf_file)$size) ||
  file.info(pdf_file)$size == 0
) {
  stop("PDF export did not produce a nonempty file.")
}

cat(
  "\nPDF saved to:\n",
  normalizePath(pdf_file, mustWork = TRUE),
  "\n\nFIGURE CAPTION:\n",
  figure_caption,
  "\n",
  sep = ""
)