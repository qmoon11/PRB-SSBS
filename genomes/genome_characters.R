# ============================================================
# PANELS A-E — COMPLETE STANDALONE WORKFLOW
#
# A. Phylogeny and genome characteristics
# B. Nitrogen acquisition, recycling, and assimilation
# C. Phosphorus acquisition, storage, and recycling
# D. Sulfur acquisition, assimilation, and recycling
# E. Iron acquisition, scavenging, and storage
#
# Each panel is saved separately. Panels are not combined.
#
# Important:
# - Amino-acid and vitamin results are annotation-text screens.
# - P, S, and Fe calls are annotation-text screens.
# - Nitrogen includes targeted corrections described below.
# - Presence indicates genomic annotation support, not activity.
# ============================================================


# ============================================================
# 1. USER SETTINGS
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

annotation_file <- file.path(
  project_directory,
  "confidence_aware_fungal_process_analysis",
  "integrated_protein_confidence_evidence.tsv"
)

assembly_stats_file <- file.path(
  project_directory,
  "asm_stats.tsv"
)

functional_structure_file <- file.path(
  project_directory,
  "genome_functional_structure_summary.tsv"
)

tree_file <- file.path(
  project_directory,
  "All_isolates_pezizomycotina_genome.rooted.nwk"
)

output_directory <- file.path(
  project_directory,
  "separate_panels_A_to_E"
)

checkpoint_directory <- file.path(
  output_directory,
  "checkpoints"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  checkpoint_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. PACKAGES
# ============================================================

cran_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "readr",
  "stringr",
  "tibble",
  "ggplot2",
  "ape",
  "scales",
  "patchwork",
  "data.table",
  "svglite"
)

missing_cran_packages <- cran_packages[
  !vapply(
    cran_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_cran_packages) > 0) {
  install.packages(
    missing_cran_packages,
    repos = "https://cloud.r-project.org"
  )
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org"
  )
}

if (!requireNamespace("ggtree", quietly = TRUE)) {
  BiocManager::install(
    "ggtree",
    ask = FALSE,
    update = FALSE
  )
}

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)
library(ggplot2)
library(ape)
library(scales)
library(patchwork)
library(data.table)
library(svglite)
library(ggtree)

# Compatibility helper for some ggtree/ggplot2 combinations.
is.waive <- function(x) {
  inherits(x, "waiver")
}


# ============================================================
# 3. VALIDATE INPUTS
# ============================================================

required_files <- c(
  annotation_file,
  assembly_stats_file,
  functional_structure_file,
  tree_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "Required files were not found:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}


# ============================================================
# 4. ISOLATE KEY
# ============================================================

isolate_key <- tibble::tribble(
  ~isolate, ~genome, ~assembly_sample, ~genus, ~display_name,
  
  "UM1742", "Para", "Paracremonium",
  "Paracremonium", "Paracremonium sp. UM1742",
  
  "UM1755", "Exo", "Exophiala",
  "Exophiala", "Exophiala mansonii UM1755",
  
  "UM1744", "Sced", "Scedosporium_PT110",
  "Scedosporium", "Scedosporium sp. UM1744",
  
  "UM1743", "Pen", "Penicillium",
  "Penicillium", "Penicillium sp. UM1743",
  
  "UM1754", "Acr", "Acremonium",
  "Acremonium", "Acremonium sp. UM1754"
)

isolate_order <- isolate_key$isolate

genome_codes <- isolate_key$genome

genome_labels <- stats::setNames(
  isolate_key$genome,
  isolate_key$genome
)


# ============================================================
# 5. COLORS
# ============================================================

coal_color <- "#8C6D4F"
water_color <- "#5B8FA8"
microbe_color <- "#718A4A"

pool_color <- "#F6E8C3"
metabolite_color <- "#F5D4C5"
product_color <- "#D8C6E0"
storage_color <- "#C8D8C0"

nitrogen_color <- "#D9A38F"
phosphorus_color <- "#8FBF9A"
sulfur_color <- "#D9B85F"
iron_color <- "#B893B1"

oxygen_color <- "#B75D69"
context_color <- "#AFAFAF"
line_color <- "#4A4A4A"

presence_color <- "#3F248C"
absence_color <- "#FFFFFF"
unknown_color <- "#D9D9D9"
cell_border_color <- "#777777"

screen_status_colors <- c(
  "Complete screen" = "#556B2F",
  "Missing one" = "#9AA35C",
  "Incomplete" = "#B58A52",
  "Absent from screen" = "#E8DDC8"
)


# ============================================================
# 6. HELPERS
# ============================================================

safe_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


find_column <- function(
    table_names,
    exact_candidates,
    regex_candidates = character()
) {
  
  exact_matches <- exact_candidates[
    exact_candidates %in% table_names
  ]
  
  if (length(exact_matches) > 0) {
    return(exact_matches[[1]])
  }
  
  for (pattern_now in regex_candidates) {
    
    hits <- table_names[
      stringr::str_detect(
        table_names,
        stringr::regex(
          pattern_now,
          ignore_case = TRUE
        )
      )
    ]
    
    if (length(hits) > 0) {
      return(hits[[1]])
    }
  }
  
  NA_character_
}


extract_um_id <- function(x) {
  
  normalized <- stringr::str_to_upper(
    as.character(x)
  )
  
  normalized <- stringr::str_replace_all(
    normalized,
    "[._ -]+",
    ""
  )
  
  stringr::str_extract(
    normalized,
    "UM(?:1742|1755|1744|1743|1754)"
  )
}


map_sample_to_isolate <- function(x) {
  
  x <- as.character(x)
  
  um <- extract_um_id(x)
  
  if (
    !is.na(um) &&
    um %in% isolate_key$isolate
  ) {
    return(um)
  }
  
  genome_match <- isolate_key$isolate[
    isolate_key$genome == x
  ]
  
  if (length(genome_match) == 1) {
    return(genome_match)
  }
  
  assembly_match <- isolate_key$isolate[
    isolate_key$assembly_sample == x
  ]
  
  if (length(assembly_match) == 1) {
    return(assembly_match)
  }
  
  genus_match <- isolate_key$isolate[
    stringr::str_to_lower(
      isolate_key$genus
    ) ==
      stringr::str_to_lower(x)
  ]
  
  if (length(genus_match) == 1) {
    return(genus_match)
  }
  
  NA_character_
}


read_tree_safely <- function(path) {
  
  tree <- tryCatch(
    ape::read.tree(path),
    error = function(e) NULL
  )
  
  if (
    !is.null(tree) &&
    inherits(tree, "phylo") &&
    length(tree$tip.label) > 0
  ) {
    return(tree)
  }
  
  tree <- tryCatch(
    ape::read.nexus(path),
    error = function(e) NULL
  )
  
  if (
    !is.null(tree) &&
    inherits(tree, "phylo") &&
    length(tree$tip.label) > 0
  ) {
    return(tree)
  }
  
  stop(
    paste0(
      "Could not parse tree:\n",
      path
    )
  )
}


save_panel <- function(
    plot,
    stem,
    width,
    height
) {
  
  png_file <- file.path(
    output_directory,
    paste0(stem, ".png")
  )
  
  pdf_file <- file.path(
    output_directory,
    paste0(stem, ".pdf")
  )
  
  svg_file <- file.path(
    output_directory,
    paste0(stem, ".svg")
  )
  
  rds_file <- file.path(
    output_directory,
    paste0(stem, ".rds")
  )
  
  ggplot2::ggsave(
    png_file,
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  
  ggplot2::ggsave(
    pdf_file,
    plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::pdf,
    bg = "white"
  )
  
  ggplot2::ggsave(
    svg_file,
    plot,
    width = width,
    height = height,
    units = "in",
    device = svglite::svglite,
    bg = "white"
  )
  
  saveRDS(
    plot,
    rds_file
  )
  
  tibble::tibble(
    panel = stem,
    file = c(
      png_file,
      pdf_file,
      svg_file,
      rds_file
    ),
    exists = file.exists(
      c(
        png_file,
        pdf_file,
        svg_file,
        rds_file
      )
    ),
    size_bytes = file.info(
      c(
        png_file,
        pdf_file,
        svg_file,
        rds_file
      )
    )$size
  )
}


# ============================================================
# 7. LOAD RAW ANNOTATIONS
# ============================================================

message(Sys.time(), " — loading raw annotations")

annotation_raw <- data.table::fread(
  annotation_file,
  na.strings = c(
    "",
    "NA"
  ),
  showProgress = TRUE
)

required_annotation_columns <- c(
  "genome",
  "protein_id",
  "combined_text"
)

missing_annotation_columns <- setdiff(
  required_annotation_columns,
  names(annotation_raw)
)

if (length(missing_annotation_columns) > 0) {
  stop(
    paste0(
      "Annotation table is missing columns:\n",
      paste(
        missing_annotation_columns,
        collapse = "\n"
      )
    )
  )
}

if (!"CAZyme_families" %in% names(annotation_raw)) {
  annotation_raw[
    ,
    CAZyme_families := ""
  ]
}

annotation_raw <- annotation_raw[
  genome %in% genome_codes
]

annotation_raw[
  is.na(combined_text),
  combined_text := ""
]

annotation_raw[
  is.na(CAZyme_families),
  CAZyme_families := ""
]

annotation_raw[
  ,
  annotation_text :=
    tolower(
      combined_text
    )
]

annotation_raw[
  ,
  isolate :=
    isolate_key$isolate[
      match(
        genome,
        isolate_key$genome
      )
    ]
]


# ============================================================
# 8. TREE AND TREE ROWS
# ============================================================

message(Sys.time(), " — preparing cladogram")

full_tree <- read_tree_safely(
  tree_file
)

tip_mapping <- tibble::tibble(
  original_tip = full_tree$tip.label,
  isolate = purrr::map_chr(
    full_tree$tip.label,
    extract_um_id
  )
) %>%
  dplyr::filter(
    isolate %in% isolate_order
  )

tip_check <- tip_mapping %>%
  dplyr::count(
    isolate,
    name = "n"
  ) %>%
  tidyr::complete(
    isolate = isolate_order,
    fill = list(n = 0L)
  )

if (any(tip_check$n != 1L)) {
  stop(
    paste0(
      "Expected exactly one tree tip per isolate:\n",
      paste0(
        tip_check$isolate,
        " = ",
        tip_check$n,
        collapse = "\n"
      )
    )
  )
}

pruned_tree <- ape::keep.tip(
  full_tree,
  tip_mapping$original_tip
)

tip_lookup <- stats::setNames(
  tip_mapping$isolate,
  tip_mapping$original_tip
)

pruned_tree$tip.label <- unname(
  tip_lookup[
    pruned_tree$tip.label
  ]
)

pruned_tree <- ape::ladderize(
  pruned_tree,
  right = FALSE
)

tree_base <- ggtree::ggtree(
  pruned_tree,
  layout = "rectangular",
  branch.length = "none",
  linewidth = 0.72
)

tree_tip_rows <- tree_base$data %>%
  dplyr::filter(isTip) %>%
  dplyr::transmute(
    label,
    row_y = y
  )

y_limits <- c(
  0.5,
  length(pruned_tree$tip.label) + 0.5
)


# ============================================================
# 9. ASSEMBLY STATISTICS
# ============================================================

assembly_raw <- readr::read_tsv(
  assembly_stats_file,
  show_col_types = FALSE
)

assembly_sample_column <- find_column(
  names(assembly_raw),
  c(
    "SampleID",
    "sample",
    "Sample",
    "genome",
    "Genome"
  ),
  c(
    "sample",
    "genome",
    "isolate"
  )
)

genome_size_column <- find_column(
  names(assembly_raw),
  c(
    "TOTAL_LENGTH",
    "total_length",
    "Genome_Size",
    "genome_size"
  ),
  c(
    "total.*length",
    "genome.*size",
    "assembly.*length"
  )
)

if (
  is.na(assembly_sample_column) ||
  is.na(genome_size_column)
) {
  stop(
    "Could not identify assembly sample/genome-size columns."
  )
}

assembly_summary <- assembly_raw %>%
  dplyr::transmute(
    isolate = purrr::map_chr(
      as.character(
        .data[[assembly_sample_column]]
      ),
      map_sample_to_isolate
    ),
    genome_size_mb =
      safe_numeric(
        .data[[genome_size_column]]
      ) / 1e6
  ) %>%
  dplyr::filter(
    isolate %in% isolate_order
  )


# ============================================================
# 10. PROTEIN COUNTS
# ============================================================

functional_raw <- readr::read_tsv(
  functional_structure_file,
  show_col_types = FALSE
)

protein_sample_column <- find_column(
  names(functional_raw),
  c(
    "SampleID",
    "sample",
    "Sample",
    "genome",
    "Genome"
  ),
  c(
    "sample",
    "genome",
    "isolate"
  )
)

protein_count_column <- find_column(
  names(functional_raw),
  c(
    "protein_count",
    "Protein_Count",
    "predicted_proteins",
    "total_proteins",
    "n_proteins"
  ),
  c(
    "protein.*count",
    "count.*protein",
    "predicted.*protein",
    "total.*protein"
  )
)

if (
  is.na(protein_sample_column) ||
  is.na(protein_count_column)
) {
  stop(
    "Could not identify protein-count columns."
  )
}

protein_summary <- functional_raw %>%
  dplyr::transmute(
    isolate = purrr::map_chr(
      as.character(
        .data[[protein_sample_column]]
      ),
      map_sample_to_isolate
    ),
    protein_count =
      as.integer(
        .data[[protein_count_column]]
      )
  ) %>%
  dplyr::filter(
    isolate %in% isolate_order
  )


# ============================================================
# 11. BGC FILES
# ============================================================

message(Sys.time(), " — processing BGC files")

all_files <- list.files(
  project_directory,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)

all_files <- all_files[
  !stringr::str_starts(
    all_files,
    output_directory
  )
]

detect_isolate_from_path <- function(path) {
  
  text <- tolower(path)
  
  dplyr::case_when(
    stringr::str_detect(
      text,
      "um1742|paracremonium|(^|[/_.-])para([/_.-]|$)"
    ) ~ "UM1742",
    
    stringr::str_detect(
      text,
      "um1755|exophiala|(^|[/_.-])exo([/_.-]|$)"
    ) ~ "UM1755",
    
    stringr::str_detect(
      text,
      "um1744|scedosporium|pt110|(^|[/_.-])sced([/_.-]|$)"
    ) ~ "UM1744",
    
    stringr::str_detect(
      text,
      "um1743|penicillium|(^|[/_.-])pen([/_.-]|$)"
    ) ~ "UM1743",
    
    stringr::str_detect(
      text,
      "um1754|acremonium|(^|[/_.-])acr([/_.-]|$)"
    ) ~ "UM1754",
    
    TRUE ~ NA_character_
  )
}

bgc_inventory <- tibble::tibble(
  file = all_files,
  basename = basename(all_files),
  isolate = purrr::map_chr(
    all_files,
    detect_isolate_from_path
  )
) %>%
  dplyr::filter(
    isolate %in% isolate_order,
    stringr::str_detect(
      tolower(file),
      "antismash|fungismash"
    ),
    stringr::str_detect(
      tolower(basename),
      "region[0-9]+.*\\.(gbk|gbff|gb)$"
    )
  )

extract_bgc_text <- function(path) {
  
  lines <- tryCatch(
    readLines(
      path,
      warn = FALSE,
      n = 4000
    ),
    error = function(e) character()
  )
  
  useful <- lines[
    stringr::str_detect(
      lines,
      stringr::regex(
        "/product=|/category=|/candidate_cluster_kind=|/kind=",
        ignore_case = TRUE
      )
    )
  ]
  
  paste(
    c(
      useful,
      basename(path)
    ),
    collapse = " "
  )
}

classify_bgc <- function(text) {
  
  text <- tolower(text)
  
  dplyr::case_when(
    stringr::str_detect(
      text,
      "nrps.*pks|pks.*nrps"
    ) ~ "Hybrid",
    
    stringr::str_detect(
      text,
      "nrps|non-ribosomal peptide"
    ) ~ "NRPS",
    
    stringr::str_detect(
      text,
      "t1pks|type.?i.?pks|type.?1.?pks"
    ) ~ "T1PKS",
    
    stringr::str_detect(
      text,
      "t2pks|type.?ii.?pks|type.?2.?pks"
    ) ~ "T2PKS",
    
    stringr::str_detect(
      text,
      "t3pks|type.?iii.?pks|type.?3.?pks"
    ) ~ "T3PKS",
    
    stringr::str_detect(
      text,
      "terpene"
    ) ~ "Terpene",
    
    stringr::str_detect(
      text,
      "indole"
    ) ~ "Indole",
    
    stringr::str_detect(
      text,
      "ripp|ribosomally synthesized"
    ) ~ "RiPP",
    
    stringr::str_detect(
      text,
      "siderophore"
    ) ~ "Siderophore",
    
    TRUE ~ "Other"
  )
}

bgc_order <- c(
  "NRPS",
  "T1PKS",
  "T2PKS",
  "T3PKS",
  "Terpene",
  "Indole",
  "RiPP",
  "Siderophore",
  "Hybrid",
  "Other"
)

bgc_colors <- c(
  NRPS = "#8E63B0",
  T1PKS = "#D95F02",
  T2PKS = "#E6AB02",
  T3PKS = "#A6761D",
  Terpene = "#1B9E77",
  Indole = "#66A61E",
  RiPP = "#E7298A",
  Siderophore = "#7570B3",
  Hybrid = "#E41A1C",
  Other = "#999999"
)

if (nrow(bgc_inventory) > 0) {
  
  bgc_counts <- bgc_inventory %>%
    dplyr::mutate(
      product_text =
        purrr::map_chr(
          file,
          extract_bgc_text
        ),
      bgc_type =
        purrr::map_chr(
          product_text,
          classify_bgc
        )
    ) %>%
    dplyr::distinct(
      isolate,
      file,
      bgc_type
    ) %>%
    dplyr::count(
      isolate,
      bgc_type,
      name = "count"
    ) %>%
    tidyr::complete(
      isolate = isolate_order,
      bgc_type = bgc_order,
      fill = list(
        count = 0L
      )
    )
  
} else {
  
  warning(
    "No antiSMASH/fungiSMASH region files found."
  )
  
  bgc_counts <- tidyr::crossing(
    isolate = isolate_order,
    bgc_type = bgc_order
  ) %>%
    dplyr::mutate(
      count = NA_integer_
    )
}

bgc_counts <- bgc_counts %>%
  dplyr::mutate(
    bgc_type = factor(
      bgc_type,
      levels = bgc_order
    )
  )


# ============================================================
# 12. CAZYME COUNTS
# ============================================================

cazyme_order <- c(
  "GH",
  "GT",
  "PL",
  "CE",
  "AA",
  "CBM"
)

cazyme_colors <- c(
  GH = "#4E79A7",
  GT = "#F28E2B",
  PL = "#E15759",
  CE = "#76B7B2",
  AA = "#59A14F",
  CBM = "#B07AA1"
)

cazyme_counts <- as.data.frame(
  annotation_raw
) %>%
  dplyr::transmute(
    isolate,
    protein_id,
    family = CAZyme_families
  ) %>%
  tidyr::separate_rows(
    family,
    sep = "[;,]\\s*"
  ) %>%
  dplyr::mutate(
    family =
      stringr::str_trim(family),
    cazyme_class =
      stringr::str_extract(
        family,
        "^(GH|GT|PL|CE|AA|CBM)"
      )
  ) %>%
  dplyr::filter(
    family != "",
    !is.na(cazyme_class)
  ) %>%
  dplyr::distinct(
    isolate,
    protein_id,
    cazyme_class
  ) %>%
  dplyr::count(
    isolate,
    cazyme_class,
    name = "count"
  ) %>%
  tidyr::complete(
    isolate = isolate_order,
    cazyme_class = cazyme_order,
    fill = list(
      count = 0L
    )
  ) %>%
  dplyr::mutate(
    cazyme_class = factor(
      cazyme_class,
      levels = cazyme_order
    )
  )


# ============================================================
# 13. MEMORY-SAFE TEXT-SEARCH HELPER
# ============================================================

search_presence <- function(
    search_reference,
    text_table
) {
  
  result_rows <- vector(
    "list",
    nrow(search_reference) *
      length(genome_codes)
  )
  
  match_rows <- list()
  
  result_index <- 1L
  match_index <- 1L
  
  for (
    reference_index in
    seq_len(
      nrow(search_reference)
    )
  ) {
    
    function_now <-
      search_reference$function_id[
        reference_index
      ]
    
    terms_now <- strsplit(
      search_reference$terms[
        reference_index
      ],
      "\\|"
    )[[1]]
    
    terms_now <- trimws(
      tolower(
        terms_now
      )
    )
    
    terms_now <- terms_now[
      terms_now != ""
    ]
    
    message(
      Sys.time(),
      " — searching ",
      function_now
    )
    
    for (
      genome_now in
      genome_codes
    ) {
      
      genome_rows <- which(
        text_table$genome ==
          genome_now
      )
      
      text_now <-
        text_table$annotation_text[
          genome_rows
        ]
      
      hit <- rep(
        FALSE,
        length(text_now)
      )
      
      matched_term <- rep(
        NA_character_,
        length(text_now)
      )
      
      for (
        term_now in
        terms_now
      ) {
        
        term_hit <- grepl(
          pattern = term_now,
          x = text_now,
          fixed = TRUE,
          useBytes = TRUE
        )
        
        matched_term[
          term_hit &
            is.na(matched_term)
        ] <- term_now
        
        hit <- hit | term_hit
      }
      
      matching_rows <-
        genome_rows[
          hit
        ]
      
      proteins <- unique(
        text_table$protein_id[
          matching_rows
        ]
      )
      
      result_rows[
        result_index
      ] <- list(
        tibble::tibble(
          function_id =
            function_now,
          genome =
            genome_now,
          present =
            length(proteins) > 0L,
          matched_protein_count =
            length(proteins),
          searched =
            TRUE
        )
      )
      
      result_index <-
        result_index + 1L
      
      if (length(matching_rows) > 0L) {
        
        match_rows[
          match_index
        ] <- list(
          tibble::tibble(
            function_id =
              function_now,
            genome =
              genome_now,
            protein_id =
              text_table$protein_id[
                matching_rows
              ],
            matched_term =
              matched_term[
                hit
              ],
            annotation_text =
              text_table$annotation_text[
                matching_rows
              ]
          ) %>%
            dplyr::distinct()
        )
        
        match_index <-
          match_index + 1L
      }
    }
    
    invisible(
      gc(
        verbose = FALSE
      )
    )
  }
  
  list(
    occurrence =
      dplyr::bind_rows(
        result_rows
      ),
    matches =
      dplyr::bind_rows(
        match_rows
      )
  )
}


# ============================================================
# 14. PANEL-A AMINO-ACID/VITAMIN PATHWAY STEPS
#
# Fixed literal alternatives separated by |.
# ============================================================

panel_a_steps <- tibble::tribble(
  ~group, ~feature, ~short_label, ~step, ~terms,
  
  "Amino acid", "Alanine", "Ala", 1L,
  "alanine aminotransferase|alanine transaminase",
  
  "Amino acid", "Arginine", "Arg", 1L,
  "n-acetylglutamate synthase|amino-acid n-acetyltransferase",
  "Amino acid", "Arginine", "Arg", 2L,
  "n-acetylglutamate kinase",
  "Amino acid", "Arginine", "Arg", 3L,
  "n-acetylornithine aminotransferase",
  "Amino acid", "Arginine", "Arg", 4L,
  "ornithine acetyltransferase|acetylornithine deacetylase",
  "Amino acid", "Arginine", "Arg", 5L,
  "ornithine carbamoyltransferase",
  "Amino acid", "Arginine", "Arg", 6L,
  "argininosuccinate synthase",
  "Amino acid", "Arginine", "Arg", 7L,
  "argininosuccinate lyase",
  
  "Amino acid", "Asparagine", "Asn", 1L,
  "asparagine synthetase",
  
  "Amino acid", "Aspartate", "Asp", 1L,
  "aspartate aminotransferase|aspartate transaminase",
  
  "Amino acid", "Cysteine", "Cys", 1L,
  "serine o-acetyltransferase",
  "Amino acid", "Cysteine", "Cys", 2L,
  "cysteine synthase|o-acetylserine sulfhydrylase",
  "Amino acid", "Cysteine", "Cys", 3L,
  "cystathionine beta-synthase",
  "Amino acid", "Cysteine", "Cys", 4L,
  "cystathionine gamma-lyase",
  
  "Amino acid", "Glutamate", "Glu", 1L,
  "glutamate synthase|glutamate dehydrogenase",
  
  "Amino acid", "Glutamine", "Gln", 1L,
  "glutamine synthetase",
  
  "Amino acid", "Glycine", "Gly", 1L,
  "serine hydroxymethyltransferase|threonine aldolase",
  
  "Amino acid", "Histidine", "His", 1L,
  "atp phosphoribosyltransferase",
  "Amino acid", "Histidine", "His", 2L,
  "phosphoribosyl-atp pyrophosphatase|phosphoribosyl-amp cyclohydrolase",
  "Amino acid", "Histidine", "His", 3L,
  "phosphoribosylformimino-aicar isomerase",
  "Amino acid", "Histidine", "His", 4L,
  "imidazole glycerol phosphate synthase",
  "Amino acid", "Histidine", "His", 5L,
  "imidazoleglycerol-phosphate dehydratase",
  "Amino acid", "Histidine", "His", 6L,
  "histidinol-phosphate aminotransferase",
  "Amino acid", "Histidine", "His", 7L,
  "histidinol phosphatase",
  "Amino acid", "Histidine", "His", 8L,
  "histidinol dehydrogenase",
  
  "Amino acid", "Isoleucine", "Ile", 1L,
  "threonine deaminase|threonine dehydratase",
  "Amino acid", "Isoleucine", "Ile", 2L,
  "acetolactate synthase|acetohydroxyacid synthase",
  "Amino acid", "Isoleucine", "Ile", 3L,
  "ketol-acid reductoisomerase|ketol acid reductoisomerase",
  "Amino acid", "Isoleucine", "Ile", 4L,
  "dihydroxy-acid dehydratase|dihydroxy acid dehydratase",
  "Amino acid", "Isoleucine", "Ile", 5L,
  "branched-chain amino acid aminotransferase",
  
  "Amino acid", "Leucine", "Leu", 1L,
  "isopropylmalate synthase",
  "Amino acid", "Leucine", "Leu", 2L,
  "isopropylmalate isomerase|isopropylmalate dehydratase",
  "Amino acid", "Leucine", "Leu", 3L,
  "isopropylmalate dehydrogenase",
  "Amino acid", "Leucine", "Leu", 4L,
  "branched-chain amino acid aminotransferase",
  
  "Amino acid", "Lysine", "Lys", 1L,
  "homocitrate synthase",
  "Amino acid", "Lysine", "Lys", 2L,
  "homoaconitase|homoaconitate hydratase",
  "Amino acid", "Lysine", "Lys", 3L,
  "homocitrate dehydrogenase|homoisocitrate dehydrogenase",
  "Amino acid", "Lysine", "Lys", 4L,
  "aminoadipate aminotransferase",
  "Amino acid", "Lysine", "Lys", 5L,
  "aminoadipate reductase",
  "Amino acid", "Lysine", "Lys", 6L,
  "saccharopine reductase|saccharopine dehydrogenase",
  
  "Amino acid", "Methionine", "Met", 1L,
  "homoserine o-acetyltransferase|homoserine transacetylase",
  "Amino acid", "Methionine", "Met", 2L,
  "cystathionine gamma-synthase|homocysteine synthase",
  "Amino acid", "Methionine", "Met", 3L,
  "cystathionine beta-lyase",
  "Amino acid", "Methionine", "Met", 4L,
  "methionine synthase",
  
  "Amino acid", "Phenylalanine", "Phe", 1L,
  "chorismate mutase",
  "Amino acid", "Phenylalanine", "Phe", 2L,
  "prephenate dehydratase|arogenate dehydratase",
  "Amino acid", "Phenylalanine", "Phe", 3L,
  "phenylalanine aminotransferase|aromatic amino acid aminotransferase",
  
  "Amino acid", "Proline", "Pro", 1L,
  "glutamate 5-kinase|gamma-glutamyl kinase",
  "Amino acid", "Proline", "Pro", 2L,
  "glutamate-5-semialdehyde dehydrogenase|glutamyl phosphate reductase",
  "Amino acid", "Proline", "Pro", 3L,
  "pyrroline-5-carboxylate reductase",
  
  "Amino acid", "Serine", "Ser", 1L,
  "phosphoglycerate dehydrogenase",
  "Amino acid", "Serine", "Ser", 2L,
  "phosphoserine aminotransferase",
  "Amino acid", "Serine", "Ser", 3L,
  "phosphoserine phosphatase",
  
  "Amino acid", "Threonine", "Thr", 1L,
  "aspartate kinase",
  "Amino acid", "Threonine", "Thr", 2L,
  "aspartate-semialdehyde dehydrogenase|aspartate semialdehyde dehydrogenase",
  "Amino acid", "Threonine", "Thr", 3L,
  "homoserine dehydrogenase",
  "Amino acid", "Threonine", "Thr", 4L,
  "homoserine kinase",
  "Amino acid", "Threonine", "Thr", 5L,
  "threonine synthase",
  
  "Amino acid", "Tryptophan", "Trp", 1L,
  "anthranilate synthase",
  "Amino acid", "Tryptophan", "Trp", 2L,
  "anthranilate phosphoribosyltransferase",
  "Amino acid", "Tryptophan", "Trp", 3L,
  "phosphoribosylanthranilate isomerase",
  "Amino acid", "Tryptophan", "Trp", 4L,
  "indole-3-glycerol phosphate synthase|indole glycerol phosphate synthase",
  "Amino acid", "Tryptophan", "Trp", 5L,
  "tryptophan synthase",
  
  "Amino acid", "Tyrosine", "Tyr", 1L,
  "chorismate mutase",
  "Amino acid", "Tyrosine", "Tyr", 2L,
  "prephenate dehydrogenase|arogenate dehydrogenase",
  "Amino acid", "Tyrosine", "Tyr", 3L,
  "tyrosine aminotransferase|aromatic amino acid aminotransferase",
  
  "Amino acid", "Valine", "Val", 1L,
  "acetolactate synthase|acetohydroxyacid synthase",
  "Amino acid", "Valine", "Val", 2L,
  "ketol-acid reductoisomerase|ketol acid reductoisomerase",
  "Amino acid", "Valine", "Val", 3L,
  "dihydroxy-acid dehydratase|dihydroxy acid dehydratase",
  "Amino acid", "Valine", "Val", 4L,
  "branched-chain amino acid aminotransferase",
  
  "Vitamin", "Thiamine", "B1", 1L,
  "phosphomethylpyrimidine synthase|hydroxymethylpyrimidine phosphate synthase|thi5",
  "Vitamin", "Thiamine", "B1", 2L,
  "hydroxyethylthiazole kinase|thiamine biosynthesis protein thi4|thi4",
  "Vitamin", "Thiamine", "B1", 3L,
  "phosphomethylpyrimidine kinase|hmp phosphate kinase",
  "Vitamin", "Thiamine", "B1", 4L,
  "thiamine-phosphate pyrophosphorylase|thiamine phosphate synthase",
  "Vitamin", "Thiamine", "B1", 5L,
  "thiamine-phosphate phosphatase|thiamine monophosphate phosphatase",
  "Vitamin", "Thiamine", "B1", 6L,
  "thiamine pyrophosphokinase",
  
  "Vitamin", "Riboflavin", "B2", 1L,
  "gtp cyclohydrolase ii",
  "Vitamin", "Riboflavin", "B2", 2L,
  "3,4-dihydroxy-2-butanone-4-phosphate synthase|ribb",
  "Vitamin", "Riboflavin", "B2", 3L,
  "diaminohydroxyphosphoribosylaminopyrimidine deaminase",
  "Vitamin", "Riboflavin", "B2", 4L,
  "riboflavin biosynthesis reductase",
  "Vitamin", "Riboflavin", "B2", 5L,
  "lumazine synthase",
  "Vitamin", "Riboflavin", "B2", 6L,
  "riboflavin synthase",
  "Vitamin", "Riboflavin", "B2", 7L,
  "riboflavin kinase",
  "Vitamin", "Riboflavin", "B2", 8L,
  "fmn adenylyltransferase|fad synthetase",
  
  "Vitamin", "NAD de novo", "B3", 1L,
  "tryptophan 2,3-dioxygenase|indoleamine 2,3-dioxygenase",
  "Vitamin", "NAD de novo", "B3", 2L,
  "kynurenine formamidase|arylformamidase",
  "Vitamin", "NAD de novo", "B3", 3L,
  "kynurenine 3-monooxygenase",
  "Vitamin", "NAD de novo", "B3", 4L,
  "kynureninase",
  "Vitamin", "NAD de novo", "B3", 5L,
  "3-hydroxyanthranilate 3,4-dioxygenase",
  "Vitamin", "NAD de novo", "B3", 6L,
  "quinolinate phosphoribosyltransferase",
  "Vitamin", "NAD de novo", "B3", 7L,
  "nicotinate-nucleotide pyrophosphorylase|nicotinate mononucleotide adenylyltransferase",
  "Vitamin", "NAD de novo", "B3", 8L,
  "nad synthetase",
  
  "Vitamin", "NAD salvage", "B3-S", 1L,
  "nicotinamidase|nicotinamide deamidase",
  "Vitamin", "NAD salvage", "B3-S", 2L,
  "nicotinate phosphoribosyltransferase",
  "Vitamin", "NAD salvage", "B3-S", 3L,
  "nicotinamide phosphoribosyltransferase",
  "Vitamin", "NAD salvage", "B3-S", 4L,
  "nicotinamide mononucleotide adenylyltransferase|nicotinate mononucleotide adenylyltransferase",
  
  "Vitamin", "Pantothenate", "B5", 1L,
  "3-methyl-2-oxobutanoate hydroxymethyltransferase|ketopantoate hydroxymethyltransferase",
  "Vitamin", "Pantothenate", "B5", 2L,
  "ketopantoate reductase",
  "Vitamin", "Pantothenate", "B5", 3L,
  "aspartate 1-decarboxylase",
  "Vitamin", "Pantothenate", "B5", 4L,
  "pantothenate synthetase",
  
  "Vitamin", "Coenzyme A", "CoA", 1L,
  "pantothenate kinase",
  "Vitamin", "Coenzyme A", "CoA", 2L,
  "phosphopantothenoylcysteine synthetase",
  "Vitamin", "Coenzyme A", "CoA", 3L,
  "phosphopantothenoylcysteine decarboxylase",
  "Vitamin", "Coenzyme A", "CoA", 4L,
  "phosphopantetheine adenylyltransferase",
  "Vitamin", "Coenzyme A", "CoA", 5L,
  "dephospho-coa kinase",
  
  "Vitamin", "Pyridoxal phosphate", "B6", 1L,
  "pyridoxal biosynthesis protein pdx1|pyridoxal 5'-phosphate synthase subunit pdx1",
  "Vitamin", "Pyridoxal phosphate", "B6", 2L,
  "pyridoxal biosynthesis protein pdx2|glutaminase subunit pdx2",
  "Vitamin", "Pyridoxal phosphate", "B6", 3L,
  "pyridoxal kinase",
  
  "Vitamin", "Biotin", "B7", 1L,
  "8-amino-7-oxononanoate synthase",
  "Vitamin", "Biotin", "B7", 2L,
  "8-amino-7-oxononanoate aminotransferase|adenosylmethionine-8-amino-7-oxononanoate aminotransferase",
  "Vitamin", "Biotin", "B7", 3L,
  "dethiobiotin synthetase",
  "Vitamin", "Biotin", "B7", 4L,
  "biotin synthase",
  "Vitamin", "Biotin", "B7", 5L,
  "biotin protein ligase|holocarboxylase synthetase",
  
  "Vitamin", "Folate", "B9", 1L,
  "gtp cyclohydrolase i",
  "Vitamin", "Folate", "B9", 2L,
  "dihydroneopterin triphosphate epimerase",
  "Vitamin", "Folate", "B9", 3L,
  "dihydroneopterin aldolase",
  "Vitamin", "Folate", "B9", 4L,
  "6-pyruvoyltetrahydropterin synthase",
  "Vitamin", "Folate", "B9", 5L,
  "dihydropteroate synthase",
  "Vitamin", "Folate", "B9", 6L,
  "dihydrofolate synthetase|folylpolyglutamate synthase",
  "Vitamin", "Folate", "B9", 7L,
  "dihydrofolate reductase"
)

panel_a_search_reference <- panel_a_steps %>%
  dplyr::mutate(
    function_id = paste(
      group,
      feature,
      step,
      sep = "___"
    )
  ) %>%
  dplyr::select(
    function_id,
    terms
  )

panel_a_search <- search_presence(
  panel_a_search_reference,
  annotation_raw
)

panel_a_step_occurrence <-
  panel_a_search$occurrence

panel_a_step_summary <- panel_a_steps %>%
  dplyr::mutate(
    function_id = paste(
      group,
      feature,
      step,
      sep = "___"
    )
  ) %>%
  dplyr::left_join(
    panel_a_step_occurrence,
    by = "function_id"
  ) %>%
  dplyr::group_by(
    isolate,
    genome,
    group,
    feature,
    short_label
  ) %>%
  dplyr::summarise(
    steps_detected =
      sum(present),
    steps_required =
      dplyr::n(),
    steps_missing =
      steps_required -
      steps_detected,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    classification = dplyr::case_when(
      steps_missing == 0L ~
        "Complete screen",
      steps_missing == 1L ~
        "Missing one",
      steps_detected > 0L ~
        "Incomplete",
      TRUE ~
        "Absent from screen"
    )
  )


# ============================================================
# 15. DNA REPAIR AND AUTOPHAGY
# ============================================================

maintenance_reference <- tibble::tribble(
  ~function_id, ~terms,
  
  "DNA repair",
  paste0(
    "dna repair|",
    "dna damage response|",
    "nucleotide excision repair|",
    "base excision repair|",
    "mismatch repair|",
    "homologous recombination|",
    "non-homologous end joining|",
    "double-strand break repair|",
    "dna photolyase|",
    "dna glycosylase|",
    "excinuclease"
  ),
  
  "Autophagy",
  "autophagy|autophagosome"
)

maintenance_search <- search_presence(
  maintenance_reference,
  annotation_raw
)

maintenance_counts <-
  maintenance_search$occurrence %>%
  dplyr::select(
    genome,
    function_id,
    matched_protein_count
  ) %>%
  tidyr::complete(
    genome = genome_codes,
    function_id =
      maintenance_reference$function_id,
    fill = list(
      matched_protein_count = 0L
    )
  ) %>%
  dplyr::mutate(
    isolate =
      isolate_key$isolate[
        match(
          genome,
          isolate_key$genome
        )
      ]
  )


# ============================================================
# 16. BUILD PANEL A DATA
# ============================================================

panel_a_summary <- isolate_key %>%
  dplyr::select(
    isolate,
    genome,
    display_name
  ) %>%
  dplyr::left_join(
    assembly_summary,
    by = "isolate"
  ) %>%
  dplyr::left_join(
    protein_summary,
    by = "isolate"
  ) %>%
  dplyr::mutate(
    label = isolate
  ) %>%
  dplyr::left_join(
    tree_tip_rows,
    by = "label"
  )

bgc_plot_data <- bgc_counts %>%
  dplyr::left_join(
    tree_tip_rows,
    by = c(
      "isolate" = "label"
    )
  )

cazyme_plot_data <- cazyme_counts %>%
  dplyr::left_join(
    tree_tip_rows,
    by = c(
      "isolate" = "label"
    )
  )

amino_order <- panel_a_steps %>%
  dplyr::filter(
    group == "Amino acid"
  ) %>%
  dplyr::distinct(
    short_label
  ) %>%
  dplyr::pull(short_label)

vitamin_order <- panel_a_steps %>%
  dplyr::filter(
    group == "Vitamin"
  ) %>%
  dplyr::distinct(
    short_label
  ) %>%
  dplyr::pull(short_label)

amino_plot_data <- panel_a_step_summary %>%
  dplyr::filter(
    group == "Amino acid"
  ) %>%
  dplyr::mutate(
    short_label = factor(
      short_label,
      levels = amino_order
    )
  ) %>%
  dplyr::left_join(
    tree_tip_rows,
    by = c(
      "isolate" = "label"
    )
  )

vitamin_plot_data <- panel_a_step_summary %>%
  dplyr::filter(
    group == "Vitamin"
  ) %>%
  dplyr::mutate(
    short_label = factor(
      short_label,
      levels = vitamin_order
    )
  ) %>%
  dplyr::left_join(
    tree_tip_rows,
    by = c(
      "isolate" = "label"
    )
  )

maintenance_plot_data <- maintenance_counts %>%
  dplyr::mutate(
    function_id = factor(
      function_id,
      levels = c(
        "DNA repair",
        "Autophagy"
      )
    )
  ) %>%
  dplyr::left_join(
    tree_tip_rows,
    by = c(
      "isolate" = "label"
    )
  ) %>%
  dplyr::group_by(function_id) %>%
  dplyr::mutate(
    normalized_count =
      dplyr::if_else(
        max(
          matched_protein_count
        ) ==
          min(
            matched_protein_count
          ),
        0.65,
        scales::rescale(
          matched_protein_count
        )
      )
  ) %>%
  dplyr::ungroup()


# ============================================================
# 17. PANEL A PLOTS
# ============================================================

tip_labels <- isolate_key %>%
  dplyr::transmute(
    label = isolate,
    tree_label = paste0(
      genus,
      " ",
      isolate
    )
  )

tree_plot_A <- tree_base %<+%
  tip_labels +
  
  ggtree::geom_tippoint(
    size = 1.5,
    shape = 21,
    fill = "#4C6A92",
    color = "white",
    stroke = 0.25
  ) +
  
  ggtree::geom_tiplab(
    ggplot2::aes(
      label = tree_label
    ),
    size = 3.6,
    fontface = "italic",
    offset = 0.02
  ) +
  
  ggtree::theme_tree() +
  
  ggplot2::coord_cartesian(
    clip = "off"
  ) +
  
  ggplot2::labs(
    title = "Phylogeny"
  ) +
  
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = 14,
      hjust = 0.5
    ),
    plot.margin = ggplot2::margin(
      4,
      55,
      30,
      2
    )
  )

genome_size_mean <- mean(
  panel_a_summary$genome_size_mb,
  na.rm = TRUE
)

genome_size_plot_A <- ggplot2::ggplot(
  panel_a_summary,
  ggplot2::aes(
    x = genome_size_mb,
    y = row_y,
    size = genome_size_mb
  )
) +
  
  ggplot2::geom_vline(
    xintercept = genome_size_mean,
    linetype = "dashed",
    color = "grey35"
  ) +
  
  ggplot2::geom_point(
    shape = 21,
    fill = "#91A9BF",
    color = "#3F5366",
    stroke = 0.4
  ) +
  
  ggplot2::scale_size_area(
    max_size = 13,
    guide = "none"
  ) +
  
  ggplot2::scale_x_continuous(
    breaks =
      scales::breaks_pretty(
        n = 4
      )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title = "1. Genome size",
    x = "Assembly size (Mb)",
    y = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 13
  ) +
  
  ggplot2::theme(
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks.y =
      ggplot2::element_blank(),
    axis.line.y =
      ggplot2::element_blank(),
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

protein_plot_A <- ggplot2::ggplot(
  panel_a_summary,
  ggplot2::aes(
    x = protein_count,
    y = row_y
  )
) +
  
  ggplot2::geom_col(
    orientation = "y",
    width = 0.62,
    fill = "#5A7FA3"
  ) +
  
  ggplot2::scale_x_continuous(
    labels =
      scales::label_number(
        scale = 1 / 1000,
        suffix = "k"
      ),
    expand = c(
      0,
      0
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title = "Protein count",
    x = "Predicted proteins",
    y = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 13
  ) +
  
  ggplot2::theme(
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks.y =
      ggplot2::element_blank(),
    axis.line.y =
      ggplot2::element_blank(),
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

bgc_plot_A <- ggplot2::ggplot(
  bgc_plot_data,
  ggplot2::aes(
    x = count,
    y = row_y,
    fill = bgc_type
  )
) +
  
  ggplot2::geom_col(
    orientation = "y",
    width = 0.62
  ) +
  
  ggplot2::scale_fill_manual(
    values = bgc_colors,
    breaks = bgc_order,
    drop = FALSE,
    name = "BGC type"
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title = "2. BGCs",
    x = "Clusters",
    y = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 13
  ) +
  
  ggplot2::theme(
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks.y =
      ggplot2::element_blank(),
    axis.line.y =
      ggplot2::element_blank(),
    legend.position = "bottom",
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

cazyme_plot_A <- ggplot2::ggplot(
  cazyme_plot_data,
  ggplot2::aes(
    x = count,
    y = row_y,
    fill = cazyme_class
  )
) +
  
  ggplot2::geom_col(
    orientation = "y",
    width = 0.62
  ) +
  
  ggplot2::scale_fill_manual(
    values = cazyme_colors,
    breaks = cazyme_order,
    drop = FALSE,
    name = "CAZyme class"
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title = "CAZymes",
    x = "Proteins",
    y = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 13
  ) +
  
  ggplot2::theme(
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks.y =
      ggplot2::element_blank(),
    axis.line.y =
      ggplot2::element_blank(),
    legend.position = "bottom",
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

screen_label <- function(
    classification,
    detected,
    required
) {
  
  dplyr::case_when(
    classification ==
      "Complete screen" ~
      "\u2713",
    classification %in%
      c(
        "Missing one",
        "Incomplete"
      ) ~
      paste0(
        detected,
        "/",
        required
      ),
    TRUE ~
      "\u2013"
  )
}

amino_plot_A <- ggplot2::ggplot(
  amino_plot_data,
  ggplot2::aes(
    x = short_label,
    y = row_y,
    fill = classification
  )
) +
  
  ggplot2::geom_tile(
    width = 1,
    height = 0.62
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label =
        screen_label(
          classification,
          steps_detected,
          steps_required
        )
    ),
    size = 3.0,
    fontface = "bold"
  ) +
  
  ggplot2::scale_fill_manual(
    values = screen_status_colors,
    drop = FALSE,
    name = "Pathway screen"
  ) +
  
  ggplot2::scale_x_discrete(
    expand = c(
      0,
      0
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title =
      "3. Amino-acid biosynthesis screen"
  ) +
  
  ggplot2::theme_minimal(
    base_size = 13
  ) +
  
  ggplot2::theme(
    panel.grid =
      ggplot2::element_blank(),
    axis.title =
      ggplot2::element_blank(),
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks =
      ggplot2::element_blank(),
    axis.text.x =
      ggplot2::element_text(
        angle = 60,
        hjust = 1,
        face = "bold"
      ),
    legend.position =
      "bottom",
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

vitamin_plot_A <- ggplot2::ggplot(
  vitamin_plot_data,
  ggplot2::aes(
    x = short_label,
    y = row_y,
    fill = classification
  )
) +
  
  ggplot2::geom_tile(
    width = 1,
    height = 0.62
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label =
        screen_label(
          classification,
          steps_detected,
          steps_required
        )
    ),
    size = 3.0,
    fontface = "bold"
  ) +
  
  ggplot2::scale_fill_manual(
    values = screen_status_colors,
    drop = FALSE,
    name = "Pathway screen"
  ) +
  
  ggplot2::scale_x_discrete(
    expand = c(
      0,
      0
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title =
      "4. Vitamin/cofactor biosynthesis screen"
  ) +
  
  ggplot2::theme_minimal(
    base_size = 13
  ) +
  
  ggplot2::theme(
    panel.grid =
      ggplot2::element_blank(),
    axis.title =
      ggplot2::element_blank(),
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks =
      ggplot2::element_blank(),
    axis.text.x =
      ggplot2::element_text(
        angle = 60,
        hjust = 1,
        face = "bold"
      ),
    legend.position =
      "bottom",
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

maintenance_plot_A <- ggplot2::ggplot(
  maintenance_plot_data,
  ggplot2::aes(
    x = function_id,
    y = row_y,
    fill = normalized_count
  )
) +
  
  ggplot2::geom_tile(
    width = 1,
    height = 0.62
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label =
        matched_protein_count
    ),
    size = 3.4
  ) +
  
  ggplot2::scale_fill_gradient(
    low = "#F3E5F5",
    high = "#6A1B9A",
    name = "Relative count"
  ) +
  
  ggplot2::scale_x_discrete(
    expand = c(
      0,
      0
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = y_limits,
    breaks = NULL
  ) +
  
  ggplot2::labs(
    title =
      "5. DNA repair and autophagy"
  ) +
  
  ggplot2::theme_minimal(
    base_size = 13
  ) +
  
  ggplot2::theme(
    panel.grid =
      ggplot2::element_blank(),
    axis.title =
      ggplot2::element_blank(),
    axis.text.y =
      ggplot2::element_blank(),
    axis.ticks =
      ggplot2::element_blank(),
    axis.text.x =
      ggplot2::element_text(
        angle = 60,
        hjust = 1,
        face = "bold"
      ),
    legend.position =
      "bottom",
    plot.title =
      ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
  )

panel_A <- patchwork::wrap_plots(
  tree_plot_A,
  genome_size_plot_A,
  protein_plot_A,
  bgc_plot_A,
  cazyme_plot_A,
  amino_plot_A,
  patchwork::plot_spacer(),
  vitamin_plot_A,
  patchwork::plot_spacer(),
  maintenance_plot_A,
  nrow = 1,
  widths = c(
    1.1,
    1.0,
    1.0,
    1.1,
    1.3,
    3.1,
    0.08,
    1.45,
    0.08,
    0.85
  ),
  guides = "keep"
) +
  
  patchwork::plot_annotation(
    title =
      "A. Phylogenetic and genomic characteristics",
    caption = paste0(
      "The phylogeny is shown as a cladogram; branch lengths are not displayed. ",
      "Genome size is shown by circle position and area, and predicted protein ",
      "count by horizontal bars. Amino-acid and vitamin tracks are curated ",
      "annotation-text screens, not validated module-completeness tests."
    ),
    theme = ggplot2::theme(
      plot.title =
        ggplot2::element_text(
          face = "bold",
          size = 18
        ),
      plot.caption =
        ggplot2::element_text(
          size = 9,
          hjust = 0
        )
    )
  )

print(panel_A)

panel_A_status <- save_panel(
  panel_A,
  "Panel_A_phylogenomic_characteristics",
  width = 30,
  height = 7
)


# ============================================================
# 18. ELEMENTAL FUNCTION SEARCH
# ============================================================

element_search_reference <- tibble::tribble(
  ~function_id, ~terms,
  
  "nitrate_transport",
  "nitrate transporter|nitrate permease|nitrate/nitrite transporter|nitrate-nitrite transporter|nitrite transporter|crna",
  
  "nitrate_reductase",
  "nitrate reductase|niad|nar1",
  
  "nitrite_reductase",
  "assimilatory nitrite reductase|nad(p)h-dependent nitrite reductase|nadph-dependent nitrite reductase|nadh-dependent nitrite reductase|niia|nii1|ferredoxin-nitrite reductase",
  
  "ammonium_transport",
  "ammonium transporter|ammonium permease|methylammonium permease|ammonium transport protein|ammonium transceptor",
  
  "glutamine_synthetase",
  "glutamine synthetase|glutamate--ammonia ligase|glutamate ammonia ligase",
  
  "glutamate_synthase",
  "glutamate synthase|glutamine oxoglutarate aminotransferase|glutamine 2-oxoglutarate aminotransferase|gogat",
  
  "glutamate_dehydrogenase",
  "glutamate dehydrogenase|nadp-specific glutamate dehydrogenase|nad-specific glutamate dehydrogenase|nad-dependent glutamate dehydrogenase|nadp-dependent glutamate dehydrogenase",
  
  "nitrilase",
  "nitrilase",
  
  "urate_oxidase",
  "urate oxidase|uricase",
  
  "hiu_hydrolase",
  "5-hydroxyisourate hydrolase|hydroxyisourate hydrolase",
  
  "ohcu_decarboxylase",
  "ohcu decarboxylase|2-oxo-4-hydroxy-4-carboxy-5-ureidoimidazoline decarboxylase",
  
  "allantoinase",
  "allantoinase|allantoin amidohydrolase",
  
  "allantoicase",
  "allantoicase|allantoate amidinohydrolase",
  
  "ureidoglycolate_hydrolase",
  "ureidoglycolate hydrolase|ureidoglycolase",
  
  "urease",
  "urease",
  
  "urea_amidolyase",
  "urea amidolyase",
  
  "acid_phosphatase",
  "acid phosphatase",
  
  "alkaline_phosphatase",
  "alkaline phosphatase",
  
  "phytase",
  "phytase|myo-inositol hexakisphosphate phosphohydrolase",
  
  "phosphate_transporter",
  "phosphate transporter|phosphate permease|inorganic phosphate transporter|high-affinity phosphate transporter|high affinity phosphate transporter",
  
  "high_affinity_phosphate_transporter",
  "high-affinity phosphate transporter|high affinity phosphate transporter|pho84|pho89",
  
  "polyphosphate_synthesis",
  "polyphosphate polymerase|vacuolar transporter chaperone|vtc complex|vtc1|vtc2|vtc3|vtc4",
  
  "exopolyphosphatase",
  "exopolyphosphatase",
  
  "endopolyphosphatase",
  "endopolyphosphatase",
  
  "sulfate_transporter",
  "sulfate transporter|sulfate permease",
  
  "atp_sulfurylase",
  "atp sulfurylase|sulfate adenylyltransferase",
  
  "aps_kinase",
  "adenylylsulfate kinase|aps kinase",
  
  "paps_reductase",
  "phosphoadenosine phosphosulfate reductase|3'-phosphoadenosine-5'-phosphosulfate reductase|paps reductase",
  
  "assimilatory_sulfite_reductase",
  "assimilatory sulfite reductase|sulfite reductase",
  
  "cysteine_synthase",
  "cysteine synthase|o-acetylserine sulfhydrylase",
  
  "homocysteine_synthase",
  "homocysteine synthase",
  
  "methionine_synthase",
  "methionine synthase",
  
  "ferric_reductase",
  "ferric reductase|ferric-chelate reductase",
  
  "ferrous_iron_transporter",
  "ferrous iron transporter|ferrous iron permease|high-affinity iron permease|high affinity iron permease",
  
  "ferroxidase",
  "ferroxidase|multicopper oxidase",
  
  "siderophore_biosynthesis",
  "siderophore biosynthesis|siderophore synthetase|nonribosomal peptide synthetase siderophore|ornithine n5-oxygenase|ornithine n(5)-oxygenase",
  
  "siderophore_transporter",
  "siderophore transporter|siderophore-iron transporter|ferrichrome transporter|ferrioxamine transporter|siderophore iron transporter"
)

element_search <- search_presence(
  element_search_reference,
  annotation_raw
)

occurrence <- element_search$occurrence %>%
  dplyr::select(
    function_id,
    genome,
    present,
    matched_protein_count
  )


# ============================================================
# 19. VERIFIED NITROGEN OVERRIDES
# ============================================================

verified_overrides <- dplyr::bind_rows(
  
  tidyr::crossing(
    function_id =
      c(
        "ammonium_transport",
        "glutamine_synthetase",
        "glutamate_synthase",
        "glutamate_dehydrogenase"
      ),
    genome =
      genome_codes
  ) %>%
    dplyr::mutate(
      present = TRUE
    ),
  
  tibble::tibble(
    function_id =
      "nitrite_reductase",
    genome =
      genome_codes,
    present =
      genome_codes %in%
      c(
        "Exo",
        "Pen"
      )
  )
)

occurrence <- occurrence %>%
  dplyr::anti_join(
    verified_overrides %>%
      dplyr::select(
        function_id,
        genome
      ),
    by = c(
      "function_id",
      "genome"
    )
  ) %>%
  dplyr::bind_rows(
    verified_overrides %>%
      dplyr::mutate(
        matched_protein_count =
          NA_integer_
      )
  )


# ============================================================
# 20. FUNCTION LABELS FOR PANELS B-E
# ============================================================

function_labels <- tibble::tribble(
  ~function_id, ~function_name, ~gene_label,
  
  "nitrate_transport",
  "Nitrate/nitrite transport",
  "NRT / CRNA-family",
  
  "nitrate_reductase",
  "Nitrate reductase",
  "NIA / NAR1",
  
  "nitrite_reductase",
  "Assimilatory nitrite reductase",
  "NiiA / NII1",
  
  "ammonium_transport",
  "Ammonium transporter",
  "MEP1-3 / AMT-family",
  
  "glutamine_synthetase",
  "Glutamine synthetase",
  "GLN1 / GS",
  
  "glutamate_synthase",
  "Glutamate synthase",
  "GLT1 / GOGAT",
  
  "glutamate_dehydrogenase",
  "Glutamate dehydrogenase",
  "GDH-family",
  
  "nitrilase",
  "Nitrilase",
  "NIT-family",
  
  "urate_oxidase",
  "Urate oxidase",
  "UOX / UAZ",
  
  "allantoinase",
  "Allantoinase",
  "DAL1-family",
  
  "urea_amidolyase",
  "Urea amidolyase",
  "DUR1,2",
  
  "acid_phosphatase",
  "Acid phosphatase",
  "PHO5-family",
  
  "phytase",
  "Phytase",
  "PHY / HAP-family",
  
  "phosphate_transporter",
  "Phosphate transporter",
  "PHO84 / PHO89-family",
  
  "polyphosphate_synthesis",
  "Polyphosphate synthesis",
  "VTC1-4 complex",
  
  "exopolyphosphatase",
  "Polyphosphate mobilization",
  "PPX / PPN-family",
  
  "sulfate_transporter",
  "Sulfate transporter",
  "SUL1 / SUL2-family",
  
  "atp_sulfurylase",
  "ATP sulfurylase",
  "MET3",
  
  "aps_kinase",
  "APS kinase",
  "MET14",
  
  "paps_reductase",
  "PAPS reductase",
  "MET16",
  
  "assimilatory_sulfite_reductase",
  "Assimilatory sulfite reductase",
  "MET5 / MET10",
  
  "cysteine_synthase",
  "Cysteine synthase",
  "CYS-family",
  
  "homocysteine_synthase",
  "Homocysteine synthase",
  "MET17-family",
  
  "methionine_synthase",
  "Methionine synthase",
  "MET6",
  
  "ferric_reductase",
  "Ferric reductase",
  "FRE-family",
  
  "ferrous_iron_transporter",
  "High-affinity iron permease",
  "FTR1-family",
  
  "ferroxidase",
  "Multicopper ferroxidase",
  "FET3-family",
  
  "siderophore_biosynthesis",
  "Siderophore biosynthesis",
  "SID / NRPS-family",
  
  "siderophore_transporter",
  "Siderophore transporter",
  "SIT / ARN-family"
)


# ============================================================
# 21. PANEL B-E LAYOUTS
# ============================================================

node_layout <- tibble::tribble(
  ~panel, ~node_id, ~label, ~x, ~y, ~node_type,
  
  "N", "coal_n",
  "Coal / organic matter\nproteins, amino acids, nitriles",
  0.08, 0.88, "coal",
  
  "N", "water_n",
  "Minerals / formation water\nNH₄⁺ and NO₃⁻",
  0.50, 0.96, "water",
  
  "N", "microbe_n",
  "Microbial community / necromass\nproteins, purines, urea, NH₄⁺",
  0.92, 0.88, "microbe",
  
  "N", "no3e",
  "NO₃⁻\nextracellular",
  0.34, 0.78, "pool",
  
  "N", "no3i",
  "NO₃⁻\nintracellular",
  0.50, 0.78, "pool",
  
  "N", "no2",
  "NO₂⁻",
  0.66, 0.78, "pool",
  
  "N", "nh4",
  "NH₄⁺\nintracellular",
  0.66, 0.48, "pool",
  
  "N", "proteins_n",
  "Proteins /\npeptides",
  0.15, 0.63, "metabolite",
  
  "N", "amino_n",
  "Amino acids",
  0.15, 0.45, "metabolite",
  
  "N", "nitrile_n",
  "Nitriles",
  0.35, 0.45, "metabolite",
  
  "N", "purines",
  "Purines",
  0.88, 0.70, "metabolite",
  
  "N", "urate",
  "Urate",
  0.88, 0.56, "oxygen",
  
  "N", "allantoin",
  "Allantoin",
  0.88, 0.40, "metabolite",
  
  "N", "urea",
  "Urea",
  0.88, 0.25, "metabolite",
  
  "N", "glutamine",
  "Glutamine",
  0.55, 0.25, "product",
  
  "N", "glutamate",
  "Glutamate",
  0.55, 0.10, "product",
  
  "N", "biomass_n",
  "Amino acids /\nbiomass N",
  0.30, 0.10, "storage",
  
  "P", "coal_p",
  "Coal / organic matter\nphosphate esters, phytate, phospholipids",
  0.08, 0.88, "coal",
  
  "P", "water_p",
  "Minerals / formation water\nphosphate minerals and dissolved PO₄³⁻",
  0.50, 0.96, "water",
  
  "P", "microbe_p",
  "Microbial community / necromass\nDNA, RNA, phospholipids, polyphosphate",
  0.92, 0.88, "microbe",
  
  "P", "mineral_p",
  "Phosphate-bearing\nminerals",
  0.50, 0.76, "metabolite",
  
  "P", "organic_p",
  "Organic phosphate\nesters",
  0.18, 0.68, "metabolite",
  
  "P", "phytate",
  "Phytate",
  0.18, 0.48, "metabolite",
  
  "P", "nucleic_p",
  "DNA / RNA /\nnucleotides",
  0.84, 0.67, "metabolite",
  
  "P", "phospholipid_p",
  "Phospholipids",
  0.84, 0.47, "metabolite",
  
  "P", "po4e",
  "Extracellular\nPO₄³⁻",
  0.50, 0.54, "pool",
  
  "P", "po4i",
  "Intracellular\nphosphate",
  0.50, 0.32, "pool",
  
  "P", "polyp",
  "Vacuolar\npolyphosphate",
  0.72, 0.17, "storage",
  
  "P", "biomass_p",
  "ATP, nucleic acids,\nphospholipids, biomass P",
  0.28, 0.12, "product",
  
  "S", "coal_s",
  "Coal / organic matter\nsulfate esters and sulfur-rich proteins",
  0.08, 0.88, "coal",
  
  "S", "water_s",
  "Minerals / formation water\nSO₄²⁻ and sulfide",
  0.50, 0.96, "water",
  
  "S", "microbe_s",
  "Microbial community / necromass\nproteins, glutathione, H₂S",
  0.92, 0.88, "microbe",
  
  "S", "sulfate_ester",
  "Organic sulfate\nesters",
  0.16, 0.66, "metabolite",
  
  "S", "organic_s",
  "Cysteine / methionine /\nglutathione",
  0.16, 0.42, "metabolite",
  
  "S", "so4e",
  "SO₄²⁻\nextracellular",
  0.38, 0.73, "pool",
  
  "S", "so4i",
  "SO₄²⁻\nintracellular",
  0.52, 0.73, "pool",
  
  "S", "aps",
  "APS",
  0.66, 0.73, "pool",
  
  "S", "paps",
  "PAPS",
  0.80, 0.73, "pool",
  
  "S", "sulfite",
  "SO₃²⁻",
  0.80, 0.52, "pool",
  
  "S", "sulfide",
  "Sulfide /\nH₂S",
  0.66, 0.40, "pool",
  
  "S", "cysteine",
  "Cysteine",
  0.50, 0.30, "product",
  
  "S", "homocysteine",
  "Homocysteine",
  0.50, 0.15, "product",
  
  "S", "methionine",
  "Methionine /\nSAM",
  0.70, 0.08, "product",
  
  "S", "glutathione",
  "Glutathione\nredox and metal stress",
  0.28, 0.12, "storage",
  
  "Fe", "coal_fe",
  "Coal / organic matter\norganic Fe, heme, metalloproteins",
  0.08, 0.88, "coal",
  
  "Fe", "water_fe",
  "Minerals / formation water\nFe(III) minerals, Fe³⁺, Fe²⁺",
  0.50, 0.96, "water",
  
  "Fe", "microbe_fe",
  "Microbial community / necromass\nsiderophores, heme, metalloproteins",
  0.92, 0.88, "microbe",
  
  "Fe", "mineral_fe",
  "Fe-bearing\nminerals",
  0.35, 0.72, "metabolite",
  
  "Fe", "ferric",
  "Soluble / chelated\nFe³⁺",
  0.50, 0.72, "pool",
  
  "Fe", "ferrous",
  "Fe²⁺",
  0.65, 0.72, "pool",
  
  "Fe", "ferroxidized",
  "Fe³⁺ at ferroxidase-\npermease complex",
  0.80, 0.72, "oxygen",
  
  "Fe", "ornithine",
  "Ornithine",
  0.28, 0.47, "metabolite",
  
  "Fe", "siderophore",
  "Fungal\nsiderophore",
  0.45, 0.47, "oxygen",
  
  "Fe", "fe_siderophore",
  "Fe³⁺-\nsiderophore",
  0.62, 0.47, "metabolite",
  
  "Fe", "xeno",
  "Microbial Fe³⁺-\nsiderophore",
  0.80, 0.45, "metabolite",
  
  "Fe", "heme",
  "Heme /\norganic iron",
  0.18, 0.26, "metabolite",
  
  "Fe", "intracellular_fe",
  "Intracellular\niron",
  0.62, 0.22, "product",
  
  "Fe", "storage_fe",
  "Vacuolar / siderophore\nstorage",
  0.82, 0.14, "storage",
  
  "Fe", "cofactors_fe",
  "Fe-S clusters, heme,\niron enzymes",
  0.42, 0.08, "storage"
)

reaction_layout <- tibble::tribble(
  ~panel, ~from, ~to, ~function_id,
  ~evidence_x, ~evidence_y, ~arrow_type,
  
  "N", "no3e", "no3i",
  "nitrate_transport",
  0.42, 0.86, "supported",
  
  "N", "no3i", "no2",
  "nitrate_reductase",
  0.58, 0.86, "supported",
  
  "N", "no2", "nh4",
  "nitrite_reductase",
  0.76, 0.65, "supported",
  
  "N", "water_n", "nh4",
  "ammonium_transport",
  0.58, 0.58, "supported",
  
  "N", "nh4", "glutamine",
  "glutamine_synthetase",
  0.60, 0.37, "supported",
  
  "N", "glutamine", "glutamate",
  "glutamate_synthase",
  0.47, 0.18, "supported",
  
  "N", "nh4", "glutamate",
  "glutamate_dehydrogenase",
  0.72, 0.27, "supported",
  
  "N", "nitrile_n", "nh4",
  "nitrilase",
  0.44, 0.54, "supported",
  
  "N", "urate", "allantoin",
  "urate_oxidase",
  0.77, 0.55, "oxygen",
  
  "N", "allantoin", "urea",
  "allantoinase",
  0.78, 0.33, "supported",
  
  "N", "urea", "nh4",
  "urea_amidolyase",
  0.78, 0.18, "supported",
  
  "P", "organic_p", "po4e",
  "acid_phosphatase",
  0.30, 0.66, "supported",
  
  "P", "phytate", "po4e",
  "phytase",
  0.30, 0.45, "supported",
  
  "P", "po4e", "po4i",
  "phosphate_transporter",
  0.58, 0.43, "supported",
  
  "P", "po4i", "polyp",
  "polyphosphate_synthesis",
  0.65, 0.27, "supported",
  
  "P", "polyp", "po4i",
  "exopolyphosphatase",
  0.80, 0.28, "supported",
  
  "S", "so4e", "so4i",
  "sulfate_transporter",
  0.45, 0.82, "supported",
  
  "S", "so4i", "aps",
  "atp_sulfurylase",
  0.59, 0.82, "supported",
  
  "S", "aps", "paps",
  "aps_kinase",
  0.73, 0.82, "supported",
  
  "S", "paps", "sulfite",
  "paps_reductase",
  0.89, 0.63, "supported",
  
  "S", "sulfite", "sulfide",
  "assimilatory_sulfite_reductase",
  0.74, 0.48, "supported",
  
  "S", "sulfide", "cysteine",
  "cysteine_synthase",
  0.58, 0.37, "supported",
  
  "S", "cysteine", "homocysteine",
  "homocysteine_synthase",
  0.40, 0.22, "supported",
  
  "S", "homocysteine", "methionine",
  "methionine_synthase",
  0.60, 0.10, "supported",
  
  "Fe", "ferric", "ferrous",
  "ferric_reductase",
  0.57, 0.82, "supported",
  
  "Fe", "ferrous", "intracellular_fe",
  "ferrous_iron_transporter",
  0.69, 0.35, "supported",
  
  "Fe", "ferrous", "ferroxidized",
  "ferroxidase",
  0.73, 0.82, "oxygen",
  
  "Fe", "ornithine", "siderophore",
  "siderophore_biosynthesis",
  0.36, 0.57, "oxygen",
  
  "Fe", "fe_siderophore", "intracellular_fe",
  "siderophore_transporter",
  0.54, 0.36, "supported",
  
  "Fe", "xeno", "intracellular_fe",
  "siderophore_transporter",
  0.80, 0.33, "supported"
)

context_edges <- tibble::tribble(
  ~panel, ~from, ~to, ~label,
  
  "N", "coal_n", "proteins_n",
  "organic nitrogen",
  "N", "microbe_n", "proteins_n",
  "necromass",
  "N", "proteins_n", "amino_n",
  "proteases / peptidases",
  "N", "amino_n", "nh4",
  "deamination",
  "N", "coal_n", "nitrile_n",
  "nitrile compounds",
  "N", "microbe_n", "purines",
  "purines",
  "N", "purines", "urate",
  "purine degradation",
  "N", "microbe_n", "urea",
  "cross-fed urea",
  "N", "glutamate", "biomass_n",
  "amino-acid biosynthesis",
  
  "P", "water_p", "mineral_p",
  "",
  "P", "mineral_p", "po4e",
  "H⁺ / oxalate / citrate",
  "P", "water_p", "po4e",
  "dissolved phosphate",
  "P", "coal_p", "organic_p",
  "",
  "P", "coal_p", "phytate",
  "",
  "P", "coal_p", "phospholipid_p",
  "",
  "P", "microbe_p", "nucleic_p",
  "",
  "P", "microbe_p", "phospholipid_p",
  "",
  "P", "nucleic_p", "po4e",
  "nucleases / nucleotidases",
  "P", "phospholipid_p", "po4e",
  "phospholipases",
  "P", "po4i", "biomass_p",
  "biosynthesis",
  
  "S", "water_s", "so4e",
  "",
  "S", "water_s", "sulfide",
  "reduced formation water",
  "S", "coal_s", "sulfate_ester",
  "",
  "S", "sulfate_ester", "so4e",
  "arylsulfatase",
  "S", "coal_s", "organic_s",
  "",
  "S", "microbe_s", "organic_s",
  "necromass",
  "S", "microbe_s", "sulfide",
  "bacterial sulfate reduction",
  "S", "organic_s", "cysteine",
  "uptake / recycling",
  "S", "cysteine", "glutathione",
  "glutathione synthesis",
  
  "Fe", "water_fe", "mineral_fe",
  "",
  "Fe", "mineral_fe", "ferric",
  "H⁺ / oxalate / citrate",
  "Fe", "water_fe", "ferric",
  "dissolved Fe³⁺",
  "Fe", "water_fe", "ferrous",
  "reducing formation water",
  "Fe", "microbe_fe", "xeno",
  "xenosiderophore",
  "Fe", "coal_fe", "heme",
  "",
  "Fe", "microbe_fe", "heme",
  "",
  "Fe", "heme", "intracellular_fe",
  "heme uptake / degradation",
  "Fe", "siderophore", "fe_siderophore",
  "+ Fe³⁺",
  "Fe", "intracellular_fe", "storage_fe",
  "storage",
  "Fe", "intracellular_fe", "cofactors_fe",
  "cofactor biogenesis"
)


# ============================================================
# 22. JOIN EDGE COORDINATES
# ============================================================

node_coordinates <- node_layout %>%
  dplyr::select(
    panel,
    node_id,
    x,
    y
  )

reaction_plot_data <- reaction_layout %>%
  dplyr::left_join(
    node_coordinates %>%
      dplyr::rename(
        from = node_id,
        x_from = x,
        y_from = y
      ),
    by = c(
      "panel",
      "from"
    )
  ) %>%
  dplyr::left_join(
    node_coordinates %>%
      dplyr::rename(
        to = node_id,
        x_to = x,
        y_to = y
      ),
    by = c(
      "panel",
      "to"
    )
  )

context_plot_data <- context_edges %>%
  dplyr::left_join(
    node_coordinates %>%
      dplyr::rename(
        from = node_id,
        x_from = x,
        y_from = y
      ),
    by = c(
      "panel",
      "from"
    )
  ) %>%
  dplyr::left_join(
    node_coordinates %>%
      dplyr::rename(
        to = node_id,
        x_to = x,
        y_to = y
      ),
    by = c(
      "panel",
      "to"
    )
  )


# ============================================================
# 23. EVIDENCE CELLS
# ============================================================

evidence_rows <- reaction_layout %>%
  dplyr::distinct(
    panel,
    function_id,
    evidence_x,
    evidence_y
  ) %>%
  dplyr::left_join(
    function_labels,
    by = "function_id"
  )

cell_width <- 0.028
cell_height <- 0.036
strip_width <-
  cell_width *
  length(genome_codes)

evidence_cells <- tidyr::crossing(
  evidence_rows,
  genome = genome_codes
) %>%
  dplyr::left_join(
    occurrence %>%
      dplyr::select(
        function_id,
        genome,
        present
      ),
    by = c(
      "function_id",
      "genome"
    )
  ) %>%
  dplyr::mutate(
    genome_index =
      match(
        genome,
        genome_codes
      ),
    xmin =
      evidence_x -
      strip_width / 2 +
      (
        genome_index -
          1
      ) *
      cell_width,
    xmax =
      xmin +
      cell_width,
    ymin =
      evidence_y -
      cell_height / 2,
    ymax =
      evidence_y +
      cell_height / 2,
    fill_color =
      dplyr::case_when(
        is.na(present) ~
          unknown_color,
        present ~
          presence_color,
        TRUE ~
          absence_color
      )
  )


# ============================================================
# 24. PATHWAY PANEL FUNCTION
# ============================================================

node_fill_values <- c(
  coal = coal_color,
  water = water_color,
  microbe = microbe_color,
  pool = pool_color,
  metabolite = metabolite_color,
  product = product_color,
  storage = storage_color,
  oxygen = metabolite_color
)

make_element_panel <- function(
    panel_id,
    title,
    pathway_color
) {
  
  panel_nodes <- node_layout %>%
    dplyr::filter(
      panel == panel_id
    ) %>%
    dplyr::mutate(
      fill_color =
        unname(
          node_fill_values[
            node_type
          ]
        ),
      border_color =
        dplyr::if_else(
          node_type ==
            "oxygen",
          oxygen_color,
          line_color
        )
    )
  
  source_nodes <- panel_nodes %>%
    dplyr::filter(
      node_type %in%
        c(
          "coal",
          "water",
          "microbe"
        )
    )
  
  other_nodes <- panel_nodes %>%
    dplyr::filter(
      !node_type %in%
        c(
          "coal",
          "water",
          "microbe"
        )
    )
  
  reactions <- reaction_plot_data %>%
    dplyr::filter(
      panel == panel_id
    ) %>%
    dplyr::mutate(
      arrow_color =
        dplyr::if_else(
          arrow_type ==
            "oxygen",
          oxygen_color,
          pathway_color
        )
    )
  
  contexts <- context_plot_data %>%
    dplyr::filter(
      panel == panel_id
    )
  
  evidence <- evidence_rows %>%
    dplyr::filter(
      panel == panel_id
    )
  
  cells <- evidence_cells %>%
    dplyr::filter(
      panel == panel_id
    )
  
  genome_text <- tidyr::crossing(
    evidence %>%
      dplyr::select(
        panel,
        function_id,
        evidence_x,
        evidence_y
      ),
    genome = genome_codes
  ) %>%
    dplyr::mutate(
      genome_index =
        match(
          genome,
          genome_codes
        ),
      label_x =
        evidence_x -
        strip_width / 2 +
        (
          genome_index -
            0.5
        ) *
        cell_width
    )
  
  ggplot2::ggplot() +
    
    ggplot2::geom_segment(
      data = contexts,
      ggplot2::aes(
        x = x_from,
        y = y_from,
        xend = x_to,
        yend = y_to
      ),
      color = context_color,
      linewidth = 1.0,
      linetype = "dashed",
      arrow = grid::arrow(
        type = "closed",
        length =
          grid::unit(
            0.16,
            "cm"
          )
      ),
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_label(
      data = contexts %>%
        dplyr::filter(
          label != ""
        ),
      ggplot2::aes(
        x =
          (
            x_from +
              x_to
          ) / 2,
        y =
          (
            y_from +
              y_to
          ) / 2,
        label = label
      ),
      size = 3.0,
      color = "grey30",
      fill = "white",
      label.size = 0,
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_segment(
      data = reactions,
      ggplot2::aes(
        x = x_from,
        y = y_from,
        xend = x_to,
        yend = y_to,
        color = arrow_color
      ),
      linewidth = 4.0,
      arrow = grid::arrow(
        type = "closed",
        length =
          grid::unit(
            0.20,
            "cm"
          )
      ),
      inherit.aes = FALSE
    ) +
    
    ggplot2::scale_color_identity() +
    
    ggplot2::geom_label(
      data = source_nodes,
      ggplot2::aes(
        x = x,
        y = y,
        label = label,
        fill = fill_color,
        color = border_color
      ),
      size = 4.5,
      fontface = "bold",
      label.size = 0.75,
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_label(
      data = other_nodes,
      ggplot2::aes(
        x = x,
        y = y,
        label = label,
        fill = fill_color,
        color = border_color
      ),
      size = 4.2,
      label.size = 0.70,
      inherit.aes = FALSE
    ) +
    
    ggplot2::scale_fill_identity() +
    
    ggplot2::geom_text(
      data = evidence,
      ggplot2::aes(
        x =
          evidence_x -
          strip_width / 2 -
          0.012,
        y =
          evidence_y,
        label =
          paste0(
            function_name,
            "\n(",
            gene_label,
            ")"
          )
      ),
      hjust = 1,
      size = 3.2,
      fontface = "italic",
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_rect(
      data = cells,
      ggplot2::aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        fill = fill_color
      ),
      color = cell_border_color,
      linewidth = 0.45,
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_text(
      data = genome_text,
      ggplot2::aes(
        x = label_x,
        y =
          evidence_y +
          cell_height / 2 +
          0.010,
        label = genome
      ),
      angle = 60,
      hjust = 0,
      size = 1.7,
      fontface = "bold",
      inherit.aes = FALSE
    ) +
    
    ggplot2::geom_label(
      data = reactions %>%
        dplyr::filter(
          arrow_type ==
            "oxygen"
        ),
      ggplot2::aes(
        x =
          (
            x_from +
              x_to
          ) / 2,
        y =
          (
            y_from +
              y_to
          ) / 2 +
          0.040,
        label =
          "O₂-dependent"
      ),
      size = 3.0,
      color = oxygen_color,
      fill = "white",
      label.size = 0,
      fontface = "bold",
      inherit.aes = FALSE
    ) +
    
    ggplot2::coord_cartesian(
      xlim = c(
        -0.06,
        1.06
      ),
      ylim = c(
        -0.02,
        1.03
      ),
      clip = "off"
    ) +
    
    ggplot2::labs(
      title = title
    ) +
    
    ggplot2::theme_void(
      base_size = 14
    ) +
    
    ggplot2::theme(
      plot.title =
        ggplot2::element_text(
          face = "bold",
          size = 17,
          hjust = 0
        ),
      plot.margin =
        ggplot2::margin(
          35,
          35,
          35,
          145
        )
    )
}


# ============================================================
# 25. CREATE PANELS B-E
# ============================================================

panel_B <- make_element_panel(
  "N",
  "B. Nitrogen acquisition, recycling, and assimilation",
  nitrogen_color
)

panel_C <- make_element_panel(
  "P",
  "C. Phosphorus acquisition, storage, and recycling",
  phosphorus_color
)

panel_D <- make_element_panel(
  "S",
  "D. Sulfur acquisition, assimilation, and recycling",
  sulfur_color
)

panel_E <- make_element_panel(
  "Fe",
  "E. Iron acquisition, scavenging, and storage",
  iron_color
)

print(panel_B)
print(panel_C)
print(panel_D)
print(panel_E)


# ============================================================
# 26. SAVE PANELS B-E SEPARATELY
# ============================================================

panel_B_status <- save_panel(
  panel_B,
  "Panel_B_nitrogen",
  width = 16,
  height = 12
)

panel_C_status <- save_panel(
  panel_C,
  "Panel_C_phosphorus",
  width = 16,
  height = 12
)

panel_D_status <- save_panel(
  panel_D,
  "Panel_D_sulfur",
  width = 16,
  height = 12
)

panel_E_status <- save_panel(
  panel_E,
  "Panel_E_iron",
  width = 16,
  height = 12
)


# ============================================================
# 27. SAVE SUPPORTING TABLES
# ============================================================

readr::write_tsv(
  panel_a_step_summary,
  file.path(
    output_directory,
    "Panel_A_amino_vitamin_screen.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  occurrence,
  file.path(
    output_directory,
    "Panels_B_to_E_function_occurrence.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  element_search$matches,
  file.path(
    output_directory,
    "Panels_B_to_E_matched_annotations.tsv"
  ),
  na = "NA"
)

readr::write_tsv(
  evidence_cells,
  file.path(
    output_directory,
    "Panels_B_to_E_evidence_cells.tsv"
  ),
  na = "NA"
)


# ============================================================
# 28. FINAL STATUS
# ============================================================

all_output_status <- dplyr::bind_rows(
  panel_A_status,
  panel_B_status,
  panel_C_status,
  panel_D_status,
  panel_E_status
)

print(
  all_output_status,
  n = Inf
)

cat(
  "\nPanels A-E were saved separately in:\n",
  normalizePath(
    output_directory,
    mustWork = FALSE
  ),
  "\n",
  sep = ""
)

message(
  Sys.time(),
  " — separate Panels A-E workflow complete"
)



#########################

# RAW eggNOG -> UPDATED PANELS C, D, E
#
# C: Nitrogen
# D: Phosphorus
# E: Iron
#
# Original files are located through the existing input manifest.
# No old presence table or hardcoded nitrogen overrides are used.
#
# KO/EC/name matches identify candidates, not confirmed activity.
# ============================================================

# -------------------- 1. Packages ----------------------------

packages <- c("data.table", "ggplot2", "patchwork")

missing_packages <- packages[
  !vapply(packages, requireNamespace,
          quietly = TRUE, FUN.VALUE = logical(1))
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

# -------------------- 2. Paths -------------------------------

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

manifest_file <- file.path(
  project_directory,
  "integrated_functional_figures",
  "functional_annotation_input_manifest.tsv"
)

output_directory <- file.path(
  project_directory,
  "updated_C_D_E_FROM_RAW"
)

dir.create(output_directory, recursive = TRUE,
           showWarnings = FALSE)

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file)
}

genome_key <- data.table(
  genome = c("Para", "Exo", "Sced", "Pen", "Acr"),
  label = c(
    "Paracremonium\nUM1742",
    "Exophiala\nUM1755",
    "Scedosporium\nUM1744",
    "Penicillium\nUM1743",
    "Acremonium\nUM1754"
  )
)

genome_order <- genome_key$genome

manifest <- fread(manifest_file, colClasses = "character")

if (!all(c("genome", "eggNOG_file") %in% names(manifest))) {
  stop("Manifest must contain genome and eggNOG_file.")
}

manifest[
  tolower(genome) %in% c("sced", "scedo", "scedosporium"),
  genome := "Sced"
]

sources <- unique(
  manifest[
    genome %in% genome_order,
    .(genome, eggNOG_file)
  ]
)

if (!setequal(sources$genome, genome_order) ||
    anyDuplicated(sources$genome)) {
  stop("Expected one original eggNOG file per genome.")
}

if (any(!file.exists(sources$eggNOG_file))) {
  stop(
    "Missing original files:\n",
    paste(
      sources$eggNOG_file[!file.exists(sources$eggNOG_file)],
      collapse = "\n"
    )
  )
}

# -------------------- 3. Raw reader --------------------------

read_eggnog <- function(path) {
  
  lines <- readLines(path, n = 150, warn = FALSE)
  h <- which(grepl("^#?query\t", lines, ignore.case = TRUE))
  
  if (!length(h)) stop("No #query header: ", path)
  
  h <- h[1]
  
  headers <- trimws(sub(
    "^#", "",
    strsplit(lines[h], "\t", fixed = TRUE)[[1]]
  ))
  
  wanted <- c(
    "query", "Preferred_name", "Description", "description",
    "KEGG_ko", "EC", "PFAMs"
  )
  
  x <- fread(
    path,
    skip = h - 1,
    header = TRUE,
    sep = "\t",
    select = which(headers %in% wanted),
    colClasses = "character",
    fill = TRUE,
    na.strings = c("", "NA", "-")
  )
  
  names(x) <- trimws(sub("^#", "", names(x)))
  
  if (!"query" %in% names(x)) {
    stop("Protein ID column missing: ", path)
  }
  
  x[
    !is.na(query) & query != "" & !grepl("^#", query)
  ]
}

# -------------------- 4. Search reference --------------------
#
# Gene labels are illustrative fungal families.
# Names do not establish exact paralog identity.
# EC assignments remain candidates requiring sequence review.
#
# Empty KO/EC fields deliberately avoid uncertain code mappings.

reference <- fread(text = "
panel\tid\tfunction_label\tgene_label\tKO\tEC\tpattern
C\tnrt\tNitrate/nitrite transporter\tCrnA/Nrt family\t\t\tnitrate transporter|nitrate permease|nitrate/nitrite transporter|\\bcrna\\b|\\bnrta\\b|\\bnrtb\\b
C\tnr\tAssimilatory nitrate reductase\tniaD/NIA1 candidates\tK10534\t1.7.1.1;1.7.1.3\tassimilatory nitrate reductase|\\bniad\\b|\\bnia1\\b
C\tnir\tNAD(P)H nitrite reductase\tniiA/NII1 candidates\t\t1.7.1.4\tassimilatory nitrite reductase|nad.*dependent nitrite reductase|\\bniia\\b|\\bnii1\\b
C\tamt\tAmmonium transporter\tMep/Amt family\tK03320\t\tammonium transporter|ammonium permease|ammonium transceptor|\\bmep[123]\\b
C\tgs\tGlutamine synthetase\tGLN1 family\tK01915\t6.3.1.2\tglutamine synthetase|glutamate.ammonia ligase|\\bgln1\\b
C\tgogat\tGlutamate synthase\tGLT1/GOGAT\tK00264\t1.4.1.14\tglutamate synthase|\\bgogat\\b|\\bglt1\\b
C\tgdh\tGlutamate dehydrogenase\tGDH family\t\t1.4.1.2;1.4.1.3;1.4.1.4\tglutamate dehydrogenase|\\bgdh[123]\\b
C\tnitrilase\tNitrilase candidate\tFunctional annotation\tK01501\t3.5.5.1\tnitrilase
C\tuox\tUrate oxidase\tUricase candidate\tK00365\t1.7.3.3\turate oxidase|uricase
C\thiu\t5-Hydroxyisourate hydrolase\tHIU hydrolase candidate\tK07127\t3.5.2.17\thydroxyisourate hydrolase
C\tohcu\tOHCU decarboxylase\tOHCU decarboxylase candidate\t\t4.1.1.97\tohcu decarboxylase|ureidoimidazoline decarboxylase
C\tdal1\tAllantoinase\tDAL1 family\tK01466\t3.5.2.5\tallantoinase|allantoin amidohydrolase|\\bdal1\\b
C\tdal2\tAllantoicase\tDAL2 family\tK01477\t3.5.3.4\tallantoicase|allantoate amidinohydrolase|\\bdal2\\b
C\turease\tUrease candidate\tURE1 family\t\t3.5.1.5\t\\burease\\b|\\bure1\\b
C\tdur\tUrea amidolyase candidate\tDUR1,2 family\t\t\turea amidolyase|\\bdur1.?2\\b
D\tacid\tAcid-phosphatase candidates\tFunctional annotation\t\t3.1.3.2\tacid phosphatase
D\talkaline\tAlkaline-phosphatase candidates\tFunctional annotation\t\t3.1.3.1\talkaline phosphatase
D\tphytase\tPhytase candidates\tFunctional annotation\t\t3.1.3.8;3.1.3.26\tphytase|inositol hexakisphosphate phosphohydrolase
D\tpit\tInorganic-phosphate transporter\tPHO84/PHO89 candidates\t\t\tphosphate transporter|phosphate permease|\\bpho84\\b|\\bpho89\\b
D\tvtc\tVTC-associated polyphosphate synthesis\tCatalytic VTC4 candidate\t\t\tpolyphosphate polymerase|\\bvtc4\\b
D\tppx\tPolyphosphate hydrolysis\tPPX candidates\t\t3.6.1.11\texopolyphosphatase|\\bppx1\\b
D\tppn\tPolyphosphate cleavage\tPPN candidates\t\t3.6.1.10\tendopolyphosphatase|\\bppn[12]\\b
E\tfre\tFerric-reductase candidates\tFRE family\t\t1.16.1.7\tferric reductase|ferric.chelate reductase|\\bfre[1-8]\\b
E\tfet\tFerroxidase candidates\tFET3/FET5 family; O2-dependent\t\t1.16.3.1\tferroxidase|\\bfet[35]\\b
E\tftr\tHigh-affinity iron permease\tFTR1/FTR2 candidates\t\t\thigh.affinity iron permease|\\bftr[12]\\b
E\tsid\tSiderophore-biosynthesis candidates\tDoes not establish a complete BGC\t\t\tsiderophore biosynthesis|siderophore synthetase|ornithine.*oxygenase|\\bsida\\b
E\tsit\tSiderophore transporter candidates\tSIT/ARN family\t\t\tsiderophore transporter|siderophore.iron transporter|ferrichrome transporter|ferrioxamine transporter|\\bsit1\\b|\\barn[1-4]\\b
", sep = "\t", header = TRUE, fill = TRUE,
                   colClasses = "character", na.strings = "")

for (field in c("KO", "EC", "pattern", "gene_label")) {
  values <- getElement(reference, field)
  values[is.na(values)] <- ""
  set(reference, j = field, value = values)
}

reference[, display_order := seq_len(.N)]

# -------------------- 5. Matching helpers --------------------

split_codes <- function(x) {
  if (!nzchar(x)) return(character())
  trimws(strsplit(x, ";", fixed = TRUE)[[1]])
}

code_hit <- function(values, codes, ec = FALSE) {
  
  hit <- rep(FALSE, length(values))
  
  for (code in codes) {
    
    escaped <- if (ec) {
      paste(strsplit(code, ".", fixed = TRUE)[[1]],
            collapse = "\\.")
    } else {
      code
    }
    
    pattern <- if (ec) {
      paste0("(?<![0-9.])", escaped, "(?![0-9.])")
    } else {
      paste0("(?<![A-Za-z0-9])", escaped, "(?![A-Za-z0-9])")
    }
    
    hit <- hit | grepl(pattern, values, perl = TRUE)
  }
  
  hit
}

# -------------------- 6. Rescan all original files -----------

count_parts <- list()
match_parts <- list()
coverage_parts <- list()

for (i in seq_len(nrow(sources))) {
  
  g <- sources$genome[i]
  path <- sources$eggNOG_file[i]
  
  message("Reading original annotations: ", g)
  
  x <- read_eggnog(path)
  
  text_fields <- intersect(
    c("Preferred_name", "Description", "description"),
    names(x)
  )
  
  ko <- if ("KEGG_ko" %in% names(x)) x$KEGG_ko else rep("", nrow(x))
  ec <- if ("EC" %in% names(x)) x$EC else rep("", nrow(x))
  
  ko[is.na(ko)] <- ""
  ec[is.na(ec)] <- ""
  
  has_text <- any(vapply(
    text_fields,
    function(f) {
      v <- getElement(x, f)
      any(!is.na(v) & nzchar(v))
    },
    logical(1)
  ))
  
  coverage_parts <- append(coverage_parts, list(
    data.table(
      genome = g,
      proteins = uniqueN(x$query),
      proteins_with_KO = uniqueN(x$query[grepl("K[0-9]{5}", ko)]),
      searchable_text_fields = paste(text_fields, collapse = "; "),
      original_file = path
    )
  ))
  
  for (j in seq_len(nrow(reference))) {
    
    target <- reference[j]
    
    k_hit <- code_hit(ko, split_codes(target$KO))
    e_hit <- code_hit(ec, split_codes(target$EC), ec = TRUE)
    
    t_hit <- rep(FALSE, nrow(x))
    description <- rep("", nrow(x))
    
    for (f in text_fields) {
      
      values <- as.character(getElement(x, f))
      values[is.na(values)] <- ""
      
      f_hit <- grepl(
        target$pattern,
        values,
        ignore.case = TRUE,
        perl = TRUE
      )
      
      description[f_hit & !t_hit] <- values[f_hit & !t_hit]
      t_hit <- t_hit | f_hit
    }
    
    hit <- k_hit | e_hit | t_hit
    
    assessable <- has_text ||
      (nzchar(target$KO) && any(nzchar(ko))) ||
      (nzchar(target$EC) && any(nzchar(ec)))
    
    count_parts <- append(count_parts, list(
      data.table(
        genome = g,
        id = target$id,
        matching_proteins = if (assessable) uniqueN(x$query[hit]) else NA_integer_,
        KO_supported = uniqueN(x$query[k_hit]),
        EC_supported = uniqueN(x$query[e_hit]),
        text_supported = uniqueN(x$query[t_hit]),
        assessable = assessable
      )
    ))
    
    if (any(hit)) {
      match_parts <- append(match_parts, list(
        data.table(
          genome = g,
          id = target$id,
          protein_id = x$query[hit],
          KO = ko[hit],
          EC = ec[hit],
          annotation_name = description[hit],
          KO_hit = k_hit[hit],
          EC_hit = e_hit[hit],
          text_hit = t_hit[hit],
          original_file = path
        )
      ))
    }
  }
  
  rm(x)
  invisible(gc())
}

counts <- rbindlist(count_parts)

matches <- if (length(match_parts)) {
  unique(rbindlist(match_parts))
} else {
  data.table(genome = character(), id = character(),
             protein_id = character())
}

counts <- merge(counts, reference, by = "id", all.x = TRUE)
counts <- merge(counts, genome_key, by = "genome", all.x = TRUE)

counts[, status := fcase(
  is.na(matching_proteins), "Insufficient annotation evidence",
  matching_proteins > 0, "Candidate recovered",
  default = "No match recovered"
)]

counts[, evidence := paste0(
  fifelse(KO_supported > 0, "K", ""),
  fifelse(EC_supported > 0, "E", ""),
  fifelse(text_supported > 0, "T", "")
)]

counts[, cell_label := fifelse(
  is.na(matching_proteins), "NA",
  fifelse(matching_proteins > 0,
          paste0("n=", matching_proteins, "\n", evidence),
          "ND")
)]

fwrite(counts, file.path(output_directory, "C_D_E_candidate_counts.tsv"),
       sep = "\t", na = "NA")
fwrite(matches, file.path(output_directory, "C_D_E_matched_proteins.tsv"),
       sep = "\t", na = "NA")
fwrite(reference, file.path(output_directory, "C_D_E_search_reference.tsv"),
       sep = "\t")
fwrite(rbindlist(coverage_parts),
       file.path(output_directory, "original_annotation_coverage.tsv"),
       sep = "\t")

print(dcast(counts, panel + function_label ~ genome,
            value.var = "matching_proteins"))

# -------------------- 7. Connected pathway definitions -------
#
# Enzyme IDs connect schematic arrows to evidence-grid rows.
# Blank IDs indicate contextual or chemical connections.
# These charts are simplified; omitted substrates/cofactors
# are noted in edge labels where especially important.

nodes <- fread(text = "
panel\tnode\tlabel\tx\ty
C\tno3\tExtracellular nitrate\t0.08\t0.90
C\tno3i\tIntracellular nitrate\t0.30\t0.90
C\tno2\tNitrite\t0.53\t0.90
C\tnh4\tIntracellular ammonium\t0.76\t0.90
C\toutside\tEnvironmental ammonium\t0.76\t0.64
C\tgln\tGlutamine\t0.53\t0.64
C\tglu\tGlutamate\t0.30\t0.64
C\tnitrile\tNitriles\t0.96\t0.90
C\turate\tUrate\t0.08\t0.34
C\thiu\t5-Hydroxyisourate\t0.25\t0.34
C\tohcu\tOHCU\t0.43\t0.34
C\tallantoin\tAllantoin\t0.60\t0.34
C\tallantoate\tAllantoate\t0.78\t0.34
C\turea\tUrea + ureidoglycolate\t0.96\t0.34
D\tmineral\tMineral-bound phosphate\t0.08\t0.80
D\torganic\tOrganic phosphate esters\t0.08\t0.50
D\tphytate\tPhytate\t0.08\t0.20
D\tpie\tExtracellular inorganic phosphate (Pi)\t0.43\t0.50
D\tpii\tIntracellular inorganic phosphate (Pi)\t0.76\t0.50
D\tpoly\tVacuolar polyphosphate\t0.76\t0.18
E\tfe3\tExtracellular Fe(III)\t0.08\t0.80
E\tfe2\tFe(II)\t0.32\t0.80
E\tcoupled\tFET3-associated oxidation\t0.58\t0.80
E\tiron\tIntracellular iron\t0.85\t0.80
E\tprecursor\tSiderophore precursors\t0.08\t0.35
E\tsidero\tFungal siderophore: potential product\t0.32\t0.35
E\tcomplex\tFe(III)-siderophore\t0.58\t0.35
E\txeno\tExternally supplied Fe(III)-siderophore\t0.85\t0.15
", sep = "\t")

edges <- fread(text = "
panel\tfrom\tto\tid\tnote\ttype
C\tno3\tno3i\tnrt\t\tcandidate
C\tno3i\tno2\tnr\t\tcandidate
C\tno2\tnh4\tnir\t\tcandidate
C\toutside\tnh4\tamt\t\tcandidate
C\tnh4\tgln\tgs\t+ glutamate + ATP\tcandidate
C\tgln\tglu\tgogat\t+ 2-oxoglutarate\tcandidate
C\tnh4\tglu\tgdh\t+ 2-oxoglutarate; reversible\tcandidate
C\tnitrile\tnh4\tnitrilase\t+ carboxylic-acid product\tcandidate
C\turate\thiu\tuox\tO2-dependent\toxygen
C\thiu\tohcu\thiu\t\tcandidate
C\tohcu\tallantoin\tohcu\t\tcandidate
C\tallantoin\tallantoate\tdal1\t\tcandidate
C\tallantoate\turea\tdal2\t\tcandidate
D\tmineral\tpie\t\tAcidification / chelation\tcontext
D\torganic\tpie\tacid\tAlkaline phosphatase also screened\tcandidate
D\tphytate\tpie\tphytase\t\tcandidate
D\tpie\tpii\tpit\t\tcandidate
D\tpii\tpoly\tvtc\tSynthesis\tcandidate
D\tpoly\tpii\tppx\tPPN cleavage also screened\tcandidate
E\tfe3\tfe2\tfre\t\tcandidate
E\tfe2\tcoupled\tfet\tO2-dependent\toxygen
E\tcoupled\tiron\tftr\tHigh-affinity uptake\tcandidate
E\tprecursor\tsidero\tsid\tRoute contains O2-dependent steps\toxygen
E\tsidero\tcomplex\t\t+ Fe(III): chelation\tcontext
E\tcomplex\tiron\tsit\tUptake and subsequent iron release\tcandidate
E\txeno\tiron\tsit\tSame transporter candidate set\tcandidate
", sep = "\t", fill = TRUE, na.strings = "")

edges[is.na(id), id := ""]
edges[is.na(note), note := ""]

edges[, x := nodes$x[match(paste(panel, from),
                           paste(nodes$panel, nodes$node))]]
edges[, y := nodes$y[match(paste(panel, from),
                           paste(nodes$panel, nodes$node))]]
edges[, xend := nodes$x[match(paste(panel, to),
                              paste(nodes$panel, nodes$node))]]
edges[, yend := nodes$y[match(paste(panel, to),
                              paste(nodes$panel, nodes$node))]]

edges <- merge(
  edges,
  reference[, .(id, function_label)],
  by = "id",
  all.x = TRUE,
  sort = FALSE
)

edges[, edge_label := fifelse(
  id == "", note,
  paste0(
    id,
    fifelse(nzchar(note), paste0("\n", note), "")
  )
)]

# Label offsets and curved links reduce overlap.
edges[, label_x := (x + xend) / 2]
edges[, label_y := (y + yend) / 2 + 0.065]
edges[panel == "C" & id == "gdh", label_y := 0.74]
edges[panel == "D" & id == "ppx", label_x := 0.89]
edges[panel == "D" & id == "vtc", label_x := 0.64]

# -------------------- 8. Panel builder -----------------------

status_colors <- c(
  "Candidate recovered" = "#3F248C",
  "No match recovered" = "#FFFFFF",
  "Insufficient annotation evidence" = "#555555"
)

make_panel <- function(panel_id, title) {
  
  n <- as.data.frame(nodes[panel == panel_id])
  e <- as.data.frame(edges[panel == panel_id])
  d <- as.data.frame(counts[panel == panel_id])
  
  ordered_labels <- reference[
    panel == panel_id,
    paste0(id, ": ", function_label, "\n(", gene_label, ")")
  ]
  
  d$row_label <- paste0(
    d$id, ": ", d$function_label, "\n(", d$gene_label, ")"
  )
  
  d$row_label <- factor(d$row_label, levels = rev(ordered_labels))
  d$genome <- factor(d$genome, levels = genome_order)
  d$text_color <- ifelse(
    d$status == "No match recovered", "#222222", "white"
  )
  
  schematic <- ggplot() +
    geom_curve(
      data = e,
      aes(x = x, y = y, xend = xend, yend = yend,
          color = type, linetype = type),
      curvature = 0.12,
      linewidth = 0.7,
      arrow = grid::arrow(type = "closed",
                          length = grid::unit(2, "mm"))
    ) +
    geom_label(
      data = e,
      aes(x = label_x, y = label_y, label = edge_label),
      size = 2.7, fill = "white", linewidth = 0
    ) +
    geom_label(
      data = n,
      aes(x = x, y = y, label = label),
      size = 3.3, fill = "#F3EBDD", linewidth = 0.3
    ) +
    scale_color_manual(
      values = c(candidate = "#718A4A",
                 context = "#999999",
                 oxygen = "#B75D69")
    ) +
    scale_linetype_manual(
      values = c(candidate = "solid",
                 context = "dashed",
                 oxygen = "solid")
    ) +
    coord_cartesian(xlim = c(0, 1.04),
                    ylim = c(0.04, 1.06), clip = "off") +
    theme_void() +
    theme(legend.position = "none",
          plot.margin = margin(12, 25, 12, 20))
  
  evidence_grid <- ggplot(
    d, aes(x = genome, y = row_label, fill = status)
  ) +
    geom_tile(width = 0.96, height = 0.98,
              color = "#CCCCCC", linewidth = 0.25) +
    geom_text(aes(label = cell_label, color = text_color),
              size = 3.2, lineheight = 0.9) +
    scale_color_identity() +
    scale_fill_manual(values = status_colors, drop = FALSE) +
    scale_x_discrete(position = "top", drop = FALSE,
                     expand = expansion(add = 0.5)) +
    labs(x = NULL, y = NULL, fill = "Annotation evidence") +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(color = "black", size = 9),
      legend.position = "bottom"
    )
  
  wrap_plots(
    schematic, evidence_grid,
    ncol = 1,
    heights = c(3, max(3, nrow(d) / 5 * 0.38))
  ) +
    plot_annotation(
      title = title,
      subtitle = "Original eggNOG rescanning; arrow IDs match evidence-grid rows",
      caption = paste(
        strwrap(paste(
          "n = distinct candidate proteins; K = KO, E = EC, T = text support.",
          "Evidence letters apply to the candidate set, not necessarily every protein.",
          "ND means no annotation match recovered; NA means insufficient evidence.",
          "Solid arrows show screened reaction candidates, not measured flux.",
          "Red identifies an oxygen-dependent reaction or route; dashed arrows show context.",
          "Family labels do not establish exact paralog identity.",
          "The diagrams omit some substrates and downstream reactions.",
          "Gene recovery does not establish substrate use, complete pathways,",
          "siderophore production, or respiratory iron reduction."
        ), width = 140),
        collapse = "\n"
      ),
      theme = theme(
        plot.title = element_text(face = "bold", size = 18),
        plot.caption = element_text(hjust = 0, size = 8.5)
      )
    )
}

# -------------------- 9. Generate separate panels ------------

panel_C <- make_panel(
  "C", "C. Nitrogen acquisition, assimilation and recycling"
)

panel_D <- make_panel(
  "D", "D. Phosphorus acquisition and polyphosphate turnover"
)

panel_E <- make_panel(
  "E", "E. Iron acquisition and siderophore-associated candidates"
)

print(panel_C)
print(panel_D)
print(panel_E)

# -------------------- 10. Export -----------------------------

plots <- list(C = panel_C, D = panel_D, E = panel_E)

for (letter in names(plots)) {
  
  p <- getElement(plots, letter)
  
  height <- if (letter == "C") 14 else 10
  
  ggsave(
    file.path(output_directory, paste0("Panel_", letter, "_RAW.pdf")),
    p, width = 16, height = height,
    device = grDevices::pdf, bg = "white"
  )
  
  ggsave(
    file.path(output_directory, paste0("Panel_", letter, "_RAW.png")),
    p, width = 16, height = height,
    dpi = 200, bg = "white"
  )
  
  saveRDS(
    p,
    file.path(output_directory, paste0("Panel_", letter, "_RAW.rds"))
  )
}

cat("\nPanels and audit tables saved in:\n",
    normalizePath(output_directory), "\n")




# ============================================================
# EXPORT GENE-NAME AND PROTEIN EVIDENCE TSV FILES
#
# Required objects:
#   counts
#   matches
#   reference
#   output_directory
# ============================================================

library(data.table)

evidence_genome_order <- c(
  "Para", "Pen", "Sced", "Acr", "Exo"
)


# ============================================================
# 1. STANDARDIZE MATCHED-PROTEIN EVIDENCE
# ============================================================

gene_evidence <- copy(as.data.table(matches))

required_match_columns <- c(
  "genome", "id", "protein_id"
)

if (!all(required_match_columns %in% names(gene_evidence))) {
  stop(
    "matches lacks: ",
    paste(
      setdiff(required_match_columns, names(gene_evidence)),
      collapse = ", "
    )
  )
}

# Preserve empty tables if no targets were recovered.
for (field in c(
  "KO", "EC", "annotation_name", "original_file"
)) {
  if (!field %in% names(gene_evidence)) {
    gene_evidence[, (field) := rep("", .N)]
  }
}

for (field in c("KO_hit", "EC_hit", "text_hit")) {
  if (!field %in% names(gene_evidence)) {
    gene_evidence[, (field) := rep(FALSE, .N)]
  }
}

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(gsub("[\t\r\n]+", " ", x))
}

for (field in c(
  "genome", "id", "protein_id",
  "KO", "EC", "annotation_name", "original_file"
)) {
  set(
    gene_evidence,
    j = field,
    value = clean_text(getElement(gene_evidence, field))
  )
}

gene_evidence <- merge(
  gene_evidence,
  unique(
    reference[
      ,
      .(
        panel,
        id,
        function_label,
        gene_label,
        display_order
      )
    ]
  ),
  by = "id",
  all.x = TRUE
)

gene_evidence[, recovered_annotation_name := fifelse(
  nzchar(annotation_name),
  annotation_name,
  "Not recorded; candidate supported by KO/EC"
)]

gene_evidence[, evidence_source := paste0(
  fifelse(KO_hit == TRUE, "K", ""),
  fifelse(EC_hit == TRUE, "E", ""),
  fifelse(text_hit == TRUE, "T", "")
)]

gene_evidence[, genome_order := match(
  genome,
  evidence_genome_order
)]

setorder(
  gene_evidence,
  display_order,
  genome_order,
  protein_id
)


# ============================================================
# 2. EXPORT ONE ROW PER MATCHED PROTEIN
# ============================================================

protein_evidence_file <- file.path(
  output_directory,
  "C_D_E_gene_names_and_protein_evidence.tsv"
)

fwrite(
  gene_evidence[
    ,
    .(
      panel,
      function_id = id,
      function_name = function_label,
      
      # Illustrative target family, not a resolved ortholog name.
      target_gene_family = gene_label,
      
      genome,
      protein_id,
      
      # Actual text recovered from the original annotation.
      recovered_annotation_name,
      
      assigned_KO = KO,
      assigned_EC = EC,
      
      KO_match = KO_hit,
      EC_match = EC_hit,
      annotation_text_match = text_hit,
      evidence_source,
      original_file
    )
  ],
  protein_evidence_file,
  sep = "\t",
  quote = TRUE,
  na = "NA"
)


# ============================================================
# 3. BUILD EVIDENCE CELLS FOR EACH FUNCTION AND ISOLATE
# ============================================================

protein_lists <- gene_evidence[
  ,
  .(
    audit_protein_count = uniqueN(protein_id),
    
    protein_details = paste(
      unique(
        paste0(
          protein_id,
          " | annotation: ",
          recovered_annotation_name,
          fifelse(
            nzchar(KO),
            paste0(" | KO: ", KO),
            ""
          ),
          fifelse(
            nzchar(EC),
            paste0(" | EC: ", EC),
            ""
          ),
          " | evidence: ",
          evidence_source
        )
      ),
      collapse = "\n"
    )
  ),
  by = .(genome, id)
]

cell_evidence <- merge(
  counts[
    ,
    .(
      panel,
      id,
      function_label,
      gene_label,
      display_order,
      genome,
      matching_proteins,
      status
    )
  ],
  protein_lists,
  by = c("genome", "id"),
  all.x = TRUE
)

cell_evidence[
  is.na(audit_protein_count),
  audit_protein_count := 0L
]

# Verify that the listed proteins reproduce plotted counts.
discrepancies <- cell_evidence[
  !is.na(matching_proteins) &
    matching_proteins != audit_protein_count
]

if (nrow(discrepancies) > 0) {
  print(discrepancies)
  stop(
    "Protein evidence does not reproduce the plotted counts. ",
    "Ensure counts and matches came from the same search."
  )
}

cell_evidence[, evidence_cell := fcase(
  is.na(matching_proteins),
  "NA — insufficient annotation evidence",
  
  matching_proteins == 0,
  "n=0 — no match recovered in screen",
  
  default = paste0(
    "n=", matching_proteins,
    "\n", protein_details
  )
)]


# ============================================================
# 4. EXPORT LONG CELL-LEVEL EVIDENCE TABLE
# ============================================================

cell_evidence_file <- file.path(
  output_directory,
  "C_D_E_function_evidence_long.tsv"
)

fwrite(
  cell_evidence,
  cell_evidence_file,
  sep = "\t",
  quote = TRUE,
  na = "NA"
)


# ============================================================
# 5. EXPORT EXCEL MATRIX: ONE COLUMN PER ISOLATE
# ============================================================

wide_evidence <- dcast(
  cell_evidence,
  panel + id + function_label + gene_label + display_order ~ genome,
  value.var = "evidence_cell"
)

setcolorder(
  wide_evidence,
  c(
    "panel",
    "id",
    "function_label",
    "gene_label",
    "display_order",
    evidence_genome_order
  )
)

setorder(wide_evidence, display_order)

wide_evidence[, display_order := NULL]

setnames(
  wide_evidence,
  c("id", "function_label", "gene_label", "Sced"),
  c("function_id", "function", "target_gene_family", "Scedo")
)

matrix_evidence_file <- file.path(
  output_directory,
  "C_D_E_gene_evidence_matrix_Excel.tsv"
)

fwrite(
  wide_evidence,
  matrix_evidence_file,
  sep = "\t",
  quote = TRUE,
  na = "NA"
)


# ============================================================
# 6. REPORT OUTPUTS
# ============================================================

evidence_files <- c(
  protein_evidence_file,
  cell_evidence_file,
  matrix_evidence_file
)

print(
  data.frame(
    file = normalizePath(
      evidence_files,
      mustWork = FALSE
    ),
    exists = file.exists(evidence_files),
    bytes = file.info(evidence_files)$size
  )
)
