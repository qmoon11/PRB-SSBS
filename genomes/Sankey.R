# ============================================================
# RAW ANNOTATIONS TO ECOLOGICAL SANKEY FIGURE
#
# Pipeline:
#
#   1. Discover raw annotation files recursively.
#   2. Assign files to five genomes:
#
#        Acr  = Acremonium sp. UM1754
#        Exo  = Exophiala mansonii UM1755
#        Para = Paracremonium sp. UM1742
#        Pen  = Penicillium sp. UM1743
#        Sced = Scedosporium sp. UM1744
#
#   3. Parse common formats:
#
#        eggNOG-mapper .emapper.annotations
#        InterProScan TSV
#        dbCAN overview.txt
#
#   4. Integrate annotations by genome + protein_id.
#   5. Search for source-processing and product-forming genes.
#   6. Classify support under:
#
#        Hypoxia: Acr, Exo, Para, Pen, Sced
#        Anoxia:  Para, Pen, Sced
#
#   7. Build one ecological Sankey figure with three source groups:
#
#        Coal-associated organic matter
#        Dissolved low-molecular-weight intermediates
#        Biofilm-derived biomass and polymers
#
#   8. Save all evidence and figure tables.
#
# IMPORTANT:
#
#   Annotation matches describe encoded potential.
#   They do not establish gene expression, substrate use,
#   secretion, source-to-product conversion, flux, or yield.
#
#   Some ecological source categories reuse broad annotation
#   evidence and require substrate-specific validation.
#
# No use of first().
# No use of ggalluvial.
# ============================================================


# ============================================================
# 1. USER SETTINGS
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"


output_directory <- file.path(
  project_directory,
  "raw_to_three_group_ecological_sankey"
)


dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


all_genomes <- c(
  "Acr",
  "Exo",
  "Para",
  "Pen",
  "Sced"
)


anoxic_genomes <- c(
  "Para",
  "Pen",
  "Sced"
)


genome_display_names <- c(
  Acr =
    "Acremonium sp. UM1754",
  
  Exo =
    "Exophiala mansonii UM1755",
  
  Para =
    "Paracremonium sp. UM1742",
  
  Pen =
    "Penicillium sp. UM1743",
  
  Sced =
    "Scedosporium sp. UM1744"
)


supported_evidence_levels <- c(
  "Candidate",
  "Strong candidate"
)


# Ribbon-width transformation:
#
#   "linear"
#   "sqrt"
#   "log1p"
width_transformation <-
  "sqrt"


minimum_display_weight <-
  0.50


maximum_display_weight <-
  4.00


# If automatic discovery selects the wrong files, put explicit
# paths here. Leave NA_character_ for automatic discovery.
#
# Each named vector must use names:
#   Acr, Exo, Para, Pen, Sced
eggnog_file_overrides <- c(
  Acr = NA_character_,
  Exo = NA_character_,
  Para = NA_character_,
  Pen = NA_character_,
  Sced = NA_character_
)


interpro_file_overrides <- c(
  Acr = NA_character_,
  Exo = NA_character_,
  Para = NA_character_,
  Pen = NA_character_,
  Sced = NA_character_
)


dbcan_file_overrides <- c(
  Acr = NA_character_,
  Exo = NA_character_,
  Para = NA_character_,
  Pen = NA_character_,
  Sced = NA_character_
)


# ============================================================
# 2. FIGURE COORDINATES
# ============================================================

group_label_x <-
  0.012


source_x_left <-
  0.055


source_x_right <-
  0.205


conceptual_arrow_x <-
  0.038


fungi_x_left <-
  0.455


fungi_x_right <-
  0.595


product_x_left <-
  0.885


product_x_right <-
  0.995


outer_y_min <-
  0.005


outer_y_max <-
  0.995


fungi_y_min <-
  0.235


fungi_y_max <-
  0.765


ribbon_gap <-
  0.010


source_group_gap <-
  0.078


# ============================================================
# 3. PACKAGES
# ============================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "readr",
  "stringr",
  "tibble",
  "ggplot2",
  "scales",
  "patchwork"
)


missing_packages <- required_packages[
  !vapply(
    required_packages,
    function(package_name) {
      requireNamespace(
        package_name,
        quietly = TRUE
      )
    },
    FUN.VALUE = logical(1)
  )
]


if (length(missing_packages) > 0) {
  install.packages(
    missing_packages
  )
}


library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)
library(ggplot2)
library(scales)
library(patchwork)


# ============================================================
# 4. GENOME-LABEL HELPERS
# ============================================================

detect_genome_from_path <- function(
    path
) {
  
  path_lower <- stringr::str_to_lower(
    path
  )
  
  
  dplyr::case_when(
    stringr::str_detect(
      path_lower,
      "um1754|acre[m]?onium|(^|[/_.-])acr([/_.-]|$)"
    ) ~
      "Acr",
    
    stringr::str_detect(
      path_lower,
      "um1755|exophiala|(^|[/_.-])exo([/_.-]|$)"
    ) ~
      "Exo",
    
    stringr::str_detect(
      path_lower,
      "um1742|paracremonium|(^|[/_.-])para([/_.-]|$)"
    ) ~
      "Para",
    
    stringr::str_detect(
      path_lower,
      "um1743|penicillium|(^|[/_.-])pen([/_.-]|$)"
    ) ~
      "Pen",
    
    stringr::str_detect(
      path_lower,
      "um1744|scedosporium|(^|[/_.-])sced([/_.-]|$)"
    ) ~
      "Sced",
    
    TRUE ~
      NA_character_
  )
}


# ============================================================
# 5. DISCOVER RAW FILES
# ============================================================

all_files <- list.files(
  project_directory,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)


# Do not treat this pipeline's outputs as raw inputs.
all_files <- all_files[
  !stringr::str_detect(
    all_files,
    stringr::fixed(
      output_directory
    )
  )
]


file_inventory <- tibble::tibble(
  file =
    all_files,
  
  basename =
    basename(
      all_files
    ),
  
  extension =
    tools::file_ext(
      all_files
    ),
  
  size_bytes =
    file.info(
      all_files
    )$size,
  
  genome =
    purrr::map_chr(
      all_files,
      detect_genome_from_path
    )
) %>%
  dplyr::arrange(
    genome,
    file
  )


readr::write_tsv(
  file_inventory,
  file.path(
    output_directory,
    "raw_file_inventory.tsv"
  ),
  na = "NA"
)


cat(
  "\nDiscovered ",
  nrow(
    file_inventory
  ),
  " files under:\n  ",
  project_directory,
  "\n",
  sep = ""
)


# ============================================================
# 6. CLASSIFY ANNOTATION FILE TYPES
# ============================================================

classify_annotation_file <- function(
    path
) {
  
  name_lower <- stringr::str_to_lower(
    basename(
      path
    )
  )
  
  
  path_lower <- stringr::str_to_lower(
    path
  )
  
  
  if (
    stringr::str_detect(
      name_lower,
      "emapper\\.annotations$|eggnog.*\\.tsv$|\\.annotations$"
    )
  ) {
    return(
      "eggNOG"
    )
  }
  
  
  if (
    stringr::str_detect(
      name_lower,
      "overview.*\\.txt$|overview.*\\.tsv$"
    ) ||
    stringr::str_detect(
      path_lower,
      "dbcan"
    ) &
    stringr::str_detect(
      name_lower,
      "overview"
    )
  ) {
    return(
      "dbCAN"
    )
  }
  
  
  if (
    stringr::str_detect(
      name_lower,
      "interpro.*\\.tsv$|iprscan.*\\.tsv$"
    ) ||
    stringr::str_detect(
      path_lower,
      "interproscan"
    ) &
    stringr::str_detect(
      name_lower,
      "\\.tsv$"
    )
  ) {
    return(
      "InterProScan"
    )
  }
  
  
  NA_character_
}


annotation_inventory <- file_inventory %>%
  dplyr::mutate(
    annotation_type =
      purrr::map_chr(
        file,
        classify_annotation_file
      )
  ) %>%
  dplyr::filter(
    !is.na(
      annotation_type
    )
  )


readr::write_tsv(
  annotation_inventory,
  file.path(
    output_directory,
    "annotation_file_inventory.tsv"
  ),
  na = "NA"
)


# ============================================================
# 7. SELECT ONE FILE PER GENOME AND ANNOTATION TYPE
# ============================================================

select_annotation_file <- function(
    genome_now,
    annotation_type_now,
    overrides
) {
  
  override_path <- unname(
    overrides[
      genome_now
    ]
  )
  
  
  if (
    !is.na(
      override_path
    ) &&
    override_path != ""
  ) {
    
    if (
      !file.exists(
        override_path
      )
    ) {
      stop(
        paste0(
          "Override file does not exist for ",
          genome_now,
          " ",
          annotation_type_now,
          ":\n",
          override_path
        )
      )
    }
    
    
    return(
      override_path
    )
  }
  
  
  candidates <- annotation_inventory %>%
    dplyr::filter(
      genome ==
        genome_now,
      
      annotation_type ==
        annotation_type_now
    ) %>%
    dplyr::arrange(
      dplyr::desc(
        size_bytes
      ),
      file
    )
  
  
  if (
    nrow(
      candidates
    ) ==
    0
  ) {
    return(
      NA_character_
    )
  }
  
  
  candidates$file[[1]]
}


selected_files <- tidyr::crossing(
  genome =
    all_genomes,
  
  annotation_type = c(
    "eggNOG",
    "InterProScan",
    "dbCAN"
  )
) %>%
  dplyr::mutate(
    file = purrr::map2_chr(
      genome,
      annotation_type,
      
      function(
    genome_now,
    annotation_type_now
      ) {
        
        overrides <- dplyr::case_when(
          annotation_type_now ==
            "eggNOG" ~
            list(
              eggnog_file_overrides
            ),
          
          annotation_type_now ==
            "InterProScan" ~
            list(
              interpro_file_overrides
            ),
          
          annotation_type_now ==
            "dbCAN" ~
            list(
              dbcan_file_overrides
            )
        )[[1]]
        
        
        select_annotation_file(
          genome_now =
            genome_now,
          
          annotation_type_now =
            annotation_type_now,
          
          overrides =
            overrides
        )
      }
    ),
    
    file_found =
      !is.na(
        file
      )
  )


readr::write_tsv(
  selected_files,
  file.path(
    output_directory,
    "selected_annotation_files.tsv"
  ),
  na = "NA"
)


cat(
  "\nSelected annotation files:\n"
)


print(
  selected_files,
  n = Inf,
  width = Inf
)


# Require at least one annotation source for every genome.
genome_file_coverage <- selected_files %>%
  dplyr::group_by(
    genome
  ) %>%
  dplyr::summarise(
    n_annotation_types =
      sum(
        file_found
      ),
    
    .groups =
      "drop"
  )


missing_all_annotations <- genome_file_coverage %>%
  dplyr::filter(
    n_annotation_types ==
      0
  ) %>%
  dplyr::pull(
    genome
  )


if (
  length(
    missing_all_annotations
  ) >
  0
) {
  stop(
    paste0(
      "No recognizable raw annotation file was found for: ",
      paste(
        missing_all_annotations,
        collapse = ", "
      ),
      ".\nReview:\n",
      file.path(
        output_directory,
        "raw_file_inventory.tsv"
      )
    )
  )
}


# ============================================================
# 8. PARSE EGGNOG-MAPPER ANNOTATIONS
# ============================================================

read_eggnog_annotations <- function(
    path,
    genome_now
) {
  
  if (
    is.na(
      path
    )
  ) {
    return(
      tibble::tibble(
        genome = character(),
        protein_id = character(),
        eggnog_text = character()
      )
    )
  }
  
  
  lines <- readLines(
    path,
    warn = FALSE
  )
  
  
  header_candidates <- which(
    stringr::str_detect(
      lines,
      "^#query\\t|^#query_name\\t|^query\\t"
    )
  )
  
  
  if (
    length(
      header_candidates
    ) >
    0
  ) {
    
    header_line_index <-
      header_candidates[[1]]
    
    
    header_line <- sub(
      "^#",
      "",
      lines[[header_line_index]]
    )
    
    
    header_fields <- strsplit(
      header_line,
      "\t",
      fixed = TRUE
    )[[1]]
    
    
    data_lines <- lines[
      seq.int(
        header_line_index +
          1,
        length(
          lines
        )
      )
    ]
    
    
    data_lines <- data_lines[
      !stringr::str_detect(
        data_lines,
        "^#"
      ) &
        data_lines != ""
    ]
    
    
    temporary_file <- tempfile(
      fileext = ".tsv"
    )
    
    
    writeLines(
      c(
        paste(
          header_fields,
          collapse = "\t"
        ),
        data_lines
      ),
      temporary_file
    )
    
    
    data <- readr::read_tsv(
      temporary_file,
      show_col_types = FALSE,
      progress = FALSE,
      name_repair = "unique"
    )
    
    
    unlink(
      temporary_file
    )
    
  } else {
    
    data <- readr::read_tsv(
      path,
      comment = "#",
      show_col_types = FALSE,
      progress = FALSE,
      name_repair = "unique"
    )
  }
  
  
  query_candidates <- c(
    "query",
    "query_name",
    "#query",
    "seed_ortholog"
  )
  
  
  query_column <- query_candidates[
    query_candidates %in%
      names(
        data
      )
  ][1]
  
  
  if (
    length(
      query_column
    ) ==
    0 ||
    is.na(
      query_column
    )
  ) {
    
    query_column <- names(
      data
    )[[1]]
    
  }
  
  
  data %>%
    dplyr::mutate(
      genome =
        genome_now,
      
      protein_id =
        as.character(
          .data[[
            query_column
          ]]
        ),
      
      eggnog_text =
        apply(
          dplyr::select(
            .,
            -dplyr::all_of(
              query_column
            )
          ),
          1,
          function(row_values) {
            paste(
              row_values[
                !is.na(
                  row_values
                ) &
                  row_values !=
                  "-"
              ],
              collapse = " | "
            )
          }
        )
    ) %>%
    dplyr::select(
      genome,
      protein_id,
      eggnog_text
    ) %>%
    dplyr::filter(
      !is.na(
        protein_id
      ),
      protein_id != ""
    ) %>%
    dplyr::group_by(
      genome,
      protein_id
    ) %>%
    dplyr::summarise(
      eggnog_text =
        paste(
          unique(
            eggnog_text[
              eggnog_text != ""
            ]
          ),
          collapse = " || "
        ),
      
      .groups =
        "drop"
    )
}


# ============================================================
# 9. PARSE INTERPROSCAN TSV
#
# Expected common InterProScan columns:
#
#   1  protein accession
#   2  sequence MD5
#   3  sequence length
#   4  analysis
#   5  signature accession
#   6  signature description
#   7  start
#   8  stop
#   9  score
#  10  status
#  11  date
#  12  InterPro accession
#  13  InterPro description
#  14+ optional GO/pathway fields
# ============================================================

read_interproscan_tsv <- function(
    path,
    genome_now
) {
  
  if (
    is.na(
      path
    )
  ) {
    return(
      tibble::tibble(
        genome = character(),
        protein_id = character(),
        interpro_text = character()
      )
    )
  }
  
  
  data <- readr::read_tsv(
    path,
    col_names = FALSE,
    comment = "#",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )
  
  
  if (
    ncol(
      data
    ) <
    5
  ) {
    stop(
      paste0(
        "InterProScan file has fewer than five columns:\n",
        path
      )
    )
  }
  
  
  data <- data %>%
    dplyr::mutate(
      genome =
        genome_now,
      
      protein_id =
        as.character(
          .data[[
            1
          ]]
        ),
      
      interpro_text =
        apply(
          .,
          1,
          function(row_values) {
            paste(
              row_values[
                !is.na(
                  row_values
                ) &
                  row_values !=
                  "-"
              ],
              collapse = " | "
            )
          }
        )
    ) %>%
    dplyr::select(
      genome,
      protein_id,
      interpro_text
    ) %>%
    dplyr::filter(
      !is.na(
        protein_id
      ),
      protein_id != ""
    ) %>%
    dplyr::group_by(
      genome,
      protein_id
    ) %>%
    dplyr::summarise(
      interpro_text =
        paste(
          unique(
            interpro_text[
              interpro_text != ""
            ]
          ),
          collapse = " || "
        ),
      
      .groups =
        "drop"
    )
  
  
  data
}


# ============================================================
# 10. PARSE DBCAN OVERVIEW
# ============================================================

read_dbcan_overview <- function(
    path,
    genome_now
) {
  
  if (
    is.na(
      path
    )
  ) {
    return(
      tibble::tibble(
        genome = character(),
        protein_id = character(),
        dbcan_text = character(),
        CAZyme_families = character()
      )
    )
  }
  
  
  data <- readr::read_tsv(
    path,
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "unique"
  )
  
  
  id_candidates <- c(
    "Gene ID",
    "Gene.ID",
    "gene_id",
    "protein_id",
    "Protein ID",
    "ID"
  )
  
  
  id_column <- id_candidates[
    id_candidates %in%
      names(
        data
      )
  ][1]
  
  
  if (
    length(
      id_column
    ) ==
    0 ||
    is.na(
      id_column
    )
  ) {
    
    id_column <- names(
      data
    )[[1]]
    
  }
  
  
  family_candidates <- names(
    data
  )[
    stringr::str_detect(
      names(
        data
      ),
      stringr::regex(
        "CAZyme|HMMER|DIAMOND|Hotpep|EC#",
        ignore_case = TRUE
      )
    )
  ]
  
  
  data %>%
    dplyr::mutate(
      genome =
        genome_now,
      
      protein_id =
        as.character(
          .data[[
            id_column
          ]]
        ),
      
      dbcan_text =
        apply(
          dplyr::select(
            .,
            -dplyr::all_of(
              id_column
            )
          ),
          1,
          function(row_values) {
            paste(
              row_values[
                !is.na(
                  row_values
                ) &
                  row_values !=
                  "-"
              ],
              collapse = " | "
            )
          }
        ),
      
      CAZyme_families = if (
        length(
          family_candidates
        ) >
        0
      ) {
        
        apply(
          dplyr::select(
            .,
            dplyr::all_of(
              family_candidates
            )
          ),
          1,
          function(row_values) {
            
            family_text <- paste(
              row_values[
                !is.na(
                  row_values
                ) &
                  row_values !=
                  "-"
              ],
              collapse = ";"
            )
            
            
            families <- stringr::str_extract_all(
              family_text,
              stringr::regex(
                "\\b(?:GH|GT|PL|CE|AA|CBM)[0-9]+(?:_[0-9]+)?\\b",
                ignore_case = TRUE
              )
            )[[1]]
            
            
            paste(
              sort(
                unique(
                  families
                )
              ),
              collapse = ";"
            )
          }
        )
        
      } else {
        
        ""
        
      }
    ) %>%
    dplyr::select(
      genome,
      protein_id,
      dbcan_text,
      CAZyme_families
    ) %>%
    dplyr::filter(
      !is.na(
        protein_id
      ),
      protein_id != ""
    ) %>%
    dplyr::group_by(
      genome,
      protein_id
    ) %>%
    dplyr::summarise(
      dbcan_text =
        paste(
          unique(
            dbcan_text[
              dbcan_text != ""
            ]
          ),
          collapse = " || "
        ),
      
      CAZyme_families =
        paste(
          sort(
            unique(
              unlist(
                strsplit(
                  paste(
                    CAZyme_families,
                    collapse = ";"
                  ),
                  ";",
                  fixed = TRUE
                )
              )
            )
          )[
            sort(
              unique(
                unlist(
                  strsplit(
                    paste(
                      CAZyme_families,
                      collapse = ";"
                    ),
                    ";",
                    fixed = TRUE
                  )
                )
              )
            ) != ""
          ],
          collapse = ";"
        ),
      
      .groups =
        "drop"
    )
}


# ============================================================
# 11. PARSE ALL SELECTED FILES
# ============================================================

eggnog_tables <- selected_files %>%
  dplyr::filter(
    annotation_type ==
      "eggNOG",
    
    file_found
  ) %>%
  dplyr::transmute(
    data = purrr::map2(
      file,
      genome,
      read_eggnog_annotations
    )
  ) %>%
  dplyr::pull(
    data
  )


interpro_tables <- selected_files %>%
  dplyr::filter(
    annotation_type ==
      "InterProScan",
    
    file_found
  ) %>%
  dplyr::transmute(
    data = purrr::map2(
      file,
      genome,
      read_interproscan_tsv
    )
  ) %>%
  dplyr::pull(
    data
  )


dbcan_tables <- selected_files %>%
  dplyr::filter(
    annotation_type ==
      "dbCAN",
    
    file_found
  ) %>%
  dplyr::transmute(
    data = purrr::map2(
      file,
      genome,
      read_dbcan_overview
    )
  ) %>%
  dplyr::pull(
    data
  )


eggnog_evidence <- if (
  length(
    eggnog_tables
  ) >
  0
) {
  dplyr::bind_rows(
    eggnog_tables
  )
} else {
  tibble::tibble(
    genome = character(),
    protein_id = character(),
    eggnog_text = character()
  )
}


interpro_evidence <- if (
  length(
    interpro_tables
  ) >
  0
) {
  dplyr::bind_rows(
    interpro_tables
  )
} else {
  tibble::tibble(
    genome = character(),
    protein_id = character(),
    interpro_text = character()
  )
}


dbcan_evidence <- if (
  length(
    dbcan_tables
  ) >
  0
) {
  dplyr::bind_rows(
    dbcan_tables
  )
} else {
  tibble::tibble(
    genome = character(),
    protein_id = character(),
    dbcan_text = character(),
    CAZyme_families = character()
  )
}


# ============================================================
# 12. INTEGRATE PER-PROTEIN ANNOTATIONS
# ============================================================

all_protein_keys <- dplyr::bind_rows(
  eggnog_evidence %>%
    dplyr::select(
      genome,
      protein_id
    ),
  
  interpro_evidence %>%
    dplyr::select(
      genome,
      protein_id
    ),
  
  dbcan_evidence %>%
    dplyr::select(
      genome,
      protein_id
    )
) %>%
  dplyr::distinct(
    genome,
    protein_id
  )


integrated_protein_evidence <- all_protein_keys %>%
  dplyr::left_join(
    eggnog_evidence,
    by = c(
      "genome",
      "protein_id"
    )
  ) %>%
  dplyr::left_join(
    interpro_evidence,
    by = c(
      "genome",
      "protein_id"
    )
  ) %>%
  dplyr::left_join(
    dbcan_evidence,
    by = c(
      "genome",
      "protein_id"
    )
  ) %>%
  dplyr::mutate(
    eggnog_text = tidyr::replace_na(
      eggnog_text,
      ""
    ),
    
    interpro_text = tidyr::replace_na(
      interpro_text,
      ""
    ),
    
    dbcan_text = tidyr::replace_na(
      dbcan_text,
      ""
    ),
    
    CAZyme_families = tidyr::replace_na(
      CAZyme_families,
      ""
    ),
    
    combined_text = stringr::str_squish(
      paste(
        eggnog_text,
        interpro_text,
        dbcan_text,
        CAZyme_families,
        sep = " | "
      )
    )
  ) %>%
  dplyr::filter(
    genome %in%
      all_genomes,
    
    !is.na(
      protein_id
    ),
    
    protein_id != ""
  ) %>%
  dplyr::distinct(
    genome,
    protein_id,
    .keep_all = TRUE
  )


protein_coverage <- integrated_protein_evidence %>%
  dplyr::count(
    genome,
    name =
      "n_integrated_proteins"
  ) %>%
  tidyr::complete(
    genome =
      all_genomes,
    
    fill = list(
      n_integrated_proteins =
        0L
    )
  ) %>%
  dplyr::arrange(
    match(
      genome,
      all_genomes
    )
  )


cat(
  "\nIntegrated protein counts:\n"
)


print(
  protein_coverage,
  n = Inf
)


missing_integrated_genomes <- protein_coverage %>%
  dplyr::filter(
    n_integrated_proteins ==
      0
  ) %>%
  dplyr::pull(
    genome
  )


if (
  length(
    missing_integrated_genomes
  ) >
  0
) {
  stop(
    paste0(
      "No integrated protein annotations were produced for: ",
      paste(
        missing_integrated_genomes,
        collapse = ", "
      ),
      ".\nReview selected_annotation_files.tsv and raw_file_inventory.tsv."
    )
  )
}


readr::write_tsv(
  integrated_protein_evidence,
  file.path(
    output_directory,
    "integrated_protein_functional_evidence.tsv"
  ),
  na = "NA"
)


# ============================================================
# 13. PROCESS DEFINITIONS
#
# These are the annotation-search categories used to build the
# per-genome evidence table.
# ============================================================

plasma_membrane_h_atpase_pattern <- paste0(
  "plasma membrane H\\+-ATPase|",
  "plasma membrane proton-transporting ATPase|",
  "P-type H\\+-transporting ATPase|",
  "proton-exporting ATPase|",
  "\\bPMA1\\b|",
  "\\bPMA2\\b"
)


h2o2_generation_pattern <- paste0(
  "glucose oxidase|",
  "aryl[- ]alcohol oxidase|",
  "methanol oxidase|",
  "alcohol oxidase|",
  "glyoxal oxidase|",
  "galactose oxidase|",
  "copper radical oxidase|",
  "cellobiose dehydrogenase|",
  "pyranose oxidase|",
  "glucooligosaccharide oxidase|",
  "GMC oxidoreductase|",
  "\\bAA3(?:_[0-9]+)?\\b|",
  "\\bAA5(?:_[0-9]+)?\\b"
)


process_reference <- tibble::tribble(
  ~process_side,
  ~display_group,
  ~process,
  ~availability,
  ~search_pattern,
  ~minimum_candidate_count,
  
  # ----------------------------------------------------------
  # BIOFILM / NECROMASS SOURCES
  # ----------------------------------------------------------
  
  "Substrate",
  "Biofilm / necromass",
  "General bacterial EPS",
  "Both",
  paste0(
    "exopolysaccharide|extracellular polysaccharide|biofilm matrix|",
    "glycoside hydrolase|\\bGH[0-9]+\\b|\\bPL[0-9]+\\b|\\bCE[0-9]+\\b"
  ),
  5L,
  
  "Substrate",
  "Biofilm / necromass",
  "PNAG / GlcNAc polymers",
  "Both",
  paste0(
    "poly-beta-1,6-N-acetylglucosamine|\\bPNAG\\b|",
    "N-acetylglucosaminidase|beta-N-acetylhexosaminidase|",
    "chitinase|\\bGH18\\b|\\bGH20\\b"
  ),
  2L,
  
  "Substrate",
  "Biofilm / necromass",
  "Uronic-acid-rich EPS",
  "Both",
  paste0(
    "alginate lyase|mannuronate lyase|guluronate lyase|",
    "glucuronidase|\\bPL5\\b|\\bPL6\\b|\\bPL7\\b|",
    "\\bPL14\\b|\\bPL15\\b|\\bPL17\\b"
  ),
  1L,
  
  "Substrate",
  "Biofilm / necromass",
  "Fucose / rhamnose-rich EPS",
  "Both",
  paste0(
    "alpha-L-fucosidase|alpha-L-rhamnosidase|beta-galactosidase|",
    "glucuronidase|carbohydrate esterase"
  ),
  3L,
  
  "Substrate",
  "Biofilm / necromass",
  "Peptidoglycan",
  "Both",
  paste0(
    "peptidoglycan|muramidase|lysozyme|N-acetylmuramidase|",
    "N-acetylglucosaminidase|beta-N-acetylhexosaminidase"
  ),
  2L,
  
  "Substrate",
  "Biofilm / necromass",
  "Membrane phospholipids",
  "Both",
  paste0(
    "phospholipase|lysophospholipase|",
    "glycerophosphodiester phosphodiesterase|lipase"
  ),
  2L,
  
  "Substrate",
  "Biofilm / necromass",
  "LPS components",
  "Both",
  paste0(
    "lipopolysaccharide|lipid A|lipase|esterase|phospholipase|",
    "alpha-L-rhamnosidase|beta-galactosidase|beta-glucosidase"
  ),
  3L,
  
  "Substrate",
  "Biofilm / necromass",
  "Bacterial proteins / peptides",
  "Both",
  paste0(
    "protease|peptidase|proteinase|aminopeptidase|",
    "carboxypeptidase|serine protease|metalloprotease"
  ),
  3L,
  
  "Substrate",
  "Biofilm / necromass",
  "Soluble microbial metabolites",
  "Both",
  paste0(
    "sugar transporter|hexose transporter|amino acid permease|",
    "amino acid transporter|monocarboxylate transporter|",
    "acetate transporter|lactate transporter|oligopeptide transporter"
  ),
  3L,
  
  # ----------------------------------------------------------
  # COAL-ASSOCIATED SOURCES
  # ----------------------------------------------------------
  
  "Substrate",
  "Coal-associated carbon",
  "Humic / lignin-like aromatic oxidation",
  "Hypoxia only",
  paste0(
    "laccase|multicopper oxidase|lignin peroxidase|",
    "manganese peroxidase|versatile peroxidase|",
    "\\bAA1(?:_[0-9]+)?\\b|\\bAA2(?:_[0-9]+)?\\b|",
    "\\bAA3(?:_[0-9]+)?\\b|\\bAA5(?:_[0-9]+)?\\b"
  ),
  2L,
  
  "Substrate",
  "Coal-associated carbon",
  "P450-mediated aromatic oxidation",
  "Hypoxia only",
  paste0(
    "cytochrome p450|p450 monooxygenase|",
    "aromatic.*monooxygenase|phenol hydroxylase"
  ),
  2L,
  
  "Substrate",
  "Coal-associated carbon",
  "Aromatic ring cleavage",
  "Hypoxia only",
  paste0(
    "aromatic.*dioxygenase|catechol dioxygenase|",
    "protocatechuate.*dioxygenase|ring-cleavage dioxygenase"
  ),
  1L,
  
  "Substrate",
  "Coal-associated carbon",
  "Terminal alkane oxidation",
  "Hypoxia only",
  "alkane monooxygenase|terminal alkane hydroxylase|cytochrome p450",
  2L,
  
  "Substrate",
  "Coal-associated carbon",
  "Pre-oxidized aromatic intermediates",
  "Anoxia only",
  paste0(
    "aromatic alcohol dehydrogenase|aromatic aldehyde dehydrogenase|",
    "quinone reductase|quinone oxidoreductase"
  ),
  2L,
  
  "Substrate",
  "Coal-associated carbon",
  "Small organic acids / oxygenates",
  "Anoxia only",
  paste0(
    "acetate transporter|lactate transporter|",
    "monocarboxylate transporter|formate transporter|",
    "alcohol transporter|organic acid transporter"
  ),
  2L,
  
  # ----------------------------------------------------------
  # PRODUCTS
  # ----------------------------------------------------------
  
  "Product",
  "Metabolic products",
  "Respiratory CO2",
  "Hypoxia only",
  paste0(
    "pyruvate dehydrogenase|isocitrate dehydrogenase|",
    "2-oxoglutarate dehydrogenase"
  ),
  3L,
  
  "Product",
  "Metabolic products",
  "Fermentative CO2",
  "Anoxia only",
  "pyruvate decarboxylase|EC[:= ]*4\\.1\\.1\\.1|\\bK01568\\b",
  1L,
  
  "Product",
  "Metabolic products",
  "Ethanol",
  "Both",
  paste0(
    "pyruvate decarboxylase|acetaldehyde reductase|",
    "ethanol dehydrogenase|EC[:= ]*4\\.1\\.1\\.1|",
    "EC[:= ]*1\\.1\\.1\\.1"
  ),
  2L,
  
  "Product",
  "Metabolic products",
  "Acetate",
  "Both",
  paste0(
    "acetaldehyde dehydrogenase|acetyl-coa hydrolase|",
    "acetate kinase|phosphotransacetylase"
  ),
  1L,
  
  "Product",
  "Metabolic products",
  "Glycerol",
  "Both",
  "glycerol-3-phosphate dehydrogenase|glycerol phosphatase",
  2L,
  
  "Product",
  "Metabolic products",
  "Lactate",
  "Both",
  "lactate dehydrogenase",
  1L,
  
  "Product",
  "Metabolic products",
  "Succinate",
  "Both",
  "fumarate reductase|succinate-producing fumarate reduction",
  1L,
  
  "Product",
  "Metabolic products",
  "Formate",
  "Both",
  "pyruvate formate-lyase|formate-producing enzyme",
  1L,
  
  "Product",
  "Metabolic products",
  "H2O2",
  "Hypoxia only",
  h2o2_generation_pattern,
  1L,
  
  "Product",
  "Metabolic products",
  "H+ export",
  "Both",
  plasma_membrane_h_atpase_pattern,
  1L
)


# ============================================================
# 14. EXPAND PROCESSES BY CONDITION
# ============================================================

process_by_condition <- dplyr::bind_rows(
  process_reference %>%
    dplyr::filter(
      availability %in%
        c(
          "Both",
          "Hypoxia only"
        )
    ) %>%
    dplyr::mutate(
      condition =
        "Hypoxia"
    ),
  
  process_reference %>%
    dplyr::filter(
      availability %in%
        c(
          "Both",
          "Anoxia only"
        )
    ) %>%
    dplyr::mutate(
      condition =
        "Anoxia"
    )
)


process_grid <- dplyr::bind_rows(
  tidyr::crossing(
    genome =
      all_genomes,
    
    process_by_condition %>%
      dplyr::filter(
        condition ==
          "Hypoxia"
      )
  ),
  
  tidyr::crossing(
    genome =
      anoxic_genomes,
    
    process_by_condition %>%
      dplyr::filter(
        condition ==
          "Anoxia"
      )
  )
)


# ============================================================
# 15. MATCH PROTEINS TO PROCESSES
# ============================================================

match_process_proteins <- function(
    genome_now,
    process_pattern
) {
  
  integrated_protein_evidence %>%
    dplyr::filter(
      genome ==
        genome_now,
      
      stringr::str_detect(
        combined_text,
        stringr::regex(
          process_pattern,
          ignore_case = TRUE
        )
      )
    ) %>%
    dplyr::distinct(
      protein_id,
      .keep_all = TRUE
    )
}


process_evidence <- process_grid %>%
  dplyr::mutate(
    matched_proteins = purrr::map2(
      genome,
      search_pattern,
      match_process_proteins
    ),
    
    matched_protein_count = purrr::map_int(
      matched_proteins,
      nrow
    ),
    
    matched_protein_ids = purrr::map_chr(
      matched_proteins,
      function(x) {
        
        if (
          nrow(
            x
          ) ==
          0
        ) {
          return("")
        }
        
        
        paste(
          x$protein_id,
          collapse = "; "
        )
      }
    ),
    
    matched_protein_annotations = purrr::map_chr(
      matched_proteins,
      function(x) {
        
        if (
          nrow(
            x
          ) ==
          0
        ) {
          return("")
        }
        
        
        paste(
          paste0(
            x$protein_id,
            ": ",
            stringr::str_trunc(
              x$combined_text,
              width = 300
            )
          ),
          collapse = " || "
        )
      }
    ),
    
    matched_dbcan_families = purrr::map_chr(
      matched_proteins,
      function(x) {
        
        families <- x$CAZyme_families[
          x$CAZyme_families !=
            ""
        ]
        
        
        if (
          length(
            families
          ) ==
          0
        ) {
          return("")
        }
        
        
        families <- unlist(
          strsplit(
            families,
            ";",
            fixed = TRUE
          )
        )
        
        
        families <- stringr::str_trim(
          families
        )
        
        
        paste(
          sort(
            unique(
              families[
                families !=
                  ""
              ]
            )
          ),
          collapse = "; "
        )
      }
    )
  ) %>%
  dplyr::mutate(
    evidence_class = dplyr::case_when(
      matched_protein_count ==
        0 ~
        "Not detected",
      
      matched_protein_count >=
        minimum_candidate_count *
        2 ~
        "Strong candidate",
      
      matched_protein_count >=
        minimum_candidate_count ~
        "Candidate",
      
      TRUE ~
        "Weak"
    ),
    
    fungus =
      unname(
        genome_display_names[
          genome
        ]
      ),
    
    justification = dplyr::if_else(
      matched_protein_count >
        0,
      
      paste0(
        "Contains ",
        matched_protein_count,
        " matching candidate protein(s): ",
        matched_protein_ids,
        "."
      ),
      
      "No matching candidate proteins were detected."
    )
  )


full_process_evidence <- process_evidence %>%
  dplyr::select(
    condition,
    genome,
    fungus,
    process_side,
    display_group,
    process,
    availability,
    evidence_class,
    matched_protein_count,
    matched_protein_ids,
    matched_protein_annotations,
    matched_dbcan_families,
    justification
  ) %>%
  dplyr::arrange(
    factor(
      condition,
      levels = c(
        "Hypoxia",
        "Anoxia"
      )
    ),
    process_side,
    display_group,
    process,
    match(
      genome,
      all_genomes
    )
  )


readr::write_tsv(
  full_process_evidence,
  file.path(
    output_directory,
    "full_process_evidence_by_genome.tsv"
  ),
  na = "NA"
)


# ============================================================
# 16. COLLAPSE PROCESS PREVALENCE
#
# No use of first().
# ============================================================

process_prevalence <- full_process_evidence %>%
  dplyr::mutate(
    supported =
      evidence_class %in%
      supported_evidence_levels,
    
    panel_total = dplyr::if_else(
      condition ==
        "Hypoxia",
      5L,
      3L
    )
  ) %>%
  dplyr::group_by(
    condition,
    process_side,
    display_group,
    process,
    panel_total
  ) %>%
  dplyr::summarise(
    n_supporting =
      sum(
        supported,
        na.rm = TRUE
      ),
    
    supporting_genomes =
      paste(
        sort(
          unique(
            genome[
              supported
            ]
          )
        ),
        collapse = "; "
      ),
    
    evidence_by_genome =
      paste(
        paste0(
          genome,
          "=",
          evidence_class
        ),
        collapse = "; "
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::mutate(
    fraction_supporting =
      n_supporting /
      panel_total,
    
    support_label =
      paste0(
        n_supporting,
        "/",
        panel_total
      )
  )


readr::write_tsv(
  process_prevalence,
  file.path(
    output_directory,
    "collapsed_process_prevalence.tsv"
  ),
  na = "NA"
)


# ============================================================
# 17. DEFINE ECOLOGICAL SOURCE GROUPS
# ============================================================

source_group_order <- c(
  "Coal-associated organic matter",
  "Dissolved low-molecular-weight intermediates",
  "Biofilm-derived biomass and polymers"
)


source_group_colors <- c(
  "Coal-associated organic matter" =
    "#6F6F6F",
  
  "Dissolved low-molecular-weight intermediates" =
    "#2A9D8F",
  
  "Biofilm-derived biomass and polymers" =
    "#8C5A2B"
)


source_reference <- tibble::tribble(
  ~source_group,
  ~process,
  ~source_order,
  
  "Coal-associated organic matter",
  "Residual carbohydrate-rich coal material",
  1L,
  
  "Coal-associated organic matter",
  "Accessible ester-linked / aliphatic structures",
  2L,
  
  "Coal-associated organic matter",
  "Pre-oxidized aromatic intermediates",
  3L,
  
  "Coal-associated organic matter",
  "Humic / lignin-like aromatic oxidation",
  4L,
  
  "Coal-associated organic matter",
  "P450-mediated aromatic oxidation",
  5L,
  
  "Coal-associated organic matter",
  "Aromatic ring cleavage",
  6L,
  
  "Coal-associated organic matter",
  "Terminal alkane oxidation",
  7L,
  
  "Coal-associated organic matter",
  "Condensed coal matrix",
  8L,
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble microbial metabolites",
  9L,
  
  "Dissolved low-molecular-weight intermediates",
  "Small organic acids / oxygenates",
  10L,
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble sugars / sugar alcohols",
  11L,
  
  "Dissolved low-molecular-weight intermediates",
  "Alcohols / aldehydes / ketones",
  12L,
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble phenolics / aromatic acids",
  13L,
  
  "Biofilm-derived biomass and polymers",
  "Bacterial proteins / peptides",
  14L,
  
  "Biofilm-derived biomass and polymers",
  "General bacterial EPS",
  15L,
  
  "Biofilm-derived biomass and polymers",
  "PNAG / GlcNAc polymers",
  16L,
  
  "Biofilm-derived biomass and polymers",
  "Uronic-acid-rich EPS",
  17L,
  
  "Biofilm-derived biomass and polymers",
  "Fucose / rhamnose-rich EPS",
  18L,
  
  "Biofilm-derived biomass and polymers",
  "Peptidoglycan",
  19L,
  
  "Biofilm-derived biomass and polymers",
  "Membrane phospholipids",
  20L,
  
  "Biofilm-derived biomass and polymers",
  "LPS components",
  21L,
  
  "Biofilm-derived biomass and polymers",
  "Extracellular DNA / nucleotides",
  22L,
  
  "Biofilm-derived biomass and polymers",
  "Dead microbial biomass / necromass",
  23L
)


source_evidence_mapping <- tibble::tribble(
  ~new_process,
  ~old_process,
  
  "Residual carbohydrate-rich coal material",
  "General bacterial EPS",
  
  "Residual carbohydrate-rich coal material",
  "Uronic-acid-rich EPS",
  
  "Residual carbohydrate-rich coal material",
  "Fucose / rhamnose-rich EPS",
  
  "Accessible ester-linked / aliphatic structures",
  "Membrane phospholipids",
  
  "Accessible ester-linked / aliphatic structures",
  "Terminal alkane oxidation",
  
  "Pre-oxidized aromatic intermediates",
  "Pre-oxidized aromatic intermediates",
  
  "Humic / lignin-like aromatic oxidation",
  "Humic / lignin-like aromatic oxidation",
  
  "P450-mediated aromatic oxidation",
  "P450-mediated aromatic oxidation",
  
  "Aromatic ring cleavage",
  "Aromatic ring cleavage",
  
  "Terminal alkane oxidation",
  "Terminal alkane oxidation",
  
  "Soluble microbial metabolites",
  "Soluble microbial metabolites",
  
  "Small organic acids / oxygenates",
  "Small organic acids / oxygenates",
  
  "Soluble sugars / sugar alcohols",
  "Soluble microbial metabolites",
  
  "Alcohols / aldehydes / ketones",
  "Small organic acids / oxygenates",
  
  "Soluble phenolics / aromatic acids",
  "Pre-oxidized aromatic intermediates",
  
  "Bacterial proteins / peptides",
  "Bacterial proteins / peptides",
  
  "General bacterial EPS",
  "General bacterial EPS",
  
  "PNAG / GlcNAc polymers",
  "PNAG / GlcNAc polymers",
  
  "Uronic-acid-rich EPS",
  "Uronic-acid-rich EPS",
  
  "Fucose / rhamnose-rich EPS",
  "Fucose / rhamnose-rich EPS",
  
  "Peptidoglycan",
  "Peptidoglycan",
  
  "Membrane phospholipids",
  "Membrane phospholipids",
  
  "LPS components",
  "LPS components",
  
  "Extracellular DNA / nucleotides",
  "Soluble microbial metabolites",
  
  "Dead microbial biomass / necromass",
  "Bacterial proteins / peptides",
  
  "Dead microbial biomass / necromass",
  "Membrane phospholipids",
  
  "Dead microbial biomass / necromass",
  "Peptidoglycan"
)


# ============================================================
# 18. BUILD UNIQUE MATCHED-PROTEIN TABLE
# ============================================================

protein_rows <- full_process_evidence %>%
  dplyr::transmute(
    condition,
    genome,
    process_side,
    display_group,
    process,
    
    protein_id = tidyr::replace_na(
      as.character(
        matched_protein_ids
      ),
      ""
    )
  ) %>%
  tidyr::separate_rows(
    protein_id,
    sep = ";\\s*"
  ) %>%
  dplyr::mutate(
    protein_id =
      stringr::str_trim(
        protein_id
      )
  ) %>%
  dplyr::filter(
    protein_id != ""
  ) %>%
  dplyr::distinct(
    condition,
    genome,
    process_side,
    process,
    protein_id
  )


# ============================================================
# 19. SOURCE SUPPORT AND GENE COUNTS
# ============================================================

source_support_by_genome <- full_process_evidence %>%
  dplyr::filter(
    process_side ==
      "Substrate"
  ) %>%
  dplyr::inner_join(
    source_evidence_mapping,
    by = c(
      "process" =
        "old_process"
    )
  ) %>%
  dplyr::group_by(
    condition,
    genome,
    new_process
  ) %>%
  dplyr::summarise(
    supported =
      any(
        evidence_class %in%
          supported_evidence_levels
      ),
    
    .groups =
      "drop"
  )


source_condition_support <- tidyr::crossing(
  condition = c(
    "Hypoxia",
    "Anoxia"
  ),
  
  process =
    source_reference$process
) %>%
  dplyr::left_join(
    source_support_by_genome %>%
      dplyr::group_by(
        condition,
        new_process
      ) %>%
      dplyr::summarise(
        n_supporting =
          sum(
            supported,
            na.rm = TRUE
          ),
        
        .groups =
          "drop"
      ),
    
    by = c(
      "condition",
      "process" =
        "new_process"
    )
  ) %>%
  dplyr::mutate(
    n_supporting = tidyr::replace_na(
      n_supporting,
      0L
    ),
    
    supported =
      n_supporting >
      0
  )


source_gene_counts <- protein_rows %>%
  dplyr::filter(
    process_side ==
      "Substrate"
  ) %>%
  dplyr::inner_join(
    source_evidence_mapping,
    by = c(
      "process" =
        "old_process"
    )
  ) %>%
  dplyr::distinct(
    genome,
    new_process,
    protein_id
  ) %>%
  dplyr::count(
    new_process,
    name =
      "gene_count"
  )


source_gene_counts <- source_reference %>%
  dplyr::select(
    new_process =
      process
  ) %>%
  dplyr::distinct() %>%
  dplyr::left_join(
    source_gene_counts,
    by =
      "new_process"
  ) %>%
  dplyr::mutate(
    gene_count = tidyr::replace_na(
      gene_count,
      0L
    )
  )


# ============================================================
# 20. PRODUCT SUPPORT AND GENE COUNTS
# ============================================================

product_order <- c(
  "CO2",
  "Ethanol",
  "Acetate",
  "Glycerol",
  "Lactate",
  "Succinate",
  "Formate",
  "H2O2",
  "H+ export"
)


product_colors <- c(
  "CO2" = "#3B6FB6",
  "Ethanol" = "#D64A4A",
  "Acetate" = "#F28E2B",
  "Glycerol" = "#59A14F",
  "Lactate" = "#B07AA1",
  "Succinate" = "#EDC948",
  "Formate" = "#9C755F",
  "H2O2" = "#D4A017",
  "H+ export" = "#6A4C93"
)


fungi_color <-
  "#243447"


co2_route_names <- c(
  "Respiratory CO2",
  "Fermentative CO2",
  "CO2"
)


product_support_non_co2 <- full_process_evidence %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    !process %in%
      co2_route_names
  ) %>%
  dplyr::group_by(
    condition,
    genome,
    process
  ) %>%
  dplyr::summarise(
    supported =
      any(
        evidence_class %in%
          supported_evidence_levels
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::group_by(
    condition,
    process
  ) %>%
  dplyr::summarise(
    n_supporting =
      sum(
        supported,
        na.rm = TRUE
      ),
    
    .groups =
      "drop"
  )


product_support_co2 <- full_process_evidence %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    process %in%
      co2_route_names
  ) %>%
  dplyr::group_by(
    condition,
    genome
  ) %>%
  dplyr::summarise(
    supported =
      any(
        evidence_class %in%
          supported_evidence_levels
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::group_by(
    condition
  ) %>%
  dplyr::summarise(
    n_supporting =
      sum(
        supported,
        na.rm = TRUE
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::mutate(
    process =
      "CO2"
  )


product_condition_support <- tidyr::crossing(
  condition = c(
    "Hypoxia",
    "Anoxia"
  ),
  
  process =
    product_order
) %>%
  dplyr::left_join(
    dplyr::bind_rows(
      product_support_non_co2,
      product_support_co2
    ),
    
    by = c(
      "condition",
      "process"
    )
  ) %>%
  dplyr::mutate(
    n_supporting = tidyr::replace_na(
      n_supporting,
      0L
    ),
    
    supported =
      n_supporting >
      0
  )


product_gene_counts_non_co2 <- protein_rows %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    !process %in%
      co2_route_names
  ) %>%
  dplyr::distinct(
    genome,
    process,
    protein_id
  ) %>%
  dplyr::count(
    process,
    name =
      "gene_count"
  )


product_gene_count_co2 <- protein_rows %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    process %in%
      co2_route_names
  ) %>%
  dplyr::distinct(
    genome,
    protein_id
  ) %>%
  dplyr::summarise(
    gene_count =
      dplyr::n()
  ) %>%
  dplyr::mutate(
    process =
      "CO2"
  )


product_gene_counts <- dplyr::bind_rows(
  product_gene_counts_non_co2,
  product_gene_count_co2
)


product_gene_counts <- tibble::tibble(
  process =
    product_order
) %>%
  dplyr::left_join(
    product_gene_counts,
    by =
      "process"
  ) %>%
  dplyr::mutate(
    gene_count = tidyr::replace_na(
      gene_count,
      0L
    )
  )


# ============================================================
# 21. COLLAPSE SUPPORT ACROSS CONDITIONS
# ============================================================

collapse_condition_support <- function(
    data,
    id_column
) {
  
  data %>%
    dplyr::select(
      condition,
      dplyr::all_of(
        id_column
      ),
      n_supporting,
      supported
    ) %>%
    tidyr::pivot_wider(
      names_from =
        condition,
      
      values_from = c(
        n_supporting,
        supported
      ),
      
      values_fill = list(
        n_supporting =
          0L,
        
        supported =
          FALSE
      )
    ) %>%
    dplyr::mutate(
      oxygen_class = dplyr::case_when(
        supported_Hypoxia &
          supported_Anoxia ~
          "Both conditions",
        
        supported_Hypoxia &
          !supported_Anoxia ~
          "Oxygen-associated only",
        
        !supported_Hypoxia &
          supported_Anoxia ~
          "Anoxic-compatible only",
        
        TRUE ~
          "Not supported"
      )
    )
}


source_support_collapsed <- collapse_condition_support(
  source_condition_support,
  "process"
)


product_support_collapsed <- collapse_condition_support(
  product_condition_support,
  "process"
)


# ============================================================
# 22. WIDTH TRANSFORMATION
# ============================================================

transform_count <- function(
    x
) {
  
  if (width_transformation == "linear") {
    return(
      as.numeric(
        x
      )
    )
  }
  
  
  if (width_transformation == "sqrt") {
    return(
      sqrt(
        as.numeric(
          x
        )
      )
    )
  }
  
  
  if (width_transformation == "log1p") {
    return(
      log1p(
        as.numeric(
          x
        )
      )
    )
  }
  
  
  stop(
    paste0(
      "Unknown width transformation: ",
      width_transformation
    )
  )
}


all_gene_counts <- c(
  source_gene_counts$gene_count,
  product_gene_counts$gene_count
)


transformed_gene_counts <- transform_count(
  all_gene_counts
)


positive_transformed <- transformed_gene_counts[
  is.finite(
    transformed_gene_counts
  ) &
    transformed_gene_counts >
    0
]


if (length(positive_transformed) == 0) {
  stop(
    "No positive gene counts were found."
  )
}


minimum_transformed <- min(
  positive_transformed
)


maximum_transformed <- max(
  positive_transformed
)


scale_weight <- function(
    gene_count
) {
  
  transformed <- transform_count(
    gene_count
  )
  
  
  if (minimum_transformed == maximum_transformed) {
    return(
      ifelse(
        gene_count >
          0,
        1,
        minimum_display_weight
      )
    )
  }
  
  
  ifelse(
    gene_count <=
      0,
    
    minimum_display_weight,
    
    minimum_display_weight +
      (
        transformed -
          minimum_transformed
      ) /
      (
        maximum_transformed -
          minimum_transformed
      ) *
      (
        maximum_display_weight -
          minimum_display_weight
      )
  )
}


# ============================================================
# 23. APPEARANCE HELPER
# ============================================================

add_appearance <- function(
    data
) {
  
  data %>%
    dplyr::mutate(
      prevalence_label = dplyr::case_when(
        oxygen_class ==
          "Both conditions" &
          n_supporting_Hypoxia <
          5L &
          n_supporting_Anoxia <
          3L ~
          paste0(
            "H:",
            n_supporting_Hypoxia,
            "/5; A:",
            n_supporting_Anoxia,
            "/3"
          ),
        
        oxygen_class ==
          "Both conditions" &
          n_supporting_Hypoxia <
          5L ~
          paste0(
            "H:",
            n_supporting_Hypoxia,
            "/5"
          ),
        
        oxygen_class ==
          "Both conditions" &
          n_supporting_Anoxia <
          3L ~
          paste0(
            "A:",
            n_supporting_Anoxia,
            "/3"
          ),
        
        oxygen_class ==
          "Oxygen-associated only" &
          n_supporting_Hypoxia <
          5L ~
          paste0(
            n_supporting_Hypoxia,
            "/5"
          ),
        
        oxygen_class ==
          "Anoxic-compatible only" &
          n_supporting_Anoxia <
          3L ~
          paste0(
            n_supporting_Anoxia,
            "/3"
          ),
        
        TRUE ~
          ""
      ),
      
      display_weight =
        scale_weight(
          gene_count
        ),
      
      fill_alpha = dplyr::case_when(
        oxygen_class ==
          "Both conditions" ~
          0.88,
        
        oxygen_class ==
          "Oxygen-associated only" ~
          0.10,
        
        oxygen_class ==
          "Anoxic-compatible only" ~
          0.18,
        
        TRUE ~
          0.03
      ),
      
      outline_linetype = dplyr::case_when(
        oxygen_class ==
          "Both conditions" ~
          "solid",
        
        oxygen_class ==
          "Oxygen-associated only" ~
          "solid",
        
        oxygen_class ==
          "Anoxic-compatible only" ~
          "dashed",
        
        TRUE ~
          "dotted"
      ),
      
      outline_width = dplyr::case_when(
        oxygen_class ==
          "Both conditions" ~
          0.85,
        
        oxygen_class ==
          "Oxygen-associated only" ~
          1.15,
        
        oxygen_class ==
          "Anoxic-compatible only" ~
          1.05,
        
        TRUE ~
          0.75
      )
    )
}


# ============================================================
# 24. SOURCE AND PRODUCT SUMMARIES
# ============================================================

source_summary <- source_reference %>%
  dplyr::left_join(
    source_support_collapsed,
    by =
      "process"
  ) %>%
  dplyr::left_join(
    source_gene_counts,
    by = c(
      "process" =
        "new_process"
    )
  ) %>%
  dplyr::mutate(
    n_supporting_Hypoxia = tidyr::replace_na(
      n_supporting_Hypoxia,
      0L
    ),
    
    n_supporting_Anoxia = tidyr::replace_na(
      n_supporting_Anoxia,
      0L
    ),
    
    supported_Hypoxia = tidyr::replace_na(
      supported_Hypoxia,
      FALSE
    ),
    
    supported_Anoxia = tidyr::replace_na(
      supported_Anoxia,
      FALSE
    ),
    
    oxygen_class = tidyr::replace_na(
      oxygen_class,
      "Not supported"
    ),
    
    gene_count = tidyr::replace_na(
      gene_count,
      0L
    ),
    
    source_group_order =
      match(
        source_group,
        source_group_order
      ),
    
    base_color =
      unname(
        source_group_colors[
          source_group
        ]
      )
  ) %>%
  add_appearance() %>%
  dplyr::mutate(
    display_label = paste0(
      process,
      
      dplyr::if_else(
        prevalence_label ==
          "",
        "",
        paste0(
          " (",
          prevalence_label,
          ")"
        )
      )
    )
  ) %>%
  dplyr::arrange(
    source_group_order,
    source_order
  )


product_summary <- tibble::tibble(
  process =
    product_order,
  
  product_order_number =
    seq_along(
      product_order
    )
) %>%
  dplyr::left_join(
    product_support_collapsed,
    by =
      "process"
  ) %>%
  dplyr::left_join(
    product_gene_counts,
    by =
      "process"
  ) %>%
  dplyr::mutate(
    n_supporting_Hypoxia = tidyr::replace_na(
      n_supporting_Hypoxia,
      0L
    ),
    
    n_supporting_Anoxia = tidyr::replace_na(
      n_supporting_Anoxia,
      0L
    ),
    
    supported_Hypoxia = tidyr::replace_na(
      supported_Hypoxia,
      FALSE
    ),
    
    supported_Anoxia = tidyr::replace_na(
      supported_Anoxia,
      FALSE
    ),
    
    oxygen_class = tidyr::replace_na(
      oxygen_class,
      "Not supported"
    ),
    
    gene_count = tidyr::replace_na(
      gene_count,
      0L
    ),
    
    base_color =
      unname(
        product_colors[
          process
        ]
      )
  ) %>%
  add_appearance() %>%
  dplyr::mutate(
    display_label = paste0(
      process,
      
      dplyr::if_else(
        prevalence_label ==
          "",
        "",
        paste0(
          " (",
          prevalence_label,
          ")"
        )
      )
    )
  ) %>%
  dplyr::filter(
    gene_count >
      0L,
    
    oxygen_class !=
      "Not supported"
  ) %>%
  dplyr::arrange(
    product_order_number
  )


if (nrow(product_summary) == 0) {
  stop(
    "No gene-supported products remain after filtering."
  )
}


readr::write_tsv(
  source_summary,
  file.path(
    output_directory,
    "detailed_source_summary.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  product_summary,
  file.path(
    output_directory,
    "product_summary.tsv"
  ),
  na = "NA"
)


# ============================================================
# 25. STACKING HELPER
# ============================================================

make_weighted_stack <- function(
    weights,
    y_min,
    y_max,
    gap,
    extra_gap_after =
      integer(),
    extra_gap_size =
      source_group_gap
) {
  
  n_items <- length(
    weights
  )
  
  
  if (n_items == 0) {
    return(
      tibble::tibble(
        item_index = integer(),
        ymin = double(),
        ymax = double(),
        ymid = double()
      )
    )
  }
  
  
  available_height <- (
    y_max -
      y_min
  ) -
    max(
      n_items -
        1,
      0
    ) *
    gap -
    length(
      extra_gap_after
    ) *
    extra_gap_size
  
  
  if (available_height <= 0) {
    stop(
      "The requested gaps consume the available plotting height."
    )
  }
  
  
  heights <- weights /
    sum(
      weights
    ) *
    available_height
  
  
  ymin_values <-
    numeric(
      n_items
    )
  
  
  ymax_values <-
    numeric(
      n_items
    )
  
  
  current_y <-
    y_max
  
  
  for (
    i in
    seq_len(
      n_items
    )
  ) {
    
    ymax_values[i] <-
      current_y
    
    
    ymin_values[i] <-
      current_y -
      heights[i]
    
    
    current_y <-
      ymin_values[i]
    
    
    if (i < n_items) {
      current_y <-
        current_y -
        gap
    }
    
    
    if (i %in% extra_gap_after) {
      current_y <-
        current_y -
        extra_gap_size
    }
  }
  
  
  tibble::tibble(
    item_index =
      seq_len(
        n_items
      ),
    
    ymin =
      ymin_values,
    
    ymax =
      ymax_values,
    
    ymid =
      (
        ymin_values +
          ymax_values
      ) /
      2
  )
}


# ============================================================
# 26. BUILD STACKS
# ============================================================

sources <- source_summary %>%
  dplyr::mutate(
    item_index =
      dplyr::row_number()
  )


products <- product_summary %>%
  dplyr::mutate(
    item_index =
      dplyr::row_number()
  )


source_group_boundaries <- sources %>%
  dplyr::group_by(
    source_group_order
  ) %>%
  dplyr::summarise(
    last_index =
      max(
        item_index
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::filter(
    source_group_order <
      max(
        source_group_order
      )
  ) %>%
  dplyr::pull(
    last_index
  )


source_outer_stack <- make_weighted_stack(
  sources$display_weight,
  outer_y_min,
  outer_y_max,
  ribbon_gap,
  source_group_boundaries,
  source_group_gap
)


source_fungi_stack <- make_weighted_stack(
  sources$display_weight,
  fungi_y_min,
  fungi_y_max,
  ribbon_gap *
    0.32,
  source_group_boundaries,
  source_group_gap *
    0.32
)


product_outer_stack <- make_weighted_stack(
  products$display_weight,
  outer_y_min,
  outer_y_max,
  ribbon_gap,
  integer(),
  0
)


product_fungi_stack <- make_weighted_stack(
  products$display_weight,
  fungi_y_min,
  fungi_y_max,
  ribbon_gap *
    0.32,
  integer(),
  0
)


sources <- sources %>%
  dplyr::left_join(
    source_outer_stack %>%
      dplyr::rename(
        outer_ymin =
          ymin,
        
        outer_ymax =
          ymax,
        
        outer_ymid =
          ymid
      ),
    
    by =
      "item_index"
  ) %>%
  dplyr::left_join(
    source_fungi_stack %>%
      dplyr::rename(
        fungi_ymin =
          ymin,
        
        fungi_ymax =
          ymax,
        
        fungi_ymid =
          ymid
      ),
    
    by =
      "item_index"
  )


products <- products %>%
  dplyr::left_join(
    product_outer_stack %>%
      dplyr::rename(
        outer_ymin =
          ymin,
        
        outer_ymax =
          ymax,
        
        outer_ymid =
          ymid
      ),
    
    by =
      "item_index"
  ) %>%
  dplyr::left_join(
    product_fungi_stack %>%
      dplyr::rename(
        fungi_ymin =
          ymin,
        
        fungi_ymax =
          ymax,
        
        fungi_ymid =
          ymid
      ),
    
    by =
      "item_index"
  )


# ============================================================
# 27. RIBBON POLYGON HELPER
# ============================================================

make_ribbon_polygon <- function(
    x0,
    x1,
    y0_bottom,
    y0_top,
    y1_bottom,
    y1_top,
    ribbon_id,
    base_color,
    fill_alpha,
    outline_linetype,
    outline_width,
    n_points =
      180
) {
  
  t <- seq(
    0,
    1,
    length.out =
      n_points
  )
  
  
  horizontal_distance <-
    x1 -
    x0
  
  
  control_x1 <-
    x0 +
    0.25 *
    horizontal_distance
  
  
  control_x2 <-
    x0 +
    0.75 *
    horizontal_distance
  
  
  bezier_x <- function() {
    
    (
      1 -
        t
    )^3 *
      x0 +
      3 *
      (
        1 -
          t
      )^2 *
      t *
      control_x1 +
      3 *
      (
        1 -
          t
      ) *
      t^2 *
      control_x2 +
      t^3 *
      x1
  }
  
  
  bezier_y <- function(
    start_y,
    end_y
  ) {
    
    (
      1 -
        t
    )^3 *
      start_y +
      3 *
      (
        1 -
          t
      )^2 *
      t *
      start_y +
      3 *
      (
        1 -
          t
      ) *
      t^2 *
      end_y +
      t^3 *
      end_y
  }
  
  
  x_forward <-
    bezier_x()
  
  
  tibble::tibble(
    ribbon_id =
      ribbon_id,
    
    x = c(
      x_forward,
      rev(
        x_forward
      )
    ),
    
    y = c(
      bezier_y(
        y0_top,
        y1_top
      ),
      
      rev(
        bezier_y(
          y0_bottom,
          y1_bottom
        )
      )
    ),
    
    base_color =
      base_color,
    
    fill_alpha =
      fill_alpha,
    
    outline_linetype =
      outline_linetype,
    
    outline_width =
      outline_width
  )
}


# ============================================================
# 28. CREATE RIBBONS
# ============================================================

source_ribbons <- purrr::pmap_dfr(
  list(
    sources$item_index,
    sources$outer_ymin,
    sources$outer_ymax,
    sources$fungi_ymin,
    sources$fungi_ymax,
    sources$base_color,
    sources$fill_alpha,
    sources$outline_linetype,
    sources$outline_width
  ),
  
  function(
    item_index,
    outer_ymin,
    outer_ymax,
    fungi_ymin,
    fungi_ymax,
    base_color,
    fill_alpha,
    outline_linetype,
    outline_width
  ) {
    
    make_ribbon_polygon(
      source_x_right,
      fungi_x_left,
      outer_ymin,
      outer_ymax,
      fungi_ymin,
      fungi_ymax,
      paste0(
        "source_",
        item_index
      ),
      base_color,
      fill_alpha,
      outline_linetype,
      outline_width
    )
  }
)


product_ribbons <- purrr::pmap_dfr(
  list(
    products$item_index,
    products$fungi_ymin,
    products$fungi_ymax,
    products$outer_ymin,
    products$outer_ymax,
    products$base_color,
    products$fill_alpha,
    products$outline_linetype,
    products$outline_width
  ),
  
  function(
    item_index,
    fungi_ymin,
    fungi_ymax,
    outer_ymin,
    outer_ymax,
    base_color,
    fill_alpha,
    outline_linetype,
    outline_width
  ) {
    
    make_ribbon_polygon(
      fungi_x_right,
      product_x_left,
      fungi_ymin,
      fungi_ymax,
      outer_ymin,
      outer_ymax,
      paste0(
        "product_",
        item_index
      ),
      base_color,
      fill_alpha,
      outline_linetype,
      outline_width
    )
  }
)


# ============================================================
# 29. BUILD BLOCK AND LABEL TABLES
# ============================================================

source_blocks <- sources %>%
  dplyr::transmute(
    source_group,
    source_group_order,
    process,
    display_label,
    gene_count,
    oxygen_class,
    
    xmin =
      source_x_left,
    
    xmax =
      source_x_right,
    
    ymin =
      outer_ymin,
    
    ymax =
      outer_ymax,
    
    ymid =
      outer_ymid,
    
    base_color,
    fill_alpha,
    outline_linetype,
    outline_width
  )


product_blocks <- products %>%
  dplyr::transmute(
    process,
    display_label,
    gene_count,
    oxygen_class,
    
    xmin =
      product_x_left,
    
    xmax =
      product_x_right,
    
    ymin =
      outer_ymin,
    
    ymax =
      outer_ymax,
    
    ymid =
      outer_ymid,
    
    base_color,
    fill_alpha,
    outline_linetype,
    outline_width
  )


fungi_block <- tibble::tibble(
  xmin =
    fungi_x_left,
  
  xmax =
    fungi_x_right,
  
  ymin =
    fungi_y_min,
  
  ymax =
    fungi_y_max,
  
  ymid =
    (
      fungi_y_min +
        fungi_y_max
    ) /
    2,
  
  label =
    "Facultatively anaerobic fungi\n(5 genomes)"
)


source_group_labels <- source_blocks %>%
  dplyr::group_by(
    source_group,
    source_group_order
  ) %>%
  dplyr::summarise(
    group_ymin =
      min(
        ymin
      ),
    
    group_ymax =
      max(
        ymax
      ),
    
    group_ymid =
      (
        group_ymin +
          group_ymax
      ) /
      2,
    
    group_color =
      unique(
        base_color
      )[[1]],
    
    .groups =
      "drop"
  ) %>%
  dplyr::mutate(
    label_x =
      group_label_x
  )


# ============================================================
# 30. BUILD CONCEPTUAL ECOLOGICAL ARROWS
# ============================================================

coal_group <- source_group_labels %>%
  dplyr::filter(
    source_group ==
      "Coal-associated organic matter"
  )


dissolved_group <- source_group_labels %>%
  dplyr::filter(
    source_group ==
      "Dissolved low-molecular-weight intermediates"
  )


biofilm_group <- source_group_labels %>%
  dplyr::filter(
    source_group ==
      "Biofilm-derived biomass and polymers"
  )


conceptual_arrows <- tibble::tibble(
  x = c(
    conceptual_arrow_x,
    conceptual_arrow_x
  ),
  
  y = c(
    coal_group$group_ymin -
      0.006,
    
    dissolved_group$group_ymin -
      0.006
  ),
  
  xend = c(
    conceptual_arrow_x,
    conceptual_arrow_x
  ),
  
  yend = c(
    dissolved_group$group_ymax +
      0.006,
    
    biofilm_group$group_ymax +
      0.006
  ),
  
  label = c(
    "Solubilization /\nfermentation",
    
    "Assimilation /\nnecromass formation"
  )
)


conceptual_arrow_labels <- conceptual_arrows %>%
  dplyr::mutate(
    label_x =
      x -
      0.006,
    
    label_y =
      (
        y +
          yend
      ) /
      2
  )


# ============================================================
# 31. BUILD CONTINUOUS WIDTH-TRANSFORMATION GUIDE
#
# The two sides are normalized separately. This is a qualitative
# transformation guide, not a common exact width ruler.
# ============================================================

width_scale_min_count <-
  10


width_scale_max_count <-
  600


width_scale_counts <- seq(
  width_scale_min_count,
  width_scale_max_count,
  length.out =
    300
)


width_scale_transformed <- transform_count(
  width_scale_counts
)


width_scale_normalized <- scales::rescale(
  width_scale_transformed,
  
  to = c(
    0.004,
    0.035
  )
)


width_scale_x <- seq(
  0.665,
  0.805,
  length.out =
    length(
      width_scale_counts
    )
)


width_scale_center_y <-
  0.105


width_scale_polygon <- tibble::tibble(
  x = c(
    width_scale_x,
    rev(
      width_scale_x
    )
  ),
  
  y = c(
    width_scale_center_y +
      width_scale_normalized /
      2,
    
    rev(
      width_scale_center_y -
        width_scale_normalized /
        2
    )
  )
)


width_scale_ticks <- tibble::tibble(
  gene_count = c(
    10,
    100,
    300,
    600
  )
) %>%
  dplyr::mutate(
    transformed =
      transform_count(
        gene_count
      ),
    
    x =
      scales::rescale(
        transformed,
        
        from =
          range(
            width_scale_transformed
          ),
        
        to =
          range(
            width_scale_x
          )
      ),
    
    tick_y0 =
      width_scale_center_y -
      0.027,
    
    tick_y1 =
      width_scale_center_y -
      0.039,
    
    label_y =
      width_scale_center_y -
      0.052,
    
    label =
      scales::comma(
        gene_count
      )
  )


# ============================================================
# 32. BUILD MAIN PLOT
# ============================================================

p_single <- ggplot2::ggplot() +
  
  ggplot2::geom_polygon(
    data =
      source_ribbons,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y,
      
      group =
        ribbon_id,
      
      fill =
        base_color,
      
      alpha =
        fill_alpha,
      
      color =
        base_color,
      
      linetype =
        outline_linetype,
      
      linewidth =
        outline_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_polygon(
    data =
      product_ribbons,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y,
      
      group =
        ribbon_id,
      
      fill =
        base_color,
      
      alpha =
        fill_alpha,
      
      color =
        base_color,
      
      linetype =
        outline_linetype,
      
      linewidth =
        outline_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::scale_fill_identity() +
  ggplot2::scale_color_identity() +
  ggplot2::scale_alpha_identity() +
  ggplot2::scale_linetype_identity() +
  ggplot2::scale_linewidth_identity() +
  
  ggplot2::geom_rect(
    data =
      source_blocks,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax,
      
      fill =
        base_color,
      
      alpha =
        fill_alpha,
      
      color =
        base_color,
      
      linetype =
        outline_linetype,
      
      linewidth =
        outline_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_rect(
    data =
      product_blocks,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax,
      
      fill =
        base_color,
      
      alpha =
        fill_alpha,
      
      color =
        base_color,
      
      linetype =
        outline_linetype,
      
      linewidth =
        outline_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_rect(
    data =
      fungi_block,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax
    ),
    
    fill =
      fungi_color,
    
    color =
      "white",
    
    linewidth =
      1,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_segment(
    data =
      conceptual_arrows,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y,
      
      xend =
        xend,
      
      yend =
        yend
    ),
    
    color =
      "grey20",
    
    linewidth =
      0.85,
    
    linetype =
      "dashed",
    
    arrow =
      grid::arrow(
        length =
          grid::unit(
            2.4,
            "mm"
          ),
        
        type =
          "closed"
      ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      conceptual_arrow_labels,
    
    mapping = ggplot2::aes(
      x =
        label_x,
      
      y =
        label_y,
      
      label =
        label
    ),
    
    angle =
      90,
    
    hjust =
      0.5,
    
    vjust =
      1,
    
    size =
      2.5,
    
    color =
      "grey25",
    
    fontface =
      "italic",
    
    lineheight =
      0.88,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      source_group_labels,
    
    mapping = ggplot2::aes(
      x =
        label_x,
      
      y =
        group_ymid,
      
      label =
        source_group,
      
      color =
        group_color
    ),
    
    angle =
      90,
    
    fontface =
      "bold",
    
    size =
      3.5,
    
    lineheight =
      0.9,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      source_blocks,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        display_label
    ),
    
    color =
      "grey10",
    
    fontface =
      "bold",
    
    size =
      1.95,
    
    lineheight =
      0.80,
    
    check_overlap =
      FALSE,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      product_blocks,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        display_label
    ),
    
    color =
      "grey10",
    
    fontface =
      "bold",
    
    size =
      2.4,
    
    lineheight =
      0.84,
    
    check_overlap =
      FALSE,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      fungi_block,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        label
    ),
    
    color =
      "white",
    
    fontface =
      "bold",
    
    size =
      4.2,
    
    lineheight =
      0.92,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      mean(
        range(
          width_scale_x
        )
      ),
    
    y =
      width_scale_center_y +
      0.048,
    
    label =
      "Matched candidate proteins",
    
    fontface =
      "bold",
    
    size =
      3.2,
    
    color =
      "grey20"
  ) +
  
  ggplot2::geom_polygon(
    data =
      width_scale_polygon,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y
    ),
    
    fill =
      "grey45",
    
    color =
      "grey20",
    
    linewidth =
      0.45,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_segment(
    data =
      width_scale_ticks,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      xend =
        x,
      
      y =
        tick_y0,
      
      yend =
        tick_y1
    ),
    
    color =
      "grey20",
    
    linewidth =
      0.45,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::geom_text(
    data =
      width_scale_ticks,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        label_y,
      
      label =
        label
    ),
    
    size =
      2.7,
    
    color =
      "grey20",
    
    vjust =
      1,
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      (
        source_x_left +
          source_x_right
      ) /
      2,
    
    y =
      -0.055,
    
    label =
      "Candidate source processes",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      (
        fungi_x_left +
          fungi_x_right
      ) /
      2,
    
    y =
      -0.055,
    
    label =
      "Fungal community",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      (
        product_x_left +
          product_x_right
      ) /
      2,
    
    y =
      -0.055,
    
    label =
      "Candidate products",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::coord_cartesian(
    xlim = c(
      -0.005,
      1.005
    ),
    
    ylim = c(
      -0.075,
      1.01
    ),
    
    clip =
      "off"
  ) +
  
  ggplot2::labs(
    title =
      "Conceptual coal-seam food web and fungal genomic potential",
    
    subtitle = paste0(
      "Detailed source categories are grouped into coal-associated matter, ",
      "dissolved intermediates, and biofilm-derived material"
    ),
    
    caption = paste0(
      "Vertical labels identify the three ecological source groups. Dashed arrows ",
      "from coal-associated organic matter to dissolved intermediates and then to ",
      "biofilm-derived material are hypothesized ecological transfers, not transformations ",
      "established by fungal genomes alone. Solid flows indicate support under both ",
      "hypoxic and anoxic-compatible analyses. Pale solid outlines indicate oxygen-associated-only ",
      "support; dashed outlines indicate anoxic-compatible-only support; dotted outlines ",
      "indicate no qualifying support. Products without matched-gene support are omitted. ",
      "Ribbon widths reflect matched candidate proteins independently associated with ",
      "source-processing potential on the left and product-forming potential on the right. ",
      "The two sides are normalized separately and should not be compared quantitatively. ",
      "The 10–600 taper illustrates the ",
      width_transformation,
      " transformation but is not an exact physical ruler for both sides. Width does not ",
      "represent expression or metabolic flux. Several ecological categories reuse broader ",
      "annotation evidence and require substrate-specific validation. CO2 combines respiratory ",
      "and fermentative routes. H2O2 is a preliminary oxygen-dependent oxidase screen."
    )
  ) +
  
  ggplot2::theme_void(
    base_size =
      11
  ) +
  
  ggplot2::theme(
    plot.title =
      ggplot2::element_text(
        face =
          "bold",
        
        size =
          17
      ),
    
    plot.subtitle =
      ggplot2::element_text(
        size =
          11,
        
        color =
          "grey30"
      ),
    
    plot.caption =
      ggplot2::element_text(
        size =
          8.2,
        
        hjust =
          0
      ),
    
    plot.margin =
      ggplot2::margin(
        25,
        60,
        65,
        85
      )
  )


# ============================================================
# 33. BUILD CONDITION-SUPPORT LEGEND
# ============================================================

appearance_levels <- c(
  "Both conditions",
  "Oxygen-associated only",
  "Anoxic-compatible only",
  "Not supported"
)


appearance_legend <- tibble::tibble(
  oxygen_class = factor(
    appearance_levels,
    levels =
      appearance_levels
  ),
  
  x =
    1,
  
  y =
    1
)


p_appearance_legend <- ggplot2::ggplot(
  appearance_legend,
  
  mapping = ggplot2::aes(
    x =
      x,
    
    y =
      y,
    
    fill =
      oxygen_class,
    
    color =
      oxygen_class,
    
    linetype =
      oxygen_class
  )
) +
  
  ggplot2::geom_point(
    shape =
      22,
    
    size =
      6,
    
    stroke =
      1.2
  ) +
  
  ggplot2::scale_fill_manual(
    values = c(
      "Both conditions" =
        "#4C78A8",
      
      "Oxygen-associated only" =
        scales::alpha(
          "#4C78A8",
          0.10
        ),
      
      "Anoxic-compatible only" =
        scales::alpha(
          "#4C78A8",
          0.18
        ),
      
      "Not supported" =
        scales::alpha(
          "#808080",
          0.03
        )
    ),
    
    name =
      "Condition support"
  ) +
  
  ggplot2::scale_color_manual(
    values = c(
      "Both conditions" =
        "#4C78A8",
      
      "Oxygen-associated only" =
        "#4C78A8",
      
      "Anoxic-compatible only" =
        "#4C78A8",
      
      "Not supported" =
        "#808080"
    ),
    
    name =
      "Condition support"
  ) +
  
  ggplot2::scale_linetype_manual(
    values = c(
      "Both conditions" =
        "solid",
      
      "Oxygen-associated only" =
        "solid",
      
      "Anoxic-compatible only" =
        "dashed",
      
      "Not supported" =
        "dotted"
    ),
    
    name =
      "Condition support"
  ) +
  
  ggplot2::guides(
    fill =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      ),
    
    color =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      ),
    
    linetype =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      )
  ) +
  
  ggplot2::coord_cartesian(
    xlim = c(
      2,
      3
    ),
    
    ylim = c(
      2,
      3
    )
  ) +
  
  ggplot2::theme_void() +
  
  ggplot2::theme(
    legend.position =
      "bottom",
    
    legend.title =
      ggplot2::element_text(
        face =
          "bold"
      )
  )


# ============================================================
# 34. COMBINE FIGURE AND LEGEND
# ============================================================

p_combined <- (
  p_single /
    p_appearance_legend
) +
  
  patchwork::plot_layout(
    heights = c(
      1,
      0.11
    )
  )


print(
  p_combined
)


# ============================================================
# 35. SAVE FIGURES
# ============================================================

png_file <- file.path(
  output_directory,
  "three_group_ecological_sankey.png"
)


pdf_file <- file.path(
  output_directory,
  "three_group_ecological_sankey.pdf"
)


svg_file <- file.path(
  output_directory,
  "three_group_ecological_sankey.svg"
)


ggplot2::ggsave(
  png_file,
  p_combined,
  width = 22,
  height = 15,
  dpi = 400,
  bg = "white"
)


ggplot2::ggsave(
  pdf_file,
  p_combined,
  width = 22,
  height = 15
)


ggplot2::ggsave(
  svg_file,
  p_combined,
  width = 22,
  height = 15
)


# ============================================================
# 36. SAVE SUPPORTING TABLES
# ============================================================

readr::write_tsv(
  source_blocks,
  file.path(
    output_directory,
    "detailed_source_blocks.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  source_group_labels,
  file.path(
    output_directory,
    "source_group_labels.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  product_blocks,
  file.path(
    output_directory,
    "product_blocks.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  conceptual_arrows,
  file.path(
    output_directory,
    "conceptual_group_transfers.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  width_scale_ticks %>%
    dplyr::select(
      gene_count,
      transformed,
      x
    ),
  
  file.path(
    output_directory,
    "ribbon_width_guide.tsv"
  ),
  
  na = "NA"
)


readr::write_tsv(
  protein_coverage,
  file.path(
    output_directory,
    "integrated_protein_coverage.tsv"
  ),
  na = "NA"
)


# ============================================================
# 37. FINAL SUMMARY
# ============================================================

cat(
  "\n============================================================\n",
  "RAW-ANNOTATION TO ECOLOGICAL SANKEY WORKFLOW COMPLETE\n",
  "============================================================\n",
  
  "Project directory:\n  ",
  project_directory,
  "\n\n",
  
  "Output directory:\n  ",
  output_directory,
  "\n\n",
  
  "Selected annotation files:\n  ",
  file.path(
    output_directory,
    "selected_annotation_files.tsv"
  ),
  "\n\n",
  
  "Integrated protein evidence:\n  ",
  file.path(
    output_directory,
    "integrated_protein_functional_evidence.tsv"
  ),
  "\n\n",
  
  "Per-genome process evidence:\n  ",
  file.path(
    output_directory,
    "full_process_evidence_by_genome.tsv"
  ),
  "\n\n",
  
  "Collapsed process prevalence:\n  ",
  file.path(
    output_directory,
    "collapsed_process_prevalence.tsv"
  ),
  "\n\n",
  
  "Detailed source summary:\n  ",
  file.path(
    output_directory,
    "detailed_source_summary.tsv"
  ),
  "\n\n",
  
  "Product summary:\n  ",
  file.path(
    output_directory,
    "product_summary.tsv"
  ),
  "\n\n",
  
  "PNG:\n  ",
  png_file,
  "\n\n",
  
  "PDF:\n  ",
  pdf_file,
  "\n\n",
  
  "SVG:\n  ",
  svg_file,
  "\n",
  sep = ""
)


```r
# ============================================================
# SPECTROSCOPY-INFORMED, CONFIDENCE-AWARE FUNGAL SANKEY
#
# Structure:
#
#   spectroscopy-supported coal fractions
#                       \
#   dissolved organic intermediates
#                         -> fungal community -> candidate products
#   biofilm-derived material
#                       /
#
# This script combines:
#
#   1. Raman/FTIR evidence for bulk coal functional-group classes.
#   2. Confidence-aware fungal source-processing annotations.
#   3. Confidence-aware fungal product-forming annotations.
#
# IMPORTANT INTERPRETATION
#
#   Raman and FTIR support bulk structural or functional-group
#   classes; they do not identify individual bioavailable compounds.
#
#   Source-processing and product-forming capacities are shown
#   independently. The plot does not assert that a specific source
#   is converted into a specific product.
#
#   Ribbon width reflects unique Higher- or Moderate-confidence
#   matched proteins. Preliminary-only matches are excluded.
#
#   Spectroscopy evidence affects source labels and borders, not
#   ribbon width.
#
#   The supplied report interprets the coal as low-to-medium
#   volatile bituminous. This script therefore uses "coal" rather
#   than "lignite" in the figure.
#
# Inputs:
#
#   confidence_aware_fungal_process_analysis/
#     full_process_evidence_by_genome.tsv
#     protein_process_confidence_matches.tsv
#
# Outputs:
#
#   spectroscopy_informed_fungal_sankey.png
#   spectroscopy_informed_fungal_sankey.pdf
#   spectroscopy_informed_fungal_sankey.svg
#   coal_spectroscopy_evidence.tsv
#   coal_bulk_parameters.tsv
#   spectroscopy_informed_source_summary.tsv
#   spectroscopy_informed_product_summary.tsv
#
# No use of first().
# No use of ggalluvial.
# ============================================================


# ============================================================
# 1. USER SETTINGS
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"


analysis_directory <- file.path(
  project_directory,
  "confidence_aware_fungal_process_analysis"
)


evidence_file <- file.path(
  analysis_directory,
  "full_process_evidence_by_genome.tsv"
)


protein_match_file <- file.path(
  analysis_directory,
  "protein_process_confidence_matches.tsv"
)


output_directory <- file.path(
  analysis_directory,
  "spectroscopy_informed_ecological_sankey"
)


dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


qualifying_match_confidence <- c(
  "Higher confidence",
  "Moderate confidence"
)


# Choices:
#   "linear"
#   "sqrt"
#   "log1p"
width_transformation <-
  "sqrt"


minimum_display_weight <-
  0.50


maximum_display_weight <-
  4.00


# ============================================================
# 2. FIGURE COORDINATES
# ============================================================

group_label_x <-
  0.006


source_x_left <-
  0.045


source_x_right <-
  0.215


fungi_x_left <-
  0.465


fungi_x_right <-
  0.595


product_x_left <-
  0.885


product_x_right <-
  0.995


outer_y_min <-
  0.005


outer_y_max <-
  0.995


fungi_y_min <-
  0.225


fungi_y_max <-
  0.775


source_gap <-
  0.009


source_group_gap <-
  0.060


product_gap <-
  0.018


# ============================================================
# 3. PACKAGES
# ============================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "readr",
  "stringr",
  "tibble",
  "ggplot2",
  "scales",
  "patchwork"
)


missing_packages <- required_packages[
  !vapply(
    required_packages,
    function(package_name) {
      requireNamespace(
        package_name,
        quietly = TRUE
      )
    },
    FUN.VALUE = logical(1)
  )
]


if (length(missing_packages) > 0) {
  install.packages(
    missing_packages
  )
}


library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)
library(ggplot2)
library(scales)
library(patchwork)


# ============================================================
# 4. LOAD AND VALIDATE CONFIDENCE-AWARE INPUTS
# ============================================================

if (!file.exists(evidence_file)) {
  stop(
    paste0(
      "Evidence file was not found:\n",
      evidence_file
    )
  )
}


if (!file.exists(protein_match_file)) {
  stop(
    paste0(
      "Protein/process confidence-match file was not found:\n",
      protein_match_file
    )
  )
}


full_process_evidence <- readr::read_tsv(
  evidence_file,
  show_col_types = FALSE
)


protein_process_matches <- readr::read_tsv(
  protein_match_file,
  show_col_types = FALSE
)


required_evidence_columns <- c(
  "condition",
  "genome",
  "process_side",
  "display_group",
  "process",
  "evidence_class"
)


missing_evidence_columns <- setdiff(
  required_evidence_columns,
  names(
    full_process_evidence
  )
)


if (length(missing_evidence_columns) > 0) {
  stop(
    paste0(
      "Evidence file is missing required columns:\n",
      paste(
        missing_evidence_columns,
        collapse = "\n"
      )
    )
  )
}


required_match_columns <- c(
  "condition",
  "genome",
  "protein_id",
  "process_side",
  "display_group",
  "process",
  "match_confidence"
)


missing_match_columns <- setdiff(
  required_match_columns,
  names(
    protein_process_matches
  )
)


if (length(missing_match_columns) > 0) {
  stop(
    paste0(
      "Protein/process match file is missing required columns:\n",
      paste(
        missing_match_columns,
        collapse = "\n"
      )
    )
  )
}


full_process_evidence <- full_process_evidence %>%
  dplyr::mutate(
    condition =
      as.character(
        condition
      ),
    
    genome =
      as.character(
        genome
      ),
    
    process_side =
      as.character(
        process_side
      ),
    
    process =
      as.character(
        process
      ),
    
    evidence_class =
      as.character(
        evidence_class
      )
  )


protein_process_matches <- protein_process_matches %>%
  dplyr::mutate(
    condition =
      as.character(
        condition
      ),
    
    genome =
      as.character(
        genome
      ),
    
    protein_id =
      as.character(
        protein_id
      ),
    
    process_side =
      as.character(
        process_side
      ),
    
    process =
      as.character(
        process
      ),
    
    match_confidence =
      as.character(
        match_confidence
      )
  )


# ============================================================
# 5. SPECTROSCOPY EVIDENCE
#
# Peak values are taken from the supplied USGS report.
# ============================================================

coal_spectroscopy_evidence <- tibble::tribble(
  ~source_group,
  ~source_process,
  ~spectroscopy,
  ~peak_cm1,
  ~assignment,
  ~spectroscopy_evidence,
  ~oxygen_mechanism,
  ~interpretation,
  
  "Spectroscopy-supported coal fractions",
  "Disordered aromatic carbon",
  "Raman",
  "1210; 1367; 1587",
  "D4, D1, and G bands",
  "Direct bulk structural evidence",
  "Oxygen-dependent",
  paste0(
    "Disordered aromatic framework. Extensive fungal oxidation ",
    "is most defensible under oxygen availability."
  ),
  
  "Spectroscopy-supported coal fractions",
  "Aromatic / sp2 carbon",
  "FTIR",
  "1613",
  "C=C stretching",
  "Direct functional-group evidence",
  "Oxygen-dependent",
  paste0(
    "Aromatic or conjugated carbon. Ring oxidation and cleavage ",
    "are primarily oxygen-dependent in characterized fungi."
  ),
  
  "Spectroscopy-supported coal fractions",
  "Carbonyl-bearing structures",
  "FTIR",
  "1682",
  "C=O stretching",
  "Direct functional-group evidence",
  "Route-dependent / uncertain",
  paste0(
    "Could include acids, aldehydes, ketones, esters, or conjugated ",
    "carbonyls. Bioavailability and compound identity are unresolved."
  ),
  
  "Spectroscopy-supported coal fractions",
  "Aliphatic CH2 / CH3 structures",
  "FTIR",
  "1377; 1446; 2849-2953",
  "CH3 bend, CH2 bend, and CH stretching",
  "Direct functional-group evidence",
  "Route-dependent / uncertain",
  paste0(
    "Could include accessible aliphatic side chains or ester-linked ",
    "structures. Bulk FTIR does not establish bioavailability."
  ),
  
  "Spectroscopy-supported coal fractions",
  "Hydroxyl-bearing structures",
  "FTIR",
  "3000-3500",
  "Broad O-H stretching",
  "Direct functional-group evidence",
  "Route-dependent / uncertain",
  paste0(
    "May include alcoholic, phenolic, carboxylic, mineral, or ",
    "water-associated hydroxyl groups."
  ),
  
  "Spectroscopy-supported coal fractions",
  "Potentially water-extractable oxygenates",
  "Interpretation",
  NA_character_,
  "Possible acids, alcohols, aldehydes, ketones, and phenolics",
  "Inferred from bulk functional groups",
  "Oxygen-independent / anoxic-compatible",
  paste0(
    "Candidate substrate pool only if compounds are already soluble. ",
    "Requires leachate chemistry for confirmation."
  )
)


coal_bulk_parameters <- tibble::tribble(
  ~sample,
  ~RBS_cm1,
  ~G_FWHM_cm1,
  ~A_factor,
  ~C_factor,
  ~branching_ratio,
  
  "Reference coal",
  220,
  90,
  0.26,
  0.10,
  5.79,
  
  "Irradiated coal",
  221,
  93,
  0.18,
  0.09,
  5.20
)


readr::write_tsv(
  coal_spectroscopy_evidence,
  file.path(
    output_directory,
    "coal_spectroscopy_evidence.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  coal_bulk_parameters,
  file.path(
    output_directory,
    "coal_bulk_parameters.tsv"
  ),
  na = "NA"
)


# ============================================================
# 6. SOURCE GROUPS AND COLORS
# ============================================================

source_group_order <- c(
  "Spectroscopy-supported coal fractions",
  "Dissolved low-molecular-weight intermediates",
  "Biofilm-derived biomass and polymers"
)


source_group_colors <- c(
  "Spectroscopy-supported coal fractions" =
    "#646464",
  
  "Dissolved low-molecular-weight intermediates" =
    "#2A9D8F",
  
  "Biofilm-derived biomass and polymers" =
    "#8C5A2B"
)


# ============================================================
# 7. SOURCE DEFINITIONS
#
# spectroscopy_supported:
#   TRUE means the source process itself corresponds to a bulk
#   coal fraction identified by Raman or FTIR.
#
# Fungal annotation mappings are defined below.
# ============================================================

source_reference <- tibble::tribble(
  ~source_group,
  ~source_process,
  ~source_order,
  ~oxygen_mechanism,
  ~spectroscopy_supported,
  
  # ----------------------------------------------------------
  # SPECTROSCOPY-SUPPORTED COAL FRACTIONS
  # ----------------------------------------------------------
  
  "Spectroscopy-supported coal fractions",
  "Disordered aromatic carbon",
  1L,
  "Oxygen-dependent",
  TRUE,
  
  "Spectroscopy-supported coal fractions",
  "Aromatic / sp2 carbon",
  2L,
  "Oxygen-dependent",
  TRUE,
  
  "Spectroscopy-supported coal fractions",
  "Carbonyl-bearing structures",
  3L,
  "Route-dependent / uncertain",
  TRUE,
  
  "Spectroscopy-supported coal fractions",
  "Aliphatic CH2 / CH3 structures",
  4L,
  "Route-dependent / uncertain",
  TRUE,
  
  "Spectroscopy-supported coal fractions",
  "Hydroxyl-bearing structures",
  5L,
  "Route-dependent / uncertain",
  TRUE,
  
  "Spectroscopy-supported coal fractions",
  "Potentially water-extractable oxygenates",
  6L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  # ----------------------------------------------------------
  # DISSOLVED INTERMEDIATES
  # ----------------------------------------------------------
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble microbial metabolites",
  7L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Dissolved low-molecular-weight intermediates",
  "Small organic acids / oxygenates",
  8L,
  "Route-dependent / uncertain",
  FALSE,
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble sugars / sugar alcohols",
  9L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Dissolved low-molecular-weight intermediates",
  "Alcohols / aldehydes / ketones",
  10L,
  "Route-dependent / uncertain",
  FALSE,
  
  "Dissolved low-molecular-weight intermediates",
  "Soluble phenolics / aromatic acids",
  11L,
  "Route-dependent / uncertain",
  FALSE,
  
  # ----------------------------------------------------------
  # BIOFILM / NECROMASS
  # ----------------------------------------------------------
  
  "Biofilm-derived biomass and polymers",
  "Bacterial proteins / peptides",
  12L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "General bacterial EPS",
  13L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "PNAG / GlcNAc polymers",
  14L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Uronic-acid-rich EPS",
  15L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Fucose / rhamnose-rich EPS",
  16L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Peptidoglycan",
  17L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Membrane phospholipids",
  18L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "LPS components",
  19L,
  "Oxygen-independent / anoxic-compatible",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Extracellular DNA / nucleotides",
  20L,
  "Route-dependent / uncertain",
  FALSE,
  
  "Biofilm-derived biomass and polymers",
  "Dead microbial biomass / necromass",
  21L,
  "Oxygen-independent / anoxic-compatible",
  FALSE
)


# ============================================================
# 8. MAP SOURCES TO CONFIDENCE-AWARE ANNOTATION CATEGORIES
#
# These are compatibility mappings, not substrate-specific proof.
# ============================================================

source_mapping <- tibble::tribble(
  ~new_process,
  ~old_process,
  
  # ----------------------------------------------------------
  # SPECTROSCOPY-SUPPORTED COAL FRACTIONS
  # ----------------------------------------------------------
  
  "Disordered aromatic carbon",
  "Humic / lignin-like aromatic oxidation",
  
  "Disordered aromatic carbon",
  "Aromatic ring cleavage",
  
  "Aromatic / sp2 carbon",
  "Humic / lignin-like aromatic oxidation",
  
  "Aromatic / sp2 carbon",
  "P450-mediated aromatic oxidation",
  
  "Aromatic / sp2 carbon",
  "Aromatic ring cleavage",
  
  "Carbonyl-bearing structures",
  "Pre-oxidized aromatic intermediates",
  
  "Carbonyl-bearing structures",
  "Small organic acids / oxygenates",
  
  "Aliphatic CH2 / CH3 structures",
  "Membrane phospholipids",
  
  "Aliphatic CH2 / CH3 structures",
  "Terminal alkane oxidation",
  
  "Hydroxyl-bearing structures",
  "Pre-oxidized aromatic intermediates",
  
  "Hydroxyl-bearing structures",
  "Small organic acids / oxygenates",
  
  "Potentially water-extractable oxygenates",
  "Soluble microbial metabolites",
  
  "Potentially water-extractable oxygenates",
  "Small organic acids / oxygenates",
  
  # ----------------------------------------------------------
  # DISSOLVED INTERMEDIATES
  # ----------------------------------------------------------
  
  "Soluble microbial metabolites",
  "Soluble microbial metabolites",
  
  "Small organic acids / oxygenates",
  "Small organic acids / oxygenates",
  
  "Soluble sugars / sugar alcohols",
  "Soluble microbial metabolites",
  
  "Alcohols / aldehydes / ketones",
  "Small organic acids / oxygenates",
  
  "Alcohols / aldehydes / ketones",
  "Pre-oxidized aromatic intermediates",
  
  "Soluble phenolics / aromatic acids",
  "Pre-oxidized aromatic intermediates",
  
  # ----------------------------------------------------------
  # BIOFILM / NECROMASS
  # ----------------------------------------------------------
  
  "Bacterial proteins / peptides",
  "Bacterial proteins / peptides",
  
  "General bacterial EPS",
  "General bacterial EPS",
  
  "PNAG / GlcNAc polymers",
  "PNAG / GlcNAc polymers",
  
  "Uronic-acid-rich EPS",
  "Uronic-acid-rich EPS",
  
  "Fucose / rhamnose-rich EPS",
  "Fucose / rhamnose-rich EPS",
  
  "Peptidoglycan",
  "Peptidoglycan",
  
  "Membrane phospholipids",
  "Membrane phospholipids",
  
  "LPS components",
  "LPS components",
  
  "Extracellular DNA / nucleotides",
  "Soluble microbial metabolites",
  
  "Dead microbial biomass / necromass",
  "Bacterial proteins / peptides",
  
  "Dead microbial biomass / necromass",
  "Membrane phospholipids",
  
  "Dead microbial biomass / necromass",
  "Peptidoglycan"
)


# ============================================================
# 9. QUALIFY PROTEIN MATCHES
# ============================================================

qualifying_matches <- protein_process_matches %>%
  dplyr::filter(
    match_confidence %in%
      qualifying_match_confidence
  ) %>%
  dplyr::distinct(
    condition,
    genome,
    process_side,
    process,
    protein_id
  )


# ============================================================
# 10. SOURCE COUNTS
#
# The same genomic protein is deduplicated across condition.
# ============================================================

source_matches <- qualifying_matches %>%
  dplyr::filter(
    process_side ==
      "Substrate"
  ) %>%
  dplyr::inner_join(
    source_mapping,
    by = c(
      "process" =
        "old_process"
    )
  )


source_gene_counts <- source_matches %>%
  dplyr::distinct(
    genome,
    new_process,
    protein_id
  ) %>%
  dplyr::count(
    new_process,
    name =
      "qualifying_gene_count"
  )


source_gene_counts <- source_reference %>%
  dplyr::select(
    new_process =
      source_process
  ) %>%
  dplyr::distinct() %>%
  dplyr::left_join(
    source_gene_counts,
    by =
      "new_process"
  ) %>%
  dplyr::mutate(
    qualifying_gene_count = tidyr::replace_na(
      qualifying_gene_count,
      0L
    )
  )


source_summary <- source_reference %>%
  dplyr::left_join(
    source_gene_counts,
    by = c(
      "source_process" =
        "new_process"
    )
  ) %>%
  dplyr::left_join(
    coal_spectroscopy_evidence %>%
      dplyr::select(
        source_process,
        spectroscopy,
        peak_cm1,
        assignment,
        spectroscopy_evidence,
        interpretation
      ),
    
    by =
      "source_process"
  ) %>%
  dplyr::mutate(
    qualifying_gene_count = tidyr::replace_na(
      qualifying_gene_count,
      0L
    ),
    
    source_group_order =
      match(
        source_group,
        source_group_order
      ),
    
    source_color =
      unname(
        source_group_colors[
          source_group
        ]
      ),
    
    spectroscopy =
      tidyr::replace_na(
        spectroscopy,
        ""
      ),
    
    peak_cm1 =
      tidyr::replace_na(
        peak_cm1,
        ""
      ),
    
    spectroscopy_label = dplyr::case_when(
      spectroscopy_supported &
        spectroscopy != "" &
        peak_cm1 != "" ~
        paste0(
          spectroscopy,
          " ",
          peak_cm1,
          " cm\u207B\u00B9"
        ),
      
      spectroscopy_supported &
        spectroscopy != "" ~
        spectroscopy,
      
      TRUE ~
        ""
    )
  ) %>%
  dplyr::filter(
    qualifying_gene_count >
      0
  ) %>%
  dplyr::arrange(
    source_group_order,
    source_order
  )


# ============================================================
# 11. PRODUCT COUNTS AND COLORS
# ============================================================

product_order <- c(
  "CO2",
  "Ethanol",
  "Acetate",
  "Glycerol",
  "Lactate",
  "Succinate",
  "Formate",
  "H2O2",
  "H+ export"
)


product_colors <- c(
  "CO2" = "#3B6FB6",
  "Ethanol" = "#D64A4A",
  "Acetate" = "#F28E2B",
  "Glycerol" = "#59A14F",
  "Lactate" = "#B07AA1",
  "Succinate" = "#EDC948",
  "Formate" = "#9C755F",
  "H2O2" = "#D4A017",
  "H+ export" = "#6A4C93"
)


fungi_color <-
  "#243447"


co2_routes <- c(
  "Respiratory CO2",
  "Fermentative CO2",
  "CO2"
)


product_gene_counts_non_co2 <- qualifying_matches %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    !process %in%
      co2_routes
  ) %>%
  dplyr::distinct(
    genome,
    process,
    protein_id
  ) %>%
  dplyr::count(
    process,
    name =
      "qualifying_gene_count"
  )


product_gene_count_co2 <- qualifying_matches %>%
  dplyr::filter(
    process_side ==
      "Product",
    
    process %in%
      co2_routes
  ) %>%
  dplyr::distinct(
    genome,
    protein_id
  ) %>%
  dplyr::summarise(
    qualifying_gene_count =
      dplyr::n()
  ) %>%
  dplyr::mutate(
    process =
      "CO2"
  )


product_gene_counts <- dplyr::bind_rows(
  product_gene_counts_non_co2,
  product_gene_count_co2
)


product_mechanisms <- tibble::tribble(
  ~product,
  ~oxygen_mechanism,
  
  "CO2",
  "Route-dependent / uncertain",
  
  "Ethanol",
  "Oxygen-independent / anoxic-compatible",
  
  "Acetate",
  "Route-dependent / uncertain",
  
  "Glycerol",
  "Oxygen-independent / anoxic-compatible",
  
  "Lactate",
  "Oxygen-independent / anoxic-compatible",
  
  "Succinate",
  "Route-dependent / uncertain",
  
  "Formate",
  "Oxygen-independent / anoxic-compatible",
  
  "H2O2",
  "Oxygen-dependent",
  
  "H+ export",
  "Oxygen-independent / anoxic-compatible"
)


product_summary <- tibble::tibble(
  product =
    product_order,
  
  product_order_number =
    seq_along(
      product_order
    )
) %>%
  dplyr::left_join(
    product_gene_counts,
    by = c(
      "product" =
        "process"
    )
  ) %>%
  dplyr::left_join(
    product_mechanisms,
    by =
      "product"
  ) %>%
  dplyr::mutate(
    qualifying_gene_count = tidyr::replace_na(
      qualifying_gene_count,
      0L
    ),
    
    product_color =
      unname(
        product_colors[
          product
        ]
      )
  ) %>%
  dplyr::filter(
    qualifying_gene_count >
      0
  ) %>%
  dplyr::arrange(
    product_order_number
  )


if (nrow(source_summary) == 0) {
  stop(
    "No confidence-qualified source categories remain."
  )
}


if (nrow(product_summary) == 0) {
  stop(
    "No confidence-qualified products remain."
  )
}


# ============================================================
# 12. WIDTH TRANSFORMATION
# ============================================================

transform_count <- function(
    x
) {
  
  if (width_transformation == "linear") {
    return(
      as.numeric(
        x
      )
    )
  }
  
  
  if (width_transformation == "sqrt") {
    return(
      sqrt(
        as.numeric(
          x
        )
      )
    )
  }
  
  
  if (width_transformation == "log1p") {
    return(
      log1p(
        as.numeric(
          x
        )
      )
    )
  }
  
  
  stop(
    "Unknown width transformation."
  )
}


all_counts <- c(
  source_summary$qualifying_gene_count,
  product_summary$qualifying_gene_count
)


positive_transformed <- transform_count(
  all_counts[
    all_counts >
      0
  ]
)


minimum_transformed <- min(
  positive_transformed
)


maximum_transformed <- max(
  positive_transformed
)


scale_weight <- function(
    count
) {
  
  transformed <- transform_count(
    count
  )
  
  
  if (
    minimum_transformed ==
    maximum_transformed
  ) {
    return(
      rep(
        1,
        length(
          count
        )
      )
    )
  }
  
  
  minimum_display_weight +
    (
      transformed -
        minimum_transformed
    ) /
    (
      maximum_transformed -
        minimum_transformed
    ) *
    (
      maximum_display_weight -
        minimum_display_weight
    )
}


source_summary <- source_summary %>%
  dplyr::mutate(
    display_weight =
      scale_weight(
        qualifying_gene_count
      )
  )


product_summary <- product_summary %>%
  dplyr::mutate(
    display_weight =
      scale_weight(
        qualifying_gene_count
      )
  )


# ============================================================
# 13. MECHANISM APPEARANCE
# ============================================================

add_mechanism_appearance <- function(
    data
) {
  
  data %>%
    dplyr::mutate(
      fill_alpha = dplyr::case_when(
        oxygen_mechanism ==
          "Oxygen-independent / anoxic-compatible" ~
          0.86,
        
        oxygen_mechanism ==
          "Oxygen-dependent" ~
          0.14,
        
        TRUE ~
          0.24
      ),
      
      line_type = dplyr::case_when(
        oxygen_mechanism ==
          "Oxygen-independent / anoxic-compatible" ~
          "solid",
        
        oxygen_mechanism ==
          "Oxygen-dependent" ~
          "solid",
        
        TRUE ~
          "dashed"
      ),
      
      line_width = dplyr::case_when(
        oxygen_mechanism ==
          "Oxygen-independent / anoxic-compatible" ~
          0.55,
        
        oxygen_mechanism ==
          "Oxygen-dependent" ~
          0.95,
        
        TRUE ~
          0.85
      )
    )
}


source_summary <- source_summary %>%
  add_mechanism_appearance()


product_summary <- product_summary %>%
  add_mechanism_appearance()


readr::write_tsv(
  source_summary,
  file.path(
    output_directory,
    "spectroscopy_informed_source_summary.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  product_summary,
  file.path(
    output_directory,
    "spectroscopy_informed_product_summary.tsv"
  ),
  na = "NA"
)


# ============================================================
# 14. STACKING HELPER
# ============================================================

make_weighted_stack <- function(
    weights,
    y_min,
    y_max,
    gap,
    extra_gap_after =
      integer(),
    extra_gap_size =
      source_group_gap
) {
  
  n_items <- length(
    weights
  )
  
  
  if (n_items == 0) {
    return(
      tibble::tibble(
        item_index = integer(),
        ymin = double(),
        ymax = double(),
        ymid = double()
      )
    )
  }
  
  
  available_height <- (
    y_max -
      y_min
  ) -
    max(
      n_items -
        1,
      0
    ) *
    gap -
    length(
      extra_gap_after
    ) *
    extra_gap_size
  
  
  if (available_height <= 0) {
    stop(
      "Requested gaps consume the available plotting height."
    )
  }
  
  
  heights <- weights /
    sum(
      weights
    ) *
    available_height
  
  
  ymin_values <-
    numeric(
      n_items
    )
  
  
  ymax_values <-
    numeric(
      n_items
    )
  
  
  current_y <-
    y_max
  
  
  for (
    i in
    seq_len(
      n_items
    )
  ) {
    
    ymax_values[i] <-
      current_y
    
    
    ymin_values[i] <-
      current_y -
      heights[i]
    
    
    current_y <-
      ymin_values[i]
    
    
    if (i < n_items) {
      current_y <-
        current_y -
        gap
    }
    
    
    if (i %in% extra_gap_after) {
      current_y <-
        current_y -
        extra_gap_size
    }
  }
  
  
  tibble::tibble(
    item_index =
      seq_len(
        n_items
      ),
    
    ymin =
      ymin_values,
    
    ymax =
      ymax_values,
    
    ymid =
      (
        ymin_values +
          ymax_values
      ) /
      2
  )
}


# ============================================================
# 15. BUILD STACKS
# ============================================================

sources <- source_summary %>%
  dplyr::mutate(
    item_index =
      dplyr::row_number()
  )


products <- product_summary %>%
  dplyr::mutate(
    item_index =
      dplyr::row_number()
  )


source_group_boundaries <- sources %>%
  dplyr::group_by(
    source_group_order
  ) %>%
  dplyr::summarise(
    last_index =
      max(
        item_index
      ),
    
    .groups =
      "drop"
  ) %>%
  dplyr::filter(
    source_group_order <
      max(
        source_group_order
      )
  ) %>%
  dplyr::pull(
    last_index
  )


source_outer_stack <- make_weighted_stack(
  sources$display_weight,
  outer_y_min,
  outer_y_max,
  source_gap,
  source_group_boundaries,
  source_group_gap
)


source_fungi_stack <- make_weighted_stack(
  sources$display_weight,
  fungi_y_min,
  fungi_y_max,
  source_gap *
    0.32,
  source_group_boundaries,
  source_group_gap *
    0.32
)


product_outer_stack <- make_weighted_stack(
  products$display_weight,
  outer_y_min,
  outer_y_max,
  product_gap,
  integer(),
  0
)


product_fungi_stack <- make_weighted_stack(
  products$display_weight,
  fungi_y_min,
  fungi_y_max,
  product_gap *
    0.32,
  integer(),
  0
)


sources <- sources %>%
  dplyr::left_join(
    source_outer_stack %>%
      dplyr::rename(
        outer_ymin =
          ymin,
        
        outer_ymax =
          ymax,
        
        outer_ymid =
          ymid
      ),
    
    by =
      "item_index"
  ) %>%
  dplyr::left_join(
    source_fungi_stack %>%
      dplyr::rename(
        fungi_ymin =
          ymin,
        
        fungi_ymax =
          ymax,
        
        fungi_ymid =
          ymid
      ),
    
    by =
      "item_index"
  )


products <- products %>%
  dplyr::left_join(
    product_outer_stack %>%
      dplyr::rename(
        outer_ymin =
          ymin,
        
        outer_ymax =
          ymax,
        
        outer_ymid =
          ymid
      ),
    
    by =
      "item_index"
  ) %>%
  dplyr::left_join(
    product_fungi_stack %>%
      dplyr::rename(
        fungi_ymin =
          ymin,
        
        fungi_ymax =
          ymax,
        
        fungi_ymid =
          ymid
      ),
    
    by =
      "item_index"
  )


# ============================================================
# 16. RIBBON POLYGON HELPER
# ============================================================

make_ribbon_polygon <- function(
    x0,
    x1,
    y0_bottom,
    y0_top,
    y1_bottom,
    y1_top,
    ribbon_id,
    fill_color,
    fill_alpha,
    line_color,
    line_type,
    line_width,
    n_points =
      180
) {
  
  t <- seq(
    0,
    1,
    length.out =
      n_points
  )
  
  
  horizontal_distance <-
    x1 -
    x0
  
  
  control_x1 <-
    x0 +
    0.25 *
    horizontal_distance
  
  
  control_x2 <-
    x0 +
    0.75 *
    horizontal_distance
  
  
  bezier_x <- function() {
    
    (
      1 -
        t
    )^3 *
      x0 +
      3 *
      (
        1 -
          t
      )^2 *
      t *
      control_x1 +
      3 *
      (
        1 -
          t
      ) *
      t^2 *
      control_x2 +
      t^3 *
      x1
  }
  
  
  bezier_y <- function(
    start_y,
    end_y
  ) {
    
    (
      1 -
        t
    )^3 *
      start_y +
      3 *
      (
        1 -
          t
      )^2 *
      t *
      start_y +
      3 *
      (
        1 -
          t
      ) *
      t^2 *
      end_y +
      t^3 *
      end_y
  }
  
  
  x_forward <-
    bezier_x()
  
  
  tibble::tibble(
    ribbon_id =
      ribbon_id,
    
    x = c(
      x_forward,
      rev(
        x_forward
      )
    ),
    
    y = c(
      bezier_y(
        y0_top,
        y1_top
      ),
      
      rev(
        bezier_y(
          y0_bottom,
          y1_bottom
        )
      )
    ),
    
    fill_color =
      fill_color,
    
    fill_alpha =
      fill_alpha,
    
    line_color =
      line_color,
    
    line_type =
      line_type,
    
    line_width =
      line_width
  )
}


# ============================================================
# 17. CREATE RIBBONS
# ============================================================

source_ribbons <- purrr::pmap_dfr(
  list(
    sources$item_index,
    sources$outer_ymin,
    sources$outer_ymax,
    sources$fungi_ymin,
    sources$fungi_ymax,
    sources$source_color,
    sources$fill_alpha,
    sources$line_type,
    sources$line_width
  ),
  
  function(
    item_index,
    outer_ymin,
    outer_ymax,
    fungi_ymin,
    fungi_ymax,
    source_color,
    fill_alpha,
    line_type,
    line_width
  ) {
    
    make_ribbon_polygon(
      source_x_right,
      fungi_x_left,
      outer_ymin,
      outer_ymax,
      fungi_ymin,
      fungi_ymax,
      paste0(
        "source_",
        item_index
      ),
      source_color,
      fill_alpha,
      source_color,
      line_type,
      line_width
    )
  }
)


product_ribbons <- purrr::pmap_dfr(
  list(
    products$item_index,
    products$fungi_ymin,
    products$fungi_ymax,
    products$outer_ymin,
    products$outer_ymax,
    products$product_color,
    products$fill_alpha,
    products$line_type,
    products$line_width
  ),
  
  function(
    item_index,
    fungi_ymin,
    fungi_ymax,
    outer_ymin,
    outer_ymax,
    product_color,
    fill_alpha,
    line_type,
    line_width
  ) {
    
    make_ribbon_polygon(
      fungi_x_right,
      product_x_left,
      fungi_ymin,
      fungi_ymax,
      outer_ymin,
      outer_ymax,
      paste0(
        "product_",
        item_index
      ),
      product_color,
      fill_alpha,
      product_color,
      line_type,
      line_width
    )
  }
)


# ============================================================
# 18. NODE TABLES
# ============================================================

source_nodes <- sources %>%
  dplyr::transmute(
    source_group,
    source_group_order,
    source_process =
      source_process,
    source_order,
    oxygen_mechanism,
    qualifying_gene_count,
    spectroscopy_supported,
    spectroscopy_label,
    spectroscopy_evidence,
    interpretation,
    
    display_label = dplyr::if_else(
      spectroscopy_label != "",
      
      paste0(
        source_process,
        "\n",
        spectroscopy_label
      ),
      
      source_process
    ),
    
    xmin =
      source_x_left,
    
    xmax =
      source_x_right,
    
    ymin =
      outer_ymin,
    
    ymax =
      outer_ymax,
    
    ymid =
      outer_ymid,
    
    fill_color =
      source_color,
    
    fill_alpha,
    line_type,
    line_width,
    
    node_border_color = dplyr::if_else(
      spectroscopy_supported,
      "#111111",
      source_color
    ),
    
    node_border_width = dplyr::if_else(
      spectroscopy_supported,
      1.2,
      line_width
    )
  )


product_nodes <- products %>%
  dplyr::transmute(
    product,
    product_order_number,
    oxygen_mechanism,
    qualifying_gene_count,
    
    xmin =
      product_x_left,
    
    xmax =
      product_x_right,
    
    ymin =
      outer_ymin,
    
    ymax =
      outer_ymax,
    
    ymid =
      outer_ymid,
    
    fill_color =
      product_color,
    
    fill_alpha,
    line_type,
    line_width
  )


fungi_node <- tibble::tibble(
  xmin =
    fungi_x_left,
  
  xmax =
    fungi_x_right,
  
  ymin =
    fungi_y_min,
  
  ymax =
    fungi_y_max,
  
  ymid =
    (
      fungi_y_min +
        fungi_y_max
    ) /
    2,
  
  label =
    "Facultatively anaerobic fungi\n(5 genomes)"
)


source_group_labels <- source_nodes %>%
  dplyr::group_by(
    source_group,
    source_group_order
  ) %>%
  dplyr::summarise(
    ymin =
      min(
        ymin
      ),
    
    ymax =
      max(
        ymax
      ),
    
    ymid =
      (
        ymin +
          ymax
      ) /
      2,
    
    color =
      unique(
        fill_color
      )[[1]],
    
    .groups =
      "drop"
  )


# ============================================================
# 19. PLOT
# ============================================================

p_sankey <- ggplot2::ggplot() +
  
  # Source-side ribbons.
  ggplot2::geom_polygon(
    data =
      source_ribbons,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y,
      
      group =
        ribbon_id,
      
      fill =
        fill_color,
      
      alpha =
        fill_alpha,
      
      color =
        line_color,
      
      linetype =
        line_type,
      
      linewidth =
        line_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  # Product-side ribbons.
  ggplot2::geom_polygon(
    data =
      product_ribbons,
    
    mapping = ggplot2::aes(
      x =
        x,
      
      y =
        y,
      
      group =
        ribbon_id,
      
      fill =
        fill_color,
      
      alpha =
        fill_alpha,
      
      color =
        line_color,
      
      linetype =
        line_type,
      
      linewidth =
        line_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  ggplot2::scale_fill_identity() +
  ggplot2::scale_alpha_identity() +
  ggplot2::scale_color_identity() +
  ggplot2::scale_linetype_identity() +
  ggplot2::scale_linewidth_identity() +
  
  # Source nodes.
  ggplot2::geom_rect(
    data =
      source_nodes,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax,
      
      fill =
        fill_color,
      
      alpha =
        fill_alpha,
      
      color =
        node_border_color,
      
      linetype =
        line_type,
      
      linewidth =
        node_border_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  # Central fungal node.
  ggplot2::geom_rect(
    data =
      fungi_node,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax
    ),
    
    fill =
      fungi_color,
    
    color =
      "white",
    
    linewidth =
      1,
    
    inherit.aes =
      FALSE
  ) +
  
  # Product nodes.
  ggplot2::geom_rect(
    data =
      product_nodes,
    
    mapping = ggplot2::aes(
      xmin =
        xmin,
      
      xmax =
        xmax,
      
      ymin =
        ymin,
      
      ymax =
        ymax,
      
      fill =
        fill_color,
      
      alpha =
        fill_alpha,
      
      color =
        fill_color,
      
      linetype =
        line_type,
      
      linewidth =
        line_width
    ),
    
    inherit.aes =
      FALSE
  ) +
  
  # Source labels.
  ggplot2::geom_text(
    data =
      source_nodes,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        display_label
    ),
    
    color =
      "grey10",
    
    fontface =
      "bold",
    
    size =
      1.90,
    
    lineheight =
      0.82,
    
    inherit.aes =
      FALSE
  ) +
  
  # Fungal label.
  ggplot2::geom_text(
    data =
      fungi_node,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        label
    ),
    
    color =
      "white",
    
    fontface =
      "bold",
    
    size =
      4.3,
    
    lineheight =
      0.92,
    
    inherit.aes =
      FALSE
  ) +
  
  # Product labels.
  ggplot2::geom_text(
    data =
      product_nodes,
    
    mapping = ggplot2::aes(
      x =
        (
          xmin +
            xmax
        ) /
        2,
      
      y =
        ymid,
      
      label =
        product
    ),
    
    color =
      "grey10",
    
    fontface =
      "bold",
    
    size =
      2.7,
    
    inherit.aes =
      FALSE
  ) +
  
  # Vertical source-group labels.
  ggplot2::geom_text(
    data =
      source_group_labels,
    
    mapping = ggplot2::aes(
      x =
        group_label_x,
      
      y =
        ymid,
      
      label =
        source_group,
      
      color =
        color
    ),
    
    angle =
      90,
    
    fontface =
      "bold",
    
    size =
      3.6,
    
    inherit.aes =
      FALSE
  ) +
  
  # Column labels.
  ggplot2::annotate(
    "text",
    
    x =
      (
        source_x_left +
          source_x_right
      ) /
      2,
    
    y =
      -0.043,
    
    label =
      "Spectroscopy-informed candidate sources",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      (
        fungi_x_left +
          fungi_x_right
      ) /
      2,
    
    y =
      -0.043,
    
    label =
      "Fungal community",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::annotate(
    "text",
    
    x =
      (
        product_x_left +
          product_x_right
      ) /
      2,
    
    y =
      -0.043,
    
    label =
      "Confidence-qualified products",
    
    fontface =
      "bold",
    
    size =
      4
  ) +
  
  ggplot2::coord_cartesian(
    xlim = c(
      -0.01,
      1.005
    ),
    
    ylim = c(
      -0.07,
      1.01
    ),
    
    clip =
      "off"
  ) +
  
  ggplot2::labs(
    title =
      "Spectroscopy-informed fungal processing potential for coal-associated carbon",
    
    subtitle = paste0(
      "Raman and FTIR identify bulk coal fractions; confidence-aware ",
      "genomic annotations indicate compatible processing and product potential"
    ),
    
    caption = paste0(
      "Raman and FTIR support the presence of disordered aromatic, aromatic/sp2, ",
      "aliphatic CH2/CH3, carbonyl-bearing, and hydroxyl-bearing structures in the ",
      "coal. Black-bordered source nodes denote direct bulk spectroscopy evidence. ",
      "Potentially water-extractable oxygenates are an interpretation requiring ",
      "leachate chemistry rather than a direct compound assignment. Ribbon width ",
      "uses unique Higher- or Moderate-confidence matched proteins; preliminary-only ",
      "matches are excluded. Solid filled flows denote oxygen-independent/anoxic-compatible ",
      "reactions, pale solid-outlined flows denote oxygen-dependent reactions, and ",
      "dashed flows denote route-dependent or uncertain categories. Source-processing ",
      "and product-forming capacities are shown independently; no direct source-to-product ",
      "conversion is inferred. Results do not establish expression, substrate use, ",
      "secretion, metabolic flux, abundance, or yield. The spectroscopy report interprets ",
      "the sample as low-to-medium volatile bituminous coal."
    )
  ) +
  
  ggplot2::theme_void(
    base_size =
      11
  ) +
  
  ggplot2::theme(
    plot.title =
      ggplot2::element_text(
        face =
          "bold",
        
        size =
          17
      ),
    
    plot.subtitle =
      ggplot2::element_text(
        size =
          11,
        
        color =
          "grey30"
      ),
    
    plot.caption =
      ggplot2::element_text(
        size =
          8.3,
        
        hjust =
          0
      ),
    
    plot.margin =
      ggplot2::margin(
        25,
        60,
        60,
        90
      )
  )


print(
  p_sankey
)


# ============================================================
# 20. MECHANISM AND SPECTROSCOPY LEGEND
# ============================================================

mechanism_levels <- c(
  "Oxygen-independent / anoxic-compatible",
  "Oxygen-dependent",
  "Route-dependent / uncertain"
)


mechanism_legend <- tibble::tibble(
  oxygen_mechanism = factor(
    mechanism_levels,
    levels =
      mechanism_levels
  ),
  
  x =
    1,
  
  y =
    1
)


p_mechanism_legend <- ggplot2::ggplot(
  mechanism_legend,
  
  mapping = ggplot2::aes(
    x =
      x,
    
    y =
      y,
    
    fill =
      oxygen_mechanism,
    
    color =
      oxygen_mechanism,
    
    linetype =
      oxygen_mechanism
  )
) +
  
  ggplot2::geom_point(
    shape =
      22,
    
    size =
      6,
    
    stroke =
      1.2
  ) +
  
  ggplot2::scale_fill_manual(
    values = c(
      "Oxygen-independent / anoxic-compatible" =
        "#4C78A8",
      
      "Oxygen-dependent" =
        scales::alpha(
          "#4C78A8",
          0.14
        ),
      
      "Route-dependent / uncertain" =
        scales::alpha(
          "#4C78A8",
          0.24
        )
    ),
    
    name =
      "Oxygen mechanism"
  ) +
  
  ggplot2::scale_color_manual(
    values = c(
      "Oxygen-independent / anoxic-compatible" =
        "#4C78A8",
      
      "Oxygen-dependent" =
        "#4C78A8",
      
      "Route-dependent / uncertain" =
        "#4C78A8"
    ),
    
    name =
      "Oxygen mechanism"
  ) +
  
  ggplot2::scale_linetype_manual(
    values = c(
      "Oxygen-independent / anoxic-compatible" =
        "solid",
      
      "Oxygen-dependent" =
        "solid",
      
      "Route-dependent / uncertain" =
        "dashed"
    ),
    
    name =
      "Oxygen mechanism"
  ) +
  
  ggplot2::guides(
    fill =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      ),
    
    color =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      ),
    
    linetype =
      ggplot2::guide_legend(
        nrow =
          1,
        
        byrow =
          TRUE
      )
  ) +
  
  ggplot2::coord_cartesian(
    xlim = c(
      2,
      3
    ),
    
    ylim = c(
      2,
      3
    )
  ) +
  
  ggplot2::theme_void() +
  
  ggplot2::theme(
    legend.position =
      "bottom",
    
    legend.title =
      ggplot2::element_text(
        face =
          "bold"
      )
  )


spectroscopy_legend <- tibble::tibble(
  evidence =
    "Direct Raman/FTIR support",
  
  x =
    1,
  
  y =
    1
)


p_spectroscopy_legend <- ggplot2::ggplot(
  spectroscopy_legend,
  
  ggplot2::aes(
    x =
      x,
    
    y =
      y
  )
) +
  
  ggplot2::geom_point(
    shape =
      22,
    
    size =
      6,
    
    fill =
      "white",
    
    color =
      "black",
    
    stroke =
      1.3
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      x =
        1.08,
      
      label =
        evidence
    ),
    
    hjust =
      0,
    
    size =
      3.3
  ) +
  
  ggplot2::coord_cartesian(
    xlim = c(
      0.95,
      1.55
    ),
    
    ylim = c(
      0.8,
      1.2
    ),
    
    clip =
      "off"
  ) +
  
  ggplot2::theme_void()


# ============================================================
# 21. COMBINE AND SAVE
# ============================================================

p_combined <- (
  p_sankey /
    (
      p_mechanism_legend |
        p_spectroscopy_legend
    )
) +
  
  patchwork::plot_layout(
    heights = c(
      1,
      0.10
    )
  )


print(
  p_combined
)


png_file <- file.path(
  output_directory,
  "spectroscopy_informed_fungal_sankey.png"
)


pdf_file <- file.path(
  output_directory,
  "spectroscopy_informed_fungal_sankey.pdf"
)


svg_file <- file.path(
  output_directory,
  "spectroscopy_informed_fungal_sankey.svg"
)


ggplot2::ggsave(
  png_file,
  p_combined,
  width = 23,
  height = 15,
  dpi = 400,
  bg = "white"
)


ggplot2::ggsave(
  pdf_file,
  p_combined,
  width = 23,
  height = 15
)


ggplot2::ggsave(
  svg_file,
  p_combined,
  width = 23,
  height = 15
)


readr::write_tsv(
  source_nodes,
  file.path(
    output_directory,
    "spectroscopy_informed_source_nodes.tsv"
  ),
  na = "NA"
)


readr::write_tsv(
  product_nodes,
  file.path(
    output_directory,
    "spectroscopy_informed_product_nodes.tsv"
  ),
  na = "NA"
)


# ============================================================
# 22. FINAL SUMMARY
# ============================================================

cat(
  "\n============================================================\n",
  "SPECTROSCOPY-INFORMED SANKEY COMPLETE\n",
  "============================================================\n",
  
  "Source ribbons: ",
  nrow(
    source_nodes
  ),
  "\n",
  
  "Product ribbons: ",
  nrow(
    product_nodes
  ),
  "\n",
  
  "Output directory:\n  ",
  output_directory,
  "\n\n",
  
  "Coal spectroscopy evidence:\n  ",
  file.path(
    output_directory,
    "coal_spectroscopy_evidence.tsv"
  ),
  "\n\n",
  
  "Coal bulk parameters:\n  ",
  file.path(
    output_directory,
    "coal_bulk_parameters.tsv"
  ),
  "\n\n",
  
  "PNG:\n  ",
  png_file,
  "\n\n",
  
  "PDF:\n  ",
  pdf_file,
  "\n\n",
  
  "SVG:\n  ",
  svg_file,
  "\n",
  sep = ""
)


# ============================================================
# EXPORT SPECTROSCOPY-INFORMED SANKEY PROTEIN EVIDENCE
#
# Input:
#   protein_process_confidence_matches.tsv
#
# Main output:
#   sankey_protein_evidence_by_fungus.tsv
#
# Structure:
#   One fungus per row.
#   One Sankey source/product category per column.
#   Cells contain protein IDs and confidence tiers.
#
# Additional outputs:
#   sankey_protein_counts_by_fungus.tsv
#   sankey_protein_evidence_long.tsv
#   sankey_category_mapping.tsv
#   sankey_category_definitions.tsv
#
# Important:
#   Source-processing and product-forming annotations are
#   independent. No direct source-to-product conversion is
#   established by this export.
#
#   The same protein can appear in multiple categories.
#   Proteins are deduplicated within each fungus/category.
# ============================================================


# ============================================================
# 1. SETTINGS
# ============================================================

project_directory <-
  "/Users/quinnmoon/Downloads/PRB_SSBS/genomes"

analysis_directory <- file.path(
  project_directory,
  "confidence_aware_fungal_process_analysis"
)

input_file <- file.path(
  analysis_directory,
  "protein_process_confidence_matches.tsv"
)

output_directory <- file.path(
  analysis_directory,
  "sankey_evidence_tables"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

qualifying_confidence <- c(
  "Higher confidence",
  "Moderate confidence"
)


# ============================================================
# 2. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "tibble"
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
  install.packages(missing_packages)
}

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(tibble)


# ============================================================
# 3. FUNGUS KEY
# ============================================================

fungus_key <- tribble(
  ~genome, ~isolate, ~fungus,
  "Acr",  "UM1754", "Acremonium sp. UM1754",
  "Exo",  "UM1755", "Exophiala mansonii UM1755",
  "Para", "UM1742", "Paracremonium sp. UM1742",
  "Pen",  "UM1743", "Penicillium sp. UM1743",
  "Sced", "UM1744", "Scedosporium sp. UM1744"
)

genome_order <- fungus_key$genome


# ============================================================
# 4. CATEGORY DEFINITIONS
#
# These match the latest spectroscopy-informed Sankey.
# ============================================================

category_definitions <- tribble(
  ~category_order, ~category_side, ~source_group, ~category,
  
  1L, "Source",
  "Spectroscopy-supported coal fractions",
  "Disordered aromatic carbon",
  
  2L, "Source",
  "Spectroscopy-supported coal fractions",
  "Aromatic / sp2 carbon",
  
  3L, "Source",
  "Spectroscopy-supported coal fractions",
  "Carbonyl-bearing structures",
  
  4L, "Source",
  "Spectroscopy-supported coal fractions",
  "Aliphatic CH2 / CH3 structures",
  
  5L, "Source",
  "Spectroscopy-supported coal fractions",
  "Hydroxyl-bearing structures",
  
  6L, "Source",
  "Spectroscopy-supported coal fractions",
  "Potentially water-extractable oxygenates",
  
  7L, "Source",
  "Dissolved low-molecular-weight intermediates",
  "Soluble microbial metabolites",
  
  8L, "Source",
  "Dissolved low-molecular-weight intermediates",
  "Small organic acids / oxygenates",
  
  9L, "Source",
  "Dissolved low-molecular-weight intermediates",
  "Soluble sugars / sugar alcohols",
  
  10L, "Source",
  "Dissolved low-molecular-weight intermediates",
  "Alcohols / aldehydes / ketones",
  
  11L, "Source",
  "Dissolved low-molecular-weight intermediates",
  "Soluble phenolics / aromatic acids",
  
  12L, "Source",
  "Biofilm-derived biomass and polymers",
  "Bacterial proteins / peptides",
  
  13L, "Source",
  "Biofilm-derived biomass and polymers",
  "General bacterial EPS",
  
  14L, "Source",
  "Biofilm-derived biomass and polymers",
  "PNAG / GlcNAc polymers",
  
  15L, "Source",
  "Biofilm-derived biomass and polymers",
  "Uronic-acid-rich EPS",
  
  16L, "Source",
  "Biofilm-derived biomass and polymers",
  "Fucose / rhamnose-rich EPS",
  
  17L, "Source",
  "Biofilm-derived biomass and polymers",
  "Peptidoglycan",
  
  18L, "Source",
  "Biofilm-derived biomass and polymers",
  "Membrane phospholipids",
  
  19L, "Source",
  "Biofilm-derived biomass and polymers",
  "LPS components",
  
  20L, "Source",
  "Biofilm-derived biomass and polymers",
  "Extracellular DNA / nucleotides",
  
  21L, "Source",
  "Biofilm-derived biomass and polymers",
  "Dead microbial biomass / necromass",
  
  22L, "Product", "Candidate products", "CO2",
  23L, "Product", "Candidate products", "Ethanol",
  24L, "Product", "Candidate products", "Acetate",
  25L, "Product", "Candidate products", "Glycerol",
  26L, "Product", "Candidate products", "Lactate",
  27L, "Product", "Candidate products", "Succinate",
  28L, "Product", "Candidate products", "Formate",
  29L, "Product", "Candidate products", "H2O2",
  30L, "Product", "Candidate products", "H+ export"
)

category_order <- category_definitions$category


# ============================================================
# 5. SOURCE CATEGORY MAPPING
#
# Reuses the mappings from the spectroscopy-informed Sankey.
# They indicate annotation compatibility, not substrate-specific
# validation.
# ============================================================

source_mapping <- tribble(
  ~category, ~process,
  
  "Disordered aromatic carbon",
  "Humic / lignin-like aromatic oxidation",
  
  "Disordered aromatic carbon",
  "Aromatic ring cleavage",
  
  "Aromatic / sp2 carbon",
  "Humic / lignin-like aromatic oxidation",
  
  "Aromatic / sp2 carbon",
  "P450-mediated aromatic oxidation",
  
  "Aromatic / sp2 carbon",
  "Aromatic ring cleavage",
  
  "Carbonyl-bearing structures",
  "Pre-oxidized aromatic intermediates",
  
  "Carbonyl-bearing structures",
  "Small organic acids / oxygenates",
  
  "Aliphatic CH2 / CH3 structures",
  "Membrane phospholipids",
  
  "Aliphatic CH2 / CH3 structures",
  "Terminal alkane oxidation",
  
  "Hydroxyl-bearing structures",
  "Pre-oxidized aromatic intermediates",
  
  "Hydroxyl-bearing structures",
  "Small organic acids / oxygenates",
  
  "Potentially water-extractable oxygenates",
  "Soluble microbial metabolites",
  
  "Potentially water-extractable oxygenates",
  "Small organic acids / oxygenates",
  
  "Soluble microbial metabolites",
  "Soluble microbial metabolites",
  
  "Small organic acids / oxygenates",
  "Small organic acids / oxygenates",
  
  "Soluble sugars / sugar alcohols",
  "Soluble microbial metabolites",
  
  "Alcohols / aldehydes / ketones",
  "Small organic acids / oxygenates",
  
  "Alcohols / aldehydes / ketones",
  "Pre-oxidized aromatic intermediates",
  
  "Soluble phenolics / aromatic acids",
  "Pre-oxidized aromatic intermediates",
  
  "Bacterial proteins / peptides",
  "Bacterial proteins / peptides",
  
  "General bacterial EPS",
  "General bacterial EPS",
  
  "PNAG / GlcNAc polymers",
  "PNAG / GlcNAc polymers",
  
  "Uronic-acid-rich EPS",
  "Uronic-acid-rich EPS",
  
  "Fucose / rhamnose-rich EPS",
  "Fucose / rhamnose-rich EPS",
  
  "Peptidoglycan",
  "Peptidoglycan",
  
  "Membrane phospholipids",
  "Membrane phospholipids",
  
  "LPS components",
  "LPS components",
  
  "Extracellular DNA / nucleotides",
  "Soluble microbial metabolites",
  
  "Dead microbial biomass / necromass",
  "Bacterial proteins / peptides",
  
  "Dead microbial biomass / necromass",
  "Membrane phospholipids",
  
  "Dead microbial biomass / necromass",
  "Peptidoglycan"
) %>%
  mutate(process_side = "Substrate")


# ============================================================
# 6. PRODUCT CATEGORY MAPPING
#
# Respiratory and fermentative CO2 proteins are deduplicated
# within each fungus.
# ============================================================

product_mapping <- tribble(
  ~category, ~process,
  
  "CO2", "Respiratory CO2",
  "CO2", "Fermentative CO2",
  "CO2", "CO2",
  
  "Ethanol", "Ethanol",
  "Acetate", "Acetate",
  "Glycerol", "Glycerol",
  "Lactate", "Lactate",
  "Succinate", "Succinate",
  "Formate", "Formate",
  "H2O2", "H2O2",
  "H+ export", "H+ export"
) %>%
  mutate(process_side = "Product")

category_mapping <- bind_rows(
  source_mapping,
  product_mapping
) %>%
  distinct(
    process_side,
    process,
    category
  ) %>%
  left_join(
    category_definitions,
    by = "category"
  )


# ============================================================
# 7. LOAD AND VALIDATE PROTEIN MATCHES
# ============================================================

if (!file.exists(input_file)) {
  stop(
    "Confidence-aware protein match file not found:\n",
    input_file
  )
}

matches <- read_tsv(
  input_file,
  show_col_types = FALSE
)

required_columns <- c(
  "genome",
  "protein_id",
  "process_side",
  "process",
  "match_confidence"
)

missing_columns <- setdiff(
  required_columns,
  names(matches)
)

if (length(missing_columns) > 0) {
  stop(
    "The input lacks required columns:\n",
    paste(missing_columns, collapse = "\n")
  )
}

if (!"condition" %in% names(matches)) {
  matches$condition <- "Not recorded"
}

matches <- matches %>%
  mutate(
    genome = as.character(genome),
    protein_id = str_trim(as.character(protein_id)),
    process_side = as.character(process_side),
    process = as.character(process),
    match_confidence = as.character(match_confidence),
    condition = as.character(condition)
  )

unknown_genomes <- setdiff(
  unique(matches$genome),
  genome_order
)

if (length(unknown_genomes) > 0) {
  stop(
    "Unrecognized genome codes in the match file: ",
    paste(unknown_genomes, collapse = ", "),
    "\nUpdate fungus_key if needed."
  )
}


# ============================================================
# 8. RETAIN QUALIFYING MATCHES
# ============================================================

qualifying_matches <- matches %>%
  filter(
    match_confidence %in% qualifying_confidence,
    !is.na(protein_id),
    protein_id != ""
  )

# Joining through the mapping intentionally allows one protein
# process to support several conceptual source categories.
# Execute separately per mapping row to avoid ambiguous joins.

mapped_list <- lapply(
  seq_len(nrow(category_mapping)),
  function(i) {
    
    mapping_row <- category_mapping[i, ]
    
    qualifying_matches %>%
      filter(
        process_side == mapping_row$process_side,
        process == mapping_row$process
      ) %>%
      mutate(
        category = mapping_row$category,
        category_order = mapping_row$category_order,
        category_side = mapping_row$category_side,
        source_group = mapping_row$source_group
      )
  }
)

mapped_matches <- bind_rows(mapped_list) %>%
  left_join(
    fungus_key,
    by = "genome"
  )

if (nrow(mapped_matches) == 0) {
  stop(
    "No qualifying proteins matched the Sankey category mappings."
  )
}


# ============================================================
# 9. LONG-FORM EVIDENCE EXPORT
#
# Preserves the available annotation descriptions, scores, and
# source information from the input file.
# ============================================================

long_evidence <- mapped_matches %>%
  distinct() %>%
  arrange(
    match(genome, genome_order),
    category_order,
    protein_id,
    condition,
    process
  )

write_tsv(
  long_evidence,
  file.path(
    output_directory,
    "sankey_protein_evidence_long.tsv"
  ),
  na = "NA"
)


# ============================================================
# 10. DEDUPLICATE PROTEINS WITHIN FUNGUS/CATEGORY
#
# A protein counted under multiple conditions or mapped source
# processes appears only once in its category's wide-table cell.
# ============================================================

category_proteins <- mapped_matches %>%
  group_by(
    genome,
    isolate,
    fungus,
    category_order,
    category,
    protein_id
  ) %>%
  summarise(
    confidence = if (
      any(match_confidence == "Higher confidence")
    ) {
      "Higher confidence"
    } else {
      "Moderate confidence"
    },
    
    supporting_processes = paste(
      sort(unique(process)),
      collapse = "; "
    ),
    
    recorded_conditions = paste(
      sort(unique(condition)),
      collapse = "; "
    ),
    
    .groups = "drop"
  )

category_lists <- category_proteins %>%
  arrange(
    genome,
    category_order,
    protein_id
  ) %>%
  group_by(
    genome,
    category
  ) %>%
  summarise(
    qualifying_protein_count = n_distinct(protein_id),
    
    protein_list = paste(
      paste0(
        protein_id,
        " [",
        confidence,
        "]"
      ),
      collapse = "; "
    ),
    
    .groups = "drop"
  )


# ============================================================
# 11. COMPLETE FIVE-FUNGUS × CATEGORY GRID
#
# An empty match cell reads:
#   No qualifying proteins detected
#
# This does not mean the function is proven absent.
# ============================================================

complete_grid <- tidyr::crossing(
  genome = genome_order,
  category = category_order
) %>%
  left_join(
    category_lists,
    by = c("genome", "category")
  ) %>%
  mutate(
    qualifying_protein_count = replace_na(
      qualifying_protein_count,
      0L
    ),
    
    protein_list = replace_na(
      protein_list,
      "No qualifying proteins detected"
    )
  ) %>%
  left_join(
    fungus_key,
    by = "genome"
  )


# ============================================================
# 12. MAIN WIDE PROTEIN-LIST TSV
#
# One fungus per row; one category per column.
# ============================================================

wide_evidence <- complete_grid %>%
  select(
    genome,
    isolate,
    fungus,
    category,
    protein_list
  ) %>%
  pivot_wider(
    names_from = category,
    values_from = protein_list
  ) %>%
  arrange(
    match(genome, genome_order)
  ) %>%
  select(
    genome,
    isolate,
    fungus,
    all_of(category_order)
  )

evidence_output <- file.path(
  output_directory,
  "sankey_protein_evidence_by_fungus.tsv"
)

write_tsv(
  wide_evidence,
  evidence_output,
  na = "NA"
)


# ============================================================
# 13. COMPANION WIDE COUNT TSV
# ============================================================

wide_counts <- complete_grid %>%
  select(
    genome,
    isolate,
    fungus,
    category,
    qualifying_protein_count
  ) %>%
  pivot_wider(
    names_from = category,
    values_from = qualifying_protein_count
  ) %>%
  arrange(
    match(genome, genome_order)
  ) %>%
  select(
    genome,
    isolate,
    fungus,
    all_of(category_order)
  )

counts_output <- file.path(
  output_directory,
  "sankey_protein_counts_by_fungus.tsv"
)

write_tsv(
  wide_counts,
  counts_output,
  na = "NA"
)


# ============================================================
# 14. EXPORT MAPPINGS AND DEFINITIONS
# ============================================================

write_tsv(
  category_mapping,
  file.path(
    output_directory,
    "sankey_category_mapping.tsv"
  ),
  na = "NA"
)

write_tsv(
  category_definitions,
  file.path(
    output_directory,
    "sankey_category_definitions.tsv"
  ),
  na = "NA"
)

write_tsv(
  category_proteins,
  file.path(
    output_directory,
    "sankey_deduplicated_category_proteins.tsv"
  ),
  na = "NA"
)


# ============================================================
# 15. INTERPRETATION NOTES
# ============================================================

notes <- c(
  "Each row in the wide evidence table is one fungus.",
  "Each category column lists qualifying protein IDs and confidence tiers.",
  "Only Higher confidence and Moderate confidence matches are included.",
  "Proteins are deduplicated within fungus/category across conditions.",
  "The same protein may appear in more than one category.",
  "Do not sum category counts to obtain the total unique proteome.",
  "Coal spectroscopy identifies bulk functional-group classes, not specific bioavailable compounds.",
  "Coal-category protein assignments indicate compatible annotation evidence, not demonstrated coal consumption.",
  "Source processing and product formation are independent assignments.",
  "No qualifying proteins detected is not proof of genomic absence.",
  "Confidence tiers are inherited from the upstream screening workflow, not experimental validation.",
  "Several source mappings are broad hypotheses, especially sugar alcohols, ketones, and extracellular DNA.",
  "The extracellular DNA/nucleotide category currently reuses soluble-metabolite evidence and is not a nuclease-specific reconstruction.",
  "H2O2 and lactate candidates require enzyme-specificity and reaction-direction review."
)

writeLines(
  notes,
  file.path(
    output_directory,
    "evidence_table_interpretation.txt"
  )
)


# ============================================================
# 16. FINAL SUMMARY
# ============================================================

cat(
  "\n============================================================\n",
  "SANKEY EVIDENCE TABLES COMPLETE\n",
  "============================================================\n",
  "Input:\n  ", input_file, "\n\n",
  "Main protein-list TSV:\n  ", evidence_output, "\n\n",
  "Companion count TSV:\n  ", counts_output, "\n\n",
  "Detailed protein evidence:\n  ",
  file.path(
    output_directory,
    "sankey_protein_evidence_long.tsv"
  ),
  "\n",
  sep = ""
)

print(
  wide_counts,
  n = Inf,
  width = Inf
)