#!/usr/bin/env Rscript

# Multi-species Gene ID to Gene Name Converter using biomaRt
# Converts Arabidopsis (AT*) and Barley (HORVU*) gene IDs to gene names

# Load required libraries
suppressMessages({
  library(biomaRt)
  library(readr)
  library(dplyr)
})

# Function to detect gene ID types
detect_gene_types <- function(gene_ids) {
  arabidopsis_ids <- gene_ids[grepl("^AT[1-5MC]G\\d+", gene_ids)]
  barley_ids <- gene_ids[grepl("^HORVU", gene_ids)]
  unknown_ids <- gene_ids[!gene_ids %in% c(arabidopsis_ids, barley_ids)]
  
  cat(sprintf("Gene ID classification:\n"))
  cat(sprintf("  Arabidopsis (AT*): %d\n", length(arabidopsis_ids)))
  cat(sprintf("  Barley (HORVU*): %d\n", length(barley_ids)))
  cat(sprintf("  Unknown format: %d\n", length(unknown_ids)))
  
  return(list(
    arabidopsis = arabidopsis_ids,
    barley = barley_ids,
    unknown = unknown_ids
  ))
}

# Function to convert Arabidopsis gene IDs
convert_arabidopsis_genes <- function(gene_ids, ensembl) {
  if (length(gene_ids) == 0) {
    return(data.frame(gene_id = character(), gene_name = character(), description = character()))
  }
  
  cat(sprintf("Converting %d Arabidopsis gene IDs...\n", length(gene_ids)))
  
  arabidopsis <- useDataset("athaliana_eg_gene", mart = ensembl)
  
  results <- getBM(
    attributes = c("tair_locus", "external_gene_name", "description"),
    filters = "tair_locus",
    values = gene_ids,
    mart = arabidopsis
  )
  
  # Create mapping with all input IDs
  gene_mapping <- data.frame(
    gene_id = gene_ids,
    stringsAsFactors = FALSE
  ) %>%
    left_join(results, by = c("gene_id" = "tair_locus")) %>%
    mutate(
      gene_name = ifelse(is.na(external_gene_name) | external_gene_name == "", 
                        "No name found", 
                        external_gene_name),
      description = ifelse(is.na(description) | description == "", 
                          "No description available", 
                          description),
      species = "Arabidopsis"
    )
  
  return(gene_mapping)
}

# Function to convert Barley gene IDs
convert_barley_genes <- function(gene_ids, ensembl) {
  if (length(gene_ids) == 0) {
    return(data.frame(gene_id = character(), gene_name = character(), description = character()))
  }
  
  cat(sprintf("Converting %d barley gene IDs...\n", length(gene_ids)))
  
  tryCatch({
    barley <- useDataset("hvulgare_eg_gene", mart = ensembl)
    
    # Try different attribute combinations for barley
    possible_attributes <- list(
      c("ensembl_gene_id", "external_gene_name", "description"),
      c("ensembl_gene_id", "external_gene_name", "gene_biotype"),
      c("ensembl_gene_id", "wikigene_name", "description"),
      c("ensembl_gene_id", "hgnc_symbol", "description")
    )
    
    results <- NULL
    for (attrs in possible_attributes) {
      tryCatch({
        cat(sprintf("Trying attributes: %s\n", paste(attrs, collapse = ", ")))
        results <- getBM(
          attributes = attrs,
          filters = "ensembl_gene_id",
          values = gene_ids,
          mart = barley
        )
        
        if (nrow(results) > 0) {
          cat("Success with this attribute combination!\n")
          break
        }
      }, error = function(e) {
        cat(sprintf("Failed with these attributes: %s\n", e$message))
      })
    }
    
    if (is.null(results) || nrow(results) == 0) {
      cat("No results from barley biomaRt - creating empty mapping\n")
      gene_mapping <- data.frame(
        gene_id = gene_ids,
        gene_name = "No name found",
        description = "No description available",
        species = "Barley",
        stringsAsFactors = FALSE
      )
    } else {
      # Create mapping with all input IDs
      gene_mapping <- data.frame(
        gene_id = gene_ids,
        stringsAsFactors = FALSE
      ) %>%
        left_join(results, by = c("gene_id" = names(results)[1])) %>%
        mutate(
          gene_name = ifelse(is.na(.data[[names(results)[2]]]) | .data[[names(results)[2]]] == "", 
                            "No name found", 
                            .data[[names(results)[2]]]),
          description = ifelse(is.na(.data[[names(results)[3]]]) | .data[[names(results)[3]]] == "", 
                              "No description available", 
                              .data[[names(results)[3]]]),
          species = "Barley"
        ) %>%
        select(gene_id, gene_name, description, species)
    }
    
    return(gene_mapping)
    
  }, error = function(e) {
    cat(sprintf("Barley dataset access failed: %s\n", e$message))
    cat("Creating empty mapping for barley genes\n")
    
    gene_mapping <- data.frame(
      gene_id = gene_ids,
      gene_name = "No name found",
      description = "No description available", 
      species = "Barley",
      stringsAsFactors = FALSE
    )
    
    return(gene_mapping)
  })
}

# Main conversion function
convert_gene_ids <- function(input_file, output_file = NULL) {
  
  cat("Starting multi-species gene ID conversion...\n")
  
  # Read input file
  if (tools::file_ext(input_file) == "csv") {
    gene_data <- read_csv(input_file, show_col_types = FALSE)
  } else {
    # Assume text file with one gene ID per line
    gene_data <- read_lines(input_file)
    gene_data <- data.frame(gene_id = gene_data[gene_data != ""])
  }
  
  # Extract gene IDs (assume first column contains gene IDs)
  if (is.data.frame(gene_data)) {
    gene_ids <- gene_data[[1]]
  } else {
    gene_ids <- gene_data
  }
  
  # Remove any empty or invalid entries
  gene_ids <- gene_ids[!is.na(gene_ids) & gene_ids != ""]
  
  cat(sprintf("Found %d gene IDs to convert\n", length(gene_ids)))
  
  # Classify gene IDs by species
  gene_types <- detect_gene_types(gene_ids)
  
  # Connect to Ensembl Plants biomaRt
  cat("Connecting to Ensembl Plants database...\n")
  ensembl <- useMart("plants_mart", host = "https://plants.ensembl.org")
  cat("Successfully connected to biomaRt!\n")
  
  # Convert each species separately
  all_results <- list()
  
  # Convert Arabidopsis genes
  if (length(gene_types$arabidopsis) > 0) {
    arabidopsis_results <- convert_arabidopsis_genes(gene_types$arabidopsis, ensembl)
    all_results[["arabidopsis"]] <- arabidopsis_results
  }
  
  # Convert Barley genes  
  if (length(gene_types$barley) > 0) {
    barley_results <- convert_barley_genes(gene_types$barley, ensembl)
    all_results[["barley"]] <- barley_results
  }
  
  # Handle unknown gene IDs
  if (length(gene_types$unknown) > 0) {
    unknown_results <- data.frame(
      gene_id = gene_types$unknown,
      gene_name = "Unknown format",
      description = "Unknown gene ID format",
      species = "Unknown",
      stringsAsFactors = FALSE
    )
    all_results[["unknown"]] <- unknown_results
  }
  
  # Combine all results
  if (length(all_results) > 0) {
    final_results <- do.call(rbind, all_results)
    rownames(final_results) <- NULL
  } else {
    final_results <- data.frame(
      gene_id = character(),
      gene_name = character(), 
      description = character(),
      species = character()
    )
  }
  
  # Reorder to match input order
  final_results <- final_results[match(gene_ids, final_results$gene_id), ]
  
  # Print summary
  species_summary <- table(final_results$species)
  cat(sprintf("\nConversion Summary by Species:\n"))
  for (species in names(species_summary)) {
    species_data <- final_results[final_results$species == species, ]
    found_names <- sum(species_data$gene_name != "No name found" & 
                      species_data$gene_name != "Unknown format")
    cat(sprintf("  %s: %d total, %d with names\n", species, species_summary[species], found_names))
  }
  
  # Overall summary
  total_found <- sum(final_results$gene_name != "No name found" & 
                    final_results$gene_name != "Unknown format")
  cat(sprintf("\nOverall: %d/%d gene IDs converted (%.1f%%)\n", 
              total_found, nrow(final_results), 
              100 * total_found / nrow(final_results)))
  
  # Display first few results
  cat("\nFirst 10 results:\n")
  print(head(final_results, 10))
  
  # Save results if output file specified
  if (!is.null(output_file)) {
    write_csv(final_results, output_file)
    cat(sprintf("\nResults saved to: %s\n", output_file))
  }
  
  return(final_results)
}

# Function to create example input file with mixed species
create_example_input <- function(filename = "example_mixed_gene_ids.txt") {
  example_genes <- c(
    # Arabidopsis genes
    "AT4G08850",
    "AT1G01010", 
    "AT2G36270",
    "AT4G18960",
    "AT1G69120",
    # Barley genes (example format - adjust based on your actual IDs)
    "HORVU.AIZU_6.PROJ.1HG00000450.1",
    "HORVU.AIZU_6.PROJ.2HG00140840.1"
  )
  
  writeLines(example_genes, filename)
  cat(sprintf("Example mixed-species input file created: %s\n", filename))
  return(filename)
}

# Main execution
main <- function() {
  # Parse command line arguments
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) == 0) {
    cat("Multi-species Gene ID to Name Converter\n")
    cat("Supports: Arabidopsis (AT*) and Barley (HORVU*) gene IDs\n\n")
    cat("Usage: Rscript gene_converter.R <input_file> [output_file]\n")
    cat("       Rscript gene_converter.R --example\n\n")
    cat("Options:\n")
    cat("  --example    Create example input file and run conversion\n")
    cat("  input_file   Text file with gene IDs (one per line) or CSV file\n")
    cat("  output_file  Optional output CSV file (default: gene_conversion_results.csv)\n\n")
    return()
  }
  
  if (args[1] == "--example") {
    # Create and run example
    example_file <- create_example_input()
    results <- convert_gene_ids(example_file, "example_mixed_results.csv")
    return(results)
  }
  
  # Regular execution
  input_file <- args[1]
  output_file <- if(length(args) > 1) args[2] else "gene_conversion_results.csv"
  
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }
  
  results <- convert_gene_ids(input_file, output_file)
  return(results)
}

# Interactive usage example
if (!interactive()) {
  main()
} else {
  cat("Multi-species Gene ID Converter loaded!\n")
  cat("Supports: Arabidopsis (AT*) and Barley (HORVU*)\n")
  cat("Usage examples:\n")
  cat("  results <- convert_gene_ids('my_genes.txt')\n")
  cat("  create_example_input('test_genes.txt')\n")
}