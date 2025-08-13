#!/usr/bin/env Rscript

# Gene ID to Gene Name Converter using biomaRt
# Converts Arabidopsis thaliana gene IDs (e.g., AT4G08850) to gene names (e.g., MIK2)

# Load required libraries
suppressMessages({
  library(biomaRt)
  library(readr)
  library(dplyr)
})

# Function to convert gene IDs to gene names
convert_gene_ids <- function(input_file, output_file = NULL) {
  
  cat("Starting gene ID conversion...\n")
  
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
  
  # Connect to Ensembl Plants biomaRt
  cat("Connecting to Ensembl Plants database...\n")
  
  ensembl <- useMart("plants_mart", host = "https://plants.ensembl.org")
  arabidopsis <- useDataset("athaliana_eg_gene", mart = ensembl)
  
  cat("Successfully connected to biomaRt!\n")
  
  # Query biomaRt for gene names
  cat("Querying biomaRt for gene annotations...\n")
  
  results <- getBM(
    attributes = c("tair_locus", "external_gene_name", "description"),
    filters = "tair_locus",
    values = gene_ids,
    mart = arabidopsis
  )
  
  # Create a comprehensive mapping table
  gene_mapping <- data.frame(
    gene_id = gene_ids,
    stringsAsFactors = FALSE
  )
  
  # Merge with biomaRt results
  gene_mapping <- gene_mapping %>%
    left_join(results, by = c("gene_id" = "tair_locus")) %>%
    mutate(
      gene_name = ifelse(is.na(external_gene_name) | external_gene_name == "", 
                        "No name found", 
                        external_gene_name),
      description = ifelse(is.na(description) | description == "", 
                          "No description available", 
                          description)
    ) %>%
    select(gene_id, gene_name, description)
  
  # Print summary
  found_names <- sum(gene_mapping$gene_name != "No name found")
  cat(sprintf("\nConversion Summary:\n"))
  cat(sprintf("Total gene IDs: %d\n", nrow(gene_mapping)))
  cat(sprintf("Found gene names: %d\n", found_names))
  cat(sprintf("No name found: %d\n", nrow(gene_mapping) - found_names))
  
  # Display first few results
  cat("\nFirst 10 results:\n")
  print(head(gene_mapping, 10))
  
  # Save results if output file specified
  if (!is.null(output_file)) {
    write_csv(gene_mapping, output_file)
    cat(sprintf("\nResults saved to: %s\n", output_file))
  }
  
  return(gene_mapping)
}

# Function to create example input file
create_example_input <- function(filename = "example_gene_ids.txt") {
  example_genes <- c(
    "AT4G08850",
    "AT1G01010", 
    "AT2G36270",
    "AT4G18960",
    "AT1G69120"
  )
  
  writeLines(example_genes, filename)
  cat(sprintf("Example input file created: %s\n", filename))
  return(filename)
}

# Main execution
main <- function() {
  # Parse command line arguments
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) == 0) {
    cat("Gene ID to Name Converter\n")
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
    results <- convert_gene_ids(example_file, "example_results.csv")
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
  cat("Gene ID Converter loaded!\n")
  cat("Usage examples:\n")
  cat("  results <- convert_gene_ids('my_genes.txt')\n")
  cat("  create_example_input('test_genes.txt')\n")
}