#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("One argument must be supplied (cafe file).\n", call.=FALSE)
} 

INPUT_CAFE = argument[1]


pkg_to_install = c("tidyverse","stringr")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}
# CAFE Ancestral States Parser
# Extract per-node expansion/contraction from ancestral states

# Function to find and parse ancestral states section
find_ancestral_states <- function(cafe_file) {
  
  lines <- readLines(cafe_file)
  
  # Look for different patterns that might indicate ancestral states
  patterns <- c(
    "# Ancestral",
    "Ancestral",
    "Family\t",
    "^\\w+\t\\d+", # Gene family followed by numbers
    "^[A-Za-z0-9_]+\t[0-9\t]+$" # Family ID followed by tab-separated numbers
  )
  
  cat("Searching for ancestral states section...\n")
  
  for (i in seq_along(patterns)) {
    matches <- grep(patterns[i], lines)
    if (length(matches) > 0) {
      cat("Pattern", i, "(", patterns[i], ") found at lines:", head(matches, 5), "\n")
      
      # Show context around matches
      for (match_line in head(matches, 3)) {
        start_context <- max(1, match_line - 2)
        end_context <- min(length(lines), match_line + 2)
        cat("Context around line", match_line, ":\n")
        for (j in start_context:end_context) {
          marker <- ifelse(j == match_line, " >>> ", "     ")
          cat(marker, j, ":", lines[j], "\n")
        }
        cat("\n")
      }
    }
  }
  
  # Look for the largest tabular section (most likely ancestral states)
  tabular_lines <- which(str_count(lines, "\t") >= 3) # Lines with 3+ tabs
  
  if (length(tabular_lines) > 0) {
    cat("Found", length(tabular_lines), "lines with 3+ tabs\n")
    cat("First tabular line:", min(tabular_lines), "\n")
    cat("Last tabular line:", max(tabular_lines), "\n")
    
    # Find the longest consecutive stretch
    consecutive_groups <- split(tabular_lines, cumsum(c(1, diff(tabular_lines) != 1)))
    largest_group <- consecutive_groups[[which.max(lengths(consecutive_groups))]]
    
    cat("Largest tabular section: lines", min(largest_group), "to", max(largest_group), "\n")
    cat("Section preview:\n")
    
    section_start <- min(largest_group)
    for (i in section_start:(section_start + 5)) {
      if (i <= length(lines)) {
        cat(i, ":", lines[i], "\n")
      }
    }
    
    return(largest_group)
  }
  
  return(NULL)
}

# Parse the ancestral states section
parse_ancestral_states <- function(cafe_file, line_range = NULL) {
  
  lines <- readLines(cafe_file)
  
  if (is.null(line_range)) {
    cat("No line range provided. Attempting to find ancestral states...\n")
    line_range <- find_ancestral_states(cafe_file)
    
    if (is.null(line_range)) {
      cat("Could not find ancestral states section.\n")
      return(NULL)
    }
  }
  
  # Extract the section
  section_lines <- lines[min(line_range):max(line_range)]
  
  # Clean the lines
  section_lines <- section_lines[section_lines != ""]
  section_lines <- section_lines[!grepl("^#", section_lines)]
  
  cat("Attempting to parse", length(section_lines), "lines as tabular data...\n")
  
  # Try to parse as table
  temp_file <- tempfile()
  writeLines(section_lines, temp_file)
  
  tryCatch({
    # Read the data
    ancestral_data <- read.table(temp_file, header = TRUE, sep = "\t", 
                                stringsAsFactors = FALSE, fill = TRUE, 
                                check.names = FALSE)
    unlink(temp_file)
    
    cat("Successfully parsed table with", nrow(ancestral_data), "rows and", ncol(ancestral_data), "columns\n")
    cat("Column names:", paste(colnames(ancestral_data), collapse = ", "), "\n")
    
    return(ancestral_data)
    
  }, error = function(e) {
    unlink(temp_file)
    cat("Error parsing table:", e$message, "\n")
    
    # Try alternative parsing
    cat("Attempting alternative parsing...\n")
    for (i in 1:min(5, length(section_lines))) {
      parts <- strsplit(section_lines[i], "\t")[[1]]
      cat("Line", i, "has", length(parts), "parts:", paste(head(parts, 3), collapse = ", "), "...\n")
    }
    
    return(NULL)
  })
}

# Calculate per-node changes from ancestral states
calculate_per_node_changes <- function(ancestral_data) {
  
  if (is.null(ancestral_data) || nrow(ancestral_data) == 0) {
    return(NULL)
  }
  
  cat("Calculating per-node changes...\n")
  
  # Assume first column is family ID, rest are nodes/species
  family_col <- 1
  node_cols <- (family_col + 1):ncol(ancestral_data)
  
  if (length(node_cols) == 0) {
    cat("No node columns found.\n")
    return(NULL)
  }
  
  node_names <- colnames(ancestral_data)[node_cols]
  cat("Found", length(node_names), "nodes:", paste(head(node_names, 5), collapse = ", "), "...\n")
  
  # Convert to numeric
  numeric_data <- ancestral_data[, node_cols, drop = FALSE]
  numeric_data <- apply(numeric_data, 2, function(x) as.numeric(as.character(x)))
  
  # Calculate changes - this is simplified; ideally you'd use the tree structure
  # For now, calculate variance or mean absolute deviation as a proxy for change
  
  node_changes <- data.frame(
    node = node_names,
    avg_change = numeric(length(node_names)),
    stringsAsFactors = FALSE
  )
  
  for (i in 1:ncol(numeric_data)) {
    node_values <- numeric_data[, i]
    node_values <- node_values[!is.na(node_values) & is.finite(node_values)]
    
    if (length(node_values) > 1) {
      # Calculate some measure of expansion/contraction
      # Method 1: Mean deviation from overall mean
      overall_mean <- mean(node_values)
      mean_deviation <- mean(node_values - overall_mean)
      
      # Method 2: Standard deviation (magnitude of change)
      std_dev <- sd(node_values)
      
      # For now, use standard deviation as measure of change magnitude
      node_changes$avg_change[i] <- std_dev
    }
  }
  
  return(node_changes)
}

# Main function to extract per-node expansion/contraction
extract_per_node_changes <- function(cafe_file) {
  
  cat("=== Extracting Per-Node Changes from", cafe_file, "===\n")
  
  # Find ancestral states
  line_range <- find_ancestral_states(cafe_file)
  
  if (is.null(line_range)) {
    cat("Could not locate ancestral states section.\n")
    return(NULL)
  }
  
  # Parse ancestral states
  ancestral_data <- parse_ancestral_states(cafe_file, line_range)
  
  if (is.null(ancestral_data)) {
    cat("Could not parse ancestral states data.\n")
    return(NULL)
  }
  
  # Calculate changes
  node_changes <- calculate_per_node_changes(ancestral_data)
  
  return(list(
    ancestral_data = ancestral_data,
    node_changes = node_changes
  ))
}

# Usage:
# result <- extract_per_node_changes("Base_report.cafe")
# if (!is.null(result$node_changes)) {
#   print(result$node_changes)
# }

# Usage:
result <- extract_per_node_changes(INPUT_CAFE)
if (!is.null(result$node_changes)) {
   print(result$node_changes)
}
write.table(results, paste(dirname(INPUT_CAFE),"cafe_intermediate_res.txt",sep="/"),
quote=FALSE,col.names=TRUE,row.names=FALSE,sep="\t")