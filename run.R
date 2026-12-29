#!/usr/bin/env Rscript

library(argparse)

# Source main functions
source("src/main.R")

# Parse command line arguments
parser <- ArgumentParser(description="OmniBenchmark module")

# Required by OmniBenchmark
parser$add_argument("--output_dir", dest="output_dir", type="character", required=TRUE,
                   help="Output directory for results")
parser$add_argument("--name", dest="name", type="character", required=TRUE,
                   help="Module name/identifier")
# Stage-specific inputs
parser$add_argument("--data.sce", dest="data_sce",
                   type="character", required=TRUE,
                   help="Input: data.sce")

# Parameters (set in benchmark.yaml)
parser$add_argument("--k", dest = "k", type = "integer", default = 20)
parser$add_argument("--min_cells", dest = "min_cells", type = "integer", default = 10)
parser$add_argument("--min_reps", dest = "min_reps", type = "integer", default = 3)
parser$add_argument(
  "--output",
  action = "append",
  default = NULL
)
args <- parser$parse_args()

cat("Output directory:", args$output_dir, "\n")
cat("Module name:", args$name, "\n")
cat("data.sce:", args$data_sce, "\n")

# TODO: Implement your module logic
# Process the data using main function
process_data(args)
