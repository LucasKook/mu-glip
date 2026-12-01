### Oracle-corruption experiment (E1): audit saved fits and summarize pairs
### Replays the binary corruption of every case and computes paired PC/GLIP
### summaries via dmg_server_analysis(); never fits.
### Run from repo root:
###   Rscript inst/code/dmg-oracle-analysis.R <design_dir> <work_root> \
###     <analysis_out> <seconds> <threads>
### Exits nonzero unless every planned case is complete.

# ---- Helpers -----------------------------------------------------------------

# Replay the corruption of a saved fit input and check it against the saved
# corruption summary; returns that summary.
dmg_oracle_input_audit <- function(input, row) {
  case <- list(
    graph = input$graph, oracle = input$oracle, tests = input$tests,
    corruption = input$corruption, V = rownames(input$graph$M1)
  )
  audit <- dmg_oracle_audit(case, row)
  if (!identical(audit, input$corruption_summary)) {
    stop("Saved corruption summary differs from replay")
  }
  audit
}

# ---- Analysis ----------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5L) {
    stop("Expected design dir, work root, analysis output, seconds and threads")
  }
  devtools::load_all()
  for (file in c("dmg-corrupted-pval.R", "dmg-evaluation.R",
                 "dmg-test-decisions.R", "dmg-paired-learning.R",
                 "dmg-fit-case.R", "dmg-oracle-design.R", "dmg-oracle-data.R",
                 "dmg-server-analysis.R")) {
    source(file.path("inst/code", file))
  }
  result <- dmg_server_analysis(
    args[1L], # design directory
    file.path(args[2L], "fits"), # fit root under the work root
    args[3L], # analysis output directory
    as.numeric(args[4L]), # time limit (s) of the fits to analyze
    as.numeric(args[5L]), # Gurobi threads of the fits to analyze
    design_factory = dmg_oracle_design,
    group_fields = c(
      "scope", "d", "M2prob", "regime", "rate", "profile", "alpha",
      "objective", "max_size"
    ),
    input_audit = dmg_oracle_input_audit,
    extra_sources = file.path("inst/code", c(
      "dmg-oracle-analysis.R", "dmg-oracle-design.R",
      "dmg-oracle-data.R", "dmg-corrupted-pval.R"
    ))
  )
  if (any(result$coverage$status != "COMPLETE")) quit(status = 1L)
}
