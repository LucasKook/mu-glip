### Build the background-knowledge fixtures of glipcut: dmg_optim() solves of
### small cases with each kind of knowledge (member semantics).
### Usage (repository root, Gurobi available):
###   Rscript inst/python/glipcut/tests/make-knowledge-fixtures.R
### Writes inst/python/glipcut/tests/fixtures/knowledge.json: per (case, spec)
### the case (0-based queries, start adjusted to the knowledge as in
### dmg_optim()), the normalized knowledge and dmg_optim()'s optimal objective
### (loss + edge_penalty * member edges).
### Specs: forbidden (edges into X1), required (X1 -> X2), forbidden_bi (all),
### required_bi (X1 <-> X3), forbidden_anc (X1 not an ancestor of X2),
### required_anc (X3 an ancestor of X1), edge_constraints (at most 2 directed
### and at most 1 bidirected edge), penalty 0.01 alone (member search,
### maximal_element_only = FALSE), penalty 0.01 with forbidden.
suppressMessages(devtools::load_all(quiet = TRUE))
source("inst/code/dmg-evaluation.R")
source("inst/code/dmg-test-decisions.R")
source("inst/code/dmg-paired-learning.R")
fx <- "inst/python/glipcut/tests/fixtures"

srcs <- list(
  list(run = "inst/results/encoding-cuts/member/run-20261113", rows = 1:2),
  list(run = "inst/results/encoding-cuts/run-20261113", rows = 1:4)
)
specs <- function(d, V) {
  Z <- matrix(0, d, d, dimnames = list(V, V))
  fb <- Z; fb[, 1] <- 1
  rq <- Z; rq[1, 2] <- 1
  fbi <- Z + 1
  rbi <- Z; rbi[1, 3] <- rbi[3, 1] <- 1
  fan <- Z; fan[1, 2] <- 1
  ran <- Z; ran[3, 1] <- 1
  one <- Z + 1
  list(
    forbidden = list(forbidden = fb),
    required = list(required = rq),
    forbidden_bi = list(forbidden_bi = fbi),
    required_bi = list(required_bi = rbi),
    forbidden_anc = list(forbidden_anc = fan),
    required_anc = list(required_anc = ran),
    edge_constraints = list(edge_constraints = list(
      list(coef = one, sense = "<=", rhs = 2),
      list(coef_bi = one, sense = "<=", rhs = 1))),
    penalty = list(edge_penalty = .01),
    penalty_forbidden = list(edge_penalty = .01, forbidden = fb)
  )
}
mat <- function(B) if (is.null(B)) NULL else unname(1 * B)

out <- list()
for (src in srcs) {
  man <- read.csv(file.path(src$run, "manifest.csv"))
  for (row in src$rows) {
    cs <- man[row, ]
    x <- readRDS(cs$path)
    tests <- if (!is.null(x$bank)) x$bank$tests else x$tests
    d <- cs$d
    V <- paste0("X", seq_len(d))
    prep <- dmg_prepare_pair(tests, V, .01, "none", cs$max_size)
    base <- jsonlite::fromJSON(file.path(src$run, "cut", sprintf("%03d.json", row)),
                               simplifyVector = FALSE)
    for (nm in names(specs(d, V))) {
      sp <- specs(d, V)[[nm]]
      args <- c(list(prep$decisions, d = d, max_size = cs$max_size, V = V,
        trafo = function(p) as.numeric(p <= .01), warmstart = prep$pc,
        cache = TRUE, cache_dir = "inst/results/encoding-cuts/run-20261113/cache",
        gurobi_args = list(TimeLimit = 60, Threads = 1, Seed = 1, MIPGap = 0,
                           MIPGapAbs = 0, OutputFlag = 0, PoolSolutions = 1,
                           PoolSearchMode = 0),
        weight_type = "const"), sp)
      if (identical(nm, "penalty")) args$maximal_element_only <- FALSE
      fit <- do.call(dmg_optim, args)
      sol <- attr(fit, "optim")
      ### [[ ]], not $: sp$forbidden would partially match forbidden_bi
      bk <- .bk_validate(V,
        forbidden = sp[["forbidden"]], required = sp[["required"]],
        forbidden_bi = sp[["forbidden_bi"]], required_bi = sp[["required_bi"]],
        forbidden_anc = sp[["forbidden_anc"]], required_anc = sp[["required_anc"]],
        edge_penalty = if (is.null(sp[["edge_penalty"]])) 0 else sp[["edge_penalty"]])
      ws <- .bk_warmstart_dmg(prep$pc, bk)
      ec <- lapply(.ec_list(sp[["edge_constraints"]]), function(k)
        list(coef = mat(k[["coef"]]), coef_bi = mat(k[["coef_bi"]]), sense = k[["sense"]], rhs = k[["rhs"]]))
      case <- base
      case$max_size <- cs$max_size
      case$start <- list(M1 = unname(ws$M1), M2 = unname(ws$M2))
      case$knowledge <- list(
        forbidden = mat(bk[["forbidden"]]), required = mat(bk[["required"]]),
        forbidden_bi = mat(bk[["forbidden_bi"]]), required_bi = mat(bk[["required_bi"]]),
        forbidden_anc = mat(bk[["forbidden_anc"]]), required_anc = mat(bk[["required_anc"]]),
        edge_constraints = ec, edge_penalty = bk[["edge_penalty"]])
      case$spec <- nm
      case$case <- cs$case
      case$r_status <- sol$status
      case$r_objval <- if (is.null(sol$objval)) NA else sol$objval
      out[[length(out) + 1]] <- case
      cat(cs$case, nm, sol$status, sol$objval, "\n")
    }
  }
}
jsonlite::write_json(out, file.path(fx, "knowledge.json"), auto_unbox = TRUE,
                     digits = NA, null = "null")
cat(length(out), "knowledge fixtures\n")
