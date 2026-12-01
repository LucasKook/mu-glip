#' Exact DMG learning with the cut and reachability formulation
#'
#' Solves the same problem as \code{\link{dmg_optim}} (the DMG minimising the
#' weighted mismatch between its mu-separation model and the test decisions,
#' optionally with background knowledge and an edge penalty) with a different
#' mixed integer formulation: mu-connection as reachability in a state graph,
#' closure inequalities for separated decisions, cut inequalities (separated
#' on demand) for dependent decisions, joint cuts and subset consistency cuts.
#' The solver is the Python module \code{glipcut} (shipped in
#' \code{inst/python}), called as a subprocess with JSON files.
#'
#' The search is over all DMGs (members of Markov equivalence classes). For
#' the full bank (\code{max_size >= d - 2}) the maximal element of the optimal
#' member is returned; for restricted banks (weak learning) a greatest
#' element need not exist, and the member is returned. The loss is a class
#' invariant, so the optimal value equals that of \code{\link{dmg_optim}};
#' graphs can differ only among tied optimal classes. Background knowledge
#' always constrains a member (as \code{knowledge_target = "member"} in
#' \code{\link{dmg_optim}}); the edge penalty counts the member's edges.
#'
#' @inheritParams learn_dmg
#' @param tests Data frame of test results with columns \code{from},
#'   \code{to}, \code{given} (comma-separated conditioning variables without
#'   \code{to}) and \code{p.value} (optionally \code{raw_p_value} for the log
#'   weights), one row per query.
#' @param d Number of variables.
#' @param max_size Largest conditioning set size \eqn{|Z|} of the queries.
#' @param V Variable names.
#' @param trafo Function mapping p-values to 0/1 decisions (1 = dependence).
#' @param warmstart Optional DMG (list with \code{M1}, \code{M2}, named as
#'   \code{V}) used as MIP start; need not be maximal.
#' @param weight_type \code{"const"} (unit weights) or \code{"log"}
#'   (\eqn{-\log_2 p + 0.1}).
#' @param verbose Logical; show the solver's console output.
#' @param gurobi_args Named list; \code{TimeLimit} (default 60), \code{Threads}
#'   (default 1), \code{Seed} (default 1), \code{MIPGap} and \code{MIPGapAbs}
#'   (default 0) are used.
#' @param cut_options Named list of solver options of \code{glipcut}:
#'   \code{subset} (\code{"lp"}, \code{"static"} or \code{"none"}),
#'   \code{joint} (logical), \code{prune} (logical), \code{nodecuts}
#'   (\code{"root"}, \code{"all"} or \code{"none"}), \code{maximalize}
#'   (logical), \code{subset_rounds}.
#' @param python Python interpreter with \code{gurobipy}; default: the
#'   environment variable \code{GLIPCUT_PYTHON}, else \code{python3}. Create
#'   one with \code{inst/code/setup-python-glipcut.sh}.
#' @param keep_files Optional directory; if given, the input and result JSON
#'   files are kept there (for replay without R).
#' @param timeout Wall-clock limit (seconds) of the subprocess; default
#'   \code{TimeLimit + 600}.
#' @param rescore Logical. Recompute the loss of the returned graph with the
#'   brute-force oracle and stop if it differs from the solver objective.
#'
#' @return An object of class \code{"dmg"} (adjacency matrices \code{M1} and
#'   \code{M2}) with attributes \code{optim} (status, objval, objbound,
#'   mipgap, runtime, nodecount, maxmemused (peak memory in GB), certified,
#'   x), \code{tests}, \code{member}
#'   (the member found), \code{knowledge_member} (the same member if
#'   background knowledge was given) and \code{cut} (the full solver result).
#'   If no feasible solution is found, \code{M1 = M2 = NULL}.
#'
#' @seealso \code{\link{dmg_optim}}, \code{\link{learn_dmg}},
#'   \code{\link{find_max_dmg}}
#' @export
dmg_cut_optim <- function(
  tests, d = 3, max_size = 1, V = letters[1:d],
  trafo = \(x) as.numeric(x <= 0.05),
  warmstart = NULL,
  gurobi_args = list(),
  weight_type = c("const", "log"),
  forbidden = NULL, required = NULL,
  forbidden_bi = NULL, required_bi = NULL,
  forbidden_anc = NULL, required_anc = NULL,
  edge_constraints = NULL, edge_penalty = 0,
  cut_options = list(),
  python = NULL, keep_files = NULL, timeout = NULL, rescore = FALSE,
  verbose = FALSE
) {
  weight_type <- match.arg(weight_type)
  stopifnot(length(V) == d)
  bk <- .bk_validate(V,
    forbidden = forbidden, required = required,
    forbidden_bi = forbidden_bi, required_bi = required_bi,
    forbidden_anc = forbidden_anc, required_anc = required_anc,
    edge_penalty = edge_penalty
  )
  cons <- .ec_list(edge_constraints)

  ### Queries: same keys, decisions and weights as dmg_optim()
  keys <- paste(tests$from, tests$to, tests$given, sep = "|")
  if (anyDuplicated(keys)) stop("Invalid or duplicate DMG query keys")
  weight_p <- if ("raw_p_value" %in% names(tests)) tests$raw_p_value else tests$p.value
  valid_p <- function(x) all(is.finite(x) & x >= 0 & x <= 1)
  if (!valid_p(tests$p.value) || !valid_p(weight_p)) {
    stop("DMG p-values must be finite and between zero and one")
  }
  p <- trafo(tests$p.value)
  if (any(!p %in% c(0, 1))) stop("`trafo` must return 0/1 decisions")
  w <- if (weight_type == "const") {
    rep(1, nrow(tests))
  } else {
    -log2(pmax(weight_p, 2 * .Machine$double.eps)) + 0.1
  }
  queries <- lapply(seq_len(nrow(tests)), function(k) {
    i <- match(tests$from[k], V)
    j <- match(tests$to[k], V)
    g <- if (nzchar(tests$given[k])) strsplit(tests$given[k], ",")[[1]] else character(0)
    Z <- match(g, V)
    if (is.na(i) || is.na(j) || anyNA(Z) || i == j || i %in% Z || j %in% Z ||
        length(Z) > max_size) {
      stop("Invalid DMG query: ", keys[k])
    }
    list(i = i - 1L, j = j - 1L, C = I(c(Z, j) - 1L), p = p[k], w = w[k])
  })

  ### Knowledge (normalized as in dmg_optim()) and warm start
  mat <- function(B) if (is.null(B)) NULL else unname(1 * B)
  knowledge <- list(
    forbidden = mat(bk[["forbidden"]]), required = mat(bk[["required"]]),
    forbidden_bi = mat(bk[["forbidden_bi"]]), required_bi = mat(bk[["required_bi"]]),
    forbidden_anc = mat(bk[["forbidden_anc"]]), required_anc = mat(bk[["required_anc"]]),
    edge_constraints = lapply(cons, function(k) {
      if (!is.null(k[["coef_bi"]]) &&
          !isSymmetric(unname(1 * .bk_align(k[["coef_bi"]], V, "coef_bi")))) {
        stop("Edge constraint: `coef_bi` must be symmetric.")
      }
      list(coef = if (is.null(k[["coef"]])) NULL else mat(.bk_align(k[["coef"]], V, "coef")),
           coef_bi = if (is.null(k[["coef_bi"]])) NULL else mat(.bk_align(k[["coef_bi"]], V, "coef_bi")),
           sense = k[["sense"]], rhs = k[["rhs"]])
    }),
    edge_penalty = bk[["edge_penalty"]]
  )
  start <- NULL
  if (!is.null(warmstart)) {
    ws <- .bk_warmstart_dmg(warmstart, bk)
    start <- list(M1 = unname(1 * ws$M1[V, V]), M2 = unname(1 * ws$M2[V, V]))
  }
  ga <- function(name, default) if (is.null(gurobi_args[[name]])) default else gurobi_args[[name]]
  options <- c(list(
    time_limit = ga("TimeLimit", 60), threads = ga("Threads", 1),
    seed = ga("Seed", 1), mip_gap = ga("MIPGap", 0), mip_gap_abs = ga("MIPGapAbs", 0)
  ), cut_options)
  case <- list(d = d, max_size = max_size, queries = queries, start = start,
               knowledge = knowledge, options = options)

  ### Run the solver
  dir <- if (is.null(keep_files)) tempfile("glipcut-") else keep_files
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(dir, c("case.json", "result.json"))
  if (is.null(keep_files)) on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  unlink(files[2L])
  jsonlite::write_json(case, files[1L], auto_unbox = TRUE, digits = NA, null = "null")
  python <- if (is.null(python)) glipcut_python() else python
  module <- system.file("python", package = "muglip")
  if (!nzchar(module) || !dir.exists(file.path(module, "glipcut"))) {
    stop("glipcut module not found (inst/python of muglip)")
  }
  if (is.null(timeout)) timeout <- options$time_limit + 600
  ### a missing interpreter only warns here; the stop() below explains it
  status <- suppressWarnings(system2(python, c("-m", "glipcut", files),
    stdout = if (verbose) "" else FALSE, stderr = if (verbose) "" else FALSE,
    env = paste0("PYTHONPATH=", module), timeout = timeout
  ))
  if (!file.exists(files[2L])) {
    stop("glipcut produced no result (exit status ", status, "); is gurobipy ",
         "installed for ", python, "? See inst/code/setup-python-glipcut.sh")
  }
  res <- jsonlite::fromJSON(files[2L], simplifyVector = TRUE)
  if (identical(res$status, "ERROR")) stop("glipcut failed: ", res$message)

  optim <- list(
    status = res$status, objval = res$objval, objbound = res$objbound,
    mipgap = res$mipgap, runtime = res$runtime, nodecount = res$nodecount,
    maxmemused = res$maxmemused, certified = res$certified
  )
  if (is.null(res$M1)) {
    return(structure(list(M1 = NULL, M2 = NULL), class = "dmg",
                     optim = optim, tests = tests, cut = res))
  }
  named <- function(M) {
    M <- matrix(as.numeric(M), d, d)
    dimnames(M) <- list(V, V)
    M
  }
  G <- list(M1 = named(res$M1), M2 = named(res$M2))
  member <- list(M1 = named(res$member_M1), M2 = named(res$member_M2))
  optim$x <- c(member$M1[row(member$M1) != col(member$M1)],
               member$M2[upper.tri(member$M2)])
  if (rescore) {
    loss <- .cut_brute_loss(G, tests, V, max_size, p, w)
    if (abs(loss + bk[["edge_penalty"]] * sum(optim$x) - res$objval) > 1e-5) {
      stop("glipcut objective does not match the brute-force loss")
    }
  }
  structure(G,
    class = "dmg", optim = optim, tests = tests, member = member,
    knowledge_member = if (.bk_any(bk, edge_constraints)) member else NULL,
    cut = res
  )
}

# Weighted mismatch of G with the decisions p (1 = dependence) by the
# brute-force oracle (statements i, j, Z + {j} matched by normalized keys).
.cut_brute_loss <- function(G, tests, V, max_size, p, w) {
  bank <- compute_oracle_separations_summary_graph(G, max_size, method = "brute")
  norm <- function(from, to, given) {
    vapply(seq_along(from), function(k) {
      g <- if (nzchar(given[k])) strsplit(given[k], ",")[[1]] else character(0)
      paste(from[k], to[k], paste(V[sort(match(g, V))], collapse = ","), sep = "|")
    }, "")
  }
  sep <- bank$p.value[match(norm(tests$from, tests$to, tests$given),
                            norm(bank$from, bank$to, bank$given))]
  if (anyNA(sep)) stop("Queries missing from the oracle bank")
  sum(w * ((1 - sep) != p))
}

# Python interpreter for glipcut: GLIPCUT_PYTHON if set and non-empty, else
# python3.
glipcut_python <- function() {
  python <- Sys.getenv("GLIPCUT_PYTHON")
  if (nzchar(python)) python else "python3"
}
