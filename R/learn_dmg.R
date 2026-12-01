#' Learn a directed mixed graph from time series data
#'
#' Runs all pairwise and conditional Granger non-causality tests up to a
#' given conditioning-set size, then solves a mixed-integer program (via
#' Gurobi) to find the DMG that is most consistent with the test results.
#'
#' @param data A data frame or matrix of time series observations (rows = time
#'   points, columns = variables).
#' @param lags Integer vector of lag orders to include as predictors and
#'   conditioning variables in every test formula.
#' @param max_size Maximum conditioning-set size for Granger non-causality
#'   tests. Defaults to \code{min(p - 2, 1)} where \code{p} is the number of
#'   variables.
#' @param test Character string naming the test passed to \code{\link{rolling}};
#'   \code{"arima"} (default; F-test in a linear regression).
#' @param window_size Minimum window size for rolling tests. Defaults to
#'   \code{floor(n / 2)}.
#' @param naive Logical. If \code{TRUE}, run tests under causal sufficiency
#'   (no hidden common causes), i.e. skip tests with conditioning sets smaller
#'   than \code{d-2}.
#' @param type Window type passed to \code{\link{rolling}}: \code{"disjoint"}
#'   (default), \code{"rolling"}, or \code{"cumulative"}.
#' @param p.adjust.method Method passed to \code{\link[stats]{p.adjust}} for
#'   combining p-values across windows within each test. Default is
#'   \code{"holm"}.
#' @param parallel Logical. If \code{TRUE}, tests are run in parallel using
#'   \code{future}/\code{future.apply}. Set \code{future::plan()} before
#'   calling if you want to control the backend.
#' @param ncores Maximum number of cores to use when \code{parallel = TRUE}.
#'   Defaults to \code{parallel::detectCores() - 1}, capped at 15.
#' @param alpha Significance level used to classify each test as significant or
#'   not. Default is \code{0.05}.
#' @param trafo Function applied to each p-value to produce a 0/1 weight for
#'   the MIP objective. Defaults to \code{function(x) as.numeric(x <= alpha)}.
#' @param warmstart Optional DMG (a list with adjacency matrices \code{M1} for
#'   directed edges and \code{M2} for bidirected edges, with variable names as
#'   row/column names) used to warm-start the Gurobi solver. The provided graph
#'   \emph{must be maximal} within its Markov equivalence class; otherwise the
#'   warm-start solution may be infeasible. If your graph is not already
#'   maximal, convert it first with \code{\link{find_max_dmg}}. Internally,
#'   \code{learn_dmg()} always computes its own warm-start via
#'   \code{dmg_oracle_learn()}, which returns a maximal DMG by construction, so
#'   passing \code{NULL} (the default) is usually sufficient.
#' @param potential_step Logical. If \code{TRUE}, run the optional (expensive)
#'   potential-parent/sibling pruning step in the oracle algorithm. Default is
#'   \code{FALSE}.
#' @param edgehints Optional matrix or data frame of edge hints passed to
#'   \code{\link{dmg_optim}} to fix or penalise specific edges.
#' @param gurobi_args Named list of additional arguments forwarded to the
#'   Gurobi solver (e.g. \code{list(TimeLimit = 60)}).
#' @param test_args Named list of additional arguments forwarded to each
#'   \code{\link{rolling}} call.
#' @param return_tests_only Logical. If \code{TRUE}, return only the data frame
#'   of test results without running the MIP optimisation.
#' @param verbose Logical. If \code{TRUE}, print progress messages and a text
#'   progress bar during testing.
#' @param cache Logical. Cache constraint matrices for the MIP to disk so that
#'   repeated calls with the same dimensions skip expensive re-computation.
#'   Default is \code{TRUE}.
#' @param cache_dir Directory used for caching constraint matrices. Default is
#'   \code{"./.cache"}.
#' @param forbidden,required Optional \eqn{d \times d} 0/1 (or logical)
#'   matrices of background knowledge on directed edges: \code{[i, j] = 1}
#'   forbids or requires the edge \eqn{i \to j}. Rows and columns are matched
#'   to the variable names if the matrix has dimnames. Diagonal entries are
#'   ignored (self-edges are always present).
#' @param forbidden_bi,required_bi As \code{forbidden}/\code{required} for
#'   bidirected edges \eqn{i \leftrightarrow j}; the matrices are symmetrized.
#' @param forbidden_anc,required_anc As \code{forbidden}/\code{required} for
#'   ancestral relations: \code{[i, j] = 1} forbids or requires a directed
#'   path \eqn{i \to \dots \to j}. Encoded with reachability variables
#'   (forbidden) and a unit flow from \eqn{i} to \eqn{j} (required).
#' @param edge_constraints Optional list of general linear constraints on the
#'   edge indicators. Each constraint is a list with a \eqn{d \times d}
#'   coefficient matrix \code{coef} (directed edges, \code{[i, j]} is the
#'   coefficient of \eqn{i \to j}) and/or a symmetric \code{coef_bi}
#'   (bidirected edges, upper triangle used), together with \code{sense}
#'   (\code{"<="}, \code{">="} or \code{"="}) and \code{rhs}. A single
#'   constraint may be passed without the enclosing list. Example: at most
#'   one parent of \code{"y"}: \code{list(coef = C, sense = "<=", rhs = 1)}
#'   with \code{C[, "y"] = 1}.
#' @param edge_penalty Single non-negative number added to the objective for
#'   every (non-self) directed and bidirected edge, e.g., to break ties among
#'   optimal graphs in favour of sparse graphs.
#' @param knowledge_target \code{"member"} (default) or \code{"maximal"}:
#'   whether the background knowledge must hold in some member of the Markov
#'   equivalence class or in its maximal element; see Details.
#' @param encoding \code{"rank"} (default): the shortest-walk encoding of
#'   \code{\link{dmg_optim}}; \code{"cut"}: the cut and reachability
#'   formulation of \code{\link{dmg_cut_optim}} (same optimization problem;
#'   needs Python with \code{gurobipy}, see \code{GLIPCUT_PYTHON}). With
#'   \code{"cut"}, background knowledge always constrains a member of the
#'   class, and \code{edgehints} are not supported.
#' @param cut_options Named list of solver options passed to
#'   \code{\link{dmg_cut_optim}} (used with \code{encoding = "cut"}).
#' @param ... Additional arguments passed to \code{\link{.list_tests()}}.
#'
#' @details
#' Background knowledge is imposed as hard constraints in the integer
#' program (bounds and additional rows and columns appended after the cached
#' constraint matrix, so caches are unaffected). If the constraints are
#' infeasible, or the solver stops before finding a feasible solution, the
#' returned graph has \code{M1 = M2 = NULL} and the solver output in
#' \code{attr(, "optim")}. The warm start is made consistent with the edge
#' knowledge by setting forbidden edges to zero and required edges to one;
#' the result need no longer be maximal, in which case Gurobi may reject it.
#'
#' The knowledge refers to the true graph, which is only identified up to
#' its Markov equivalence class. With \code{knowledge_target = "member"}
#' (default), a class is admissible if \emph{some} member satisfies the
#' knowledge: the program is solved without maximality constraints, and the
#' returned graph is the maximal element of the class found (full
#' conditioning sets), which need not satisfy the knowledge itself; the
#' member that does is stored in \code{attr(, "knowledge_member")}. For
#' example, a confounded pair \eqn{p \leftrightarrow m} has directed edges
#' \eqn{p \to m} and \eqn{m \to p} in its maximal element, yet is admissible
#' when \eqn{p \to m} is forbidden. With \code{knowledge_target = "maximal"}
#' (as in glip), the knowledge is imposed on the maximal element; forbidden
#' edges and ancestral relations then also exclude such classes.
#'
#' @return An object of class \code{"learned_dmg"}, a list with components:
#'   \describe{
#'     \item{\code{tests}}{Data frame with one row per test, containing columns
#'       \code{from}, \code{to}, \code{given}, \code{formula}, \code{p.value},
#'       and \code{weight}.}
#'     \item{\code{graph}}{The learned DMG returned by \code{\link{dmg_optim}},
#'       containing adjacency matrices \code{M1} (directed) and \code{M2}
#'       (bidirected).}
#'   }
#'   Attributes include \code{vars}, \code{max_size}, \code{test}, and
#'   \code{warmstart} (the oracle DMG used to initialise the solver).
#'
#' @seealso \code{\link{dmg_optim}}, \code{\link{falsify_dmg}},
#'   \code{\link{find_max_dmg}}, \code{\link{rolling}}
#'
#' @export
#' @importFrom future.apply future_lapply
#' @importFrom future plan multisession sequential
learn_dmg <- function(
  data, lags, max_size = NULL, test = "arima", window_size = NULL,
  naive = FALSE, type = "disjoint", p.adjust.method = "holm",
  parallel = FALSE, ncores = NULL, alpha = 0.05,
  trafo = \(x) as.numeric(x <= alpha),
  warmstart = NULL, potential_step = FALSE, edgehints = NULL,
  gurobi_args = list(), test_args = NULL, return_tests_only = FALSE,
  verbose = FALSE, cache = TRUE, cache_dir = "./.cache",
  forbidden = NULL, required = NULL, forbidden_bi = NULL, required_bi = NULL,
  forbidden_anc = NULL, required_anc = NULL, edge_constraints = NULL,
  edge_penalty = 0, knowledge_target = c("member", "maximal"),
  encoding = c("rank", "cut"), cut_options = list(), ...
) {
  knowledge_target <- match.arg(knowledge_target)
  encoding <- match.arg(encoding)
  if (encoding == "cut") {
    if (!is.null(edgehints)) stop("`edgehints` are not supported with encoding = \"cut\".")
    if (knowledge_target == "maximal") {
      stop("encoding = \"cut\" imposes knowledge on a member (knowledge_target = \"member\").")
    }
  }
  ### Pre-process
  vars <- colnames(data)
  ### Fail early on invalid background knowledge (before running any test)
  .bk_validate(vars,
    forbidden = forbidden, required = required,
    forbidden_bi = forbidden_bi, required_bi = required_bi,
    forbidden_anc = forbidden_anc, required_anc = required_anc,
    edge_penalty = edge_penalty
  )
  max_size <- min(max(1, length(vars) - 2), max_size)

  if (parallel) {
    nc <- min(parallel::detectCores() - 1, 15, ncores)
    plan(multisession, workers = nc)
    my_apply <- \(...) future_lapply(..., future.seed = TRUE)
  } else {
    my_apply <- lapply
  }

  if (is.null(window_size)) {
    window_size <- floor(NROW(data) / 2)
  }

  ### Set naive = TRUE to run tests under causal sufficiency assumption
  all_tests <- .list_tests(vars, max_size, lX = lags, lZ = lags, naive = naive, ...)
  sets <- all_tests$sets
  fml <- all_tests$formulas

  if (verbose) {
    cat("\nRunning Granger causality tests...\n")
    pb <- utils::txtProgressBar(min = 0, max = length(fml), style = 3, width = 60)
  }
  res <- my_apply(seq_along(fml), \(iter) {
    if (verbose) {
      utils::setTxtProgressBar(pb, iter)
    }
    res <- do.call("rolling", c(list(
      formula = fml[[iter]], data = data, test = test,
      min_size = window_size, type = type
    ), test_args))
    pval <- min(stats::p.adjust(res$p.values, method = p.adjust.method))
    data.frame(
      from = sets[[iter]][["X"]],
      to = sets[[iter]][["Y"]],
      given = paste0(sets[[iter]][["Z"]], collapse = ","),
      formula = paste0(deparse(fml[[iter]]), collapse = ""),
      p.value = pval, size = length(sets[[iter]][["Z"]]), weight = 1
    )
  }) |> do.call("rbind", args = _)

  if (parallel) {
    plan(sequential)
  }

  if (return_tests_only) {
    return(res)
  }

  if (is.null(warmstart)) {
    if (verbose) {
      cat("\nComputing warmstart DMG...\n")
    }
    warmstart <- dmg_oracle_learn(res, vars, alpha, potential_step = potential_step)
  }

  dmg <- if (encoding == "cut") {
    dmg_cut_optim(res,
      d = length(vars), max_size = max_size, V = vars,
      trafo = trafo, warmstart = warmstart, gurobi_args = gurobi_args,
      forbidden = forbidden, required = required,
      forbidden_bi = forbidden_bi, required_bi = required_bi,
      forbidden_anc = forbidden_anc, required_anc = required_anc,
      edge_constraints = edge_constraints, edge_penalty = edge_penalty,
      cut_options = cut_options, verbose = verbose
    )
  } else dmg_optim(res,
    d = length(vars), max_size = max_size, V = vars,
    trafo = trafo, warmstart = warmstart, edgehints = edgehints,
    gurobi_args = gurobi_args, verbose = verbose, cache = cache,
    cache_dir = cache_dir, forbidden = forbidden, required = required,
    forbidden_bi = forbidden_bi, required_bi = required_bi,
    forbidden_anc = forbidden_anc, required_anc = required_anc,
    edge_constraints = edge_constraints, edge_penalty = edge_penalty,
    knowledge_target = knowledge_target
  )

  structure(list(tests = res, graph = dmg),
    class = "learned_dmg", vars = vars, max_size = max_size,
    test = test, warmstart = warmstart, encoding = encoding
  )
}

#' @exportS3Method print learned_dmg
print.learned_dmg <- function(x, print_tests = FALSE, ...) {
  if (print_tests) {
    cat("\nTests:\n")
    print(x$tests[, c("from", "to", "given", "p.value")])
  }
  cat("\nLearned DMG:\n")
  print(x$graph)
}
