#' LPCMCI as a competitor for summary-DMG learning
#'
#' Learns a lagged window graph with latent variables by LPCMCI (Gerhardus
#' and Runge, 2020; Python package \pkg{tigramite}) and turns it into a
#' summary DMG that is comparable with \code{learn_dmg()}:
#' \enumerate{
#'   \item \strong{Window graph}: LPCMCI with lagged links only
#'         (\code{tau_min = 1}) and partial-correlation t-tests.
#'   \item \strong{ADMG}: every lagged link points forward in time, so its
#'         later endpoint is an arrowhead. Circle (\code{o}) and conflict
#'         (\code{x}) marks at the earlier endpoint become tails (as in
#'         Zhang's construction of a MAG from a PAG); \code{<->} stays
#'         bidirected. Orienting forward in time cannot create directed
#'         cycles.
#'   \item \strong{Summary graph}: \eqn{X \to Y} if some
#'         \eqn{X_{t-\tau} \to Y_t}, and \eqn{X \leftrightarrow Y} if some
#'         \eqn{X_{t-\tau} \leftrightarrow Y_t}.
#'   \item \strong{Maximal element}: the largest DMG with the same
#'         mu-separations as the summary graph (full conditioning).
#' }
#'
#' @param data Numeric matrix or data frame of observed time series, one
#'   column per process and rows in time order (no missing values).
#' @param tau_max Maximum lag of the window graph; use the largest lag of the
#'   F-tests used for DMG learning.
#' @param alpha Significance level of the conditional-independence tests
#'   (LPCMCI's \code{pc_alpha}).
#' @param time_limit Wall-clock limit in seconds for the LPCMCI run itself
#'   (\code{Inf} for none). A run that reaches it returns no graph.
#' @param python Python interpreter with \pkg{tigramite} installed; defaults
#'   to the environment variable \code{LPCMCI_PYTHON}, else \code{python3}.
#'
#' @return \code{lpcmci_dmg_learn()} returns a list with the \code{status}
#'   (\code{"COMPLETED"} or \code{"TIME_LIMIT"}), the maximal summary DMG
#'   \code{graph} (\code{M1}, \code{M2}), the collapsed \code{summary} graph
#'   before maximalization, the LPCMCI \code{window} graph (character array),
#'   the counts of resolved endpoint \code{marks}, the settings, the
#'   \pkg{tigramite} version and the LPCMCI runtime in seconds. The graphs and
#'   marks are \code{NULL} when the time limit was reached.
#'
#' @details LPCMCI runs in a separate Python process, so that the time limit
#'   can stop it; the data are passed exactly as binary doubles.
#'
#' @export
lpcmci_dmg_learn <- function(data, tau_max, alpha, time_limit = Inf,
                             python = lpcmci_python()) {
  data <- as.data.frame(data)
  V <- colnames(data)
  window <- lpcmci_window_graph(data, tau_max, alpha, time_limit, python)
  result <- list(
    status = window$status, graph = NULL, summary = NULL, window = NULL,
    marks = NULL, tau_max = tau_max, alpha = alpha, time_limit = time_limit,
    tigramite_version = window$tigramite_version, runtime = window$runtime
  )
  if (window$status == "COMPLETED") {
    admg <- lpcmci_window_admg(window$graph)
    result$summary <- lpcmci_summary_dmg(admg, V)
    result$graph <- lpcmci_maximal_dmg(result$summary)
    result$window <- window$graph
    result$marks <- admg$marks
  }
  result
}

#' @describeIn lpcmci_dmg_learn Run LPCMCI (lagged links only) in a Python
#'   process. Returns the status, the runtime, the tigramite version and the
#'   window graph: a character array \code{[i, j, tau + 1]} with the link from
#'   process i at time t - tau to process j at time t (\code{NULL} after a
#'   time limit).
#' @export
lpcmci_window_graph <- function(data, tau_max, alpha, time_limit = Inf,
                                python = lpcmci_python()) {
  data <- as.matrix(data)
  if (!is.numeric(data) || anyNA(data) || ncol(data) < 2L) {
    stop("LPCMCI needs a complete numeric matrix with at least two columns")
  }
  if (length(tau_max) != 1L || tau_max < 1 || tau_max != round(tau_max)) {
    stop("tau_max must be a positive integer")
  }
  if (length(time_limit) != 1L || is.na(time_limit) || time_limit <= 0) {
    stop("time_limit must be positive (Inf for none)")
  }
  V <- colnames(data)

  # Exchange files: data as row-major little-endian doubles, results as text.
  files <- tempfile(c("lpcmci-script-", "lpcmci-data-", "lpcmci-out-"))
  on.exit(unlink(files), add = TRUE)
  writeLines(lpcmci_python_script, files[1L])
  con <- file(files[2L], "wb")
  writeBin(as.vector(t(data)), con, size = 8L, endian = "little")
  close(con)
  limit <- if (is.finite(time_limit)) time_limit else 0
  # The script stops LPCMCI itself; the outer timeout only guards a hang.
  status <- system2(
    python,
    c(files[1L], files[2L], files[3L], nrow(data), ncol(data), tau_max, alpha, limit),
    stdout = FALSE, stderr = FALSE,
    timeout = if (is.finite(time_limit)) time_limit + 600 else 0
  )
  if (status != 0L || !file.exists(files[3L])) {
    stop("LPCMCI failed (exit status ", status, "); is tigramite installed for ",
         python, "?")
  }

  out <- readLines(files[3L])
  graph <- NULL
  if (out[1L] == "COMPLETED") {
    # Python writes the [i, j, tau] array in row-major order, "." for no link.
    values <- strsplit(out[4L], "\t", fixed = TRUE)[[1L]]
    values[values == "."] <- ""
    d <- ncol(data)
    graph <- aperm(array(values, c(tau_max + 1L, d, d)), c(3L, 2L, 1L))
    dimnames(graph) <- list(V, V, paste0("lag", 0:tau_max))
  }
  list(
    status = out[1L], runtime = as.numeric(out[2L]),
    tigramite_version = out[3L], graph = graph
  )
}

# Python interpreter for LPCMCI: LPCMCI_PYTHON if set and non-empty, else
# python3.
lpcmci_python <- function() {
  python <- Sys.getenv("LPCMCI_PYTHON")
  if (nzchar(python)) python else "python3"
}

# Python side of lpcmci_window_graph(): LPCMCI with partial-correlation
# t-tests, lagged links only, stopped by a timer after `limit` seconds (0: no
# limit). Output lines: status, runtime, tigramite version, graph.
lpcmci_python_script <- c(
  "import signal, sys, time",
  "from importlib.metadata import version",
  "import numpy as np",
  "from tigramite import data_processing as pp",
  "from tigramite.lpcmci import LPCMCI",
  "from tigramite.independence_tests.parcorr import ParCorr",
  "data, out, n, d, tau_max, alpha, limit = sys.argv[1:8]",
  "x = np.fromfile(data, dtype='<f8').reshape(int(n), int(d))",
  "learner = LPCMCI(dataframe=pp.DataFrame(x),",
  "                 cond_ind_test=ParCorr(significance='analytic'), verbosity=0)",
  "class TimeLimit(Exception):",
  "    pass",
  "def stop(signum, frame):",
  "    raise TimeLimit()",
  "signal.signal(signal.SIGALRM, stop)",
  "start = time.time()",
  "if float(limit) > 0:",
  "    signal.setitimer(signal.ITIMER_REAL, float(limit))",
  "try:",
  "    graph = learner.run_lpcmci(tau_min=1, tau_max=int(tau_max),",
  "                               pc_alpha=float(alpha))['graph']",
  "    signal.setitimer(signal.ITIMER_REAL, 0)",
  "    status = 'COMPLETED'",
  "except TimeLimit:",
  "    graph, status = None, 'TIME_LIMIT'",
  "runtime = time.time() - start",
  "lines = [status, repr(runtime), version('tigramite')]",
  "if graph is not None:",
  "    lines.append('\\t'.join(v if v else '.' for v in graph.ravel(order='C')))",
  "open(out, 'w').write('\\n'.join(lines) + '\\n')"
)

#' @describeIn lpcmci_dmg_learn Resolve the endpoint marks of a lagged LPCMCI
#'   window graph into directed and bidirected links (logical arrays) and
#'   count the marks.
#' @param graph LPCMCI window graph: character array \code{[i, j, tau + 1]}.
#' @export
lpcmci_window_admg <- function(graph) {
  if (!is.character(graph) || length(dim(graph)) != 3L ||
      dim(graph)[1L] != dim(graph)[2L] || dim(graph)[3L] < 2L) {
    stop("Expected a character array [process, process, lag]")
  }
  if (any(graph[, , 1L] != "")) {
    stop("Contemporaneous links are not allowed (tau_min = 1)")
  }
  # Earlier endpoint first, later endpoint (always an arrowhead) last.
  to_tail <- c("-->", "o->", "x->")
  known <- c("", to_tail, "<->")
  if (!all(graph %in% known)) {
    stop("Unexpected LPCMCI link: ", paste(setdiff(unique(graph), known), collapse = ", "))
  }
  marks <- vapply(c(to_tail, "<->"), function(m) sum(graph == m), 0)
  list(
    directed = array(graph %in% to_tail, dim(graph), dimnames(graph)),
    bidirected = array(graph == "<->", dim(graph), dimnames(graph)),
    marks = marks
  )
}

#' @describeIn lpcmci_dmg_learn Collapse a window ADMG to its summary DMG
#'   (self-edges always present, as for every DMG in this package).
#' @param admg Output of \code{lpcmci_window_admg()}.
#' @param V Process names.
#' @export
lpcmci_summary_dmg <- function(admg, V) {
  M1 <- apply(admg$directed, c(1, 2), any) * 1
  # A link i(t - tau) <-> j(t) is the same latent confounding of i and j.
  M2 <- apply(admg$bidirected, c(1, 2), any)
  M2 <- (M2 | t(M2)) * 1
  diag(M1) <- diag(M2) <- 1
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  list(M1 = M1, M2 = M2)
}

#' @describeIn lpcmci_dmg_learn Maximal DMG with the same mu-separations as
#'   \code{G} (full conditioning), as for the PC representative.
#' @param G Summary DMG, a list with \code{M1} and \code{M2}.
#' @export
lpcmci_maximal_dmg <- function(G) {
  V <- colnames(G$M1)
  separations <- compute_oracle_separations_summary_graph(
    G, length(V) - 2L, method = "brute"
  )
  maximal <- dmg_oracle_learn(separations, V, alpha = 0.5, potential_step = TRUE)
  graph <- list(M1 = maximal$M1, M2 = maximal$M2)
  check <- compute_oracle_separations_summary_graph(
    graph, length(V) - 2L, method = "brute"
  )
  if (!identical(check$p.value, separations$p.value)) {
    stop("Maximalization changed the separation model")
  }
  graph
}
