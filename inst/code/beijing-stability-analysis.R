### Beijing air quality: descriptive chronological stability summaries of the
### learned graphs (PC and GLIP, optionally LPCMCI) across calendar windows
### Sourced by the result collectors; defines beijing_stability_summary().
### `graphs` is a named list by plan case_id, each holding the available DMGs
### by method. Only adjacent PLANNED windows form transitions, so missing fits never
### bridge gaps. Windows overlap: no independence assumptions or fitting.

# ---- Helpers -----------------------------------------------------------------

# Summarize edge presence, per-stratum edge persistence, changes between
# chronologically adjacent windows and pairwise method disagreement per window.
# Strata are role x profile x alpha x objective x budget. "paired" windows have
# graphs from all `methods`. V: the four processes (default: taken from the
# graphs' names, else PM2.5, NO2, TEMP, WSPM).
beijing_stability_summary <- function(plan, graphs, methods = c("PC", "GLIP"),
                                      V = NULL) {
  required <- c(
    "case_id", "window_id", "role", "profile", "alpha", "objective",
    "start_date", "end_date", "seconds", "threads"
  )
  if (!is.data.frame(plan) || !nrow(plan) || !all(required %in% names(plan)) ||
      anyNA(plan[required]) || anyDuplicated(plan$case_id) ||
      !is.list(graphs) ||
      (length(graphs) && (is.null(names(graphs)) ||
        anyDuplicated(names(graphs)) || !all(names(graphs) %in% plan$case_id)))) {
    stop("Invalid stability inputs")
  }
  plan$start_date <- as.Date(plan$start_date)
  plan$end_date <- as.Date(plan$end_date)
  if (anyNA(plan$start_date) || anyNA(plan$end_date) ||
      any(plan$end_date < plan$start_date)) {
    stop("Invalid calendar dates")
  }

  # Fixed edge bank: 12 ordered directed pairs, then 6 unordered bidirected.
  if (is.null(V)) {
    first <- unlist(lapply(graphs, function(x) Filter(Negate(is.null), x)),
                    recursive = FALSE)
    V <- if (length(first)) rownames(first[[1L]]$M1) else NULL
    if (is.null(V)) V <- c("PM2.5", "NO2", "TEMP", "WSPM")
  }
  if (length(V) != 4L || anyDuplicated(V)) stop("Expected four distinct processes")
  directed <- expand.grid(from = V, to = V, stringsAsFactors = FALSE)
  directed <- directed[directed$from != directed$to, ]
  directed$type <- "directed"
  bidirected <- as.data.frame(t(combn(V, 2)), stringsAsFactors = FALSE)
  names(bidirected) <- c("from", "to")
  bidirected$type <- "bidirected"
  edges <- rbind(directed, bidirected)
  rownames(edges) <- NULL

  # 0/1 indicator of each bank edge in graph G.
  edge_values <- function(G) {
    vapply(seq_len(nrow(edges)), function(i) {
      G[[if (edges$type[i] == "directed") "M1" else "M2"]][edges$from[i], edges$to[i]]
    }, 0)
  }

  # Validated graphs and their separation banks, by case and method.
  clean <- banks <- list()
  for (id in names(graphs)) {
    x <- graphs[[id]]
    if (!is.list(x) || anyDuplicated(names(x)) || !all(names(x) %in% methods)) {
      stop("Unknown or duplicate method")
    }
    clean[[id]] <- banks[[id]] <- list()
    for (method in names(x)) {
      if (!is.null(x[[method]])) {
        G <- dmg_metric_graph(x[[method]], V)
        clean[[id]][[method]] <- G
        banks[[id]][[method]] <- dmg_pair_bank(G, 2L)
      }
    }
  }
  available <- function(id, m) !is.null(clean[[id]][[m]])

  strata <- c("role", "profile", "alpha", "objective", "seconds", "threads")
  groups <- split(
    seq_len(nrow(plan)),
    interaction(plan[strata], drop = TRUE, lex.order = TRUE)
  )
  coverage <- plan
  for (method in methods) {
    coverage[[paste0(tolower(method), "_available")]] <-
      vapply(plan$case_id, available, FALSE, m = method)
  }
  coverage$paired <- Reduce(`&`, coverage[paste0(tolower(methods), "_available")])
  persistence <- transitions <- method_pairs <- list()

  # Edge presence per case, method and edge; NA where the graph is missing.
  presence <- list()
  for (i in seq_len(nrow(plan))) {
    for (method in methods) {
      id <- plan$case_id[i]
      ok <- available(id, method)
      meta <- plan[
        rep(i, nrow(edges)),
        c("case_id", "window_id", "start_date", "end_date", strata),
        drop = FALSE
      ]
      rownames(meta) <- NULL
      presence[[length(presence) + 1L]] <- cbind(
        meta,
        method = method, edges, available = ok,
        present = if (ok) {
          edge_values(clean[[id]][[method]])
        } else {
          rep(NA_real_, nrow(edges))
        }
      )
    }
  }

  # Graph distance, separation disagreement and edge changes between two
  # (case, method) graphs; incomplete when either graph is missing.
  compare <- function(id1, m1, id2, m2) {
    if (!available(id1, m1) || !available(id2, m2)) {
      return(data.frame(
        complete = FALSE, graph_distance = NA_real_, sep = NA_real_,
        n_queries = 48L, edges_added = NA_real_, edges_removed = NA_real_
      ))
    }
    a <- edge_values(clean[[id1]][[m1]])
    b <- edge_values(clean[[id2]][[m2]])
    data.frame(
      complete = TRUE,
      graph_distance = dmg_shd_components(clean[[id1]][[m1]], clean[[id2]][[m2]])$total,
      sep = dmg_separation_distance(banks[[id1]][[m1]], banks[[id2]][[m2]])$fraction,
      n_queries = 48L,
      edges_added = sum(a == 0 & b == 1),
      edges_removed = sum(a == 1 & b == 0)
    )
  }

  for (indices in groups) {
    p <- plan[indices, ]
    p <- p[order(p$start_date), ]
    meta <- p[1, strata, drop = FALSE]
    if (anyDuplicated(p$window_id) || anyDuplicated(p$start_date)) {
      stop("Duplicate window in stability stratum")
    }
    matched <- p$case_id[vapply(p$case_id, function(id) {
      all(vapply(methods, available, FALSE, id = id))
    }, FALSE)]
    for (method in methods) {
      ids <- p$case_id[vapply(p$case_id, available, FALSE, m = method)]

      # Edge persistence over all available windows and over paired windows.
      for (population in c("available", "paired")) {
        used <- if (population == "paired") matched else ids
        counts <- if (length(used)) {
          rowSums(vapply(used, function(id) edge_values(clean[[id]][[method]]), numeric(18)))
        } else {
          rep(0, 18)
        }
        persistence[[length(persistence) + 1L]] <- cbind(
          meta[rep(1L, nrow(edges)), , drop = FALSE],
          method = method, population = population, edges,
          planned_windows = nrow(p),
          available_windows = length(used),
          present_windows = counts,
          persistence = if (length(used)) counts / length(used) else NA_real_
        )
      }

      # Changes between chronologically adjacent planned windows.
      if (nrow(p) > 1L) {
        for (i in seq_len(nrow(p) - 1L)) {
          overlap <- max(0, as.integer(
            min(p$end_date[i], p$end_date[i + 1]) -
              max(p$start_date[i], p$start_date[i + 1])
          ) + 1L)
          transitions[[length(transitions) + 1L]] <- cbind(
            meta,
            method = method,
            earlier_window = p$window_id[i], later_window = p$window_id[i + 1],
            earlier_start = p$start_date[i], later_start = p$start_date[i + 1],
            overlap_days = overlap,
            compare(p$case_id[i], method, p$case_id[i + 1], method)
          )
        }
      }
    }

    # Each pair of methods within each window (PC versus GLIP first).
    for (pair in utils::combn(methods, 2L, simplify = FALSE)) {
      for (i in seq_len(nrow(p))) {
        method_pairs[[length(method_pairs) + 1L]] <- cbind(
          meta,
          method_1 = pair[1L], method_2 = pair[2L],
          window_id = p$window_id[i], start_date = p$start_date[i],
          end_date = p$end_date[i],
          compare(p$case_id[i], pair[1L], p$case_id[i], pair[2L])
        )
      }
    }
  }

  # Row-bind a list of data frames, or return an empty data frame.
  bind <- function(x) {
    if (length(x)) {
      z <- do.call(rbind, x)
      rownames(z) <- NULL
      z
    } else {
      data.frame()
    }
  }
  list(
    coverage = coverage,
    edge_presence = bind(presence),
    edge_persistence = bind(persistence),
    chronological_changes = bind(transitions),
    method_disagreement = bind(method_pairs)
  )
}
