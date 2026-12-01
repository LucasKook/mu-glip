### Fast maximalization of a DMG.
###
### mu_connection_bank(): mu-connection z[i, j, C] = 1 for every ordered pair
### and conditioning set C (in the order used by dmg_optim()), by reachability
### of state (j, head) from i in a state graph over (node, arrival mark):
###   source -> (u, head) via i -> u or i <-> u; source -> (u, tail) via u -> i
###   (v, .)    -> (u, head) via v -> u   if v not in C           (noncollider)
###   (v, h)    -> (u, tail) via u -> v   if (h = head, v in C) or (h = tail, v not in C)
###   (v, h)    -> (u, head) via v <-> u  same condition
### computed for all sources at once as a Boolean fixed point; z = 0 if i in C.
### Self-loops are always present. Agrees with is_mu_separated().
###
### mu-connection is monotone in the edge set (a supergraph has more walks).
###
### find_max_dmg() (default): full banks use the closed form (method "closed"):
### the maximality conditions encoded in dmg_optim() (J1/J2 with the I2-I4 and
### I7-I8 terms) evaluated on G's own bank, iterated to a fixed point.
### Restricted banks (max_size < d - 2) use the fast greedy search (method
### "greedy"), which replicates find_max_dmg_legacy(): each absent edge, in the
### same order, is added if it creates no new mu-connection among the queried
### statements (i != j, C = Z + {j}, i not in C, |Z| <= max_size).

.dmg_csets <- function(d, max_size) {
  unlist(lapply(0:(max_size + 1), \(x) utils::combn(d, x, simplify = FALSE)),
    recursive = FALSE
  )
}

### Boolean matrices for one conditioning set: H[i, u] = state (u, head)
### reachable from source i (rows with i in C are zeroed).
.mu_reach <- function(M1, M2, inC) {
  d <- NROW(M1)
  inCm <- matrix(inC, d, d, byrow = TRUE)
  H <- M1 | M2
  Tl <- t(M1)
  tM1 <- t(M1)
  repeat {
    ok <- (H & inCm) | (Tl & !inCm)
    Hn <- H | (((H | Tl) & !inCm) %*% M1 > 0) | (ok %*% M2 > 0)
    Tn <- Tl | (ok %*% tM1 > 0)
    if (identical(Hn, H) && identical(Tn, Tl)) break
    H <- Hn
    Tl <- Tn
  }
  H[inC, ] <- FALSE
  H
}

.as_bool_dmg <- function(G) {
  M1 <- unname(G$M1) > 0
  M2 <- unname(G$M2) > 0
  diag(M1) <- TRUE
  diag(M2) <- TRUE
  list(M1 = M1, M2 = M2)
}

mu_connection_bank <- function(G, max_size = NROW(G$M1) - 2, CC = NULL) {
  B <- .as_bool_dmg(G)
  d <- NROW(B$M1)
  if (is.null(CC)) CC <- .dmg_csets(d, max_size)
  z <- array(0L, dim = c(d, d, length(CC)))
  for (C in seq_along(CC)) {
    inC <- logical(d)
    inC[CC[[C]]] <- TRUE
    z[, , C] <- .mu_reach(B$M1, B$M2, inC)
  }
  attr(z, "CC") <- CC
  z
}

#' Maximal element of a DMG's Markov equivalence class
#'
#' Adds edges to \code{G} that leave its mu-separation model unchanged until
#' no further edge can be added. The model consists of the statements
#' "\eqn{i} is mu-separated from \eqn{j} given \eqn{Z \cup \{j\}}{Z + {j}}"
#' for \eqn{i \ne j}{i != j} and \eqn{|Z| \le} \code{max_size}.
#'
#' With the full bank (\code{max_size >= d - 2}) the Markov equivalence class
#' has a unique greatest element, and \code{method = "closed"} (the default
#' there) computes it in closed form: the maximality conditions encoded in
#' \code{\link{dmg_optim}} are evaluated on the mu-connections of \code{G}.
#' \code{method = "greedy"} gives the same graph.
#'
#' With a restricted bank (\code{max_size < d - 2}, weak learning) the class
#' need not have a greatest element, so the maximal element is \strong{not
#' unique in general}: several graphs can be maximal (no edge can be added
#' without changing the restricted model) while their union is not in the
#' class. The default there is \code{method = "greedy"}, which adds absent
#' edges one at a time in a fixed order (rows, then columns; directed before
#' bidirected) and returns one maximal element that depends on this order.
#' \code{method = "closed"} is not available for restricted banks.
#'
#' The previous implementation is kept as \code{find_max_dmg_legacy()} (same
#' greedy search with a much slower brute-force oracle).
#'
#' @param G A DMG: a list with adjacency matrices \code{M1} (directed,
#'   \code{M1[i, j] = 1} for \eqn{i \to j}{i -> j}) and \code{M2} (bidirected,
#'   symmetric). Self-loops are treated as present.
#' @param max_size Largest conditioning set size \eqn{|Z|} of the queries.
#' @param method \code{"auto"} (closed form for the full bank, greedy
#'   otherwise), \code{"closed"} or \code{"greedy"}.
#' @return \code{G} with \code{M1} and \code{M2} replaced by those of the
#'   maximal element (names and other list elements are kept).
#' @seealso \code{\link{learn_dmg}}, \code{\link{dmg_optim}}
#' @keywords internal
find_max_dmg <- function(G, max_size = NROW(G$M1) - 2,
                         method = c("auto", "closed", "greedy")) {
  method <- match.arg(method)
  full <- max_size >= NROW(G$M1) - 2
  if (method == "auto") method <- if (full) "closed" else "greedy"
  if (method == "closed" && !full) {
    stop("The closed form needs the full bank (max_size >= d - 2); use method = \"greedy\"")
  }
  if (method == "closed") {
    find_max_dmg_closed(G, max_size)
  } else {
    find_max_dmg_greedy(G, max_size)
  }
}

find_max_dmg_closed <- function(G, max_size = NROW(G$M1) - 2, max_iter = 10L) {
  d <- NROW(G$M1)
  CC <- .dmg_csets(d, max_size)
  nC <- length(CC)
  iInC <- matrix(FALSE, d, nC)
  for (C in seq_len(nC)) iInC[CC[[C]], C] <- TRUE
  cur <- list(M1 = unname(G$M1) * 1, M2 = unname(G$M2) * 1)
  diag(cur$M1) <- 1
  diag(cur$M2) <- 1
  for (it in seq_len(max_iter)) {
    z <- mu_connection_bank(cur, CC = CC)
    M1 <- matrix(1, d, d)
    M2 <- matrix(1, d, d)
    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        if (i == j) next
        ### J1: directed edge i -> j
        m <- 1
        for (C in which(!iInC[i, ])) {
          zc <- z[, , C]
          m <- min(m, zc[i, j],
            1 - zc[, i] + zc[, j], # I2
            if (iInC[j, C]) 2 - outer(zc[, j], zc[i, ], "+") + zc else NULL, # I3
            if (!iInC[j, C]) 1 - zc[i, ] + zc[j, ] else NULL # I4
          )
          if (m == 0) break
        }
        M1[i, j] <- m
        ### J2: bidirected edge i <-> j (i < j)
        if (i < j) {
          m <- 1
          for (C in seq_len(nC)) {
            zc <- z[, , C]
            m <- min(m,
              if (!iInC[i, C]) zc[i, j] else NULL,
              if (!iInC[j, C]) zc[j, i] else NULL,
              if (iInC[j, C]) 1 - zc[, j] + zc[, i] else NULL, # I7
              if (iInC[i, C]) 1 + zc[, j] - zc[, i] else NULL # I8
            )
            if (m == 0) break
          }
          M2[i, j] <- M2[j, i] <- m
        }
      }
    }
    new <- list(M1 = M1, M2 = M2)
    if (identical(new, cur)) break
    cur <- new
  }
  G$M1[] <- cur$M1
  G$M2[] <- cur$M2
  G
}

find_max_dmg_greedy <- function(G, max_size = NROW(G$M1) - 2) {
  B <- .as_bool_dmg(G)
  d <- NROW(B$M1)
  CC <- .dmg_csets(d, max_size)
  ### queried statements per conditioning set: i not in C, j in C, i != j
  sets <- lapply(CC, \(x) {
    inC <- logical(d)
    inC[x] <- TRUE
    inC
  })
  query <- lapply(sets, \(inC) {
    q <- outer(!inC, inC, "&")
    diag(q) <- FALSE
    q
  })
  keep <- vapply(query, any, logical(1))
  sets <- sets[keep]
  query <- query[keep]
  base <- lapply(sets, \(inC) .mu_reach(B$M1, B$M2, inC))
  ### e adds no new queried mu-connection (monotonicity: only additions possible)
  same_model <- function(M1, M2) {
    for (k in seq_along(sets)) {
      H <- .mu_reach(M1, M2, sets[[k]])
      if (any(H[query[[k]]] & !base[[k]][query[[k]]])) return(FALSE)
    }
    TRUE
  }
  M1 <- B$M1
  M2 <- B$M2
  ### same order as find_max_dmg_legacy(): rows, then columns; directed first
  for (a in seq_len(d)) {
    for (b in seq_len(d)) {
      if (!M1[a, b]) {
        T1 <- M1
        T1[a, b] <- TRUE
        if (same_model(T1, M2)) M1 <- T1
      }
      if (!M2[a, b]) {
        T2 <- M2
        T2[a, b] <- T2[b, a] <- TRUE
        if (same_model(M1, T2)) M2 <- T2
      }
    }
  }
  G$M1[] <- M1 * 1
  G$M2[] <- M2 * 1
  G
}
