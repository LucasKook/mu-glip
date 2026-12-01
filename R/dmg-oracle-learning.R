#' Oracle algorithm for learning the maximal DMG (DMEG representative)
#'
#' Implements the three-step procedure from Theorem 18 of Mogensen, Malinsky,
#' and Hansen (2018, UAI) using pre-computed p-values as the independence
#' oracle.  Returns the maximal element N of the Markov equivalence class
#' [G0], suitable as a warm-start for \code{dmg_optim()} / \code{learn_dmg()}.
#'
#' The three steps are:
#' \enumerate{
#'   \item \strong{Separation}: start from the complete DMG and remove every
#'         directed edge \eqn{\alpha\to\beta} (and the corresponding
#'         bidirected edge \eqn{\alpha\leftrightarrow\beta}) for which a
#'         separating set \eqn{C} with \eqn{\alpha\perp_\mu\beta\mid C} is
#'         found among the pre-computed tests.
#'   \item \strong{Pruning}: use unshielded W-structures together with the
#'         recorded separating sets to remove further directed or bidirected
#'         edges (Subalgorithm 2 of Mogensen et al., 2018).
#'   \item \strong{Potential} (optional, expensive): remove edges whose
#'         endpoints do not satisfy the potential-parent / potential-sibling
#'         criteria (Subalgorithm 3 / Definitions 23-24 of Mogensen et al.,
#'         2018).
#' }
#'
#' Because \code{learn_dmg()} already runs all pairwise and conditional
#' independence tests up to \code{max_size}, Step 1 can be reduced to a
#' lookup: for each ordered pair \eqn{(\alpha,\beta)} we search the test
#' results (sorted by conditioning-set size) for the smallest set that
#' separates the pair.
#'
#' @param tests Data frame with columns \code{from}, \code{to}, \code{given},
#'   \code{p.value}.  This is the \code{$tests} component returned by
#'   \code{learn_dmg()}, or the direct output when
#'   \code{return_tests_only = TRUE}.
#' @param V Character vector of node names (must match \code{colnames(data)}
#'   used in \code{learn_dmg()}).
#' @param alpha Significance threshold.  A test result with
#'   \code{p.value > alpha} is treated as evidence of local independence.
#' @param potential_step Logical.  Whether to run Step 3.  Rarely removes
#'   edges (empirically ~0.8 per graph on 5 nodes) but costs many additional
#'   oracle calls.  Defaults to \code{FALSE}.
#'
#' @return A list with elements \code{M1} (d x d directed-edge adjacency
#'   matrix) and \code{M2} (d x d bidirected-edge adjacency matrix), with
#'   \code{dimnames} set to \code{V}.  Compatible with the \code{warmstart}
#'   argument of \code{dmg_optim()} and \code{learn_dmg()}.
#'
#' @references
#'   Mogensen, S.W., Malinsky, D., and Hansen, N.R. (2018).
#'   Causal Learning for Partially Observed Stochastic Dynamical Systems.
#'   \emph{Proceedings of the 34th Conference on Uncertainty in Artificial
#'   Intelligence (UAI-18)}.
dmg_oracle_learn <- function(
  tests, V, alpha = 0.05,
  separation_step = TRUE,
  pruning_step = TRUE,
  potential_step = TRUE,
  verbose = FALSE
) {
  d <- length(V)
  max_size <- max(tests$size)

  # ---- helpers ----------------------------------------------------------------

  .norm_given <- function(g) {
    g <- g[nzchar(g)]
    paste(sort(g), collapse = ",")
  }

  # Augment tests with a normalised given key and conditioning-set size
  tests$.gk <- vapply(strsplit(tests$given, ","), .norm_given, character(1L))
  tests$.sz <- vapply(
    strsplit(tests$.gk, ","),
    function(g) sum(nzchar(g)),
    integer(1L)
  )

  # Point lookup: return p-value for (from, to, given) or NA if not tested
  .pvalue <- function(from_v, to_v, given_v) {
    gk <- .norm_given(given_v)
    r <- tests[tests$from == from_v & tests$to == to_v & tests$.gk == gk, ,
      drop = FALSE
    ]
    if (nrow(r) == 0L) {
      return(NA_real_)
    }
    r$p.value[1L]
  }

  # ---- initialise complete DMG ------------------------------------------------
  # M1[i,j] = 1 means directed edge i -> j; self-loops always 1.
  # M2[i,j] = 1 means bidirected edge i <-> j (symmetric); diagonal always 1.

  M1 <- matrix(1L, d, d, dimnames = list(V, V))
  M2 <- matrix(1L, d, d, dimnames = list(V, V))
  diag(M1) <- diag(M2) <- 1L

  # sep_C[i, j] stores the separating set C for the directed pair (V[i], V[j]).
  sep_C <- array(list(), dim = c(d, d), dimnames = list(V, V))

  # ---- Step 1: Separation -----------------------------------------------------
  # For each ordered pair (i -> j), scan available tests in increasing order of
  # conditioning-set size.  The first test with p.value > alpha provides a
  # separating set; both the directed and bidirected edges are then removed.

  if (separation_step) {
    tests_ord <- tests[order(tests$.sz), , drop = FALSE]

    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        if (i == j) next
        av <- V[i]
        bv <- V[j]
        pt <- tests_ord[tests_ord$from == av & tests_ord$to == bv, , drop = FALSE]
        for (k in seq_len(nrow(pt))) {
          pv <- pt$p.value[k]
          if (!is.na(pv) && pv > alpha) {
            if (verbose) {
              cat("\nRemoving edge from", av, "to", bv)
            }
            C <- strsplit(pt$.gk[k], ",")[[1L]]
            sep_C[[i, j]] <- C[nzchar(C)]
            M1[i, j] <- 0L
            # bidirected edge is symmetric; zero both directions
            if (verbose) {
              cat("\nRemoving bidirected edge between", av, "and", bv)
            }
            M2[i, j] <- M2[j, i] <- 0L
            break
          }
        }
      }
    }

    if (verbose) {
      cat("\nAfter Step 1: Separation\n")
      print(M1)
      print(M2)
    }
  }

  if (pruning_step) {
    # Snapshot of separability graph S (used for W-structure detection in Step 2)
    S_M1 <- M1
    S_M2 <- M2

    # ---- Step 2: Pruning --------------------------------------------------------
    # For every unshielded W-structure w(alpha, beta, gamma) in S — defined by
    #   alpha -> beta  *-> gamma  (head at gamma),  alpha -> gamma NOT in S —
    # use the separating set S_{alpha,gamma} to decide which edge to delete:
    #   beta IN  S_{alpha,gamma}  =>  remove beta <-> gamma
    #   beta NOT IN S_{alpha,gamma}  =>  remove beta -> gamma

    if (verbose) {
      cat("\nEntering Step 2: Pruning")
    }

    for (i in seq_len(d)) { # alpha index
      if (sum(S_M1[i, ]) == 1L) next # alpha has no children in S (only self-loop)
      for (j in seq_len(d)) { # beta index
        if (j == i) next
        if (S_M1[i, j] == 0L) next # need alpha -> beta in S
        for (k in seq_len(d)) { # gamma index
          if (k == i || k == j) next
          # beta *-> gamma (directed or bidirected with head at gamma)
          if (S_M1[j, k] == 0L && S_M2[j, k] == 0L) next
          # unshielded: alpha -> gamma absent in S (per Subalgorithm 2)
          if (S_M1[i, k] == 1L) next
          # separating set for (alpha, gamma)
          Sag <- sep_C[[i, k]]
          if (is.null(Sag)) next
          if (V[j] %in% Sag) {
            if (verbose) {
              cat("\nRemoving bidirected edge between", V[j], "and", V[k])
            }
            M2[j, k] <- M2[k, j] <- 0L # remove beta <-> gamma
          } else {
            if (verbose) {
              cat("\nRemoving edge from", V[j], "to", V[k])
            }
            M1[j, k] <- 0L # remove beta -> gamma
          }
        }
      }
    }

    if (verbose) {
      cat("\nAfter Step 2: Pruning\n")
      print(M1)
      print(M2)
    }
  }

  # ---- Step 3: Potential step (optional) -------------------------------------
  # For each remaining edge e, keep it only if either:
  #   (a) removing e would contradict a known dependency (I(G-e) ∩ Ln ≠ ∅), OR
  #   (b) the endpoints satisfy the potential-parent / potential-sibling criteria.
  # We approximate Ln with all tests whose p.value <= alpha.

  if (potential_step) {
    if (verbose) {
      cat("\nEntering potential step")
    }
    deps <- tests[!is.na(tests$p.value) & tests$p.value <= alpha, , drop = FALSE]

    # Returns TRUE when I(G - e) ∩ Ln = ∅, i.e. it is safe to consider removal.
    .Ln_empty <- function(G_me) {
      for (r in seq_len(nrow(deps))) {
        fv <- deps$from[r]
        tv <- deps$to[r]
        gv <- strsplit(deps$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        # The oracle conditions on c(Z, to); Ln triples must be checked the
        # same way, otherwise I(G-e) is compared against the wrong statement.
        if (is_mu_separated(G_me, fv, tv, c(gv, tv))) {
          return(FALSE)
        }
      }
      TRUE
    }

    # Potential-parent check: conditions (p2-4) from Appendix E.
    .is_pp <- function(i, j) {
      av <- V[i]
      bv <- V[j]

      # (p2): gamma ⊥ beta | C  (p > alpha, alpha ∉ C)  =>  gamma ⊥ alpha | C
      # The stored `given` is Z; the actual conditioning used by the oracle is
      # c(Z, beta), so the counter-lookup must also use c(gv, bv).
      indep_to_b <- tests[tests$to == bv & !is.na(tests$p.value) &
        tests$p.value > alpha, , drop = FALSE]
      for (r in seq_len(nrow(indep_to_b))) {
        gv <- strsplit(indep_to_b$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        if (av %in% gv) next
        pv <- .pvalue(indep_to_b$from[r], av, c(gv, bv))
        if (!is.na(pv) && pv <= alpha) {
          if (verbose) {
            cat("\ncp2 says", av, "is not a potential C-parent of", bv)
          }
          return(FALSE)
        }
      }

      # (p3): gamma ⊥ delta | C  =>  gamma ⊥ alpha | C or alpha ⊥ delta | C
      # to_check <- tests[!is.na(tests$p.value) & tests$p.value > alpha, , drop = FALSE]
      # for (r in seq_len(nrow(to_check))) {
      #   gv <- strsplit(to_check$.gk[r], ",")[[1L]]
      #   gv <- gv[nzchar(gv)]
      #   if (av %in% gv) next
      #   pv1 <- .pvalue(to_check$from[r], bv, gv)
      #   pv2 <- .pvalue(av, to_check$to[r], gv)
      #   print(c(pv1, pv2))
      #   if (!is.na(pv1) && !is.na(pv2) && pv1 <= alpha && pv2 <= alpha) {
      #     return(FALSE)
      #   }
      # }

      # (cp3): for test (gamma, delta, Z) with p > alpha, C := Z u {delta}.
      #   If alpha not in C and beta in Z (=> beta in C, beta != delta):
      #     (gamma, beta, C) dep  AND  (alpha, delta, C) dep  =>  alpha not a C-parent.
      to_check <- tests[!is.na(tests$p.value) & tests$p.value > alpha, , drop = FALSE]
      for (r in seq_len(nrow(to_check))) {
        dv <- to_check$to[r] # delta
        gv <- strsplit(to_check$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        if (av %in% gv || av == dv) next # alpha must not be in C = Z u {delta}
        if (!(bv %in% gv)) next # beta must be in Z (=> in C, and beta != delta)
        # pv1: (gamma, beta, C) with C = Z u {delta}; oracle adds beta so given = C \ {beta}
        gv1 <- gv[gv != bv]
        gv1 <- c(gv1, dv)
        pv1 <- .pvalue(to_check$from[r], bv, gv1) # (gamma, beta, C)
        pv2 <- .pvalue(av, dv, gv) # (alpha, delta, C); oracle adds delta so given = Z
        if (!is.na(pv1) && !is.na(pv2) && pv1 <= alpha && pv2 <= alpha) {
          if (verbose) {
            cat("\ncp3 says", av, "is not a potential C-parent of", bv)
          }
          return(FALSE)
        }
      }

      # (p4): beta ⊥ gamma | C  (alpha ∉ C)  =>  beta ⊥ gamma | C ∪ {alpha}
      # indep_from_b <- tests[tests$from == bv & !is.na(tests$p.value) &
      #   tests$p.value > alpha, , drop = FALSE]
      # for (r in seq_len(nrow(indep_from_b))) {
      #   gv <- strsplit(indep_from_b$.gk[r], ",")[[1L]]
      #   gv <- gv[nzchar(gv)]
      #   if (av %in% gv) next
      #   pv <- .pvalue(bv, indep_from_b$to[r], c(gv, av)) # p4
      #   if (!is.na(pv) && pv <= alpha) {
      #     return(FALSE)
      #   }
      # }

      # (cp4): beta ⊥ gamma | C  =>  alpha ⊥ gamma | C
      indep_from_b <- tests[tests$from == bv & !is.na(tests$p.value) &
        tests$p.value > alpha, , drop = FALSE]
      for (r in seq_len(nrow(indep_from_b))) {
        gv <- strsplit(indep_from_b$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        if (av %in% gv || bv %in% gv) next
        pv <- .pvalue(av, indep_from_b$to[r], gv) # cp4
        if (!is.na(pv) && pv <= alpha) {
          if (verbose) {
            cat("\ncp4 says", av, "is not a potential C-parent of", bv)
          }
          return(FALSE)
        }
      }

      TRUE
    }

    # Potential-sibling check: conditions (s2) and (s3) from Appendix E.
    .is_ps <- function(i, j) {
      av <- V[i]
      bv <- V[j]

      # (s2): gamma ⊥ alpha | C  (beta ∈ C)  =>  gamma ⊥ beta | C
      # The reference test stores Z = C \ {alpha}; the counter-test for beta
      # must store the same C minus its own target beta, i.e. C \ {beta}.
      indep_to_a <- tests[tests$to == av & !is.na(tests$p.value) &
        tests$p.value > alpha, , drop = FALSE]
      for (r in seq_len(nrow(indep_to_a))) {
        gv <- strsplit(indep_to_a$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        if (!(bv %in% gv)) next
        pv <- .pvalue(indep_to_a$from[r], bv, setdiff(c(gv, av), bv))
        if (!is.na(pv) && pv <= alpha) {
          if (verbose) {
            cat("\ncs2 says", av, "is not a potential C-sibling of", bv)
          }
          return(FALSE)
        }
      }

      # (s3): gamma ⊥ beta | C  (alpha ∈ C)  =>  gamma ⊥ alpha | C
      # The reference test stores Z = C \ {beta}; the counter-test for alpha
      # must store the same C minus its own target alpha, i.e. C \ {alpha}.
      indep_to_b <- tests[tests$to == bv & !is.na(tests$p.value) &
        tests$p.value > alpha, , drop = FALSE]
      for (r in seq_len(nrow(indep_to_b))) {
        gv <- strsplit(indep_to_b$.gk[r], ",")[[1L]]
        gv <- gv[nzchar(gv)]
        if (!(av %in% gv)) next
        pv <- .pvalue(indep_to_b$from[r], av, setdiff(c(gv, bv), av))
        if (!is.na(pv) && pv <= alpha) {
          if (verbose) {
            cat("\ncs3 says", av, "is not a potential C-sibling of", bv)
          }
          return(FALSE)
        }
      }

      TRUE
    }

    # --- directed edges
    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        if (i == j || M1[i, j] == 0L) next
        G_me <- list(M1 = M1, M2 = M2)
        G_me$M1[i, j] <- 0L
        # cat("\nTrying to remove 1 -> 3")
        # cat("\n.Ln_empty says:", .Ln_empty(G_me))
        # cat("\n.is_pp says:", .is_pp(i, j))
        if (.Ln_empty(G_me) && !.is_pp(i, j)) {
          if (verbose) {
            cat("\nRemoving", V[i], "->", V[j])
          }
          M1[i, j] <- 0L
        }
      }
    }

    # --- bidirected edges (symmetric, iterate upper triangle)
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        if (M2[i, j] == 0L) next
        G_me <- list(M1 = M1, M2 = M2)
        G_me$M2[i, j] <- G_me$M2[j, i] <- 0L
        # cat("\nTrying to remove 1 <-> 3")
        # cat("\n.Ln_empty says:", .Ln_empty(G_me))
        # cat("\n.is_pp says:", .is_ps(i, j))
        if (.Ln_empty(G_me) && !.is_ps(i, j)) {
          if (verbose) {
            cat("\nRemoving", V[i], "<->", V[j])
          }
          M2[i, j] <- M2[j, i] <- 0L
        }
      }
    }
  }

  # Restore self-loops (invariant in DMG representation used by this package)
  diag(M1) <- diag(M2) <- 1L

  list(M1 = M1, M2 = M2)
}
