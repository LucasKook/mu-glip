#!/usr/bin/env bash
### Run one stage of an experiment on a single machine, many tasks in parallel.
###   E1 oracle      oracle-corruption study
###   E2 simulation  finite-sample full/weak learning study
###   E3 beijing     Beijing air-quality application
### Usage (from the repository root):
###   bash inst/code/run-experiment.sh <oracle|simulation|beijing> <stage>
### Stages, in order: design, data, lpcmci, cache, fit, select, analyse
### (or: all). lpcmci runs the LPCMCI competitor (E2, E3; no Gurobi).
### fit solves every case once with its final time limit: 300 s for full
### learning (E1, E2 full panel, E3), 60 s for restricted (weak) learning
### (E2). Gurobi stops as soon as it certifies optimality. select records the
### final fit per case (budget policy); it solves nothing.
### Settings (environment variables):
###   RUN_ROOT  output root, default runs/<experiment>
###   THREADS   Gurobi threads per fit, default 4
###   CORES     CPUs to use, default the job's CPU quota (cgroup) or nproc
###   WORKERS   parallel fits, default CORES / THREADS
###   LPCMCI_SECONDS  time limit per LPCMCI run, default 300 (GLIP's longest)
###   LPCMCI_WORKERS  parallel LPCMCI runs, default number of cores (a slow
###                   run can need ~3 GB; lower this if memory is short)
###   LPCMCI_PYTHON   Python with tigramite (see setup-python.sh)
###   Data generation uses all cores; neither it nor LPCMCI uses Gurobi.
###   GRAPHS    random graphs per setting (E1/E2), default 50
###   DGP       E2 data-generating process for the design stage: var1 (default)
###             var2, var3 or var4 (VAR(p) panel; each needs its own RUN_ROOT)
###   BID       optional bidirected probability of a separate latent-only E2
###             panel (e.g. 0.1; full learning, primary profile; own RUN_ROOT)
###   RADIUS    optional spectral radius of a large-radius E2 panel (e.g. 0.99;
###             random coefficients; any DGP, split over its lags; with BID
###             the partially observed design uses BID instead of .3; own
###             RUN_ROOT)
###   SCOPE     with RADIUS: "weak" for the weak-learning version of the panel
###             (|Z| <= 1, d = 3..8, GLIP and mu-FCI only; own RUN_ROOT)
###   WEAK_SECONDS  time limit of weak-learning fits (default 60)
###   PANEL_PROFILE  with RADIUS: run this profile (primary, alpha or weight)
###             instead of the primary one
###   VARS      E3 processes for the design stage, comma-separated (default
###             PM2.5,NO2,TEMP,WSPM; see beijing-subsets.R; own RUN_ROOT)
###   PROFILES  E3 profiles, comma-separated subset of primary,threshold,weight
###   CASES     optional extended regex: only data, LPCMCI and fit tasks whose
###             ID matches run (for small smoke runs; see README). The design
###             stays complete, so unselected cases show as not run.
### Every stage is resumable: finished tasks are recognised from their
### checkpoints and not recomputed. Failed tasks are listed in
### RUN_ROOT/logs/<stage>/failed.txt, with their error messages in
### failed-reasons.txt; they stay missing in the analysis (never filled). With
### `all`, later stages still run after a stage reports failures or incomplete
### coverage, and the script exits with status 1 at the end.
### The Gurobi WLS licence counts one session per machine, so run fits from
### one machine at a time.

set -euo pipefail

### CLI-ARGS
experiment="${1:?Experiment: oracle, simulation or beijing}"
stage="${2:?Stage: design, data, lpcmci, cache, fit, select, analyse or all}"

### Args
root="${RUN_ROOT:-runs/$experiment}"
threads="${THREADS:-4}"
graphs="${GRAPHS:-50}"
dgp="${DGP:-var1}"
bid="${BID:-}" # optional sparse latent panel (E2 design stage)
radius="${RADIUS:-}" # optional large-radius VAR(p) panel (E2 design stage)
scope="${SCOPE:-}" # optional "weak" version of a large-radius panel
weak_seconds="${WEAK_SECONDS:-60}" # time limit of weak-learning fits
panel_profile="${PANEL_PROFILE:-}" # optional profile of a large-radius panel (default primary)
vars="${VARS:-}" # optional E3 processes, comma-separated (default four)
profiles="${PROFILES:-}" # optional E3 profiles, comma-separated (default all)
# CPUs available to this job: the container's CPU quota (cgroup v2) if set,
# else nproc without OpenMP limits (env.sh sets OMP_NUM_THREADS=1), else macOS.
detect_cores() {
  local quota period
  if read -r quota period 2>/dev/null < /sys/fs/cgroup/cpu.max &&
      [[ "$quota" != max ]]; then
    echo $(( quota / period > 0 ? quota / period : 1 ))
  elif command -v nproc > /dev/null; then
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc
  else
    sysctl -n hw.ncpu
  fi
}
cores="${CORES:-$(detect_cores)}"
workers="${WORKERS:-$(( cores / threads > 0 ? cores / threads : 1 ))}"
lpcmci_seconds="${LPCMCI_SECONDS:-300}"
lpcmci_workers="${LPCMCI_WORKERS:-$cores}"
export root threads lpcmci_seconds

# ---- Helpers -----------------------------------------------------------------

# Print one column of a CSV file (by name), one value per line.
csv_column() {
  Rscript -e 'a <- commandArgs(TRUE)' \
    -e 'writeLines(as.character(read.csv(a[1], stringsAsFactors = FALSE)[[a[2]]]))' \
    "$1" "$2"
}

# Keep only task IDs (stdin) that match CASES, if set.
select_cases() {
  if [[ -n "${CASES:-}" ]]; then grep -E -- "$CASES" || true; else cat; fi
}

# Build the constraint caches (d:max_size keys) needed by the selected cases
# of a design, one at a time, before any parallel fit reads them.
build_caches() {
  local key
  for key in $(Rscript -e 'a <- commandArgs(TRUE)' \
      -e 'x <- read.csv(a[1], stringsAsFactors = FALSE)' \
      -e 'if (nzchar(a[2])) x <- x[grepl(a[2], x$case_id), ]' \
      -e 'writeLines(unique(paste(x$d, x$max_size, sep = ":")))' \
      "$1" "${CASES:-}"); do
    Rscript inst/code/dmg-server-cache.R "$2" "$key"
  done
}

# Run "<function> <task>" for every task ID on stdin, $2 tasks at a time.
# Each task logs to RUN_ROOT/logs/<name>/<task>.log; failures are collected.
run_parallel() {
  local name="$1" jobs="$2" fn="$3"
  local logs="$root/logs/$name"
  local tasks
  tasks="$(cat)"
  mkdir -p "$logs"
  : > "$logs/failed.txt"
  : > "$logs/failed-reasons.txt"
  if [[ -z "$tasks" ]]; then
    echo "$name: no tasks"
    return 0
  fi
  export logs fn
  printf '%s\n' "$tasks" | xargs -P "$jobs" -n 1 bash -c '
    task="$1"
    if ! "$fn" "$task" > "$logs/$task.log" 2>&1; then
      echo "$task" >> "$logs/failed.txt"
      reason="$(grep -A1 -m1 "^Error" "$logs/$task.log" | tr -s "\n " " ")"
      printf "%s\t%s\n" "$task" "$reason" >> "$logs/failed-reasons.txt"
    fi' _
  local failed
  failed=$(wc -l < "$logs/failed.txt" | tr -d " ")
  echo "$name: $failed failed task(s); logs in $logs"
  [[ "$failed" == 0 ]]
}

# ---- E1: oracle corruption ---------------------------------------------------

oracle_data() {
  Rscript inst/code/dmg-oracle-server.R "$root/design" "$root/work" data "$1"
}
oracle_fit() {
  Rscript inst/code/dmg-oracle-server.R "$root/design" "$root/work" fit "$1" \
    "$seconds" "$threads"
}

oracle_stage() {
  case "$1" in
    design)
      Rscript inst/code/dmg-oracle-design.R "$root/design" "$graphs" ;;
    data)
      csv_column "$root/design/data.csv" data_id | select_cases |
        run_parallel data "$cores" oracle_data ;;
    lpcmci)
      echo "oracle: LPCMCI is not part of E1" ;;
    cache)
      build_caches "$root/design/fits.csv" "$root/work/fits/constraint-cache" ;;
    fit)
      # Full learning only: one solve per case with a 300 s limit.
      export seconds=300
      csv_column "$root/design/fits.csv" case_id | select_cases |
        run_parallel fit-300 "$workers" oracle_fit ;;
    select)
      select_fits oracle "$root/design" "$root/work/fits" "$root/work/fits" ;;
    analyse)
      selected_results ;;
  esac
}

# ---- E2: finite-sample simulations -------------------------------------------

simulation_data() {
  Rscript inst/code/dmg-server-prepare.R "$root/design" "$root/data" "$1"
}
simulation_fit() {
  Rscript inst/code/dmg-server-fit.R "$root/design" "$root/data" "$root/fits" \
    "$1" fit "$seconds" "$threads"
}

simulation_lpcmci() {
  Rscript inst/code/dmg-lpcmci-task.R simulation "$root/design" "$root/data" \
    "$root/lpcmci" "$lpcmci_seconds" "$1"
}

simulation_stage() {
  case "$1" in
    design)
      if [ -n "$radius" ] && [ -n "$panel_profile" ]; then
        Rscript inst/code/dmg-simulation-design.R "$root/design" "$graphs" \
          "$dgp" "${bid:--}" "$radius" "${scope:--}" "$panel_profile"
      elif [ -n "$radius" ]; then
        Rscript inst/code/dmg-simulation-design.R "$root/design" "$graphs" \
          "$dgp" "${bid:--}" "$radius" $scope
      else
        Rscript inst/code/dmg-simulation-design.R "$root/design" "$graphs" "$dgp" $bid
      fi ;;
    data)
      csv_column "$root/design/data.csv" data_id | select_cases |
        run_parallel data "$cores" simulation_data ;;
    lpcmci)
      # LPCMCI is compared in full learning only (none in a weak panel).
      if [ "$scope" = weak ]; then
        echo "simulation: no LPCMCI runs in a weak-learning panel"
      else
        Rscript inst/code/dmg-lpcmci-task.R simulation "$root/design" \
          "$root/data" "$root/lpcmci" "$lpcmci_seconds" list | select_cases |
          run_parallel lpcmci "$lpcmci_workers" simulation_lpcmci
      fi ;;
    cache)
      build_caches "$root/design/fits.csv" "$root/fits/constraint-cache" ;;
    fit)
      # One solve per case: full learning 300 s, weak learning WEAK_SECONDS
      # (default 60 s).
      local status=0
      export seconds=300
      scope_cases "$root/design/fits.csv" full | select_cases |
        run_parallel fit-300 "$workers" simulation_fit || status=1
      export seconds="$weak_seconds"
      scope_cases "$root/design/fits.csv" weak | select_cases |
        run_parallel "fit-$weak_seconds" "$workers" simulation_fit || status=1
      return "$status" ;;
    select)
      select_fits simulation "$root/design" "$root/fits" "$root/fits" ;;
    analyse)
      # Each analysis runs even if an earlier one reports incomplete coverage.
      local status=0
      selected_results || status=1
      if [ "$scope" != weak ]; then
        Rscript inst/code/dmg-lpcmci-analysis.R simulation "$root/design" \
          "$root/data" "$root/lpcmci" "$root/analysis-selected" \
          "$root/analysis-lpcmci" || status=1
      fi
      return "$status" ;;
  esac
}

# ---- E3: Beijing application -------------------------------------------------

beijing_fit_300() {
  Rscript inst/code/beijing-application-task.R "$root/plan-300" "$root/run-300" fit "$1"
}

beijing_lpcmci() {
  Rscript inst/code/dmg-lpcmci-task.R beijing "$root/plan-60" \
    "$root/preparation/inputs" "$root/lpcmci" "$lpcmci_seconds" "$1"
}

beijing_stage() {
  local prep="$root/preparation"
  case "$1" in
    design)
      # Download (checksum-verified), preprocess and test once; then plan fits.
      Rscript inst/code/beijing-data-audit.R inst/data/beijing-air "$prep/audit"
      Rscript inst/code/beijing-daily-windows.R "$prep/audit" "$prep/windows"
      Rscript inst/code/beijing-daily-prepare.R "$prep/audit" "$prep/windows" "$prep/inputs" $vars
      Rscript inst/code/beijing-daily-evidence.R "$prep/inputs" "$prep/evidence"
      Rscript inst/code/beijing-final-plan.R "$prep/evidence" "$root/plan-60" 60 "$threads" $profiles
      Rscript inst/code/beijing-final-plan.R "$prep/evidence" "$root/plan-300" 300 "$threads" $profiles ;;
    data)
      echo "beijing: no separate data stage; the design stage prepares the evidence" ;;
    lpcmci)
      Rscript inst/code/dmg-lpcmci-task.R beijing "$root/plan-60" \
        "$root/preparation/inputs" "$root/lpcmci" "$lpcmci_seconds" list | select_cases |
        run_parallel lpcmci "$lpcmci_workers" beijing_lpcmci ;;
    cache)
      Rscript inst/code/dmg-server-cache.R "$root/plan-300/constraint-cache" 4:2 ;;
    fit)
      # Full learning only: one solve per case with a 300 s limit. (plan-60
      # only indexes the windows for the pairing and LPCMCI; it is not fitted.)
      csv_column "$root/plan-300/plan.csv" case_id | select_cases |
        run_parallel fit-300 "$workers" beijing_fit_300 ;;
    select)
      select_fits beijing "$root/plan-60" "$root/run-60" "$root/run-300" ;;
    analyse)
      # Each analysis runs even if an earlier one reports incomplete coverage.
      local status=0
      selected_results || status=1
      Rscript inst/code/dmg-lpcmci-analysis.R beijing "$root/pairs" \
        "$root/lpcmci" "$root/analysis-selected" "$root/analysis-lpcmci" || status=1
      return "$status" ;;
  esac
}

# ---- Shared stages -----------------------------------------------------------

# Pair each case's 60 s and 300 s checkpoint paths and record its final fit
# (budget policy; no solving). The policy exits with status 1 if a case has no
# final fit (missing or failed); such cases stay missing in the analysis.
# Arguments: experiment, design dir, 60 s root, 300 s root.
select_fits() {
  Rscript inst/code/dmg-budget-pair-plan.R "$1" "$2" "$3" "$4" "$threads" \
    "$root/pairs"
  Rscript inst/code/dmg-budget-policy.R "$root/pairs/pairs.csv" "$root/policy" ||
    { echo "budget policy: cases without a final fit (see policy/decisions.csv)"; return 1; }
}

# Case IDs of one learning scope (full or weak) in an E2 design.
scope_cases() {
  Rscript -e 'a <- commandArgs(TRUE)' \
    -e 'x <- read.csv(a[1], stringsAsFactors = FALSE)' \
    -e 'writeLines(x$case_id[x$scope == a[2]])' \
    "$1" "$2"
}

# Collect the final fits into the reported results.
selected_results() {
  Rscript inst/code/dmg-selected-results.R "$root/pairs" "$root/analysis-selected"
}

export -f oracle_data oracle_fit simulation_data simulation_fit \
  simulation_lpcmci beijing_fit_300 beijing_lpcmci

# ---- Run ---------------------------------------------------------------------

case "$experiment" in
  oracle|simulation|beijing) ;;
  *) echo "Unknown experiment: $experiment" >&2; exit 2 ;;
esac
case "$stage" in
  all) stages="design data lpcmci cache fit select analyse" ;;
  design|data|lpcmci|cache|fit|select|analyse) stages="$stage" ;;
  *) echo "Unknown stage: $stage" >&2; exit 2 ;;
esac

mkdir -p "$root"
echo "$experiment: root=$root threads=$threads workers=$workers cores=$cores" \
  "lpcmci_seconds=$lpcmci_seconds lpcmci_workers=$lpcmci_workers weak_seconds=$weak_seconds cases=${CASES:-all}"
# Each stage runs in its own subshell with errexit, so a failing command ends
# that stage only; later stages still run and the exit status records it.
status=0
for s in $stages; do
  echo "== $experiment: $s ($(date '+%F %T'))"
  set +e
  ( set -e; "${experiment}_stage" "$s" )
  rc=$?
  set -e
  if [[ $rc -ne 0 ]]; then
    echo "== $experiment: $s finished with status $rc"
    status=1
  fi
done
exit "$status"
