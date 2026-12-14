#!/usr/bin/env Rscript
# ==============================================================================
# Piezo1 | rerun check
# Compares every table (csv, xlsx) and figure file (pdf) that was written during
# the rerun with the original file at the same relative path.
#
# usage: PIEZO_DIR=<rerun folder> PIEZO_SRC=<original project folder> Rscript collect_and_compare.R
# ==============================================================================
NEW <- normalizePath(Sys.getenv("PIEZO_DIR")); OLD <- normalizePath(Sys.getenv("PIEZO_SRC"))
OUT <- file.path(NEW, "_panels_check"); dir.create(OUT, showWarnings = FALSE)
start <- file.mtime(file.path(NEW, "_rerun_logs", ".start"))
all_files <- list.files(NEW, recursive = TRUE)
all_files <- all_files[!grepl("^_panels_check/|^_rerun_logs/|(^|/)~\\$|(^|/)\\._", all_files)]
new_files <- all_files[file.mtime(file.path(NEW, all_files)) > start]

read_tabs <- function(p) {
  if (tolower(tools::file_ext(p)) == "csv") return(list(csv = utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)))
  sh <- readxl::excel_sheets(p)
  stats::setNames(lapply(sh, function(s) as.data.frame(suppressMessages(readxl::read_excel(p, sheet = s)), check.names = FALSE)), sh)
}
sort_df <- function(d) if (nrow(d) && ncol(d)) d[do.call(order, unname(lapply(d, as.character))), , drop = FALSE] else d
cmp_df <- function(a, b) {
  if (!identical(dim(a), dim(b))) return(c("dimensions differ", sprintf("%dx%d vs %dx%d", nrow(a), ncol(a), nrow(b), ncol(b))))
  if (!identical(names(a), names(b))) return(c("column names differ", ""))
  one <- function(a, b) {
    maxd <- 0; nd <- 0
    for (j in seq_along(a)) {
      x <- a[[j]]; y <- b[[j]]
      if (is.numeric(x) && is.numeric(y)) {
        d <- abs(x - y); d[is.na(d)] <- 0
        tol <- 1e-6 * pmax(1, abs(y), na.rm = TRUE); tol[is.na(tol)] <- 1e-6
        nd <- nd + sum(is.na(x) != is.na(y) | d > tol); maxd <- max(maxd, d)
      } else { x <- as.character(x); y <- as.character(y); nd <- nd + sum(is.na(x) != is.na(y) | (!is.na(x) & !is.na(y) & x != y)) }
    }
    c(nd, maxd)
  }
  r <- one(a, b)
  if (r[1] == 0) return(c("identical", sprintf("max abs numeric diff %.3g", r[2])))
  if (one(sort_df(a), sort_df(b))[1] == 0) return(c("identical after sorting rows", ""))
  c("values differ", sprintf("%d of %d cells differ; max abs numeric diff %.3g", r[1], nrow(a) * ncol(a), r[2]))
}
# optional name map (csv: original,repo) for local files named differently than in the scripts
to_old <- function(f) f
nm <- Sys.getenv("NAME_MAP")
if (nzchar(nm) && file.exists(nm)) {
  map <- utils::read.csv(nm, stringsAsFactors = FALSE)
  to_old <- function(f) vapply(f, function(f) { for (i in seq_len(nrow(map))) f <- gsub(map$repo[i], map$original[i], f, fixed = TRUE); f }, character(1), USE.NAMES = FALSE)
}
res <- list()
for (f in new_files[grepl("\\.(csv|xlsx)$", new_files, ignore.case = TRUE)]) {
  o <- file.path(OLD, to_old(f)); n <- file.path(NEW, f)
  if (!file.exists(o)) { res[[length(res) + 1]] <- data.frame(file = f, sheet = "", verdict = "no original at this path", detail = ""); next }
  if (max(file.size(o), file.size(n)) > 60e6) { res[[length(res) + 1]] <- data.frame(file = f, sheet = "", verdict = "not compared (file > 60 MB)", detail = ""); next }
  res[[length(res) + 1]] <- tryCatch({
    A <- read_tabs(n); B <- read_tabs(o)
    do.call(rbind, lapply(union(names(A), names(B)), function(s) {
      if (is.null(A[[s]]) || is.null(B[[s]])) return(data.frame(file = f, sheet = s, verdict = "sheet only in one file", detail = ""))
      r <- cmp_df(A[[s]], B[[s]]); data.frame(file = f, sheet = s, verdict = r[1], detail = r[2])
    }))
  }, error = function(e) data.frame(file = f, sheet = "", verdict = "could not be read", detail = conditionMessage(e)))
}
cmp <- if (length(res)) do.call(rbind, res) else data.frame(file = character(), sheet = character(), verdict = character(), detail = character())
write.csv(cmp, file.path(OUT, "table_comparison.csv"), row.names = FALSE)

# regenerated figure files: copy rerun and original side by side
figs <- new_files[grepl("\\.(pdf|png|jpg|jpeg)$", new_files, ignore.case = TRUE)]
fig_rep <- data.frame(file = figs, original = file.exists(file.path(OLD, to_old(figs))), stringsAsFactors = FALSE)
dir.create(file.path(OUT, "figures"), showWarnings = FALSE)
for (f in figs) {
  flat <- gsub("/", "__", tools::file_path_sans_ext(f)); ext <- tools::file_ext(f)
  file.copy(file.path(NEW, f), file.path(OUT, "figures", paste0(flat, "__RERUN.", ext)), overwrite = TRUE)
  if (file.exists(file.path(OLD, to_old(f)))) file.copy(file.path(OLD, to_old(f)), file.path(OUT, "figures", paste0(flat, "__ORIGINAL.", ext)), overwrite = TRUE)
}
write.csv(fig_rep, file.path(OUT, "figure_files.csv"), row.names = FALSE)

cat("\n===== table comparison (rerun vs original) =====\n")
print(as.data.frame(table(verdict = cmp$verdict)), row.names = FALSE)
print(cmp[!cmp$verdict %in% c("identical", "identical after sorting rows"), ], row.names = FALSE, right = FALSE)
cat("\nregenerated figure files:", nrow(fig_rep), "(with original:", sum(fig_rep$original), ")\n")
