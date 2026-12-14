#!/usr/bin/env Rscript
# ==============================================================================
# Piezo1 | rerun of the figure scripts
#
# Runs one step of the rerun (see run_rerun.sh). Each step executes one script
# from code/ section by section on a copy of its inputs. Object generation
# (QC, integration, subclustering) is not part of the rerun.
#
# usage: PIEZO_DIR=/path/to/rerun_folder Rscript run_step.R <step>
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
step <- if (length(args)) args[1] else stop("usage: run_step.R <step>")

cmd  <- commandArgs(trailingOnly = FALSE)
self <- sub("^--file=", "", cmd[grep("^--file=", cmd)])
REPO <- normalizePath(file.path(dirname(self), ".."))
PIEZO_DIR <- Sys.getenv("PIEZO_DIR")
if (!nzchar(PIEZO_DIR) || !dir.exists(PIEZO_DIR)) stop("PIEZO_DIR is not set or does not exist")
PIEZO_DIR <- normalizePath(PIEZO_DIR)
Sys.setenv(PIEZO_DIR = PIEZO_DIR)
LOG_DIR <- file.path(PIEZO_DIR, "_rerun_logs")
dir.create(LOG_DIR, showWarnings = FALSE)

DRY <- nzchar(Sys.getenv("RERUN_DRY"))   # RERUN_DRY=1: only list the sections that would run
options(warn = 1, width = 160)
# plots that are only printed (not saved) go to a null device instead of Rplots.pdf
options(device = function(...) grDevices::pdf(file = NULL))

DASH_HEADER <- "^\\s*#.*-{4,}\\s*([0-9.]+)?\\s*$"   # "#Section title -------"
status <- data.frame(script = character(), section = character(), status = character(),
                     seconds = numeric(), message = character(), stringsAsFactors = FALSE)

# Evaluate a file expression by expression; errors are logged and evaluation continues.
eval_each <- function(tmp) {
  exprs <- tryCatch(parse(tmp, keep.source = FALSE, encoding = "UTF-8"), error = function(e) e)
  if (inherits(exprs, "error")) return(conditionMessage(exprs))
  fails <- character()
  for (e in exprs) {
    d <- deparse(e, width.cutoff = 120L)
    cat("\n> ", d[1], if (length(d) > 1) " ...", "\n", sep = "")
    r <- tryCatch({
      v <- withVisible(eval(e, envir = globalenv()))
      if (v$visible) print(v$value)
      NULL
    }, error = function(err) conditionMessage(err))
    if (!is.null(r)) {
      cat("[rerun] ERROR: ", r, "\n", sep = "")
      fails <- c(fails, paste0(substr(d[1], 1, 60), ": ", r))
    }
  }
  if (!length(fails)) "ok" else paste0(length(fails), " of ", length(exprs), " expressions failed; first: ", fails[1])
}

# Run a script section by section. A section starts at a header line and ends
# before the next one; lines before the first header are the preamble.
#   header   regex that identifies header lines
#   run      regex vector; only sections whose header matches one of them are run
#            (NULL = all). The preamble always runs unless preamble = FALSE.
#   skip     regex vector; sections whose header matches are not run
#   drop     regex; single lines matching it are removed from the sections that run
#   continue TRUE: evaluate a section expression by expression and carry on after
#            an error (for plotting code where the expressions are independent)
run_script <- function(file, header = DASH_HEADER, run = NULL, skip = NULL,
                       drop = NULL, preamble = TRUE, continue = FALSE, log_skips = TRUE,
                       uncomment = NULL) {
  path  <- file.path(REPO, file)
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  # uncomment: regex; matching commented lines are activated for this run only
  if (!is.null(uncomment)) { u <- grepl(uncomment, lines); lines[u] <- sub("^\\s*#\\s?", "", lines[u]) }
  # the repo scripts set PIEZO_DIR themselves; keep the value of this run
  lines[grepl("^PIEZO_DIR <- Sys.getenv", lines)] <- ""
  # output folders of the original project that do not exist in the copy are created
  fp <- unlist(regmatches(lines, gregexpr('file\\.path\\(PIEZO_DIR, "[^"]+\\.[A-Za-z0-9]{2,9}"', lines)))
  for (o in unique(fp)) dir.create(dirname(file.path(PIEZO_DIR, sub('"$', "", sub('.*PIEZO_DIR, "', "", o)))), recursive = TRUE, showWarnings = FALSE)
  # working directories set by the scripts and the relative output folders used below them
  wd <- unlist(regmatches(lines, gregexpr('setwd\\(file\\.path\\(PIEZO_DIR, "[^"]+"', lines)))
  wd <- file.path(PIEZO_DIR, sub('"$', "", sub('.*PIEZO_DIR, "', "", wd)))
  rel <- unique(unlist(regmatches(lines, gregexpr('"(plots|tables)/[^"]*"', lines))))
  for (w in unique(wd)) {
    dir.create(w, recursive = TRUE, showWarnings = FALSE)
    for (r in rel) dir.create(dirname(file.path(w, gsub('"', "", r))), recursive = TRUE, showWarnings = FALSE)
  }
  h <- grep(header, lines, perl = TRUE)
  starts <- c(1, h); ends <- c(h - 1, length(lines))
  titles <- c("(preamble)", trimws(gsub("[^[:alnum:] _().,:/&+-]|-{3,}.*$", "", iconv(lines[h], "UTF-8", "ASCII", sub = ""))))
  keep <- ends >= starts
  starts <- starts[keep]; ends <- ends[keep]; titles <- titles[keep]
  sec <- lapply(seq_along(starts), function(i) lines[starts[i]:ends[i]])
  hdr <- vapply(seq_along(starts), function(i) if (titles[i] == "(preamble)") "" else lines[starts[i]], "")
  # if a header sits inside an expression the split is not valid: run as one block
  ok <- vapply(sec, function(s) !inherits(try(parse(text = s, keep.source = FALSE), silent = TRUE), "try-error"), TRUE)
  if (!all(ok)) {
    if (!is.null(run) || length(skip)) stop("sections of ", file, " cannot be split cleanly; nothing was run")
    message("[rerun] ", file, ": sections cannot be split cleanly, running the file as one block")
    sec <- list(lines); titles <- "(whole file)"; hdr <- ""; starts <- 1; ends <- length(lines)
  }
  for (i in seq_along(sec)) {
    is_pre <- titles[i] %in% c("(preamble)", "(whole file)")
    sel <- if (is_pre) preamble || titles[i] == "(whole file)" else
      (is.null(run) || any(vapply(run, grepl, TRUE, x = hdr[i], perl = TRUE))) &&
      !(length(skip) && any(vapply(skip, grepl, TRUE, x = hdr[i], perl = TRUE)))
    if (!sel) {
      if (log_skips) status[nrow(status) + 1, ] <<- list(file, titles[i], "skipped", 0, "")
      next
    }
    if (DRY) {
      status[nrow(status) + 1, ] <<- list(file, titles[i], "would run", 0, paste(starts[i], ends[i], sep = "-"))
      next
    }
    cat("\n\n######## [rerun] ", file, " :: ", titles[i], " ########\n", sep = "")
    txt <- sec[[i]]
    if (!is.null(drop)) txt[grepl(drop, txt)] <- ""
    tmp <- tempfile(fileext = ".R"); writeLines(txt, tmp, useBytes = TRUE)
    t0 <- Sys.time()
    res <- if (continue) eval_each(tmp) else tryCatch({
      source(tmp, echo = TRUE, print.eval = TRUE, max.deparse.length = 400,
             local = globalenv(), keep.source = FALSE, encoding = "UTF-8", spaced = FALSE)
      "ok"
    }, error = function(e) conditionMessage(e))
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    if (identical(res, "ok")) {
      status[nrow(status) + 1, ] <<- list(file, titles[i], "ok", secs, "")
    } else {
      cat("\n[rerun] ERROR in section '", titles[i], "': ", res, "\n", sep = "")
      status[nrow(status) + 1, ] <<- list(file, titles[i], "FAILED", secs, gsub("[\r\n\t]+", " ", res))
    }
  }
  invisible(NULL)
}

# ------------------------------------------------------------------------------
# FindAllMarkers sections (marker heatmap, marker dot plot) are skipped by default; set RERUN_MARKERS=1 to run them.
MARKERS <- nzchar(Sys.getenv("RERUN_MARKERS"))
# rerun only, for current Seurat/SeuratObject versions in which GetAssayData(slot = ) is defunct:
# GetAssayData accepts slot = again, and run_de hands the count matrix and the metadata to Libra
# (Libra reads the counts of a Seurat object with GetAssayData(slot = "counts") internally).
seurat_shims <- function() {
  assign("GetAssayData", function(object, slot = NULL, layer = NULL, ...)
    SeuratObject::GetAssayData(object, layer = if (is.null(layer)) slot else layer, ...), envir = globalenv())
  assign("run_de", function(input, ...) {
    if (inherits(input, "Seurat"))
      Libra::run_de(SeuratObject::GetAssayData(input, layer = "counts"), meta = input@meta.data, ...)
    else Libra::run_de(input, ...)
  }, envir = globalenv())
}
steps <- list(
  fig1bcd = function() run_script("code/Figure_1/Fig1BCD_UMAP_markers_composition.R", continue = TRUE,
                                  skip = if (MARKERS) NULL else "Doe Heatmap"),
  fig1efg = function() run_script("code/Figure_1/Fig1EFG_SenMayo_module.R", continue = TRUE),
  fig2ab  = function() run_script("code/Figure_2/Fig2AB_myeloid_UMAP_marker_dotplot.R", continue = TRUE,
                                  skip = if (MARKERS) NULL else "Plot cluster defining Genes"),
  fig2de  = function() run_script("code/Figure_2/Fig2DE_GSEA_TLF_MHCII.R", continue = TRUE),
  fig2f   = function() run_script("code/Figure_2/Fig2F_ion_channel_heatmaps.R", continue = TRUE),
  fig2gh  = function() run_script("code/Figure_2/Fig2GH_senescence_correlations.R", continue = TRUE),
  fig2j   = function() { seurat_shims(); run_script("code/Figure_2/Fig2J_human_PIEZO1_pseudobulk.R", header = "^# --- [0-9]+\\. ", continue = TRUE) },
  fig4de  = function() {
    # rerun only: the two parts run one after the other and the objects of the first part are released
    # in between, so that the full object is not held in memory several times
    f <- "code/Figure_4/Fig4DE_UMAP_composition_KO_WT.R"
    run_script(f, run = "UMAPS for Figure", continue = TRUE, log_skips = FALSE)
    rm(list = intersect(c("KO", "WT", "piezo_harmony"), ls(globalenv())), envir = globalenv()); invisible(gc())
    run_script(f, preamble = FALSE, run = "export abundance", continue = TRUE, log_skips = FALSE,
               drop = "^head\\(md\\)$")
  },
  # pseudobulk DE with Libra (neurorestore/Libra); not in the default list
  de_age_wt_cells    = function() { seurat_shims(); run_script("code/02_differential_expression/DE_age_WT_cells.R", continue = TRUE) },
  de_age_wt_nuclei   = function() { seurat_shims(); run_script("code/02_differential_expression/DE_age_WT_nuclei.R", continue = TRUE) },
  de_age_wt_myeloid  = function() { seurat_shims(); run_script("code/02_differential_expression/DE_age_WT_myeloid_subsets.R", continue = TRUE) },
  de_ko_2m_cells     = function() { seurat_shims(); run_script("code/02_differential_expression/DE_KO_vs_WT_2m_cells.R", continue = TRUE) },
  de_ko_2m_nuclei    = function() { seurat_shims(); run_script("code/02_differential_expression/DE_KO_vs_WT_2m_nuclei.R", continue = TRUE) },
  de_ko_6m_cells     = function() { seurat_shims(); run_script("code/02_differential_expression/DE_KO_vs_WT_6m_cells.R", continue = TRUE) },
  de_ko_12m_cells    = function() { seurat_shims(); run_script("code/02_differential_expression/DE_KO_vs_WT_12m_cells.R", continue = TRUE) },
  de_ko_12m_nuclei   = function() { seurat_shims(); run_script("code/02_differential_expression/DE_KO_vs_WT_12m_nuclei.R", continue = TRUE) }
)

if (!step %in% names(steps)) stop("unknown step '", step, "'. Available: ", paste(names(steps), collapse = ", "))
cat("[rerun] step ", step, " | PIEZO_DIR = ", PIEZO_DIR, " | ", format(Sys.time()), "\n", sep = "")
err <- tryCatch({ steps[[step]](); NULL }, error = function(e) conditionMessage(e))
if (!is.null(err)) {
  cat("\n[rerun] step aborted: ", err, "\n", sep = "")
  status[nrow(status) + 1, ] <- list("(step)", step, "FAILED", 0, gsub("[\r\n\t]+", " ", err))
}
write.table(status, file.path(LOG_DIR, paste0(step, "_sections.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n\n[rerun] section summary for step ", step, "\n", sep = "")
print(status[, c("section", "status", "seconds", "message")], right = FALSE, row.names = FALSE)
cat("\n[rerun] sessionInfo\n"); print(sessionInfo())
quit(status = if (any(status$status == "FAILED")) 1 else 0)
