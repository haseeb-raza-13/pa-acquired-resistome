# Shared publication theme and the three-format figure exporter.
#
# Every figure in this analysis goes through save_fig(), so export settings are defined
# once rather than repeated (and forgotten) per figure.

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

# ---------------------------------------------------------------------------
# Journal geometry. Widths are the usual single / 1.5 / double column sizes in mm.
# ---------------------------------------------------------------------------
FIG_W <- c(single = 89, onehalf = 120, double = 183)

# ---------------------------------------------------------------------------
# Colour. Okabe-Ito is colour-blind safe for categorical data; viridis for continuous.
# Named so that a category keeps its colour across every figure in the paper.
# ---------------------------------------------------------------------------
OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#999999")

CONTINENT_COLS <- c(
  "Africa"        = "#E69F00",
  "Asia"          = "#56B4E9",
  "Europe"        = "#009E73",
  "North America" = "#0072B2",
  "South America" = "#D55E00",
  "Oceania"       = "#CC79A7",
  "Not recorded"  = "#999999"
)

# Presence/absence and positive/negative keep one consistent meaning throughout.
POSNEG_COLS <- c("yes" = "#B2182B", "no" = "grey85",
                 "Positive" = "#B2182B", "Negative" = "grey85")

scale_fill_pub  <- function(...) scale_fill_manual(values = unname(OKABE_ITO), ...)
scale_col_pub   <- function(...) scale_colour_manual(values = unname(OKABE_ITO), ...)

# ---------------------------------------------------------------------------
# Theme: white background, no decoration, text legible at printed size.
# base_size 8 pt is chosen so that a double-column figure reduced to 183 mm still has
# readable axis text in print.
# ---------------------------------------------------------------------------
theme_pub <- function(base_size = 8, base_family = "") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(linewidth = 0.25, colour = "grey92"),
      panel.border       = element_rect(linewidth = 0.4, colour = "grey30", fill = NA),
      panel.background   = element_rect(fill = "white", colour = NA),
      plot.background    = element_rect(fill = "white", colour = NA),
      strip.background   = element_rect(fill = "grey95", colour = NA),
      strip.text         = element_text(size = base_size, face = "bold"),
      axis.text          = element_text(size = base_size - 0.5, colour = "grey20"),
      axis.title         = element_text(size = base_size, face = "plain"),
      axis.ticks         = element_line(linewidth = 0.3, colour = "grey40"),
      legend.key         = element_rect(fill = "white", colour = NA),
      legend.key.size    = unit(3.2, "mm"),
      legend.text        = element_text(size = base_size - 0.5),
      legend.title       = element_text(size = base_size, face = "bold"),
      legend.background  = element_blank(),
      plot.title         = element_text(size = base_size + 1.5, face = "bold", hjust = 0),
      plot.subtitle      = element_text(size = base_size, colour = "grey30", hjust = 0),
      plot.caption       = element_text(size = base_size - 1, colour = "grey40", hjust = 0),
      plot.tag           = element_text(size = base_size + 2, face = "bold")
    )
}

# ---------------------------------------------------------------------------
# save_fig(): one call exports PDF (vector), JPG (300 dpi) and TIFF (600 dpi, LZW).
#
# Raster DPI differs by format on purpose: JPG at 300 dpi is for quick viewing and
# submission portals, TIFF at 600 dpi is what journals usually demand for line art.
# PDF stays vector so it never pixelates.
# ---------------------------------------------------------------------------
FIG_DIR <- Sys.getenv("PA_FIG_DIR", unset = "outputs/figures")

save_fig <- function(plot, name,
                     width = FIG_W["double"], height = 120,
                     dir = FIG_DIR,
                     dpi_jpg = 300, dpi_tiff = 600,
                     quiet = FALSE) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  width <- unname(width)
  stem  <- file.path(dir, name)
  if (identical(Sys.getenv("PA_BARE_FIGS"), "1")) plot <- strip_figure_text(plot)

  # --- PDF: vector. cairo_pdf keeps fonts and transparency sane.
  ggsave(paste0(stem, ".pdf"), plot, device = cairo_pdf,
         width = width, height = height, units = "mm", limitsize = FALSE)

  # --- JPG: 300 dpi
  ggsave(paste0(stem, ".jpg"), plot, device = "jpeg",
         width = width, height = height, units = "mm", dpi = dpi_jpg,
         quality = 95, limitsize = FALSE)

  # --- TIFF: 600 dpi, LZW compressed (lossless, and far smaller than uncompressed)
  ok <- TRUE
  tryCatch(
    ggsave(paste0(stem, ".tiff"), plot, device = "tiff",
           width = width, height = height, units = "mm", dpi = dpi_tiff,
           compression = "lzw", limitsize = FALSE),
    error = function(e) { ok <<- FALSE; message("  TIFF failed for ", name, ": ", e$message) }
  )

  if (!quiet) {
    sizes <- vapply(c("pdf", "jpg", "tiff"), function(ext) {
      f <- paste0(stem, ".", ext)
      if (file.exists(f)) sprintf("%s %.1fMB", ext, file.size(f) / 1e6) else paste(ext, "FAILED")
    }, character(1))
    message(sprintf("  saved %-34s %s", name, paste(sizes, collapse = " | ")))
  }
  invisible(stem)
}

# For figures drawn by base/grid devices (ComplexHeatmap), which ggsave cannot capture.
save_fig_grid <- function(draw_fn, name,
                          width = FIG_W["double"], height = 150,
                          dir = FIG_DIR, dpi_jpg = 300, dpi_tiff = 600) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  width <- unname(width)
  stem <- file.path(dir, name)
  inch <- function(mm) mm / 25.4

  cairo_pdf(paste0(stem, ".pdf"), width = inch(width), height = inch(height)); draw_fn(); dev.off()
  jpeg(paste0(stem, ".jpg"), width = inch(width), height = inch(height),
       units = "in", res = dpi_jpg, quality = 95); draw_fn(); dev.off()
  tryCatch({
    tiff(paste0(stem, ".tiff"), width = inch(width), height = inch(height),
         units = "in", res = dpi_tiff, compression = "lzw"); draw_fn(); dev.off()
  }, error = function(e) message("  TIFF failed for ", name, ": ", e$message))

  message(sprintf("  saved %-34s pdf | jpg | tiff", name))
  invisible(stem)
}

# Standing caveat appended to figures that show determinant frequencies, so a figure
# lifted out of the paper still carries the qualification.
CAPTION_GENOTYPE <- paste(
  "Genotype: determinants detected in assembled genomes, not measured susceptibility.",
  "Submitted-genome convenience sample, not population prevalence.", sep = "\n")

# ---------------------------------------------------------------------------
# Bare figures for journal submission
# ---------------------------------------------------------------------------
# Journals want the figure panel only: the title, subtitle and caption belong in the
# manuscript text, not burned into the image. Setting PA_BARE_FIGS=1 strips that text
# at save time, so every figure script produces submission-ready output without each
# one needing its own flag. Panel tags (A, B, C) and short panel subtitles are kept,
# because they are part of the panel rather than a duplicate of the caption.
strip_figure_text <- function(p) {
  # A patchwork object inherits from ggplot as well, so the branches must be exclusive:
  # its $labels belong to the first panel of the composite, and clearing those would
  # silently remove panel A heading rather than the figure-level text.
  if (inherits(p, "patchwork")) {
    ann <- p$patches$annotation
    if (!is.null(ann)) {
      # assign through [ ] so the element stays present but empty; dropping the name
      # entirely makes patchwork fall back to its own default annotation
      ann["title"]    <- list(NULL)
      ann["subtitle"] <- list(NULL)
      ann["caption"]  <- list(NULL)
      p$patches$annotation <- ann
    }
  } else if (inherits(p, "ggplot")) {
    p$labels["title"]    <- list(NULL)
    p$labels["subtitle"] <- list(NULL)
    p$labels["caption"]  <- list(NULL)
  }
  p
}

BARE_FIGS <- function() identical(Sys.getenv("PA_BARE_FIGS"), "1")
