
# Read the window table next to this script, including when run from another directory.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) {
  path <- sub("^--file=", "", script_arg[[1]])
  if (!file.exists(path)) {
    # Rscript can escape whitespace in the --file value it exposes.
    path <- gsub("~+~", " ", path, fixed = TRUE)
    path <- gsub("~t~", "\t", path, fixed = TRUE)
    path <- gsub("~n~", "\n", path, fixed = TRUE)
  }
  normalizePath(path, mustWork = TRUE)
} else {
  file.path(getwd(), "windows_plot-for-Haplotypes.R")
}
plot_dir <- dirname(script_path)
prefix <- sub("windows_plot-for-Haplotypes[.]R$", "", basename(script_path))
plot_file <- function(name) file.path(plot_dir, paste0(prefix, name))

windows <- read.delim(
  plot_file("HaplotypeTools_windows.tab"),
  colClasses = c("character", "numeric", "numeric", "numeric", "character", "character"),
  na.strings = character(), quote = "", comment.char = ""
)
genome_end <- if (nrow(windows)) tail(windows$Running_Position, 1) else 0
width <- max(7, min(120, genome_end / width_scale / 87))
assigned <- sort(setdiff(unique(c(windows$Hap1, windows$Hap2)), "NA"))
missing_colour <- "#E6E8EB"
colours <- if (length(assigned)) hcl.colors(length(assigned), "Dark 3") else character()
names(colours) <- assigned
legend_labels <- c(assigned, "Unassigned")
legend_colours <- c(unname(colours), missing_colour)
legend_columns <- min(length(legend_labels), max(1, floor(width / 1.5)))
# Allow long taxon names to share fewer columns on a narrow page.
legend_columns <- max(1, min(legend_columns, floor(width * 12 / max(nchar(legend_labels)))))
legend_rows <- ceiling(length(legend_labels) / legend_columns)

# Give both drawing areas the same height after reserving room for the x-axis.
track_height <- 0.84
hap1_margins <- c(0.10, 0.90, 0.03, 0.25)
hap2_margins <- c(0.92, 0.90, 0.03, 0.25)
panel_heights <- c(
  0.70 + 0.26 * legend_rows,
  track_height + sum(hap1_margins[c(1, 3)]),
  track_height + sum(hap2_margins[c(1, 3)])
)

pdf(
  plot_file("windows_plot-for-Haplotypes.pdf"),
  width = width, height = sum(panel_heights),
  title = "Haplotype placement by reference window"
)

if (genome_end == 0) {
  plot.new()
  text(0.5, 0.5, "No reference windows to plot")
} else {
  window_lengths <- windows$Window_Stop - windows$Window_Start + 1
  starts <- windows$Running_Position - window_lengths
  stops <- windows$Running_Position
  contig_first <- which(!duplicated(windows$Contig))
  contig_starts <- starts[contig_first]
  contig_ends <- c(contig_starts[-1], genome_end)
  contig_names <- windows$Contig[contig_first]
  label_contigs <- contig_ends - contig_starts >= min(1000000, genome_end / 12)

  layout(matrix(1:3, ncol = 1), heights = panel_heights)
  par(mar = c(0, 0.5, 1.65, 0.5))
  plot.new()
  title(main = "Haplotype placement by reference window", line = 0.4, cex.main = 1.12)
  legend(
    "center", legend = legend_labels, fill = legend_colours,
    border = NA, bty = "n", ncol = legend_columns, cex = 0.83
  )

  draw_track <- function(labels, title_text) {
    fill <- unname(colours[labels])
    fill[is.na(fill)] <- missing_colour
    plot.new()
    plot.window(xlim = c(0, genome_end), ylim = c(0, 1), xaxs = "i", yaxs = "i")
    rect(starts, 0, stops, 1, col = fill, border = NA)
    abline(v = contig_starts, col = "#444A50", lwd = 0.75)
    box(col = "#444A50")
    mtext(title_text, side = 2, line = 0.85, las = 1, cex = 0.85)
  }

  par(mai = hap1_margins)
  draw_track(windows$Hap1, "Hap1")
  par(mai = hap2_margins)
  draw_track(windows$Hap2, "Hap2")
  unit <- if (genome_end >= 1000000) 1000000 else 1
  ticks <- pretty(c(0, genome_end / unit), n = 6)
  ticks <- ticks[ticks >= 0 & ticks * unit <= genome_end]
  axis(1, at = ticks * unit, labels = format(ticks, trim = TRUE, scientific = FALSE), cex.axis = 0.8)
  if (any(label_contigs)) {
    mtext(
      contig_names[label_contigs],
      at = ((contig_starts + contig_ends) / 2)[label_contigs],
      side = 1, line = 2.05, cex = 0.74
    )
  }
  mtext(sprintf("Genome Position (%s)", if (unit == 1) "bp" else "Mb"),
        side = 1, line = 3.25, cex = 0.8)
}
invisible(dev.off())
