# Run from the package root with Rscript tools/build-manual.R.
# Produces ../frailtyHL.pdf (custom order), ../frailtyHL_CRAN.pdf (standard CRAN order),
# and ../frailtyHL.html (standalone CRAN-style HTML reference manual).
stopifnot(file.exists("DESCRIPTION"), dir.exists("man"))
pkg_root <- normalizePath(".")
out_dir <- normalizePath("..")
engine <- Sys.getenv("FRAILTYHL_PDFLATEX", Sys.which("pdflatex"))
makeindex <- Sys.getenv("FRAILTYHL_MAKEINDEX", Sys.which("makeindex"))
stopifnot(nzchar(engine), file.exists(engine), nzchar(makeindex), file.exists(makeindex))
Sys.setenv(
  R_RD4PDF = "times,inconsolata,hyper",
  TEXINPUTS = paste0(file.path(R.home("share"), "texmf", "tex", "latex"),
                     .Platform$path.sep, Sys.getenv("TEXINPUTS"))
)

compile_pdf <- function(work, use_makeindex = FALSE) {
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE)
  run_pass <- function() {
    status <- system2(engine, c("-interaction=nonstopmode", "-halt-on-error", "Rd2.tex"),
                      stdout = "pdflatex-output.txt", stderr = "pdflatex-errors.txt")
    if (status != 0L) stop(paste(tail(readLines("pdflatex-output.txt"), 20), collapse = "\n"))
  }
  run_pass()
  if (use_makeindex) {
    status <- system2(makeindex, "Rd2.idx", stdout = "makeindex-output.txt", stderr = "makeindex-errors.txt")
    if (status != 0L) stop("makeindex failed")
  }
  run_pass()
  run_pass()
  if (any(grepl("undefined references|Label\\(s\\) may have changed", readLines("Rd2.log")))) {
    stop("Manual page references did not converge")
  }
  file.path(work, "Rd2.pdf")
}

# 1. Build unmodified CRAN-order manual (frailtyHL_CRAN.pdf)
cran_work <- tempfile("frailtyHL-cran-")
dir.create(cran_work)
cran_tex <- file.path(cran_work, "Rd2.tex")
tools:::.Rd2pdf(pkgdir = pkg_root, outfile = cran_tex, title = "Package `frailtyHL'",
                enc = "UTF-8", files_or_dir = pkg_root, OSdir = .Platform$OS.type)
cran_lines <- readLines(cran_tex, encoding = "UTF-8")
message("Compiling CRAN manual with ", engine)
cran_pdf <- compile_pdf(cran_work, use_makeindex = TRUE)
stopifnot(file.copy(cran_pdf, file.path(out_dir, "frailtyHL_CRAN.pdf"), overwrite = TRUE))

# 2. Build custom-order manual (frailtyHL.pdf)
custom_work <- tempfile("frailtyHL-custom-")
dir.create(custom_work)
custom_tex <- file.path(custom_work, "Rd2.tex")
lines <- gsub("\\aliasA{", "\\aliasB{", cran_lines, fixed = TRUE)
starts <- which(startsWith(lines, "\\HeaderA{"))
topics <- sub("^\\\\HeaderA\\{([^}]+).*", "\\1", lines[starts])
move_after <- function(ord, topic, previous) {
  stopifnot(all(c(topic, previous) %in% ord))
  ord <- ord[ord != topic]
  append(ord, topic, after = match(previous, ord))
}
ord <- move_after(topics, "bladder", "bladder0")
ord <- move_after(ord, "frailty.vs", "frailtyHL")
ord <- move_after(ord, "jmfit", "jointmodeling")
end <- which(startsWith(lines, "\\printindex"))
stopifnot(length(end) == 1L)
blocks <- Map(seq.int, starts, c(starts[-1L], end) - 1L)
indices <- c(seq_len(starts[1L] - 1L), unlist(blocks[match(ord, topics)]),
             seq.int(end, length(lines)))
lines[starts] <- paste0(lines[starts], "\\label{manual:", topics, "}")
lines[end] <- paste(c("\\begin{theindex}",
    sprintf("\\item \\texttt{%s}, \\pageref{manual:%s}", ord, ord),
    "\\end{theindex}"), collapse = "\n")
writeLines(enc2utf8(lines[indices]), custom_tex, useBytes = TRUE)
message("Compiling custom manual with ", engine)
custom_pdf <- compile_pdf(custom_work, use_makeindex = FALSE)
stopifnot(file.copy(custom_pdf, file.path(out_dir, "frailtyHL.pdf"), overwrite = TRUE))

# 3. Build standalone CRAN-style HTML manual (frailtyHL.html)
if (!exists("pkg2HTML", envir = asNamespace("tools"), inherits = FALSE)) {
  stop("tools::pkg2HTML() requires R >= 4.4.0 to build frailtyHL.html")
}
html_out <- file.path(out_dir, "frailtyHL.html")
css_file <- file.path(R.home("doc"), "html", "R-nav.css")
stopifnot(file.exists(css_file))
message("Building HTML manual ", html_out)
tools::pkg2HTML(
  dir = pkg_root,
  out = html_out,
  stylesheet = "R-nav.css",
  toc_entry = "name",
  include_description = TRUE,
  prism = TRUE
)
html_lines <- readLines(html_out, encoding = "UTF-8", warn = FALSE)
css_link <- '<link rel="stylesheet" type="text/css" href="R-nav.css" />'
link_idx <- which(html_lines == css_link)
stopifnot(length(link_idx) == 1L)
css_lines <- readLines(css_file, encoding = "UTF-8", warn = FALSE)
html_lines <- append(html_lines[-link_idx], c("<style>", css_lines, "</style>"), after = link_idx - 1L)
writeLines(enc2utf8(html_lines), html_out, useBytes = TRUE)
