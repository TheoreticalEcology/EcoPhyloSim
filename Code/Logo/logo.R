# Draws the hexagonal logo of the package (a dandelion as a phylogeny, its seeds disperse over a
# landscape) and the simplified favicon of the website. Run from the root of the repository with the
# path of the font file Lato-Bold.ttf, see README.md in this folder:
#   Rscript Code/Logo/logo.R path/to/Lato-Bold.ttf
# Needs the package systemfonts (1.3.2 was used).

library(systemfonts)
fontFile <- commandArgs(TRUE)[1]
stopifnot(file.exists(fontFile))

W <- 500 * sqrt(3); H <- 1000   # hex sticker format, sqrt(3):2
line <- "#FFF6E6"; front <- "#2F2A57"; border <- "#C9BAF7"; accent <- "#FFD0A6"
skyCols <- c("#4A4588", "#8478C4", "#E3A6CB", "#FFCFB8")
seedCols <- c("#FFADA3", "#FFD0A6", "#FFEDB0", "#B4E8D3", "#A9D8F5", "#C9BAF7", "#F8C0DF")

# SVG elements ------------------------------------------------------------------
num <- function(x) format(round(x, 1), trim = TRUE, drop0trailing = TRUE, scientific = FALSE)
xy <- function(x, y, collapse = NULL) paste(sapply(x, num), sapply(y, num), sep = ",", collapse = collapse)
hexagon <- function(scale, fill) {
  a <- (0:5) * pi / 3
  sprintf('<polygon points="%s" fill="%s"/>', xy(W/2 + scale*500*sin(a), 500 - scale*500*cos(a), " "), fill)
}
lines <- function(d, width) sprintf('<path d="%s" fill="none" stroke="%s" stroke-width="%s" stroke-linecap="round" stroke-linejoin="round"/>',
                                    paste(d, collapse = ""), line, num(width))
circle <- function(x, y, r, fill, width = 0) sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s"%s/>', num(x), num(y), num(r), fill,
                                                     if (width > 0) sprintf(' stroke="%s" stroke-width="%s"', line, num(width)) else "")
hill <- function(y, amplitude, phase, period, fill, bottom = 712) {
  x <- seq(-10, W + 10, length.out = 45)
  sprintf('<path d="M%sV%sH-10Z" fill="%s"/>', xy(x, y + amplitude*sin(x/period*2*pi + phase), "L"), bottom, fill)
}
sky <- function(bottom) c(
  '<linearGradient id="sky" x1="0" y1="0" x2="0" y2="1">',
  sprintf('<stop offset="%s" stop-color="%s"/>', num(c(0, 33.3, 66.7, 100)/100), skyCols), "</linearGradient>",
  sprintf('<path d="M0,0H%sV%sH0Z" fill="url(#sky)"/>', num(W), bottom))
# text as outlines, centred, so that the font is not needed to show the logo
outlines <- function(label, baseline, width, fill) {
  shape <- shape_string(label, path = fontFile, size = 100)$shape
  g <- glyph_outline(shape$index, path = fontFile, size = 100, tolerance = 0.3)
  g$x <- g$x + shape$x_offset[g$glyph]
  scale <- width / diff(range(g$x))
  g$x <- W/2 + (g$x - mean(range(g$x))) * scale
  g$y <- baseline - g$y * scale
  sapply(split(g, fill[g$glyph]), function(part) sprintf('<path d="%s" fill="%s"/>', paste(sapply(
    split(part, list(part$contour, part$glyph), drop = TRUE), function(k) paste0("M", xy(k$x, k$y, "L"), "Z")), collapse = ""), fill[part$glyph[1]]))
}

# dandelion ---------------------------------------------------------------------
seed <- function(x, y, angle, size, r, width, fill) {
  a <- angle + seq(-0.8, 0.8, length.out = 5)
  c(if (size > 0) lines(paste0("M", xy(x, y), "L", xy(x + size*cos(a), y - size*sin(a))), width*0.6), circle(x, y, r, fill, width*0.65))
}
# four main branches at (x0, y0) that split in two until there are n tips; radii: distance of the nodes
# and tips from the center; 'gone': tips that have lost their seed
dandelion <- function(x0, y0, radii, n, width, stem, size, r, gone = NULL) {
  at <- function(radius, angle) xy(x0 + radius*cos(angle), y0 - radius*sin(angle))
  tips <- angle <- pi/2 + (seq_len(n) - 0.5)/n * 2*pi
  branches <- NULL
  for (i in length(radii):2) {
    parent <- rep(colMeans(matrix(angle, 2)), each = 2)
    middle <- mean(radii[c(i - 1, i)])
    branches <- c(branches, paste0("M", at(radii[i - 1], parent), "C", at(middle, parent), " ", at(middle, angle), " ", at(radii[i], angle)))
    angle <- unique(parent)
  }
  branches <- c(branches, paste0("M", xy(x0, y0), "L", at(radii[1], angle)))
  R <- max(radii)
  fill <- if (n == 8) seedCols[c(1:7, 7)] else seedCols[c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 7, 1)]
  c(lines(stem, width*1.9), lines(branches, width), circle(x0, y0, width*1.5, line),
    unlist(lapply(setdiff(seq_len(n), gone), function(i)
      seed(x0 + R*cos(tips[i]), y0 - R*sin(tips[i]), tips[i], size, r, width, fill[i]))))
}

# files -------------------------------------------------------------------------
save <- function(file, content) {
  con <- file(file, "wb"); on.exit(close(con))   # LF line ends also on Windows
  writeLines(c(
    sprintf('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %s %d" width="%s" height="%d">', num(W), H, num(W/2), H/2),
    "<title>EcoPhyloSim</title>", sprintf('<clipPath id="inside">%s</clipPath>', hexagon(0.95, front)),
    hexagon(1, border), hexagon(0.95, front), '<g clip-path="url(#inside)">', content, "</g>", "</svg>"), con)
}

save("EcoPhyloSim/man/figures/logo.svg", c(
  sky(712), circle(600, 395, 128, "#C77FB4"),
  hill(550, 42, 0.6, 700, "#9A8AD6"), hill(605, 34, 3, 600, "#6F69B5"), hill(648, 22, 5.2, 760, "#524C94"),
  dandelion(385, 342, c(73, 131, 182), 16, 11, "M385,342C375,492 385,558 410,675", 50, 18, gone = c(13, 14)),
  seed(640, 338, 0.5, 50, 18, 11, seedCols[7]), seed(712, 278, 0.75, 50, 18, 11, seedCols[1]), seed(752, 420, 0.3, 50, 18, 11, seedCols[4]),
  hill(668, 14, 1, 900, front, H),
  outlines("EcoPhyloSim", 785, 630, rep(c("#FFFFFF", accent, "#FFFFFF"), c(3, 5, 3)))))

save("EcoPhyloSim/pkgdown/favicon/favicon.svg", c(
  sky(1000), hill(800, 30, 1, 900, front, H),
  dandelion(433, 430, c(120, 250), 8, 42, "M433,430V900", 0, 58)))
