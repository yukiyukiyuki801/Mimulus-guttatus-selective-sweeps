# PLOS Biology text-size override. Source AFTER style/ch4_palette.R.
# Redefines theme_ch4 so that every theme text element is >= 8 pt and <= 12 pt at the saved size
# (theme_classic otherwise scales axis text to 0.8 x base). Use TXT for geom_text / annotate sizes (8 pt in mm).
PT8 <- 8; TXT <- PT8 / ggplot2::.pt   # 2.81 mm = 8 pt
theme_ch4 <- function(base = 8) {
  base <- min(max(base, 8), 10)
  ggplot2::theme_classic(base_size = base, base_family = "Helvetica") +
    ggplot2::theme(axis.text = ggplot2::element_text(size = base), axis.title = ggplot2::element_text(size = base),
                   legend.text = ggplot2::element_text(size = base), legend.title = ggplot2::element_text(size = base),
                   strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold", size = base),
                   plot.title = ggplot2::element_text(face = "bold", size = min(base + 1, 12)),
                   plot.subtitle = ggplot2::element_text(size = base), plot.caption = ggplot2::element_text(size = base),
                   legend.key.size = ggplot2::unit(0.35, "cm"))
}
# shared minimum-text theme for scripts that used theme_minimal / small overrides
small8 <- ggplot2::theme(text = ggplot2::element_text(size = PT8), axis.text = ggplot2::element_text(size = PT8),
                         legend.text = ggplot2::element_text(size = PT8), legend.title = ggplot2::element_text(size = PT8),
                         strip.text = ggplot2::element_text(size = PT8))
