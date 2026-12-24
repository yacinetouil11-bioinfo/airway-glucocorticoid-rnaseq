COL <- list(
  up = "#ec4647", down = "#257de0",
  control = "#257de0", steroid = "#f47230",
  focus = "#257de0", muted = "#c4c4c4", mid = "#efefef",
  ink = "#191919", ink2 = "#666666"
)

theme_report <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = COL$ink),
      axis.text = element_text(colour = COL$ink2),
      plot.title = element_text(face = "bold", size = rel(1.05)),
      plot.title.position = "plot",
      plot.subtitle = element_text(colour = COL$ink2, size = rel(0.88)),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
      strip.text = element_text(face = "bold", hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      legend.box.spacing = unit(4, "pt"),
      legend.margin = margin(0, 0, 0, 0)
    )
}

save_fig <- function(plot, name, width, height) {
  ggsave(
    file.path("figures", paste0(name, ".png")), plot,
    width = width, height = height, dpi = 200, device = ragg::agg_png
  )
}
