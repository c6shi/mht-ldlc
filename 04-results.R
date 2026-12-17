ipsi_results <- read.csv("ipsi_curve.csv")

ggplot(data = ipsi_results, aes(x = delta, y = psi)) + 
  geom_ribbon(
    aes(ymin = ulo, ymax = uhi, fill = "Uniform 95% CI", color = "Uniform 95% CI"),
    alpha = 1
  ) + 
  geom_ribbon(
    aes(ymin = lo, ymax = hi, fill = "Pointwise 95% CI", color = "Pointwise 95% CI"),
    alpha = 1
  ) + 
  geom_smooth(aes(fill = "Estimate", color = "Estimate"), se = FALSE) + 
  geom_vline(xintercept = 1, linetype = "dotted") + 
  scale_fill_manual(
    name = "Legend",
    values = c("Estimate" = NA, "Pointwise 95% CI" = "steelblue", "Uniform 95% CI" = "lightskyblue")
  ) +
  scale_color_manual(
    name = "Legend",
    values = c("Estimate" = "black", "Pointwise 95% CI" = NA, "Uniform 95% CI" = NA)
  ) + 
  labs(
    x = "MHT initiation odds ratio (delta)",
    y = "LDL-C at visit 7 (mg/dL)"
  ) + 
  guides(
    fill = guide_legend(
      override.aes = list(
        linetype = c(1, 0, 0),       # 1 = solid line for Trend, 0 = no line for ribbons
        alpha    = c(1, 1, 1)    # Match ribbon transparency in legend keys
      )
    )
  ) +
  ylim(118, 127) + 
  theme_minimal() + 
  theme(legend.position = "bottom")

ggsave("ipsi_curve_plot.png")
