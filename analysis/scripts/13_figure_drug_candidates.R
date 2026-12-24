# 13_figure_drug_candidates.R
project_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
fig_dir <- file.path(project_dir, "figures")
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})
theme_set(theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 10),
        axis.text = element_text(colour = "black")))

save_plot <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = "pdf")
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(fig_dir, paste0(name, ".tif")), p, width = width, height = height, dpi = 300,
         device = "tiff", compression = "lzw")
}

drug_dir <- file.path(project_dir, "results", "drug_screen")
top <- read.csv(file.path(drug_dir, "drug_candidates_top30_annotated.csv"), check.names = FALSE)
top15 <- top %>% arrange(desc(reversal_score)) %>% head(15)
top15$drug <- factor(top15$drug, levels = rev(top15$drug))
top15$class <- ifelse(top15$mechanism_note == "HSP90 inhibitor", "HSP90 inhibitor",
                      ifelse(top15$both_adc, "Shared CSCC + ADC", "CSCC reversal"))

pA <- ggplot(top15, aes(x = reversal_score, y = drug, fill = class)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(`HSP90 inhibitor` = "#D55E00", `Shared CSCC + ADC` = "#E69F00", `CSCC reversal` = "#0072B2")) +
  labs(x = "Reversal score (CSCC: ITGB1-high down + ITGB1-low up)", y = NULL, fill = NULL,
       title = "A  Top 15 reversal candidates (LINCS L1000)") +
  theme(legend.position = "bottom", legend.key.size = unit(0.3, "cm"))

long <- top15 %>%
  select(drug, cscc_pos_down_adjp, cscc_neg_up_adjp, adc_pos_down_adjp, adc_neg_up_adjp) %>%
  pivot_longer(-drug, names_to = "condition", values_to = "adjp") %>%
  mutate(condition = recode(condition,
    cscc_pos_down_adjp = "CSCC\nITGB1-high down",
    cscc_neg_up_adjp = "CSCC\nITGB1-low up",
    adc_pos_down_adjp = "ADC\nITGB1-high down",
    adc_neg_up_adjp = "ADC\nITGB1-low up"),
    condition = factor(condition, levels = c("CSCC\nITGB1-high down", "CSCC\nITGB1-low up", "ADC\nITGB1-high down", "ADC\nITGB1-low up")),
    score = pmin(-log10(adjp), 12),
    star = ifelse(adjp < 0.05, "*", ""))
pB <- ggplot(long, aes(x = condition, y = drug, fill = score)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = star), size = 4, vjust = 0.75, colour = "black") +
  scale_fill_gradient(low = "#F2F2F2", high = "#0072B2", name = "-log10(FDR)\n(capped 12)") +
  labs(x = NULL, y = NULL, title = "B  Directional reversal evidence (* FDR<0.05)") +
  theme(axis.text.x = element_text(size = 7), legend.key.width = unit(0.35, "cm"))

dsig <- read.csv(file.path(drug_dir, "DSigDB_top_candidates.csv"), check.names = FALSE)
dsig_top <- dsig %>% filter(query == "CSCC_pos_top150") %>% arrange(best_adj_p) %>% head(8)
dsig_top$term <- factor(dsig_top$term, levels = rev(dsig_top$term))
pC <- ggplot(dsig_top, aes(x = -log10(best_adj_p), y = term)) +
  geom_col(fill = "#CC79A7", width = 0.65) +
  labs(x = "-log10(FDR)", y = NULL, title = "C  DSigDB supportive: drugs down-regulating ITGB1-high genes") +
  theme(axis.text.y = element_text(size = 7))

fig05 <- (pA | pB) / pC + plot_layout(heights = c(1.15, 0.85), widths = c(1, 1.25))
save_plot(fig05, "Fig05_ITGB1_drug_candidates", width = 12, height = 9)
cat("Fig05 saved\n")