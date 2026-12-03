library(tidyverse)
library(ggplot2)

# ── 1. Read data ──────────────────────────────────────────────────────────────
df <- read_csv("wide_cyano_results_vs_T0_withclusters.csv")   # adjust path / separator as needed

# ── 2. Tidy: pivot the log2FC time-point columns to long format ───────────────
timepoint_cols <- grep("_log2FoldChange$", names(df), value = TRUE)

long <- df %>%
  select(gene,
         mfuzz  = `MFUZZ CLUSTER`,
         # wgcna  = `WGCNA CLUSTER`,
         all_of(timepoint_cols)) %>%
  pivot_longer(
    cols      = all_of(timepoint_cols),
    names_to  = "timepoint",
    values_to = "log2FC"
  ) %>%
  mutate(
    # extract numeric hour from column names like "12_log2FoldChange"
    hour = as.numeric(str_extract(timepoint, "^[0-9]+"))
  )

# ── 3. Average line per cluster × timepoint ───────────────────────────────────
avg_mfuzz <- long %>%
  filter(!is.na(mfuzz), mfuzz != "", mfuzz != "unclustered") %>%
  group_by(mfuzz, hour) %>%        # keep wgcna for colour mapping
  summarise(mean_log2FC = mean(log2FC, na.rm = TRUE), .groups = "drop")

# avg_wgcna <- long %>%
#   filter(!is.na(wgcna), wgcna != "", wgcna != "unclustered") %>%
#   group_by(wgcna, hour) %>%
#   summarise(mean_log2FC = mean(log2FC, na.rm = TRUE), .groups = "drop")

# ── 4. Collect all WGCNA colour names present in the data ────────────────────
# wgcna_colours <- sort(unique(na.omit(df$`WGCNA CLUSTER`)))
# wgcna_colours <- wgcna_colours[wgcna_colours != "" & wgcna_colours != "unclustered"]

# Build a named colour vector: WGCNA module names ARE valid R colours, so we
# can use them directly.  For names that are not standard R colours, fall back
# to a palette.
colour_map <- setNames(wgcna_colours, wgcna_colours)


# ORDER
# Define your desired cluster order
mfuzz_order <- c(2, 7, 24, 6,22, 16, 11,19,1,10,13,15,14,5,9,3,17,8,20,12, 21, 23,25, 26, 18)  # extend with all your clusters

long <- long %>%
  mutate(mfuzz = factor(mfuzz, levels = as.character(mfuzz_order)))

avg_mfuzz <- avg_mfuzz %>%
  mutate(mfuzz = factor(mfuzz, levels = as.character(mfuzz_order)))

# ── 5. Plot A – faceted by MFUZZ CLUSTER ─────────────────────────────────────
plot_mfuzz <- long %>%
  filter(!is.na(mfuzz), mfuzz != "", mfuzz != "unclustered") %>%
  replace_na(list(log2FC = 0)) %>%
  ggplot(aes(x = as.numeric(hour), y = log2FC)) +
  
  # individual gene lines
  geom_line(aes(group = gene),
            colour = "grey50", alpha = 0.3, linewidth = 0.35) +
  
  # average line coloured by the WGCNA cluster of each gene
  geom_line(data = avg_mfuzz,
            aes(x = as.numeric(hour),y = mean_log2FC),
            linewidth = 1.2, lineend = "round",colour = "royalblue3") +
  facet_wrap(~ mfuzz, scales = "free_y", ncol=4) +
  geom_hline(yintercept = 0)+  
  geom_vline(xintercept = 36,linetype="dotdash")+
  geom_vline(xintercept = 66,linetype="dotdash")+
  scale_x_continuous(
    breaks = c(12,24,30,36,40,44,48,52,56,60,66,68,72,78,84)) +
  labs(title = "Expression profiles — faceted by Mfuzz cluster",
       x     = "Time (h)",
       y     = expression(log[2]~"Fold Change")) +
  
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold",size = 11),
    legend.position  = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90, colour = "black"),
    axis.text.y = element_text(colour = "black"),
  )
plot_mfuzz
# ── 6. Plot B – faceted by WGCNA CLUSTER ─────────────────────────────────────
# plot_wgcna <- long %>%
#   filter(!is.na(wgcna), wgcna != "", wgcna != "unclustered") %>%
#   ggplot(aes(x = hour, y = log2FC)) +
#   
#   geom_line(aes(group = gene),
#             colour = "grey50", alpha = 0.3, linewidth = 0.35) +
#   
#   geom_line(data = avg_wgcna,
#             aes(y = mean_log2FC, colour = wgcna),
#             linewidth = 1.2, lineend = "round") +
#   geom_hline(yintercept = 0)+  
#   geom_vline(xintercept = 36,linetype="dotdash")+
#   geom_vline(xintercept = 66,linetype="dotdash")+
#   scale_colour_manual(values = colour_map,
#                       name   = "WGCNA cluster",
#                       na.value = "black") +
#   
#   facet_wrap(~ wgcna, scales = "free_y") +
#   
#   labs(title = "Expression profiles — faceted by WGCNA cluster",
#        x     = "Time (h)",
#        y     = expression(log[2]~"Fold Change")) +
#   
#   theme_bw(base_size = 12) +
#   theme(
#     strip.background = element_rect(fill = "grey92"),
#     strip.text       = element_text(face = "bold"),
#     legend.position  = "none",   # colour == facet label, legend redundant
#     panel.grid.minor = element_blank()
#   )
# 
# 
# plot_wgcna
# ── 7. Save ───────────────────────────────────────────────────────────────────
# ggsave("cluster_lines_mfuzz.pdf",  plot_mfuzz, width = 12, height = 8)
# ggsave("cluster_lines_wgcna.pdf",  plot_wgcna, width = 14, height = 10)

# Or display interactively:
# print(plot_mfuzz)
# print(plot_wgcna)