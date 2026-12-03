library(tidyverse)
library(ggtext)      # for element_markdown() - lets us italicize part of a label


# --- 1. Load your data -------------------------------------------------
# Replace this with read.csv("your_file.csv") or however you're importing it
df <- read.csv("TPM_values_for_plotting.csv")  # adjust as needed

df$time <- as.numeric(as.character(df$time))

# --- 2. Compute a scaling factor for the secondary axis -----------------
# We scale VC1 down so it overlays nicely on the cyano axis, then
# use sec_axis() to relabel that scaled axis back into VC1's real units.
scale_factor <- max(df$cyano, na.rm = TRUE) / max(df$VC1, na.rm = TRUE)

df <- df %>%
  mutate(VC1_scaled = VC1 * scale_factor)

#  --- 3. Reshape to long format for plotting ------------------------------
df_long <- df %>%
  select(exp, replicate, time, cyano, VC1_scaled) %>%
  pivot_longer(
    cols = c(cyano, VC1_scaled),
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(
    variable = recode(variable, cyano = "cyano", VC1_scaled = "VC1"),
    var_exp = paste(variable, exp, sep = "_"),   # e.g. "cyano_Treatment"
    group = interaction(exp, replicate, variable, sep = "_")
  )

# --- 4. Plot --------------------------------------------------------------
# Keep time as numeric so the x-axis is proportional to real elapsed hours
# (i.e. the gap between hour 0 and hour 12 is smaller than the gap between
# hour 72 and hour 96), but explicitly set breaks at every timepoint that
# was actually sampled so each one gets a labeled tick.
time_breaks <- sort(unique(df_long$time))

# Base colors for treatment lines, with a lighter tint auto-generated
# for the corresponding control lines
cyano_treat_col <- "#21c292"
vc1_treat_col   <- "#375FA9"
cyano_ctrl_col  <- "#73E7C5"
vc1_ctrl_col    <- "#84A1D7"

p <- ggplot(df_long, aes(x = time, y = value,
                         color = var_exp,
                         linetype = factor(exp),
                         group = group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2, alpha = 0.6) +
  scale_x_continuous(breaks = time_breaks) +
  scale_y_continuous(
    name = "*Sodalinema* (TPM)",
    sec.axis = sec_axis(~ . / scale_factor, name = "VC1 (TPM)")
  ) +
  scale_color_manual(
    name = "Variable / Treatment",
    values = c(
      "cyano_Treatment" = cyano_treat_col,
      "cyano_Control"   = cyano_ctrl_col,
      "VC1_Treatment"   = vc1_treat_col,
      "VC1_Control"     = vc1_ctrl_col
    ),
    labels = c(
      "cyano_Treatment" = "*Sodalinema* \u2013 Treatment",
      "cyano_Control"   = "*Sodalinema* \u2013 Control",
      "VC1_Treatment"   = "VC1 \u2013 Treatment",
      "VC1_Control"     = "VC1 \u2013 Control"
    )
  ) +
  scale_linetype_manual(
    name = "Experiment",
    values = c("Control" = "solid", "Treatment" = "dashed")
  ) +
  labs(x = "Time (h)") +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.title.y = element_markdown(face = "bold"),   # renders the * *  as italics
    axis.title.x = element_markdown(face = "bold"),   # renders the * *  as italics
    legend.text  = element_markdown(size=11),    # renders italics in legend labels too
    legend.title = element_blank(),
    axis.text = element_text(size=11,colour = "black")
  ) +
  guides(colour=guide_legend(nrow=2,byrow=TRUE)) +
  guides(linetype=guide_legend(nrow=2,byrow=TRUE))

p

