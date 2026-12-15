### PLOTS R code for Manuscript "Testing a Meaning-Centered Intervention for  
### Internalizing Symptoms: A Randomized Controlled Trial" by Marcel Näther, 
### Brian D. Ostafin, Mirjam I. Frey, Lourens J. Waldorp, Reinout W. Wiers, 
### and Peter J. de Jong

# ------------------------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

# ------------------------------------------------------------------------------

RCT_final    <- read_csv("RCT_final.csv")
RCT_drinkers <- read_csv("RCT_drinkers_recoded.csv")

summarise_change <- function(data,
                             outcomes,
                             time_labels = c("Baseline", "Post", "Follow-up")) {
  pat <- paste0("(", paste(names(outcomes), collapse = "|"), ")_T([1-3])$")
  
  data %>%
    mutate(Condition = as.factor(Condition)) %>%
    select(Condition, matches(pat)) %>%
    pivot_longer(
      -Condition,
      names_to = c("Outcome", "Time"),
      names_pattern = pat,
      values_to = "Value"
    ) %>%
    mutate(
      Outcome = factor(
        Outcome,
        levels = names(outcomes),
        labels = unname(outcomes)
      ),
      Time    = factor(Time, levels = 1:3, labels = time_labels)
    ) %>%
    group_by(Condition, Outcome, Time) %>%
    summarise(
      N    = sum(!is.na(Value)),
      Mean = mean(Value, na.rm = TRUE),
      SE   = sd(Value, na.rm = TRUE) / sqrt(N),
      .groups = "drop"
    ) %>%
    mutate(CI_lower = Mean - 1.96 * SE, CI_upper = Mean + 1.96 * SE)
}


# ------------------------------------------------------------------------------

plot_change <- function(df,
                        condition_labels,
                        axis_text = 12,
                        spacing_x = 1.2) {
  ggplot(df, aes(Time, Mean, color = Condition, group = Condition)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper),
                  width = 0.15,
                  linewidth = 0.8) +
    facet_wrap( ~ Outcome, scales = "free_y", ncol = 2) +
    labs(x = "Assessment", y = "Score") +
    scale_color_manual(values = c("0" = "#0072B2", "1" = "#D55E00"),
                       labels = condition_labels) +
    guides(color = guide_legend(nrow = 1, title = NULL)) +
    theme_minimal(base_family = "sans") +
    theme(
      axis.title = element_text(size = 15),
      axis.text  = element_text(size = axis_text),
      strip.text = element_text(face = "bold", size = 13),
      legend.position = "bottom",
      legend.text = element_text(size = 11),
      panel.spacing.x = unit(spacing_x, "lines"),
      panel.spacing.y = unit(1.2, "lines"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
}

# ------------------------------------------------------------------------------

apa_main <- RCT_final %>%
  summarise_change(
    outcomes = c(MLQ_Presence_Sum = "Presence of meaning", DASS_Sum =
                   "Internalizing symptoms")
  ) %>%
  plot_change(c("0" = "Waitlist control condition",
                "1" = "Experimental condition"))


# ------------------------------------------------------------------------------

apa_dass <- RCT_final %>%
  summarise_change(
    outcomes = c(
      DASS_Depression_Sum = "Depression",
      DASS_Anxiety_Sum    = "Anxiety",
      DASS_Stress_Sum     = "Stress"
    )
  ) %>%
  plot_change(c("0" = "Waitlist control", "1" = "Intervention condition"))

# ------------------------------------------------------------------------------

dimensions_data <- summarise_change(
  RCT_final,
  c(
    "3DM_Coherence_Sum"    = "Coherence",
    "3DM_Purpose_Sum"      = "Purpose",
    "3DM_Significance_Sum" = "Significance"
  )
)

drinking_data <- summarise_change(RCT_drinkers,
                                  c(TRI_GOVERN = "Dyscontrolled drinking"))

secondary_data <- bind_rows(drinking_data, dimensions_data) %>%
  mutate(Outcome = factor(
    Outcome,
    levels = c(
      "Dyscontrolled drinking",
      "Coherence",
      "Purpose",
      "Significance"
    )
  ))

apa_secondary <- plot_change(
  secondary_data,
  c("0" = "Waitlist control condition", "1" = "Experimental condition"),
  axis_text = 11,
  spacing_x = 1.8
)

# ------------------------------------------------------------------------------

apa_main
apa_dass
apa_secondary