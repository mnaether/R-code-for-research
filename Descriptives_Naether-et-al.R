### DESCRIPTIVES AND NORMATIVE DASS-21 CATEGORY PROPORTIONS R code for 
### Manuscript "Testing a Meaning-Centered Intervention for Internalizing
### Symptoms: A Randomized Controlled Trial" by Marcel Näther, 
### Brian D. Ostafin, Mirjam I. Frey, Lourens J. Waldorp, Reinout W. Wiers, and
### Peter J. de Jong

# ------------------------------------------------------------------------------

library(readr)
library(dplyr)
library(tidyr)
library(psych)
RCT_final<-read.csv("RCT_final.csv", check.names = FALSE)

## Descriptives ## 
Descr<-describeBy(RCT_final)

# ------------------------------------------------------------------------------
## Normative DASS-21 Proportions ##

RCT_final$Condition <- factor(
  RCT_final$Condition,
  levels = c(0, 1),
  labels = c("Waitlist control", "Experimental condition")
)

table(RCT_final$Condition, useNA = "ifany")

categorize_dass <- function(score, subscale) {
  
  breaks <- switch(
    subscale,
    Depression = c(-Inf, 9, 13, 20, 27, Inf),
    Anxiety    = c(-Inf, 7, 9, 14, 19, Inf),
    Stress     = c(-Inf, 14, 18, 25, 33, Inf),
    stop("Unknown subscale")
  )
  
  cut(
    score,
    breaks = breaks,
    labels = c("Normal", "Mild", "Moderate", "Severe", "Extremely Severe")
  )
}

# ------------------------------------------------------------------------------

subscales  <- c("Depression", "Anxiety", "Stress")
timepoints <- c("T1", "T2", "T3")

for (sub in subscales) {
  for (tp in timepoints) {
    
    score_col <- paste0("DASS_", sub, "_Sum_", tp)
    col_name  <- paste0(sub, "_category_", tp)
    
    RCT_final[[col_name]] <- categorize_dass(RCT_final[[score_col]], sub)
    
  }
}

# ------------------------------------------------------------------------------

prop_table <- bind_rows(lapply(subscales, function(sub) {
  bind_rows(lapply(timepoints, function(tp) {
    
    cat_col <- paste0(sub, "_category_", tp)
    
    RCT_final %>%
      filter(!is.na(.data[[cat_col]]), !is.na(Condition)) %>% 
      count(Condition, Category = .data[[cat_col]], .drop = FALSE) %>%
      group_by(Condition) %>%
      mutate(Observed_N = sum(n),
             Proportion = n / Observed_N) %>%
      ungroup() %>%
      mutate(Subscale = sub, Timepoint = tp, .before = 1)
    
  }))
}))

# ------------------------------------------------------------------------------

nrow(prop_table)

prop_table %>%
  group_by(Subscale, Timepoint, Condition) %>%
  summarise(total = sum(Proportion), .groups = "drop") %>%
  filter(abs(total - 1) > 1e-8)

# ------------------------------------------------------------------------------

# Long format: one row per Subscale x Timepoint x Condition x Category
print(prop_table, n = Inf)
write_csv(prop_table, "dass_category_proportions.csv")

# Report format: conditions side by side, cells as "n (%)"
prop_wide <- prop_table %>%
  mutate(Result = sprintf("%d (%.1f%%)", n, 100 * Proportion)) %>%
  select(Subscale, Timepoint, Category, Condition, Result) %>%
  pivot_wider(names_from = Condition, values_from = Result)

print(prop_wide, n = Inf)
write_csv(prop_wide, "dass_category_proportions_wide.csv")
