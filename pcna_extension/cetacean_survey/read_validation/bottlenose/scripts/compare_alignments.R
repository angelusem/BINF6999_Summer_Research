library(tidyverse)

# Load alignment metrics
df <- read_tsv(
  "results/Ex1Ex6B_alignments.tsv",
  show_col_types = FALSE
)

# Simplify reference names
df <- df %>%
  mutate(
    Reference = str_remove(
      Reference, "BottlenoseDolphin_"
    )
  )

# Retain best-scoring reported alignment per read per copy
best <- df %>%
  group_by(ReadID, Reference) %>%
  slice_max(Score, n = 1, with_ties = FALSE) %>%
  ungroup()

# Compare both retrocopies for each read
comparison <- best %>%
  select(ReadID, Reference, Score, Identity,
         Coverage, MAPQ, Type) %>%
  pivot_wider(
    names_from = Reference,
    values_from = c(
      Score, Identity, Coverage, MAPQ, Type
    )
  ) %>%
  mutate(
    Score_difference = Score_RG1 - Score_RG2,
    Identity_difference = Identity_RG1 - Identity_RG2
  )

# Save comparison table
write_csv(
  comparison,
  "results/Ex1Ex6B_read_comparison.csv"
)

# Preliminary score-based comparison
comparison %>%
  mutate(
    Favoured = case_when(
      is.na(Score_difference) ~ "Alternative not reported",
      Score_difference > 0 ~ "RG1",
      Score_difference < 0 ~ "RG2",
      TRUE ~ "Equal"
    )
  ) %>%
  count(Favoured) %>%
  print()
