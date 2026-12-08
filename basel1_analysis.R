# BaSeL-1: caregivers' use of the L1 and English in adult-directed (ADS) and infant-directed speech (IDS)
#
# beta-binomial logistic models of the annotated clips (L1 vs English)
#
# input:  basel1_data_long.csv, the long data: one row per clip (see basel1_data_long_dictionary.csv)
# output: csv tables in the folder tables/
# run from the folder that holds basel1_data_long.csv

library(dplyr)
library(glmmTMB)

# long data: one row per clip, with L1 = 1 for a clip in the L1 and 0 for a clip in English
long <- read.csv("basel1_data_long.csv")
long$register <- factor(long$register, levels = c("ADS", "IDS"))
long$L1_group <- factor(long$L1_group, levels = c("Share an L1", "Do not share an L1"))

# the scores of the caregivers, in SD units (what a higher score means: basel1_data_long_dictionary.csv)
scores <- list(
  "LEAP-Q" = c("EN_total", "EN_acquisition", "EN_fluency", "EN_proficiency", "EN_accent"),
  "EOQ + Custom Lab" = c("EOQ_total", "CustomLab_total", paste0("PC", 1:6))
)

# beta-binomial logistic models of the clips ----

# the clips of a caregiver in a register differ in nothing but their language, and the beta-binomial
# takes them as two counts, the number of L1 clips and the number of English clips:
# count_clips() counts them (one row per caregiver and register)
count_clips <- function(data) {
  data |>
    group_by(across(-L1)) |>
    summarise(n_L1 = sum(L1), n_EN = sum(L1 == 0), .groups = "drop")
}

# L1 clips vs English clips, with a random intercept per infant and caregiver
# (every caregiver was recorded with one infant, so this is one intercept per caregiver)
f_score <- cbind(n_L1, n_EN) ~ register * score + age + (1 | infant:caregiver)
f_group <- cbind(n_L1, n_EN) ~ register * score * L1_group + age + (1 | infant:caregiver)

# each model is fitted with ADS and then with IDS as the reference register,
# which gives the effect of the score in each register
fit <- function(v, formula, data) {
  data <- data[!is.na(data[[v]]), ]
  data$score <- data[[v]]
  data <- count_clips(data)
  bind_rows(lapply(c(ADS = "ADS", IDS = "IDS"), function(ref) {
    data$register <- relevel(data$register, ref)
    m <- glmmTMB(formula, data = data, family = betabinomial)
    b <- coef(summary(m))$cond
    data.frame(
      term = rownames(b), estimate = b[, 1], se = b[, 2], z = b[, 3], p = b[, 4],
      sd_caregiver = sqrt(VarCorr(m)$cond[["infant:caregiver"]][1]),
      dispersion = sigma(m),
      caregivers = n_distinct(data$caregiver),
      clips = sum(data$n_L1 + data$n_EN),
      row.names = NULL
    )
  }), .id = "reference")
}

# every score: all caregivers, each group of couples, and the model with the group
models <- bind_rows(lapply(unlist(scores, use.names = FALSE), function(v) {
  bind_rows(
    "All caregivers" = fit(v, f_score, long),
    "Share an L1" = fit(v, f_score, filter(long, L1_group == "Share an L1")),
    "Do not share an L1" = fit(v, f_score, filter(long, L1_group == "Do not share an L1")),
    "Group difference" = fit(v, f_group, long),
    .id = "model"
  ) |>
    mutate(score = v, .before = 1)
})) |>
  mutate(
    questionnaire = ifelse(score %in% scores[["LEAP-Q"]], "LEAP-Q", "EOQ + Custom Lab"),
    OR = exp(estimate),
    OR_low = exp(estimate - 1.96 * se),
    OR_high = exp(estimate + 1.96 * se)
  )

# odds ratio per SD of the score in ADS and in IDS, and their ratio (Register x Score)
# q: false discovery rate over the scores of a questionnaire, within group and register
odds_ratios <- models |>
  filter(model != "Group difference", term == "score" | (term == "registerIDS:score" & reference == "ADS")) |>
  mutate(register = ifelse(term == "score", reference, "IDS vs ADS")) |>
  group_by(questionnaire, model, register) |>
  mutate(q = p.adjust(p, "BH")) |>
  ungroup() |>
  arrange(match(score, unlist(scores)), match(model, unique(model)), register) |>
  select(questionnaire, score, group = model, register, estimate, se, OR, OR_low, OR_high, p, q, caregivers)

# Score x Group in each register (q over the tests of a questionnaire), and the group term:
# the difference between the groups at the mean score
group_effects <- models |>
  filter(model == "Group difference", grepl("^(score:)?L1_group", term)) |>
  mutate(effect = ifelse(grepl("^score", term), "Score x Group", "Group"), register = reference) |>
  group_by(questionnaire, effect) |>
  mutate(q = ifelse(effect == "Score x Group", p.adjust(p, "BH"), NA)) |>
  ungroup() |>
  select(questionnaire, score, effect, register, estimate, se, OR, OR_low, OR_high, p, q)

# every coefficient of every model (ADS as the reference register)
full_models <- models |>
  filter(reference == "ADS") |>
  select(questionnaire, score, model, term, estimate, se, z, p, sd_caregiver, dispersion, caregivers, clips)

# tables ----

tables <- list(
  logistic_odds_ratios = odds_ratios,
  logistic_group_effects = group_effects,
  logistic_full_models = full_models
)
dir.create("tables", showWarnings = FALSE)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path("tables", paste0(name, ".csv")), row.names = FALSE)
}
