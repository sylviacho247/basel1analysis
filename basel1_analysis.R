# BaSeL-1: caregivers' use of the L1 and English in adult-directed (ADS) and infant-directed speech (IDS)
#
#   1. sample selection
#   2. factor analysis of the LEAP-Q; principal component analysis of the EOQ and Custom Lab questionnaires
#   3. beta-binomial logistic models of the annotated clips (L1 vs English)
#
# input:  basel1_data.csv, one row per caregiver and recording (see basel1_data_dictionary.csv)
#         parts 1 and 2 run from it, and make the long data
# long data: basel1_data_long.csv, one row per clip (see basel1_data_long_dictionary.csv)
#         part 3, the models, runs from it
# output: csv tables in the folder tables/
# run from the folder that holds basel1_data.csv

library(dplyr)
library(tidyr)
library(lavaan)
library(psych)
library(glmmTMB)

d <- read.csv("basel1_data.csv", na.strings = c("", "NA"))

leapq <- c("AgeAcq", "AgeRead", "AgeFluent", "AgeFluRead", "SpeakProf", "ListenProf", "ReadProf", "SelfAccent", "OtherAccent")
ages <- leapq[1:4]
prof <- leapq[5:7]
accent <- leapq[8:9]
eoq <- names(select(d, friendID:eth.discrim))        # 31 EOQ questions
lab <- names(select(d, self.speak:comm.multi.rep))   # 27 Custom Lab questions

# questionnaire answers ----

# every EOQ and Custom Lab question is oriented so that a higher answer means more heritage language
# EOQ: the language-choice questions run from the heritage language (1) to English (5)
eoq_rev <- c("speak.pref", "read.pref", "radio.pref", "fam.choice", "frd.choice", "personal.choice", "angry.choice")
d[eoq_rev] <- 6 - d[eoq_rev]

# Custom Lab: each question on 0-1; the questions about English and the two statements that
# the heritage language harms English are reversed
lab_rev <- c("self.fluent.eng", "self.peers.eng", "self.neg.eng", "self.imp.eng", "child.neg.lang",
             "comm.good.eng", "comm.canada.eng", "comm.vis.eng")
range01 <- function(x) (x - min(x, na.rm = TRUE)) / diff(range(x, na.rm = TRUE))
d[lab] <- lapply(d[lab], range01)
d[lab_rev] <- 1 - d[lab_rev]

# totals: mean of the answered questions, each on 0-1
d$EOQ_total <- 30 * rowMeans(sapply(d[eoq], range01), na.rm = TRUE)
d$CustomLab_total <- 10 * rowMeans(d[lab], na.rm = TRUE)

# LEAP-Q (answers about English): an age of -1 means not applicable
d[ages][d[ages] < 0] <- NA

# 1. sample ----

steps <- list(
  "All caregivers" = TRUE,
  "Family GSZ removed" = d$family != "GSZ",
  "Has an annotated recording" = !is.na(d$annotated_minutes),
  "One recording per caregiver (first twin only)" = !duplicated(d$caregiver),
  "Has a LEAP-Q and an EOQ" = d$has_LEAPQ & d$has_EOQ,
  "Not a native English speaker" = d$native_english == "No",
  "Has adult-directed speech" = d$n_L1_ADS + d$n_EN_ADS > 0,
  "Has infant-directed speech" = d$n_L1_IDS + d$n_EN_IDS > 0
)

keep <- rep(TRUE, nrow(d))
exclusions <- NULL
for (step in names(steps)) {
  keep <- keep & steps[[step]] %in% TRUE
  exclusions <- rbind(exclusions, data.frame(
    step = step,
    caregivers = n_distinct(d$caregiver[keep]),
    families = n_distinct(d$family[keep])
  ))
}

# the structure of the EOQ and Custom Lab questions is estimated on every non-native caregiver
# with an EOQ, whether or not their recording is in the analysis
pca_sample <- !duplicated(d$caregiver) & d$family != "GSZ" & d$has_EOQ & d$native_english == "No"

# 2a. LEAP-Q: confirmatory factor analysis of the nine English questions ----

# the two accent questions are nearly the same question; their residual variances are set equal
accent_equal <- "SelfAccent ~~ e*SelfAccent \n OtherAccent ~~ e*OtherAccent"
cfa_models <- c(
  "1 factor" = "G =~ AgeAcq + AgeRead + AgeFluent + AgeFluRead + SpeakProf + ListenProf + ReadProf + SelfAccent + OtherAccent",
  "2 factors" = "Ages =~ AgeAcq + AgeRead + AgeFluent + AgeFluRead
                 Spoken =~ SpeakProf + ListenProf + ReadProf + SelfAccent + OtherAccent",
  "3 factors" = paste("Ages =~ AgeAcq + AgeRead + AgeFluent + AgeFluRead
                 Proficiency =~ SpeakProf + ListenProf + ReadProf
                 Accent =~ SelfAccent + OtherAccent", accent_equal, sep = "\n"),
  "4 factors" = paste("Acquisition =~ AgeAcq + AgeRead
                 Fluency =~ AgeFluent + AgeFluRead
                 Proficiency =~ SpeakProf + ListenProf + ReadProf
                 Accent =~ SelfAccent + OtherAccent", accent_equal, sep = "\n")
)
cfas <- lapply(cfa_models, function(m) {
  cfa(m, data = d[keep, leapq], std.lv = TRUE, estimator = "MLR", missing = "fiml")
})

fit_indices <- c("chisq.scaled", "df", "pvalue.scaled", "cfi.robust", "tli.robust", "rmsea.robust",
                 "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr", "bic")
cfa_fit <- data.frame(model = names(cfas), t(sapply(cfas, fitMeasures, fit_indices)), row.names = NULL)

cfa_3_vs_4 <- lavTestLRT(cfas[["3 factors"]], cfas[["4 factors"]], model.names = c("3 factors", "4 factors"))
cfa_3_vs_4 <- data.frame(model = rownames(cfa_3_vs_4), cfa_3_vs_4, row.names = NULL, check.names = FALSE)

# standardized loadings and factor correlations of the four-factor model
cfa_estimates <- standardizedSolution(cfas[["4 factors"]]) |>
  filter(op == "=~" | (op == "~~" & lhs != rhs)) |>
  select(lhs, op, rhs, est.std, se, ci.lower, ci.upper, pvalue)

# one score per factor: the mean of its questions (proficiency may miss one of the three)
d$EN_acquisition <- rowMeans(d[c("AgeAcq", "AgeRead")])
d$EN_fluency <- rowMeans(d[c("AgeFluent", "AgeFluRead")])
d$EN_proficiency <- ifelse(rowSums(is.na(d[prof])) > 1, NA, rowMeans(d[prof], na.rm = TRUE))
d$EN_accent <- rowMeans(d[accent])

# total: the nine questions on 0-1 over the range in the sample, ages and accent reversed
# (earlier and less accent = higher), mean x 10, for caregivers with at least 7 answers
lo <- sapply(d[keep, leapq], min, na.rm = TRUE)
hi <- sapply(d[keep, leapq], max, na.rm = TRUE)
leapq01 <- as.data.frame(scale(d[leapq], center = lo, scale = hi - lo))
leapq01[c(ages, accent)] <- 1 - leapq01[c(ages, accent)]
d$EN_total <- ifelse(rowSums(!is.na(leapq01)) < 7, NA, 10 * rowMeans(leapq01, na.rm = TRUE))

# in the models a higher score means a less English-like profile on all five English scores
d$EN_proficiency <- 10 - d$EN_proficiency
d$EN_total <- 10 - d$EN_total

# 2b. EOQ and Custom Lab: principal component analysis of the 58 questions ----

X <- d[pca_sample, c(eoq, lab)]

# parallel analysis: a component is kept when its eigenvalue is above the 95th percentile of the
# eigenvalues of 1000 simulated random data sets
# (on one core, so that the simulated eigenvalues are the same on every computer)
options(mc.cores = 1)
set.seed(2)
pa <- fa.parallel(X, fa = "pc", n.iter = 1000, quant = .95, use = "pairwise", plot = FALSE)
simulated <- pa$values[, ncol(X) + seq_along(X)]   # after the columns of the resampled data
eigenvalues <- data.frame(
  component = seq_along(X),
  eigenvalue = pa$pc.values,
  random_mean = pa$pc.sim,
  random_95th_percentile = apply(simulated, 2, quantile, .95)
)

# six components, varimax rotation; a missing answer is set to the median of the question
X_filled <- X
for (q in names(X)) X_filled[[q]][is.na(X[[q]])] <- median(X[[q]], na.rm = TRUE)
pca <- principal(X_filled, nfactors = 6, rotate = "varimax")

# each component is turned so that its defining questions (|loading| >= .40) load positively;
# the discrimination component (PC3) is then reversed, so that higher = less discrimination
# PC1 commitment to the heritage language, PC2 heritage-language orientation, PC3 discrimination,
# PC4 language in identity and public life, PC5 'one language harms the other', PC6 childhood network
L <- unclass(pca$loadings)
turn <- sign(colSums(L * (abs(L) >= .40)))
turn[3] <- -turn[3]
L <- sweep(L, 2, turn, "*")
pcs <- paste0("PC", 1:6)
colnames(L) <- pcs
d[pca_sample, pcs] <- sweep(pca$scores, 2, turn, "*")

loadings <- data.frame(question = rownames(L), L, communality = rowSums(L^2), row.names = NULL)
variance <- data.frame(component = pcs, proportion = unname(pca$Vaccounted["Proportion Var", ]))

# reliability ----

# Cronbach's alpha over the caregivers who answered every question of the score
# (r: correlation between the two questions of a two-question score)
cronbach <- function(items) {
  items <- na.omit(items)
  data.frame(
    questions = ncol(items),
    caregivers = nrow(items),
    alpha = psych::alpha(items, warnings = FALSE)$total$raw_alpha,
    r = if (ncol(items) == 2) cor(items[[1]], items[[2]]) else NA
  )
}

# a component is measured by the questions that load most on it (at least .40), oriented by their loading
top <- apply(abs(L), 1, which.max)
component_items <- lapply(setNames(1:6, pcs), function(j) {
  q <- rownames(L)[top == j & abs(L[, j]) >= .40]
  sweep(X[q], 2, sign(L[q, j]), "*")
})

reliability <- bind_rows(lapply(c(
  list(
    EN_acquisition = d[keep, c("AgeAcq", "AgeRead")],
    EN_fluency = d[keep, c("AgeFluent", "AgeFluRead")],
    EN_proficiency = d[keep, prof],
    EN_accent = d[keep, accent],
    EN_total = leapq01[keep, ],
    EOQ_total = X[eoq],
    CustomLab_total = X[lab]
  ),
  component_items
), cronbach), .id = "score")

# long data ----

scores <- list(
  "LEAP-Q" = c("EN_total", "EN_acquisition", "EN_fluency", "EN_proficiency", "EN_accent"),
  "EOQ + Custom Lab" = c("EOQ_total", "CustomLab_total", pcs)
)

# analysis sample: scores in SD units, infant age centred at the mean over infants
s <- d[keep, ]
s[unlist(scores)] <- lapply(s[unlist(scores)], function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))
s$age <- s$infant_age_months - mean(s$infant_age_months[!duplicated(s$infant)])

# one row per clip, with L1 = 1 for a clip in the L1 and 0 for a clip in English
s |>
  pivot_longer(n_L1_ADS:n_EN_IDS, names_to = c("language", "register"), names_pattern = "n_(.*)_(.*)",
               values_to = "clips") |>
  uncount(clips) |>
  mutate(L1 = as.integer(language == "L1")) |>
  select(family, caregiver, infant, L1_group, register, L1, age, all_of(unlist(scores, use.names = FALSE))) |>
  write.csv("basel1_data_long.csv", row.names = FALSE)

# 3. beta-binomial logistic models of the clips ----

# the models are run from the long data
long <- read.csv("basel1_data_long.csv")
long$register <- factor(long$register, levels = c("ADS", "IDS"))
long$L1_group <- factor(long$L1_group, levels = c("Share an L1", "Do not share an L1"))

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
  exclusions = exclusions,
  leapq_cfa_fit = cfa_fit,
  leapq_cfa_3_vs_4_factors = cfa_3_vs_4,
  leapq_cfa_estimates = cfa_estimates,
  pca_eigenvalues = eigenvalues,
  pca_loadings = loadings,
  pca_variance = variance,
  reliability = reliability,
  logistic_odds_ratios = odds_ratios,
  logistic_group_effects = group_effects,
  logistic_full_models = full_models
)
dir.create("tables", showWarnings = FALSE)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path("tables", paste0(name, ".csv")), row.names = FALSE)
}
