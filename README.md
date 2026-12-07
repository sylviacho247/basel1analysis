# Talk the talk: Do language skills, experiences, or attitudes predict heritage language use in multilingual caregivers?

Data and analysis code for the paper.

## Files

| File | Content |
|---|---|
| `basel1_analysis.R` | The complete analysis: sample selection, factor analysis of the LEAP-Q, principal component analysis of the EOQ and Custom Lab questionnaires, and the beta-binomial logistic models |
| `basel1_data.csv` | The data: one row per caregiver and recording (108 rows, 80 columns) |
| `basel1_data_dictionary.csv` | What each column of the data file is |
| `tables/` | The eleven tables that the script writes, so that they can be read without running it |
| `Supplementary_Materials.pdf` | Supplementary Materials: full model results (Tables S1-S12) |

## Running the analysis

The script needs R 4.1 or later and five packages:

```r
install.packages(c("dplyr", "tidyr", "lavaan", "psych", "glmmTMB"))
```

Set the working directory to the folder that holds these files and run

```r
source("basel1_analysis.R")
```

It takes about a minute and writes its results as csv files to `tables/`. It draws no figures.

The results in the paper were obtained with R 4.4.3, lavaan 0.6-19 and psych 2.6.5. Other versions can give slightly different last digits; on a second computer (Linux, R 4.3.3 and older versions of the packages) no number in the tables differed by more than 0.00001.

While it runs, psych prints `Number of categories should be increased in order to count frequencies` several times, and R warns a few times that `the standard deviation is zero`. Both are expected. The first is about an optional frequency table of `alpha()`. The second comes from the parallel analysis, which draws a resampled data set again when one of its questions has no variation.

## What the script does

1. Sample. 59 of the 106 caregivers (39 families) are analysed. `tables/exclusions.csv` gives the number left after each exclusion step.
2. Scores.
   - LEAP-Q: confirmatory factor models with one to four factors of the nine questions about English (lavaan), and five scores: one for each of the four factors, and a total.
   - EOQ and Custom Lab: a parallel analysis and a principal component analysis of the 58 questions, with six varimax-rotated components (psych). These are estimated on the 77 caregivers who are not native speakers of English and filled in an EOQ, whether or not their recording is analysed. Eight scores: the EOQ total, the Custom Lab total and the six components.
3. Models. For each of the 13 scores, a beta-binomial logistic mixed model of the annotated clips (glmmTMB),

   ```
   cbind(L1 clips, English clips) ~ register * score + infant age + (1 | caregiver)
   ```

   fitted to all caregivers and within each group (caregivers who share an L1 with their partner, and caregivers who do not), and a model with the group (`register * score * group`). Every caregiver has one recording, so `(1 | caregiver)` is the `(1 | Child:Caregiver)` of the Supplementary Materials.

The parallel analysis uses a fixed seed and one core, so that its simulated eigenvalues are the same on every computer.

## Tables

| File in `tables/` | Content | Supplementary Materials |
|---|---|---|
| `exclusions.csv` | Caregivers and families left after each exclusion step | |
| `leapq_cfa_fit.csv` | Fit of the one- to four-factor models of the LEAP-Q | |
| `leapq_cfa_3_vs_4_factors.csv` | Chi-square difference test of the three- and four-factor models | |
| `leapq_cfa_estimates.csv` | Standardized loadings and factor correlations of the four-factor model | |
| `pca_eigenvalues.csv` | Eigenvalues of the 58 questions, with the mean and the 95th percentile of the eigenvalues of 1000 simulated data sets | |
| `pca_loadings.csv` | Rotated loadings and communalities | |
| `pca_variance.csv` | Proportion of variance of each component | |
| `reliability.csv` | Cronbach's alpha of each score | |
| `logistic_odds_ratios.csv` | Odds ratio per SD of each score in ADS and in IDS, and their ratio, for all caregivers and within each group; q = FDR | Tables S1, S3 (LEAP-Q); S7, S9 (EOQ + Custom Lab) |
| `logistic_group_effects.csv` | Score x Group in each register (q = FDR), and the difference between the groups at the mean score | Tables S5 (LEAP-Q), S11 (EOQ + Custom Lab) |
| `logistic_full_models.csv` | Every coefficient of every model | Tables S2, S4, S6 (LEAP-Q); S8, S10, S12 (EOQ + Custom Lab) |

In the full-output tables of the Supplementary Materials, Rows is two per caregiver (one per register).

### Names of the scores

| In the tables | In the paper |
|---|---|
| `EN_total` | English total (9 questions) (higher = less English-like profile) |
| `EN_acquisition` | Factor 1 - English age of acquisition (higher = acquired later) |
| `EN_fluency` | Factor 2 - English age of fluency (higher = fluent later) |
| `EN_proficiency` | Factor 3 - English proficiency (higher = less proficient) |
| `EN_accent` | Factor 4 - English accent (higher = stronger accent) |
| `EOQ_total` | EOQ total (31 questions) (higher = more oriented to the heritage language & group) |
| `CustomLab_total` | Custom Lab total (27 questions) (higher = more oriented to the heritage language) |
| `PC1` | Commitment to the heritage language (higher = heritage language more important for self & child) |
| `PC2` | Heritage-language orientation (higher = speaks, reads, writes & prefers the heritage language more) |
| `PC3` | Discrimination (higher = less discrimination experienced) |
| `PC4` | Importance of language to identity and public life (higher = both languages matter more; wants heritage language present in community, Canada, schools; English is important in identity and public life) |
| `PC5` | 'One language harms the other' (higher = stronger belief that one language harms the other) |
| `PC6` | Childhood heritage-group network (higher = more heritage-group schoolmates, friends, neighbors) |

### Names of the model terms

| In `logistic_full_models.csv` | In the Supplementary Materials |
|---|---|
| `(Intercept)` | Intercept |
| `registerIDS` | Register (IDS - ADS) |
| `score` | Score (ADS slope); in the models with the group: Score (ADS slope, share an L1) |
| `age` | Child age (per month, centered) |
| `registerIDS:score` | Register x score |
| `L1_groupDo not share an L1` | Group (do not share - share) |
| `registerIDS:L1_groupDo not share an L1` | Register x Group |
| `score:L1_groupDo not share an L1` | Score x Group (difference in the ADS slope) |
| `registerIDS:score:L1_groupDo not share an L1` | Register x score x Group |
