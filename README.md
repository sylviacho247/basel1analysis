# Talk the talk: Do language skills, experiences, or attitudes predict heritage language use in multilingual caregivers?

Supplemental materials, data, and analysis code for the paper.

## Files

| File | Content |
|---|---|
| `basel1_analysis.R` | The analysis: the beta-binomial logistic models of the clips |
| `basel1_data_long.csv` | The data in long format: one row per clip (25,365 rows, 20 columns) |
| `basel1_data_long_dictionary.csv` | What each column of the data file is |
| `tables/` | The three tables that the script writes, so that they can be read without running it |
| `Supplementary_Materials.pdf` | Supplementary Materials: full model results (Tables S1-S12) |

## Running the analysis

The script needs R 4.1 or later and two packages:

```r
install.packages(c("dplyr", "glmmTMB"))
```

Set the working directory to the folder that holds these files and run

```r
source("basel1_analysis.R")
```

It takes under a minute and writes its results as csv files to `tables/`. It draws no figures.

The results in the paper were obtained with R 4.4.3. Other versions can give slightly different last digits. On a second computer (Linux, R 4.5.3, glmmTMB 1.1.14), the script gave the same numbers as the Supplementary Materials, to the decimals shown there.

## The data

`basel1_data_long.csv` has one row per annotated clip: the 25,365 clips of the 59 caregivers who are analyzed (39 families).

- `register` is ADS (adult-directed speech) or IDS (infant-directed speech).
- `L1` is 1 for a clip in the L1 and 0 for a clip in English.
- Every row also has the 13 scores of the caregiver and the age of the infant, so the file has everything that the models need.

The file was made in three steps. The code of these steps and the answers to the questionnaires are not in this folder.

1. Sample. 59 of the 106 caregivers are analyzed. Caregivers and families left after each exclusion step:

   | Step | Caregivers | Families |
   |---|---|---|
   | All caregivers | 106 | 53 |
   | One family removed | 104 | 52 |
   | Has an annotated recording | 86 | 43 |
   | One recording per caregiver (first twin only) | 86 | 43 |
   | Has a LEAP-Q and an EOQ | 83 | 43 |
   | Not a native English speaker | 61 | 40 |
   | Has adult-directed speech | 59 | 39 |
   | Has infant-directed speech | 59 | 39 |

2. Scores.
   - LEAP-Q: confirmatory factor models with one to four factors of the nine questions about English (lavaan), and five scores: one for each of the four factors, and a total.
   - EOQ and Custom Lab: a parallel analysis and a principal component analysis of the 58 questions, with six varimax-rotated components (psych). These are estimated on the 77 caregivers 1. who are not native speakers of English and 2. filled in an EOQ, whether or not their recording is analyzed. Eight scores: the EOQ total, the Custom Lab total and the six components.
   - In the data, the 13 scores are in SD units: 0 is the mean of the analyzed caregivers, and 1 is one standard deviation.
3. Long format. Every annotated clip of the 59 caregivers is one row.

## What the script does

For each of the 13 scores, a beta-binomial logistic mixed model of the annotated clips (glmmTMB),

```
cbind(L1 clips, English clips) ~ register * score + infant age + (1 | infant:caregiver)
```

fitted to all caregivers and within each group (caregivers who share an L1 with their partner, and caregivers who do not), and a model with the group (`register * score * group`).

- The script reads the long data. The beta-binomial takes the clips as two counts, the number of L1 clips and the number of English clips. So before it fits a model, the script counts the clips of each caregiver in each register (`count_clips()`).
- Every caregiver was recorded with one infant, so `(1 | infant:caregiver)` is one intercept per caregiver. It is the `(1 | Child:Caregiver)` of the Supplementary Materials.

## Tables

| File in `tables/` | Content | Supplementary Materials |
|---|---|---|
| `logistic_odds_ratios.csv` | Odds ratio per SD of each score in ADS and in IDS, and their ratio, for all caregivers and within each group; q = FDR | Tables S1, S3 (LEAP-Q); S7, S9 (EOQ + Custom Lab) |
| `logistic_group_effects.csv` | Score x Group in each register (q = FDR), and the difference between the groups at the mean score | Tables S5 (LEAP-Q), S11 (EOQ + Custom Lab) |
| `logistic_full_models.csv` | Every coefficient of every model | Tables S2, S4, S6 (LEAP-Q); S8, S10, S12 (EOQ + Custom Lab) |

The full-output tables of the Supplementary Materials also give the Clip correlation. It is 1 / (1 + dispersion).

### Names of the scores

| In the data and the tables | In the paper |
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
