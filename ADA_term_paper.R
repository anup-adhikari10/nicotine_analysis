# ============================================================
# NSDUH 2024 – COPD & Nicotine Use Project
# Complete R code for Midterm + Final Term Paper
# Author: Anup Adhikari
# ============================================================

install.packages(c("tidyverse", "gtsummary", "broom", "epitools", "table1", "pROC"))

library(tidyverse)
library(broom)
library(gtsummary)
library(epitools)
library(pROC)

load("~/Desktop/ADA/NSDUH_2024.RData")

ls()

if (exists("PUF2024")) {
  dat <- PUF2024
} else if (exists("nsduh")) {
  dat <- nsduh
} else if (exists("NSDUH2024")) {
  dat <- NSDUH2024
} else {
  objs <- ls()
  sizes <- sapply(objs, function(x) {
    obj <- get(x)
    if (is.data.frame(obj)) nrow(obj) else 0
  })
  dat <- get(names(which.max(sizes)))
}

cat("Data loaded. Dimensions:", dim(dat), "\n")
cat("First few column names:\n")
print(head(names(dat), 20))

vars_needed <- c(
  "COPDEVER2",
  "CIGMON",
  "NICVAPMON",
  "CATAG6",
  "IRSEX",
  "NEWRACE2",
  "POVERTY3"
)

missing_vars <- setdiff(vars_needed, names(dat))
if (length(missing_vars) > 0) {
  stop("These variables are missing: ", paste(missing_vars, collapse = ", "))
}

df <- dat %>%
  select(all_of(vars_needed)) %>%
  mutate(
    copd = case_when(
      COPDEVER2 == 1 ~ 1L,
      COPDEVER2 == 2 ~ 0L,
      TRUE ~ NA_integer_
    ),
    cig = case_when(
      CIGMON == 1 ~ 1L,
      CIGMON == 0 ~ 0L,
      TRUE ~ NA_integer_
    ),
    vape = case_when(
      NICVAPMON == 1 ~ 1L,
      NICVAPMON == 0 ~ 0L,
      TRUE ~ NA_integer_
    ),
    age = factor(CATAG6,
                 levels = 1:6,
                 labels = c("12-17", "18-25", "26-34", "35-49", "50-64", "65+")),
    sex = factor(IRSEX,
                 levels = 1:2,
                 labels = c("Male", "Female")),
    race = case_when(
      NEWRACE2 == 1 ~ "Non-Hispanic White",
      NEWRACE2 == 2 ~ "Non-Hispanic Black",
      NEWRACE2 == 7 ~ "Hispanic",
      NEWRACE2 == 4 ~ "Non-Hispanic Asian",
      NEWRACE2 %in% c(3, 5, 6) ~ "Other non-Hispanic",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Non-Hispanic White", "Non-Hispanic Black",
                            "Hispanic", "Non-Hispanic Asian", "Other non-Hispanic")),
    poverty = factor(POVERTY3,
                     levels = 1:3,
                     labels = c("Below poverty line",
                                "Up to 2× poverty line",
                                "More than 2× poverty line"))
  )

df <- df %>%
  mutate(
    nicotine = case_when(
      is.na(cig) | is.na(vape) ~ NA_character_,
      cig == 0 & vape == 0 ~ "None",
      cig == 1 & vape == 0 ~ "Cigarettes only",
      cig == 0 & vape == 1 ~ "E-cigarettes only",
      cig == 1 & vape == 1 ~ "Both"
    ) %>% factor(levels = c("None", "Cigarettes only", "E-cigarettes only", "Both"))
  )

analytic <- df %>%
  filter(age != "12-17") %>%
  filter(!is.na(copd), !is.na(nicotine),
         !is.na(age), !is.na(sex),
         !is.na(race), !is.na(poverty)) %>%
  mutate(
    age = factor(age, levels = c("18-25", "26-34", "35-49", "50-64", "65+")),
    nicotine = relevel(nicotine, ref = "None"),
    age      = relevel(age, ref = "18-25"),
    sex      = relevel(sex, ref = "Male"),
    race     = relevel(race, ref = "Non-Hispanic White"),
    poverty  = relevel(poverty, ref = "More than 2× poverty line")
  )

cat("Analytic n =", nrow(analytic), "\n")
cat("COPD cases =", sum(analytic$copd), 
    sprintf("(%.1f%%)\n", 100*mean(analytic$copd)))

table(analytic$nicotine)
table(analytic$copd)
nrow(analytic)

make_row_pct <- function(data, var) {
  tab <- table(data[[var]], data$copd)
  pct <- prop.table(tab, 1) * 100
  data.frame(
    Category = rownames(tab),
    Yes = sprintf("%d (%.1f%%)", tab[, "1"], pct[, "1"]),
    No  = sprintf("%d (%.1f%%)", tab[, "0"], pct[, "0"]),
    Total = rowSums(tab),
    row.names = NULL
  )
}

cat("\n===== TABLE 1 =====\n")
cat("\nNicotine use:\n"); print(make_row_pct(analytic, "nicotine"))
cat("\nAge:\n");         print(make_row_pct(analytic, "age"))
cat("\nSex:\n");         print(make_row_pct(analytic, "sex"))
cat("\nRace:\n");        print(make_row_pct(analytic, "race"))
cat("\nPoverty:\n");     print(make_row_pct(analytic, "poverty"))

vars_for_test <- c("nicotine", "age", "sex", "race", "poverty")

for (v in vars_for_test) {
  cat("\n\n==========", toupper(v), "==========\n")
  tbl <- table(analytic[[v]], analytic$copd)
  print(tbl)
  cat("\nChi-square test:\n")
  print(chisq.test(tbl))
  cat("\nCrude Odds Ratios (ref = first level):\n")
  print(oddsratio(tbl, method = "wald")$measure)
}

# 6. 80/20 Train-Test Split + Logistic Regression

set.seed(123)

n <- nrow(analytic)
train_idx <- sample(1:n, size = floor(0.80 * n))
train <- analytic[train_idx, ]
test  <- analytic[-train_idx, ]

cat("\nTraining set size:", nrow(train), "\n")
cat("Testing set size: ", nrow(test), "\n")
cat("COPD rate in train:", round(mean(train$copd)*100, 1), "%\n")
cat("COPD rate in test: ", round(mean(test$copd)*100, 1), "%\n")

model <- glm(copd ~ nicotine + age + sex + race + poverty,
             data = train,
             family = binomial)

summary(model)

or_table <- tidy(model, conf.int = TRUE, exponentiate = TRUE) %>%
  mutate(
    across(c(estimate, conf.low, conf.high), ~ round(., 2)),
    p.value = signif(p.value, 3)
  ) %>%
  select(term, estimate, conf.low, conf.high, p.value) %>%
  rename(
    Variable     = term,
    `Adj. OR`    = estimate,
    `95% CI Lo`  = conf.low,
    `95% CI Hi`  = conf.high,
    `p-value`    = p.value
  )

cat("\n\n===== ADJUSTED ODDS RATIOS (Training Set) =====\n")
print(or_table, n = 40)

write.csv(or_table, "~/Desktop/ADA/logistic_results.csv", row.names = FALSE)
cat("\nResults saved to Desktop/ADA/logistic_results.csv\n")

test$pred_prob <- predict(model, newdata = test, type = "response")
test$pred_class <- ifelse(test$pred_prob >= 0.5, 1, 0)

cat("\n===== Confusion Matrix (Test Set) =====\n")
print(table(Predicted = test$pred_class, Actual = test$copd))

accuracy <- mean(test$pred_class == test$copd)
cat("\nAccuracy on test set:", round(accuracy * 100, 1), "%\n")

cm <- table(Predicted = test$pred_class, Actual = test$copd)
if (all(c("0","1") %in% rownames(cm)) && all(c("0","1") %in% colnames(cm))) {
  sens <- cm["1","1"] / sum(cm[,"1"])
  spec <- cm["0","0"] / sum(cm[,"0"])
  cat("Sensitivity:", round(sens, 3), "\n")
  cat("Specificity:", round(spec, 3), "\n")
}

roc_obj <- roc(test$copd, test$pred_prob, quiet = TRUE)
cat("AUC on test set:", round(auc(roc_obj), 3), "\n")

plot(roc_obj, main = "ROC Curve – Test Set", col = "#C0392B", lwd = 2)
abline(a = 0, b = 1, lty = 2, col = "gray")

model_int <- glm(copd ~ nicotine * sex + age + race + poverty,
                 data = train,
                 family = binomial)

anova(model, model_int, test = "LRT")

analytic_final <- analytic %>%
  select(copd, nicotine, age, sex, race, poverty)




# Cleaner ROC plot (conventional orientation)
roc_obj <- roc(test$copd, test$pred_prob, quiet = TRUE)

png("~/Desktop/ADA/fig3_roc_test.png", width = 700, height = 550, res = 130)
plot(roc_obj,
     main = "Figure 3. ROC Curve – Test Set Performance",
     col  = "#C0392B",
     lwd  = 3,
     print.auc = TRUE,
     print.auc.x = 0.6,
     print.auc.y = 0.3,
     legacy.axes = TRUE,   # shows 1-Specificity on x-axis
     xlab = "1 - Specificity (False Positive Rate)",
     ylab = "Sensitivity (True Positive Rate)")
abline(a = 0, b = 1, lty = 2, col = "gray50")
dev.off()

cat("AUC =", round(auc(roc_obj), 3), "\n")











save(analytic_final, file = "~/Desktop/ADA/NSDUH_2024_analytic.RData")
write.csv(analytic_final, "~/Desktop/ADA/NSDUH_2024_analytic.csv", row.names = FALSE)

cat("\nDone! Analytic dataset saved.\n")

pct <- c(2.0, 7.1, 1.7, 4.1)
names(pct) <- c("None", "Cigarettes\nonly", "E-cigarettes\nonly", "Both")
barplot(pct, col=c("#4E79A7","#E15759","#76B7B2","#F28E2B"),
        ylim=c(0,9), ylab="COPD Prevalence (%)",
        main="Figure 1. Prevalence of Self-Reported COPD\nby Past-30-Day Nicotine Use")

pct2 <- c(0.5, 1.0, 2.2, 5.2, 8.4)
names(pct2) <- c("18-25","26-34","35-49","50-64","65+")
barplot(pct2, col=c("#DEEBF7","#9ECAE1","#6BAED6","#3182BD","#08519C"),
        ylim=c(0,10), ylab="COPD Prevalence (%)", xlab="Age Group")