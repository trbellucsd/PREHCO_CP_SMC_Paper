# ============================
# Load required packages
# ============================
library(OpenMx)
library(psych)
library(devtools)
library(umx)
library(haven)
library(dplyr)
library(car)
library(lme4)
library(nlme)
library(lmerTest)
library(ggplot2)
library(tidyverse)
library(multilevelTools)
library(JWileymisc)
library(effects)
library(sjPlot)
library(sjmisc)
library(reghelper)
library(emmeans)
library(interactions)
library(expss)
library(tidyr)
library(table1)
library(forcats)
library(patchwork)
library(officer)
library(rvg)
library(emmeans)

# ============================
# Set working directory & read data
# ============================
setwd("C:/Users/trbell/Documents/Lab/Research/PREHCO")

PREHCO <- read_sav("C:/Users/trbell/Documents/Lab/Research/PREHCO/Caitlin IADL Paper/PREHCO Dataset 01212026.sav", encoding = "latin1")
names(PREHCO) <- toupper(names(PREHCO))

# ============================
# Subset samples
# ============================
PREHCO_step1 <- subset(PREHCO, CI_W3 == 0)
PREHCO_step1 <- subset(PREHCO_step1, CI_W3 == 0 & complete.cases(CHRONICPAIN, MEMORY_DECLINE_W3, MEMR_W3))

PREHCO_step1$EPISODIC_MEM_W3 <- PREHCO_step1$WLL_W3+PREHCO_step1$WLD_W3

PREHCO_step1$EPISODIC_MEM_W4 <- PREHCO_step1$WLL_W4+PREHCO_step1$WLD_W4
# ============================
# Create new variables
# ============================
PREHCO_step1 <- PREHCO_step1 %>%
  mutate(
    EPISODIC_MEM_W4_RES = EM_V4_RES,
    MEMR_W3 = MEMORY_RATE_W3,
    MEMRW_4 = MEMORY_RATE_W4,
    TIME_DIF = AGE_W4 - AGE_W3,
    MMC_DIF = MMC_W4 - MMC_W3,
    MEMR_DIF = MEMORY_RATE_W4 - MEMORY_RATE_W3,
    MEMORY_DECLINE_DIF = MEMORY_DECLINE_W4 - MEMORY_DECLINE_W3,
    TICS27_DIF = TICS27_SCORE_W4 - TICS27_SCORE_W3,
    GDS_DIF = GDS_NOMEM_W4 - GDS_NOMEM_W3,
    MEMR_CAT_W3 = ifelse(MEMORY_RATE_W3 %in% 1:3, 0,
                         ifelse(MEMORY_RATE_W3 %in% 4:5, 1, NA)),
    MEMD_CAT_W3 = ifelse(MEMORY_DECLINE_W3 %in% c(1, 2), 0,
                         ifelse(MEMORY_DECLINE_W3 == 3, 1, NA)),
    CHRONICPAIN_W3 = ifelse(
      CHRONICPAIN == 1 & PAIN_SEVERITY_W3 > 0 &
        !is.na(CHRONICPAIN) & !is.na(PAIN_SEVERITY_W3),
      1, ifelse(!is.na(CHRONICPAIN), 0, NA))
  )
PREHCO_step1$MEMORY_RATE_W3


PREHCO_step1$EPISODIC_MEM_DIFF <- PREHCO_step1$EPISODIC_MEM_W4 - PREHCO_step1$EPISODIC_MEM_W3
table(PREHCO_step1$STROKE_W3)
table(PREHCO_step1$DIAB_W3)
table(PREHCO_step1$MYOC_W3)
table(PREHCO_step1$CHF_W3)
table(PREHCO_step1$HYPTN_W3)
table(PREHCO_step1$ARTH_W3)


health_vars <- c("CHF_W4", "STROKE_W3", "DIAB_W3", "HYPTN_W3", "MYOC_W3")
PREHCO_step1 <- PREHCO_step1 %>%
  mutate(CV_TOTAL_W3 = rowSums(across(all_of(health_vars), ~if_else(. == 1, 1, missing = 0)))))

table(PREHCO_step1$STROKE_W4)
table(PREHCO_step1$DIAB_W4)
table(PREHCO_step1$MYOC_W4)
table(PREHCO_step1$CHF_W4)
table(PREHCO_step1$HYPTN_W4)
table(PREHCO_step1$ARTH_W4)


health_vars2 <- c("CHF_W4", "STROKE_W4", "DIAB_W4", "HYPTN_W4", "MYOC_W4")
# Create CV_TOTAL_W4 by summing health conditions (1 = present, 0 = not present, NA treated as 0)
PREHCO_step1 <- PREHCO_step1 %>%
  mutate(CV_TOTAL_W4 = rowSums(across(all_of(health_vars2), ~if_else(. == 1, 1, 0, missing = 0))))
table(PREHCO_step1$CV_TOTAL_W3)
table(PREHCO_step1$CV_TOTAL_W4)
# ============================
# Descriptive tables
# ============================
table1(~ AGE_W3  + MEMR_W3 + CV_TOTAL_W3 + 
         MEMORY_DECLINE_W3 +
         GDSC_W3 + MMC_W3 + 
         EPISODIC_MEM_W3 + 
         factor(GENDER) + EDUC | CHRONICPAIN_W3, 
       data = PREHCO_step1)

PREHCO_step1$MEMR_W3 <- PREHCO_step1$MEMORY_RATE_W3

PREHCO_step1$MEMR_W4 <- PREHCO_step1$MEMORY_RATE_W4

PREHCO_step1 <- subset(PREHCO_step1, CI_W3 == 0 & complete.cases(CHRONICPAIN, MEMORY_DECLINE_W3, MEMR_W3, MMC_W4,TICS27_SCORE_W4))

table1(~  AGE_W4 + MEMR_W4  +
          MEMORY_DECLINE_W4 +
          GDSC_W4 + MMC_W4 + 
          EPISODIC_MEM_W4 + factor(CHRONICPAIN_W3) + 
         factor(GENDER) + EDUC | CHRONICPAIN_W3, 
       data = PREHCO_step2)
PREHCO_step1$
# ============================
# Figures
# ============================
PREHCO_step1 <- PREHCO_step1 %>%
  mutate(
    MEMR_CAT_W3 = ifelse(MEMR_W3 %in% 1:3, 0,
                         ifelse(MEMR_W3 %in% 4:5, 1, NA)),
    MEMD_CAT_W3 = ifelse(MEMORY_DECLINE_W3 %in% c(1, 2), 0,
                         ifelse(MEMORY_DECLINE_W3 == 3, 1, NA))
  )
PREHCO_step1 <- PREHCO_step1 %>%
  filter(complete.cases(
    MEMR_W3,          # perceived memory difficulty (raw)
    MEMR_CAT_W3,      # perceived memory difficulty (binary category)
    MEMD_CAT_W3,      # perceived memory decline (binary category)
    MEMORY_DECLINE_W3,# perceived memory decline (raw)
    TICS27_SCORE_W3,  # baseline TICS-27
    TICS27_DIF,       # longitudinal TICS-27 change
    GDSC_W3,          # depressive symptoms
    CHRONICPAIN_W3    # chronic pain status
  ))
## Figure 1: Perceived Memory Difficulty & Depressive Symptoms


figure1p1.mlm <- lm(MEMR_W3 ~ AGE_W3 + factor(GENDER) + EDUC + GDSC_W3, 
                  data = PREHCO_step1, na.action = na.exclude)
summary(figure1p1.mlm)

# Extract unstandardized residuals and merge into PREHCO_step1
PREHCO_step1$MEMR_W3_RESID <- residuals(figure1p1.mlm)
PREHCO_step1$MEMR_W3_RESID<-scale(PREHCO_step1$MEMR_W3_RESID)
summary_data <- PREHCO_step1 %>%
  group_by(CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(MEMR_W3_RESID, na.rm = TRUE),
    se_score = sd(MEMR_W3_RESID, na.rm = TRUE) / sqrt(sum(!is.na(MEMR_W3_RESID))),
    .groups = "drop"
  )

Figure1p1 <- ggplot(summary_data, aes(x = factor(CHRONICPAIN_W3), y = mean_score, color = factor(CHRONICPAIN_W3))) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  labs(x = "Chronic Pain", y = "Perceived Memory Difficulty") +
  scale_color_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                     labels = c("No Chronic Pain", "Chronic Pain")) + ylim(-1,1) +
  theme_minimal() + theme(legend.position = "none")
Figure1p1




figure1p2.mlm <- lm(MEMORY_DECLINE_W3 ~ AGE_W3 + factor(GENDER) + EDUC + GDSC_W3, 
                    data = PREHCO_step1, na.action = na.exclude)


summary(figure1p2.mlm)

# Extract unstandardized residuals and merge into PREHCO_step1
PREHCO_step1$MEMD_W3_RESID <- residuals(figure1p2.mlm)
PREHCO_step1$MEMD_W3_RESID<-scale(PREHCO_step1$MEMD_W3_RESID)
summary_data <- PREHCO_step1 %>%
  group_by(CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(MEMD_W3_RESID, na.rm = TRUE),
    se_score = sd(MEMD_W3_RESID, na.rm = TRUE) / sqrt(sum(!is.na(MEMD_W3_RESID))),
    .groups = "drop"
  )
Figure1p2 <- ggplot(summary_data, aes(x = factor(CHRONICPAIN_W3), y = mean_score, color = factor(CHRONICPAIN_W3))) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  labs(x = "Chronic Pain", y = "Perceived Memory Difficulty") +
  scale_color_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                     labels = c("No Chronic Pain", "Chronic Pain")) + ylim(-1,1) + 
  theme_minimal() + theme(legend.position = "none")
Figure1p2


figure1p3.mlm <- lm(GDSC_W3 ~ AGE_W3 + factor(GENDER) + EDUC , 
                    data = PREHCO_step1, na.action = na.exclude)


summary(figure1p3.mlm)

# Extract unstandardized residuals and merge into PREHCO_step1
PREHCO_step1$GDS_W3_RESID <- residuals(figure1p3.mlm)
PREHCO_step1$GDS_W3_RESID<-scale(PREHCO_step1$GDS_W3_RESID)

summary_data <- PREHCO_step1 %>%
  group_by(CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(GDS_W3_RESID, na.rm = TRUE),
    se_score = sd(GDS_W3_RESID, na.rm = TRUE) / sqrt(sum(!is.na(GDS_W3_RESID))),
    .groups = "drop"
  )

Figure1p3 <- ggplot(summary_data, aes(x = factor(CHRONICPAIN_W3), y = mean_score, color = factor(CHRONICPAIN_W3))) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  labs(x = "Chronic Pain", y = "Depressive Symptoms") +
  scale_color_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                     labels = c("No Chronic Pain", "Chronic Pain")) + ylim(-1,1) + 
  theme_minimal() + theme(legend.position = "none")
Figure1p3
Figure1 <- Figure1p1 + Figure1p2 + Figure1p3
Figure1
ppt <- read_pptx()
ppt <- add_slide(ppt, layout = "Title and Content", master = "Office Theme")
ppt <- ph_with(ppt, dml(ggobj = Figure1), location = ph_location_fullsize())
print(ppt, target = "C:/Users/trbell/Documents/Lab/Research/PREHCO/Figure1_08282025_redone.pptx")

# ----------------------------
## Figure 2: Memory Categories and TICS27 (Cross-sectional)

summary_data <- PREHCO_step1 %>%
  group_by(MEMR_CAT_W3, CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(EPISODIC_MEM_W3, na.rm = TRUE),
    se_score = sd(EPISODIC_MEM_W3, na.rm = TRUE) / sqrt(sum(!is.na(EPISODIC_MEM_W3))),
    .groups = "drop"
  )

Figure2p1 <- ggplot(summary_data, aes(x = factor(MEMR_CAT_W3), y = mean_score, fill = factor(MEMR_CAT_W3))) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  facet_wrap(~CHRONICPAIN_W3, labeller = labeller(CHRONICPAIN_W3 = c("0" = "No Chronic Pain", "1" = "Chronic Pain"))) +
  labs(x = "Memory Ability Category", y = "Mean TICS27 Score (Wave 3)") +
  scale_fill_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                    labels = c("Low Memory", "High Memory")) +
  theme_minimal() + theme(legend.position = "none")
Figure2p1

summary_data <- PREHCO_step1 %>%
  group_by(MEMD_CAT_W3, CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(EPISODIC_MEM_W3, na.rm = TRUE),
    se_score = sd(EPISODIC_MEM_W3, na.rm = TRUE) / sqrt(sum(!is.na(EPISODIC_MEM_W3))),
    .groups = "drop"
  )

Figure2p2 <- ggplot(summary_data, aes(x = factor(MEMD_CAT_W3), y = mean_score, fill = factor(MEMD_CAT_W3))) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  facet_wrap(~CHRONICPAIN_W3, labeller = labeller(CHRONICPAIN_W3 = c("0" = "No Chronic Pain", "1" = "Chronic Pain"))) +
  labs(x = "Memory Decline Category", y = "Mean TICS27 Score (Wave 3)") +
  scale_fill_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                    labels = c("No Decline", "Decline")) +
  theme_minimal() + theme(legend.position = "none")
Figure2p2

Figure2 <- Figure2p1 + Figure2p2
Figure2

ppt <- read_pptx()
ppt <- add_slide(ppt, layout = "Title and Content", master = "Office Theme")
ppt <- ph_with(ppt, dml(ggobj = Figure2), location = ph_location_fullsize())
print(ppt, target = "C:/Users/trbell/Documents/Lab/Research/PREHCO/Figure2_08282025.pptx")

# ----------------------------

figure3.mlm <- lm(EPISODIC_MEM_W4 ~ EPISODIC_MEM_W3 + AGE_W3 + factor(GENDER) + EDUC + TIME_DIF, 
                  data = PREHCO_step1, na.action = na.exclude)
summary(figure3.mlm)

# Extract unstandardized residuals and merge into PREHCO_step1
PREHCO_step1$EPISODIC_MEM_DIFF_RESID <- residuals(figure3.mlm)

## Figure 3: Memory Ability and Change in TICS27 (Longitudinal)
summary_data <- PREHCO_step1 %>%
  group_by(MEMR_CAT_W3, CHRONICPAIN_W3) %>%
  summarise(
    mean_score = mean(EPISODIC_MEM_DIFF_RESID, na.rm = TRUE),
    se_score = sd(EPISODIC_MEM_DIFF_RESID, na.rm = TRUE) / sqrt(sum(!is.na(EPISODIC_MEM_DIFF_RESID))),
    .groups = "drop"
  )



Figure3 <- ggplot(summary_data, aes(x = factor(MEMR_CAT_W3), y = mean_score, fill = factor(MEMR_CAT_W3))) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean_score - se_score, ymax = mean_score + se_score), width = 0.2) +
  facet_wrap(~CHRONICPAIN_W3, labeller = labeller(CHRONICPAIN_W3 = c("0" = "No Chronic Pain", "1" = "Chronic Pain"))) +
  labs(x = "Memory Ability Category (Wave 3)", y = "Change in TICS27 Score (W4 - W3)") +
  scale_fill_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                    labels = c("Low Memory", "High Memory"))  +
  theme_minimal()
Figure3

Figure3 <- ggplot(PREHCO_step1, 
                  aes(x = MEMR_W3, 
                      y = EPISODIC_MEM_DIFF_RESID, 
                      color = factor(CHRONICPAIN_W3))) +  
  geom_smooth(method = "lm", se = TRUE) +   # fitted regression line with CI band
  labs(x = "Perceived Memory Difficulty (Wave 3)", 
       y = "Residualized Episodic Memory Change",
       color = "Chronic Pain") + xlim(2,5) +
  scale_color_manual(values = c("0" = "#1f77b4", "1" = "#ff7f0e"),
                     labels = c("No Chronic Pain", "Chronic Pain")) +
  theme_minimal()
Figure3
ppt <- read_pptx()
ppt <- add_slide(ppt, layout = "Title and Content", master = "Office Theme")
ppt <- ph_with(ppt, dml(ggobj = Figure3), location = ph_location_fullsize())
print(ppt, target = "C:/Users/trbell/Documents/Lab/Research/PREHCO/Figure3_08262025.pptx")

#Models
#Make residualized scores;

MEMR.res.mlm <- lm(MEMR_W4 ~ MEMR_W3, 
                    data = PREHCO_step1, na.action = na.exclude)
summary(MEMR.res.mlm)
PREHCO_step1$MEMR_W4_RES <- residuals(MEMR.res.mlm)

MEMD.res.mlm <- lm(MEMORY_DECLINE_W4 ~ MEMORY_DECLINE_W3, 
                   data = PREHCO_step1, na.action = na.exclude)
summary(MEMD.res.mlm)
PREHCO_step1$MEMD_W4_RES <- residuals(MEMD.res.mlm)

GDS.res.mlm <- lm(GDSC_W4 ~ GDSC_W3, 
                   data = PREHCO_step1, na.action = na.exclude)
summary(GDS.res.mlm)
PREHCO_step1$GDS_W4_RES <- residuals(GDS.res.mlm)

MMC.res.mlm <- lm(MMC_W4 ~ MMC_W3, 
                  data = PREHCO_step1, na.action = na.exclude)
summary(MMC.res.mlm)
PREHCO_step1$MMC_W4_RES <- residuals(MMC.res.mlm)

EPISODIC_MEM.res.mlm <- lm(EPISODIC_MEM_W4 ~ EPISODIC_MEM_W3, 
                  data = PREHCO_step1, na.action = na.exclude)
summary(EPISODIC_MEM.res.mlm)
PREHCO_step1$EPISODIC_MEM_W4_RES <- residuals(EPISODIC_MEM.res.mlm)

#Table 2 Results;
##Memory Difficulty
MMC_W4.memr.mlm <- lm(scale(MMC_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMR_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMR_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMR_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMR_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)


##Memory Decline
MMC_W4.memr.mlm <- lm(scale(MMC_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)


# List to store model results
model_results <- list()

# Linear models
MEMR_W3.mlm <- lm(scale(MEMR_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                    factor(CHRONICPAIN_W3) + scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                  data = PREHCO_step1, na.action = na.exclude)
summary(MEMR_W3.mlm)
MEMR_W4.mlm <- lm(scale(MEMR_W4_RES) ~ scale(MEMR_W3) + scale(AGE_W3) + factor(GENDER) + 
                    scale(EDUC) + scale(TIME_DIF) + factor(CHRONICPAIN_W3) + scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                  data = PREHCO_step1, na.action = na.exclude)
summary(MEMR_W4.mlm)
MEMD_W3.mlm <- lm(scale(MEMORY_DECLINE_W3) ~ scale(AGE_W3) + factor(GENDER) + 
                    scale(EDUC) + factor(CHRONICPAIN_W3) + scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                  data = PREHCO_step1, na.action = na.exclude)
summary(MEMD_W3.mlm)
MEMD_W4.mlm <- lm(scale(MEMD_W4_RES) ~ scale(MEMORY_DECLINE_W3) + scale(AGE_W3) + 
                    factor(GENDER) + scale(EDUC) + scale(TIME_DIF) + factor(CHRONICPAIN_W3) + scale(GDSC_W3)  + scale(CV_TOTAL_W3), 
                  data = PREHCO_step1, na.action = na.exclude)
summary(MEMD_W4.mlm)

GDS_W3.mlm <- lm(scale(GDSC_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                   factor(CHRONICPAIN_W3)  + scale(CV_TOTAL_W3), 
                 data = PREHCO_step1, na.action = na.exclude)
summary(GDS_W3.mlm)
GDS_W4.mlm <- lm(scale(GDS_W4_RES) ~ scale(GDSC_W3) + scale(AGE_W3) + factor(GENDER) + 
                   scale(EDUC) + scale(TIME_DIF) + factor(CHRONICPAIN_W3)+ scale(CV_TOTAL_W3), 
                 data = PREHCO_step1, na.action = na.exclude)
summary(GDS_W4.mlm)

MMC_W3.memr.mlm <- lm(scale(MMC_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        factor(CHRONICPAIN_W3) * scale(MEMR_W3) + factor(CHRONICPAIN_W3) * scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W3.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + factor(CHRONICPAIN_W3) * scale(MEMR_DIF) + 
                        factor(CHRONICPAIN_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W4.memr.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + scale(MEMORY_DECLINE_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)

MMC_W3.memd.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) +  factor(CHRONICPAIN_W3) * scale(MEMD_W4_RES) + 
                        factor(CHRONICPAIN_W3) +  scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W3.memd.mlm)



MMC_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + factor(CHRONICPAIN_W3) * scale(MEMR_W4_RES) + 
                        factor(CHRONICPAIN_W3) + scale(GDSC_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memr.mlm)
emtrends(MMC_W4.memr.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMR_W4_RES")

MMC_W3.memd.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                       factor(CHRONICPAIN_W3) * scale(MEMR_W3)  +  scale(GDSC_W3)*factor(CHRONICPAIN_W3) , 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W3.memd.mlm)

emtrends(MMC_W3.memd.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMR_W3")


MMC_W3.memd.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        factor(CHRONICPAIN_W3) * scale(MEMORY_DECLINE_W3)  +  scale(GDSC_W3) , 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W3.memd.mlm)

emtrends(MMC_W3.memd.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMORY_DECLINE_W3")

EPISODIC_MEM_W4_RES
emtrends(MMC_W3.memd.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMORY_DECLINE_W3")


MMC_W4.memd.mlm <- lm(scale(MMC_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + scale(EDUC) + 
                        scale(TIME_DIF) + factor(CHRONICPAIN_W3) * scale(MEMORY_DECLINE_W3) + 
                        factor(CHRONICPAIN_W3) * scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                      data = PREHCO_step1, na.action = na.exclude)
summary(MMC_W4.memd.mlm)

TICS27_W3.memr.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + 
                           scale(EDUC) + factor(CHRONICPAIN_W3) * scale(MEMR_W3) + 
                           factor(CHRONICPAIN_W3) * scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                         data = PREHCO_step1, na.action = na.exclude)

summary(TICS27_W3.memr.mlm)
emtrends(TICS27_W3.memr.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "GDSC_W3")

TICS27_W4.memr.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(AGE_W3) + factor(GENDER) + 
                           scale(EDUC) + scale(TIME_DIF) + factor(CHRONICPAIN_W3) * scale(MEMR_W3) + 
                           factor(CHRONICPAIN_W3) * scale(GDSC_W3), 
                         data = PREHCO_step1, na.action = na.exclude)
summary(TICS27_W4.memr.mlm)

emtrends(TICS27_W4.memr.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMR_W3")

TICS27_W3.memd.mlm <- lm(scale(EPISODIC_MEM_W3) ~ scale(AGE_W3) + factor(GENDER) + 
                           scale(EDUC) + factor(CHRONICPAIN_W3) * scale(MEMORY_DECLINE_W3) + 
                           factor(CHRONICPAIN_W3) * scale(GDSC_W3)+ scale(CV_TOTAL_W3), 
                         data = PREHCO_step1, na.action = na.exclude)
summary(TICS27_W3.memd.mlm)
emtrends(TICS27_W3.memd.mlm, 
         ~ CHRONICPAIN_W3, 
         var = "MEMORY_DECLINE_W3")
TICS27_W4.memd.mlm <- lm(scale(EPISODIC_MEM_W4_RES) ~ scale(TICS27_SCORE_W3) + scale(AGE_W3) + 
                           factor(GENDER) + scale(EDUC) + scale(TIME_DIF) + 
                           factor(CHRONICPAIN_W3) * scale(MEMORY_DECLINE_W3) + 
                           factor(CHRONICPAIN_W3) * scale(GDSC_W3) + scale(CV_TOTAL_W3), 
                         data = PREHCO_step1, na.action = na.exclude)
summary(TICS27_W4.memd.mlm)

table(PREHCO_step1$TIME_DIF)

# 8. Model Diagnostics and Output
# ------------------------------

# Store model results
models <- list(
  MEMR_W3 = MEMR_W3.mlm, MEMR_W4 = MEMR_W4.mlm, 
  MEMD_W3 = MEMD_W3.mlm, MEMD_W4 = MEMD_W4.mlm,
  GDS_W3 = GDS_W3.mlm, GDS_W4 = GDS_W4.mlm,
  MMC_W3_memr = MMC_W3.memr.mlm, MMC_W4_memr = MMC_W4.memr.mlm,
  MMC_W3_memd = MMC_W3.memd.mlm, MMC_W4_memd = MMC_W4.memd.mlm,
  TICS27_W3_memr = TICS27_W3.memr.mlm, TICS27_W4_memr = TICS27_W4.memr.mlm,
  TICS27_W3_memd = TICS27_W3.memd.mlm, TICS27_W4_memd = TICS27_W4.memd.mlm,
  TICS35_W3_memr = TICS35_W3.memr.mlm, TICS35_W4_memr = TICS35_W4.memr.mlm,
  TICS35_W3_memd = TICS35_W3.memd.mlm, TICS35_W4_memd = TICS35_W4.memd.mlm,
  IADL_W3_memr = IADL_W3.memr.mlm, IADL_W4_memr = IADL_W4.memr.mlm,
  IADL_W3_memd = IADL_W3.memd.mlm, IADL_W4_memd = IADL_W4.memd.mlm,
  ADL_W3_memr = ADL_W3.memr.mlm, ADL_W4_memr = ADL_W4.memr.mlm,
  ADL_W3_memd = ADL_W3.memd.mlm, ADL_W4_memd = ADL_W4.memd.mlm,
  TICS27_W3_cp = TICS27_W3.cp.mlm, sex_memr = sex.memr.mlm, sex_memd = sex.memd.mlm
)

# Extract coefficients and fit statistics
library(broom)
for (model_name in names(models)) {
  model_results[[model_name]] <- list(
    coefficients = tidy(models[[model_name]]),
    fit_stats = glance(models[[model_name]])
  )
  model_results[[model_name]]$coefficients$model <- model_name
  model_results[[model_name]]$fit_stats$model <- model_name
}

# Save results to Excel
wb <- createWorkbook()
for (model_name in names(model_results)) {
  addWorksheet(wb, model_name)
  writeData(wb, sheet = model_name, x = "Coefficients", startRow = 1, startCol = 1)
  writeData(wb, sheet = model_name, x = model_results[[model_name]]$coefficients, startRow = 2, startCol = 1)
  writeData(wb, sheet = model_name, x = "Model Fit Statistics", 
            startRow = nrow(model_results[[model_name]]$coefficients) + 4, startCol = 1)
  writeData(wb, sheet = model_name, x = model_results[[model_name]]$fit_stats, 
            startRow = nrow(model_results[[model_name]]$coefficients) + 5, startCol = 1)
}
saveWorkbook(wb, "Model_Results_07292025.xlsx", overwrite = TRUE)

# Save combined coefficients
all_coefs <- bind_rows(lapply(model_results, function(x) x$coefficients))
write.xlsx(all_coefs, "Model_Results_Combined_07292025.xlsx", sheetName = "All_Coefficients", rowNames = FALSE)

# 9. Additional Diagnostics
# ------------------------

# Simple slopes for MMC_W3.memr.mlm
slopes <- emtrends(MMC_W3.memr.mlm, specs = ~ CHRONICPAIN_W3, var = "GDSC_W3")
print(slopes)
pairs(slopes)

# Simple slopes for TICS27_W3.memr.mlm
emtrends(TICS27_W3.memr.mlm, ~ CHRONICPAIN_W3, var = "MEMR_W3")
sim_slopes(TICS27_W3.memr.mlm, pred = "GDSC_W3", modx = "CHRONICPAIN_W3", johnson_neyman = TRUE)