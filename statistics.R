# set up work directory
getwd()
setwd()

# load packages
library(tidyverse)
library(car)
library(DHARMa)

# read files 
data1 <- read.csv("Biomass_mono.csv", header = T)
data2 <- read.csv("mono_20_average growth rate.csv", header = T)
data3 <- read.csv("Biomass_mono&pairs.csv", header = T)

# set the order of factor levels in data frames
data1$Species <- factor(data1$Species)
data1$Nutrient <- factor(data1$Nutrient, levels = c("low", "high"))
data1$Temperature <- factor(data1$Temperature, levels = c("control", "heat"))

Biomass_mono20 <- subset(data1, Temperature=="control")

data2$Species <- factor(data2$Species)
data2$Nutrient <- factor(data2$Nutrient, levels = c("low", "high"))

data3$Culture <- factor(data3$Culture, levels = c("mono", "pairwise"))
data3$Nutrient <- factor(data3$Nutrient, levels = c("low", "high"))
data3$Temperature <- factor(data3$Temperature, levels = c("control", "heat"))


summary_df1 <- data2 %>%
  group_by(Species, Nutrient) %>%
  summarise(
    mean = mean(growth.rate, na.rm = TRUE),
    se   = sd(growth.rate, na.rm = TRUE) / sqrt(sum(!is.na(growth.rate))),
    .groups = "drop"
  )

write.csv(summary_df1, "baseline growth rate_summary.csv", row.names = FALSE)

summary_df2 <- Biomass_mono20 %>%
  group_by(Temperature, Nutrient, Species) %>%
  summarise(
    mean = mean(Biomass, na.rm = TRUE),
    se = sd(Biomass, na.rm = TRUE) / sqrt(sum(!is.na(Biomass))),
    .groups = "drop"
  )
write.csv(summary_df2, "biomass_mono_20_summary.csv", row.names = FALSE)



# 1. ANOVA and post-hoc tests (for figure 2)

# growth rate (figure 2A)
model1 <- lm(growth.rate~Species*Nutrient, data=data2)
sim_res <- simulateResiduals(fittedModel = model1, n = 1000)

# Plot diagnostics
plot(sim_res)

anova(model1)

# biomass in monocultures at 20 degrees (figure 2B)
# build nested models
model2_main <- glm(Biomass~Species+Nutrient, family = Gamma(link = "log"), data = Biomass_mono20)
model2 <- glm(Biomass~Species*Nutrient, family = Gamma(link = "log"), data = Biomass_mono20)
# compare models with likelihood ratio test
anova(model2_main, model2, test = "Chisq")

sim_res <- simulateResiduals(fittedModel = model2, n = 1000)
# Plot diagnostics
plot(sim_res)

# marginal significance test
Anova(model2, type = 3, test = "LR")

# make composite factor for species-nutrient interaction
data2$Group <- interaction(data2$Species, data2$Nutrient, sep = "_")
model1_combo <- lm(growth.rate ~ Group, data = data2)
summary(model1_combo)

Biomass_mono20$Group <- interaction(Biomass_mono20$Species, Biomass_mono20$Nutrient, sep = "_")
model2_combo <- glm(Biomass ~ Group, family = Gamma(link = "log"), data = Biomass_mono20)
summary(model2_combo)

# post-hoc with emmeans
library(emmeans)
emm1 <- emmeans(model1_combo, pairwise ~ Group, adjust = "bonferroni")
summary(emm1)
pc1 <- as.data.frame(emm1$contrasts)


emm2 <- emmeans(model2_combo, pairwise ~ Group, adjust = "bonferroni")
summary(emm2)         
pc2 <- as.data.frame(emm2$contrasts)

write.csv(pc1, "pairwise_comparisons1.csv", row.names = FALSE)
write.csv(pc2, "pairwise_comparisons2.csv", row.names = FALSE)

library(multcomp)
library(multcompView)
cld_result_1 <- cld(emm1, adjust = "bonferroni", Letters = letters, reverse = TRUE)
cld_result_2 <- cld(emm2, adjust = "bonferroni", Letters = letters, reverse = TRUE)




# 2. mixed-effects model (for figure 3)
library(lme4)
library(lmerTest)
library(MuMIn)

# Three-way mixed-effects model for overall cultures
mp <- read.csv("radial growth dynamic_mono&pairs.csv", header = T)

mp$Temperature <- factor(mp$Temperature, levels = c("control", "heat"))
mp$Nutrient <- factor(mp$Nutrient, levels = c("low", "high"))
mp$Culture <- factor(mp$Culture, levels = c("mono", "pairwise"))
mp$Time_point <- factor(mp$Time_point)
mp$dish <- factor(mp$dish)
mp$colony <- factor(mp$colony)

# exclude time point =0
mp1 <- subset(mp, Time_point != "0")

# combined mixed-effects model (across species and pairs)

model <- lmer(log(radius+1)~Temperature*Nutrient*Culture+Time_point+
                (1|dish), mp1) 

plot(model)
# Simulate residuals
sim_res <- simulateResiduals(fittedModel = model, n = 1000)
# Plot diagnostics
plot(sim_res)
testUniformity(sim_res)

summary(model)
anova(model)

r_squared <- r.squaredGLMM(model)

anova_table <- anova(model)
anova_df <- as.data.frame(anova_table)
anova_df$Effect <- rownames(anova_df)
rownames(anova_df) <- NULL  # Remove row names
anova_df <- anova_df[, c("Effect", names(anova_df)[names(anova_df) != "Effect"])]
write.csv(anova_df, file = "anova on mixed-effects model.csv", row.names = FALSE)

mixed_effects <- coef(summary(model))
mixed_effects_table <- cbind(Estimate = mixed_effects[, 1], 
                             SE = mixed_effects[, 2],
                             df = mixed_effects[, 3],
                             t_value = mixed_effects[, 4], 
                             p_value = format.pval(mixed_effects[, 5]))
write.csv(mixed_effects_table, file = "mixed-effects model.csv", row.names = TRUE)



# mp_1 is the dataset mp after removing M. elata and T. atroviride pair. This dataset is for testing whether the effect of competition on fungal radial growth is mainly driven by the competition between M. elata and T. atroviride
mp_1 <- read.csv("radial growth dynamic_mono&pairs_v2.csv", header = T)

mp_1$Temperature <- factor(mp_1$Temperature, levels = c("control", "heat"))
mp_1$Nutrient <- factor(mp_1$Nutrient, levels = c("low", "high"))
mp_1$Culture <- factor(mp_1$Culture, levels = c("mono", "pairwise"))
mp_1$Time_point <- factor(mp_1$Time_point)
mp_1$dish <- factor(mp_1$dish)
mp_1$colony <- factor(mp_1$colony)

mp_1 <- subset(mp_1, Time_point != "0")

model_1 <- lmer(log(radius+1)~Temperature*Nutrient*Culture+Time_point +
                     (1|dish), mp_1)

sim_res <- simulateResiduals(fittedModel = model_1, n = 1000)
plot(sim_res)
summary(model_1)
anova(model_1)

r_squared <- r.squaredGLMM(model_1)

anova_table <- anova(model_1)
anova_df <- as.data.frame(anova_table)
anova_df$Effect <- rownames(anova_df)
rownames(anova_df) <- NULL  # Remove row names
anova_df <- anova_df[, c("Effect", names(anova_df)[names(anova_df) != "Effect"])]
write.csv(anova_df, file = "anova on mixed-effects model(Me&Ta removed).csv", row.names = FALSE)




# 3. effect size analysis (for figure 4&S2)

rg <- read.csv("mono&pairs_relative growth rate.csv", header=T)
A <- read.csv("M. elata_relative growth rate.csv")
B <- read.csv("M. sextelata_relative growth rate.csv")
C <- read.csv("T. atroviride_relative growth rate.csv")
D <- read.csv("T. rossicum_relative growth rate.csv")

rg$TEMP <- factor(rg$TEMP, levels = c("2", "1"))
A$TEMP <- factor(A$TEMP, levels = c("2", "1"))
B$TEMP <- factor(B$TEMP, levels = c("2", "1"))
C$TEMP <- factor(C$TEMP, levels = c("2", "1"))
D$TEMP <- factor(D$TEMP, levels = c("2", "1"))

rg_mono_low <- subset(rg, Culture == "mono" & Nutrient == "low")
rg_mono_high <- subset(rg, Culture == "mono" & Nutrient == "high")

rg_pair_low <- subset(rg, Culture == "pair" & Nutrient == "low")
rg_pair_high <- subset(rg, Culture == "pair" & Nutrient == "high")

# M. elata
Me_mono_low <- subset(A, Culture == "mono" & Nutrient == "low")
Me_mono_high <- subset(A, Culture == "mono" & Nutrient == "high")

Me_Ms_low <- subset(A, Culture == "with M. sextelata" & Nutrient == "low")
Me_Ms_high <- subset(A, Culture == "with M. sextelata" & Nutrient == "high")

Me_Ta_low <- subset(A, Culture == "with T. atroviride" & Nutrient == "low")
Me_Ta_high <- subset(A, Culture == "with T. atroviride" & Nutrient == "high")

Me_Tr_low <- subset(A, Culture == "with T. rossicum" & Nutrient == "low")
Me_Tr_high <- subset(A, Culture == "with T. rossicum" & Nutrient == "high")

# M. sextelata
Ms_mono_low <- subset(B, Culture == "mono" & Nutrient == "low")
Ms_mono_high <- subset(B, Culture == "mono" & Nutrient == "high")

Ms_Me_low <- subset(B, Culture == "with M. elata" & Nutrient == "low")
Ms_Me_high <- subset(B, Culture == "with M. elata" & Nutrient == "high")

Ms_Ta_low <- subset(B, Culture == "with T. atroviride" & Nutrient == "low")
Ms_Ta_high <- subset(B, Culture == "with T. atroviride" & Nutrient == "high")

Ms_Tr_low <- subset(B, Culture == "with T. rossicum" & Nutrient == "low")
Ms_Tr_high <- subset(B, Culture == "with T. rossicum" & Nutrient == "high")

# T. atroviride
Ta_mono_low <- subset(C, Culture == "mono" & Nutrient == "low")
Ta_mono_high <- subset(C, Culture == "mono" & Nutrient == "high")

Ta_Me_low <- subset(C, Culture == "with M. elata" & Nutrient == "low")
Ta_Me_high <- subset(C, Culture == "with M. elata" & Nutrient == "high")

Ta_Ms_low <- subset(C, Culture == "with M. sextelata" & Nutrient == "low")
Ta_Ms_high <- subset(C, Culture == "with M. sextelata" & Nutrient == "high")

Ta_Tr_low <- subset(C, Culture == "with T. rossicum" & Nutrient == "low")
Ta_Tr_high <- subset(C, Culture == "with T. rossicum" & Nutrient == "high")

# T. rossicum
Tr_mono_low <- subset(D, Culture == "mono" & Nutrient == "low")
Tr_mono_high <- subset(D, Culture == "mono" & Nutrient == "high")

Tr_Me_low <- subset(D, Culture == "with M. elata" & Nutrient == "low")
Tr_Me_high <- subset(D, Culture == "with M. elata" & Nutrient == "high")

Tr_Ms_low <- subset(D, Culture == "with M. sextelata" & Nutrient == "low")
Tr_Ms_high <- subset(D, Culture == "with M. sextelata" & Nutrient == "high")

Tr_Ta_low <- subset(D, Culture == "with T. atroviride" & Nutrient == "low")
Tr_Ta_high <- subset(D, Culture == "with T. atroviride" & Nutrient == "high")


# calculation of resistance and recovery with cohen's d analysis. Growth_rate_1 is for resistance and growth_rate_2 is for recovery.

library(effectsize)

# monocultures and pairwise cultures
results1 <- list(
  rg_mono_low_1 = cohens_d(Growth_rate_1 ~ TEMP, data = rg_mono_low),
  rg_mono_low_2 = cohens_d(Growth_rate_2 ~ TEMP, data = rg_mono_low),
  rg_mono_high_1 = cohens_d(Growth_rate_1 ~ TEMP, data = rg_mono_high),
  rg_mono_high_2 = cohens_d(Growth_rate_2 ~ TEMP, data = rg_mono_high),
  rg_pair_low_1 = cohens_d(Growth_rate_1 ~ TEMP, data = rg_pair_low),
  rg_pair_low_2 = cohens_d(Growth_rate_2 ~ TEMP, data = rg_pair_low),
  rg_pair_high_1 = cohens_d(Growth_rate_1 ~ TEMP, data = rg_pair_high),
  rg_pair_high_2 = cohens_d(Growth_rate_2 ~ TEMP, data = rg_pair_high)
)

# M. elata
results2 <- list(
  Me_mono_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_mono_low),
  Me_mono_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_mono_low),
  Me_mono_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_mono_high),
  Me_mono_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_mono_high),
  
  Me_Ms_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Ms_low),
  Me_Ms_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Ms_low),
  Me_Ms_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Ms_high),
  Me_Ms_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Ms_high),
  
  Me_Ta_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Ta_low),
  Me_Ta_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Ta_low),
  Me_Ta_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Ta_high),
  Me_Ta_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Ta_high),
  
  Me_Tr_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Tr_low),
  Me_Tr_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Tr_low),
  Me_Tr_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Me_Tr_high),
  Me_Tr_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Me_Tr_high)
)

# M. sextelata
results3 <- list(
  Ms_mono_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_mono_low),
  Ms_mono_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_mono_low),
  Ms_mono_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_mono_high),
  Ms_mono_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_mono_high),
  
  Ms_Me_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Me_low),
  Ms_Me_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Me_low),
  Ms_Me_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Me_high),
  Ms_Me_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Me_high),
  
  Ms_Ta_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Ta_low),
  Ms_Ta_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Ta_low),
  Ms_Ta_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Ta_high),
  Ms_Ta_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Ta_high),
  
  Ms_Tr_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Tr_low),
  Ms_Tr_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Tr_low),
  Ms_Tr_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ms_Tr_high),
  Ms_Tr_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ms_Tr_high)
)

# T. atroviride
results4 <- list(
  Ta_mono_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_mono_low),
  Ta_mono_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_mono_low),
  Ta_mono_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_mono_high),
  Ta_mono_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_mono_high),
  
  Ta_Me_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Me_low),
  Ta_Me_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Me_low),
  Ta_Me_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Me_high),
  Ta_Me_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Me_high),
  
  Ta_Ms_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Ms_low),
  Ta_Ms_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Ms_low),
  Ta_Ms_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Ms_high),
  Ta_Ms_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Ms_high),
  
  Ta_Tr_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Tr_low),
  Ta_Tr_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Tr_low),
  Ta_Tr_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Ta_Tr_high),
  Ta_Tr_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Ta_Tr_high)
  
)

# T. rossicum
results5 <- list(
  Tr_mono_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_mono_low),
  Tr_mono_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_mono_low),
  Tr_mono_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_mono_high),
  Tr_mono_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_mono_high),
  
  Tr_Me_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Me_low),
  Tr_Me_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Me_low),
  Tr_Me_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Me_high),
  Tr_Me_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Me_high),
  
  Tr_Ms_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Ms_low),
  Tr_Ms_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Ms_low),
  Tr_Ms_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Ms_high),
  Tr_Ms_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Ms_high),
  
  Tr_Ta_low_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Ta_low),
  Tr_Ta_low_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Ta_low),
  Tr_Ta_high_1 = cohens_d(Growth_rate_1~ TEMP, data = Tr_Ta_high),
  Tr_Ta_high_2 = cohens_d(Growth_rate_2~ TEMP, data = Tr_Ta_high)
)


df_results1 <- bind_rows(
  lapply(names(results1), function(name) {
    df <- as.data.frame(results1[[name]])
    df$Comparison <- name  # add a column to keep track of the source
    return(df)
  })
)

df_results2 <- bind_rows(
  lapply(names(results2), function(name) {
    df <- as.data.frame(results2[[name]])
    df$Comparison <- name  # add a column to keep track of the source
    return(df)
  })
)

df_results3 <- bind_rows(
  lapply(names(results3), function(name) {
    df <- as.data.frame(results3[[name]])
    df$Comparison <- name  # add a column to keep track of the source
    return(df)
  })
)

df_results4 <- bind_rows(
  lapply(names(results4), function(name) {
    df <- as.data.frame(results4[[name]])
    df$Comparison <- name  # add a column to keep track of the source
    return(df)
  })
)

df_results5 <- bind_rows(
  lapply(names(results5), function(name) {
    df <- as.data.frame(results5[[name]])
    df$Comparison <- name  # add a column to keep track of the source
    return(df)
  })
)

write.csv(df_results1, "effectsizes_mono&pairs.csv", row.names = FALSE)
write.csv(df_results2, "effectsizes_M. elata.csv", row.names = FALSE)
write.csv(df_results3, "effectsizes_M. sextelata.csv", row.names = FALSE)
write.csv(df_results4, "effectsizes_T. atroviride.csv", row.names = FALSE)
write.csv(df_results5, "effectsizes_T. rossicum.csv", row.names = FALSE)




# 4. ANOVA (for figure S1)
# Biomass
model3 <- glm(Biomass~Temperature*Nutrient*Culture, family = Gamma(link = "log"), data = data3)
sim_res <- simulateResiduals(fittedModel = model3, n = 1000)
# Plot diagnostics
plot(sim_res)

table <- Anova(model3, type = 3, test = "LR")

