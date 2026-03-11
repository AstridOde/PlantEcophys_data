# Code for data analysis and plotting as used in:
# Experimental evidence for coordinated leaf trait responses to elevated CO2 in five common crop species
# Odé at al. (yr), in preparation

install.packages("emmeans")
install.packages("patchwork")
install.packages("readxl")
install.packages("ggplot2")
install.packages("plantecophys")
install.packages("plyr")
install.packages("tm")
install.packages("writexl")
install.packages("dplyr")
install.packages("lme4")
install.packages("performance")
install.packages("tidyr")
install.packages("car")  
install.packages("pracma")
install.packages("ggpattern")
install.packages("FSA")

library(ggpattern)
library(pracma)
library(car) 
library(tidyr)
library(lme4)
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(broom)
library(AICcmodavg)
library("writexl")
library(tm)
library(plyr)
library(plantecophys)
library(readxl)
library(emmeans)
library(patchwork)
library(performance) 
library(dplyr)
library(ggplot2)
library(car)
library(rstatix)
library(lsr)
library(FSA)
############################Isotopes###################################################
isotope_chi <- read_excel("~/Data_masterfile.xlsx",
                          sheet = "Isotopederived_chi")

#Figure S1
plot_13c<-ggplot(isotope_chi, aes(x=Species, y=d13C))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  ggtitle("Leaf δ13C values per species and treatment")+
  labs(x="Species", y="δ13C vs VPDB (‰)")+
  theme_bw()

isotope_chi_c3 <- isotope_chi %>%
  filter(Species!="Maize")

plot_chi<-ggplot(isotope_chi_c3, aes(x=Species, y=isotope_chi_davis))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  ggtitle("Isotope derived χ per species and treatment")+
  labs(x="Species", y="χ(iso)")+
  theme_bw()

combined_plot <- plot_13c + plot_chi + 
  plot_layout(ncol = 2)
print(combined_plot)

#summary table
summary_table <- subset_c3 %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_chi = mean(log_chi, na.rm = TRUE),
  ) %>%
  ungroup()

chi_wide <- summary_table %>%
  select(Species, Treatment, mean_chi) %>%
  pivot_wider(names_from = Treatment, values_from = mean_chi)

chi_wide <- chi_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, chi_wide %>% select(Species, percent_change), by = "Species")
print(final_table)

############################Gas exchange###################################################

#gs(avg) calculation
dataset<- read_excel("~/Data_masterfile.xlsx", 
                              sheet = "Diurnal_gs")

dataset<-dataset[!(is.na(dataset$Sample)), ]
dataset<-dataset[!(is.na(dataset$Cond_av)), ]

# Convert HHMMSS to hms format
dataset <- dataset %>%
  mutate(HHMMSS = hms::as_hms(HHMMSS))

AUC_cond <- data.frame(Sample = character(), Species = character(), Treatment = character(), AUC = numeric(), Timespan = numeric(), stringsAsFactors = FALSE)

#Calculate gs(avg)
for (species in unique(dataset$Species)) {
  print(species)

  for (sample in unique(dataset$Sample[dataset$Species == species])) {
    print(sample)
    
    for (treatment in unique(dataset$Treatment[dataset$Species == species & dataset$Sample == sample])) {
      print(treatment)

      subset_data <- subset(dataset, Species == species & Sample == sample & Treatment == treatment)
      

      subset_data$HHMMSS <- as.POSIXct(subset_data$HHMMSS, format = '%H:%M:%S', tz = 'UTC')
      
      subset_data$Seconds <- as.numeric(difftime(subset_data$HHMMSS, as.POSIXct(format(min(subset_data$HHMMSS), "%Y-%m-%d 00:00:00"), tz = 'UTC'), units = "secs"))
      timespan <- max(subset_data$Seconds) - min(subset_data$Seconds)
      
      AUC <- trapz(subset_data$Seconds, subset_data$Cond_av)
      
      AUC_cond <- rbind(AUC_cond, data.frame(Species = species, Sample = sample, Treatment = treatment, AUC = AUC, Timespan = timespan))
      
      # Plotting
      p <- ggplot(subset_data, aes(x = Seconds, y = Cond_av)) +
        geom_line() +
        ggtitle(paste("Species:", species, "Sample:", sample, "Treatment:", treatment, "AUC:", round(AUC, 2))) +
        labs(x = "Time (seconds)", y = "Conductivity (Cond)") +
        theme_minimal()
      
      print(p)
    }
  }
}

AUC_cond$rate <- AUC_cond$AUC / AUC_cond$Timespan

write.csv(AUC_cond, file = "AUC_rate.csv")
AUC_rate<-read_excel("AUC_rate.xlsx")

ggplot(AUC_rate, aes(x = Species, y = rate)) +
  geom_boxplot(aes(color = Treatment)) +
  labs(
    title = "AUC gs rate per species",
    x = "Time",
    y = expression(paste("gs (", mmol ~ m^{-2} ~ s^{-1}, ")"))
  ) +
  theme_bw()+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)
  

#Figure 3
diurnals<- read_excel("~/Data_masterfile.xlsx", 
                     sheet = "Diurnal_gs")
diurnals<-diurnals[!(is.na(diurnals$Cond_av)), ]
diurnals<-subset(diurnals, Species!='Buckwheat')
diurnals$HHMMSS<-as.POSIXct(diurnals$HHMMSS,format='%H:%M:%S')
cols.num <- c(11:86)
diurnals[,(cols.num)] <- sapply(diurnals[,(cols.num)],as.numeric)

long_data <- dataset_gasexchange %>%
  pivot_longer(cols = c(gs_op, gs_int), names_to = "measurement", values_to = "value")

diurnals$Species <- factor(diurnals$Species, levels = c("Borlotti","Soybean", "Wheat", "Maize"))

diurnals_binned <- diurnals %>%
  mutate(TimeBin = floor_date(HHMMSS, unit = "60 minutes")) %>%
  dplyr::group_by(Species, Treatment, TimeBin) %>%
  dplyr::summarise(
    Cond_mean = mean(Cond_av, na.rm = TRUE),
    Cond_se   = sd(Cond_av, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

#plot, change date to current date
plot_diurnals<-ggplot(diurnals, aes(x = HHMMSS, y = Cond_av)) +
  geom_rect(aes(xmin = as.POSIXct("2026-03-11 06:00:00"), 
                xmax = as.POSIXct("2026-03-11 09:00:00"), 
                ymin = -Inf, ymax = Inf),
            fill = "lightgrey", alpha = 0.05) +
  geom_rect(aes(xmin = as.POSIXct("2026-03-11 20:00:00"), 
                xmax = as.POSIXct("2026-03-11 21:00:00"), 
                ymin = -Inf, ymax = Inf),
            fill = "lightgrey", alpha = 0.05) +
  
  geom_line(data = diurnals, aes(x = HHMMSS, y = Cond_av, color = Treatment, group = Sample)) +
  
  geom_line(data = diurnals_binned, aes(x = TimeBin, y = Cond_mean, color = Treatment, group = Treatment), linewidth = 1.5) +
  
  facet_grid(~Species) +
  
  labs(
    title = "Diurnal gs per species and CO2 treatment",
    x = "Time",
    y = expression(paste("gsw (", mmol ~ m^{-2} ~ s^{-1}, ")"))
  ) +
  theme_bw() +
  
  geom_vline(xintercept = as.POSIXct("2026-03-11 13:30:00"),
             linetype = "dotted", color = "black", linewidth = 0.7) +
  geom_vline(xintercept = as.POSIXct("2026-03-11 16:00:00"),
             linetype = "dotted", color = "black", linewidth = 0.7)

long_data$Species <- factor(long_data$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))

measurement_labels <- c(gs_op = "gs(op)", gs_int = "gs(int)")
long_data$measurement <- factor(long_data$measurement, levels = c("gs_op", "gs_int"))

plot_gs<-ggplot(long_data, aes(x = Species, y = value))  +
  geom_boxplot(aes(color = Treatment), width = 0.6, position = position_dodge(width = 0.8)) +
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  theme_bw() +
  labs(
    title = "gs(op) and gs(int) per species and treatment",
    x = "Species",
    y = expression(paste("gsw (", mol ~ m^{-2} ~ s^{-1}, ")"))
  ) +
  facet_wrap(~measurement, labeller = as_labeller(measurement_labels), scales="free_x")

combined_plot <- plot_diurnals + plot_gs + 
  plot_layout(ncol = 1)
print(combined_plot)

###Stats gsop
long_data_gsop<-long_data %>%
  filter(measurement == "gs_op")
long_data_gsint<-long_data %>%
  filter(measurement == "gs_int")

long_data_gsop$log_value <- log(long_data_gsop$value)
long_data_gsint$log_value <- log(long_data_gsint$value)

model<- lm(log_value ~ Species * Treatment, data = long_data_gsop)
model<- lm(log_value ~ Species * Treatment, data = long_data_gsint)

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

eta_squared <- etaSquared(model)
print(eta_squared)

Anova(model, type=2)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

Anova(model, type=3)

#summary table gs(op)#
summary_table <- long_data_gsop %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_gs = mean(value, na.rm = TRUE),
    sd_gs = sd(value, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

gs_wide <- summary_table %>%
  select(Species, Treatment, mean_gs) %>%
  pivot_wider(names_from = Treatment, values_from = mean_gs)

gs_wide <- gs_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, gs_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

#summary table gs(int)#
summary_table <- long_data_gsint %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_gs = mean(value, na.rm = TRUE),
    sd_gs = sd(value, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

gs_wide <- summary_table %>%
  select(Species, Treatment, mean_gs) %>%
  pivot_wider(names_from = Treatment, values_from = mean_gs)

gs_wide <- gs_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, gs_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

#descriptives diurnals
summary <- diurnals%>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    range_gs = range(Cond_av, na.rm = TRUE),
    min_gs = min(Cond_av, na.rm = TRUE),
    max_gs = max(Cond_av, na.rm = TRUE),
    .groups = "drop"
  )

############################Biochemistry###################################################
dataset_photosynthesis <- read_excel("~/Data_masterfile.xlsx", 
                              sheet = "Photosynthesis")

Narea <- read_excel("~/Data_masterfile.xlsx", 
                                      sheet = "LMA_Narea")

morpho <- read_excel("~/Data_masterfile.xlsx", 
                                      sheet = "LMA")

#Remove Nans
Narea <- Narea %>% 
  filter(!is.na(N_area))
Narea <- Narea %>%
  filter(!is.na(C_area))

#Calculate CNratio
Narea$Nmass <- Narea$"N_mass_sample(g)" * Narea$LMA_gm2
Narea$Cmass <- Narea$"C_mass_sample(g)" * Narea$LMA_gm2
Narea$CNmass <- Narea$Cmass / Narea$Nmass

#Calculate J/V ratio
dataset_photosynthesis$Jmax_Vcmax <- dataset_photosynthesis$Jmax / dataset_photosynthesis$Vcmax

#Set species order
dataset_photosynthesis$Species <- factor(dataset_photosynthesis$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))
Narea$Species <- factor(Narea$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))

#Figure 2: Biochemistry
plot_v<-dataset_photosynthesis %>%
  filter(Species != "Maize") %>%
  ggplot(aes(x=Species, y=Vcmax))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    y = expression(V[cmax] ~ (mu * mol ~ m^{-2} ~ s^{-1}))
  )+
  theme_bw()+
  scale_y_continuous(trans='log10')

plot_vp <- C4_clean %>%
  filter(Species == "Maize") %>%
  ggplot(aes(x = Species, y = Vpmax)) +
  geom_boxplot(aes(color = Treatment)) +
  geom_point(aes(color = Treatment), 
             alpha = 0.4, 
             position = position_jitterdodge(jitter.width = 0.2)) +
  labs(
    y = expression(V[pmax] ~ (mu * mol ~ m^{-2} ~ s^{-1}))
  ) +
  theme_bw()+
  scale_y_continuous(trans='log10')

plot_a<-C4_clean %>%
  filter(Species == "Maize") %>%
  ggplot(aes(x=Species, y=Amax))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    y = expression(A[max] ~ (mu * mol ~ m^{-2} ~ s^{-1})),
    title = expression(A[max])
  )+
  theme_bw()+
  scale_y_continuous(trans='log10')

plot_j<-dataset_photosynthesis %>%
  filter(Species != "Maize") %>%
  ggplot(aes(x=Species, y=Jmax))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    y = expression(J[1000] ~ (mu * mol ~ m^{-2} ~ s^{-1}))
  ) +
  scale_y_continuous(trans='log10')+
  theme_bw()

plot_jv <- dataset_photosynthesis %>%
  filter(Species != "Maize") %>%
  ggplot(aes(x = Species, y = Jmax_Vcmax)) +
  geom_boxplot(aes(color = Treatment)) +
  geom_point(
    aes(color = Treatment),
    alpha = 0.4,
    position = position_jitterdodge(jitter.width = 0)
  ) +
  labs(
    x = "Species",
    y = expression(J[1000] / V[cmax])
  ) +
  scale_y_continuous(trans = "log10") +
  theme_bw()

plot_narea<-ggplot(Narea, aes(x=Species, y=N_area))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    x = "Species",
    y = expression("N"[area] (g*m^{-2}))
  ) +
  theme_bw()+
  scale_y_continuous(trans='log10')

vp_combined <- plot_vp + plot_a + plot_layout(ncol = 2, widths = c(1, 1))

combined_plot <- plot_v + plot_j + plot_jv + plot_narea + vp_combined +
  plot_layout(ncol = 2)
print(combined_plot)

#Stats Vcmax
model<- lm(logVcmax ~ Species * Treatment, data = dataset_photosynthesis_c3)
model<- lm(logVpmax ~ Treatment, dataset_photosynthesis_c4)

hist(dataset_photosynthesis_c4$Vcmax)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

dataset_photosynthesis_c3$log_Vcmax <- log(dataset_filtered$Vcmax)
dataset_photosynthesis_c4$log_Vpmax <- log(dataset_photosynthesis_c4$Vcmax)

model <- lm(logVcmax ~ Species*Treatment, data = dataset_photosynthesis_c3, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=2)
eta_squared <- etaSquared(model)
print(eta_squared)

#Posthoc
emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#Vpmax (maize) 
t.test(Vpmax ~ Treatment, data = dataset_photosynthesis_c4, var.equal = FALSE)

#summary table Vcmax#
summary_table <- dataset_photosynthesis %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_vcmax = mean(Vcmax, na.rm = TRUE),
    sd_vcmax = sd(Vcmax, na.rm = TRUE),
    mean_jmax = mean(Jmax, na.rm = TRUE),
    sd_jmax = sd(Jmax, na.rm = TRUE),
    mean_jmax_vcmax = mean(Jmax_Vcmax, na.rm = TRUE),
    sd_jmax_vcmax = sd(Jmax_Vcmax, na.rm = TRUE)
  ) %>%
  ungroup()

print(summary_table)

Vcmax_wide <- summary_table %>%
  select(Species, Treatment, mean_jmax_vcmax) %>%
  pivot_wider(names_from = Treatment, values_from = mean_jmax_vcmax)

vcmax_wide <- Vcmax_wide %>%
  mutate(
    percent_change_vcmax = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, vcmax_wide %>% select(Species, percent_change_vcmax), by = "Species")

print(final_table)

#Stats Jmax
model<- lm(logJmax ~ Species*Treatment, data = dataset_photosynthesis_c3)
model<- lm(logJmax ~ Treatment, data = dataset_photosynthesis_c4)

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Anova(model, type=2)

#Posthoc
emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#Amax (maize)
t.test(Amax ~ Treatment, data = dataset_photosynthesis_c4)

#Stats Vcmax/Jmax ratio
model<- lm(log_Jmax_Vcmax ~Species*Treatment, data = dataset_photosynthesis_c3)

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Anova(model, type=2)
eta_squared <- etaSquared(model)
print(eta_squared)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#summary table#
summary_table <- dataset_photosynthesis_c3 %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_vcmax = mean(Vcmax, na.rm = TRUE),
    sd_vcmax = sd(Vcmax, na.rm = TRUE),
    mean_jmax = mean(Jmax, na.rm = TRUE),
    sd_jmax = sd(Jmax, na.rm = TRUE),
    mean_jmax_vcmax = mean(Jmax_Vcmax, na.rm = TRUE),
    sd_jmax_vcmax = sd(Jmax_Vcmax, na.rm = TRUE)
  ) %>%
  ungroup()

print(summary_table)

Vcmax_Jmax_wide <- summary_table %>%
  select(Species, Treatment, mean_jmax_vcmax) %>%
  pivot_wider(names_from = Treatment, values_from = mean_jmax_vcmax)

vcmax_wide <- Vcmax_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, vcmax_jmax_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

#Stats Narea
model<- lm(log(N_area) ~ Species*Treatment, data = Narea)

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Narea_clean <- Narea[-10, ]
Narea_clean <- Narea_clean[-51, ]

model<- lm(N_area ~ Species*Treatment, data = Narea_clean)

Anova(model, type=2)
eta_squared <- etaSquared(model)
print(eta_squared)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

model <- lm(N_area ~ Species*Treatment, data = Narea_clean, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=3)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#Summary table
summary_table <- Narea_clean %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_Narea = mean(N_area, na.rm = TRUE),
    sd_Narea = sd(N_area, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

Narea_wide <- summary_table %>%
  select(Species, Treatment, mean_Narea) %>%
  pivot_wider(names_from = Treatment, values_from = mean_Narea)

Narea_wide <- Narea_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, Narea_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

############################Morphology#################################

Narea <- read_excel("~/Data_masterfile.xlsx", 
                              sheet = "LMA_Narea")
morpho <- read_excel("~/Data_masterfile.xlsx", 
                              sheet = "LMA")

Narea <- Narea %>%
  filter(!is.na(N_area))

Narea <- Narea %>%
  filter(!is.na(C_area))

morpho$area_cm <- morpho$area_m * 10000

Narea$Nmass_mg_g <- Narea$"N_mass_sample(g)" * Narea$LMA_gm2
Narea$Cmass_mg_g <- Narea$"C_mass_sample(g)" * Narea$LMA_gm2
Narea$CNmass_mg_g <- Narea$Cmass_mg_g / Narea$Nmass_mg_g

Narea$Species <- factor(Narea$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))
morpho$Species <- factor(morpho$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))                        

plot1<-ggplot(morpho, aes(x=Species, y=area_cm))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(title = "Leaf size",
       y='Leaf size (cm-2)')+
  theme_bw()
plot2<-ggplot(Narea, aes(x=Species, y=LMA_gm2))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  #labs(
  #y = expression(V[cmax] ~ (mu * "mol" ~ m^{-2} ~ s^{-1}))
  #) +
  labs(title = "LMA",
       y='LMA (gm-2)')+
  theme_bw()
plot3<-ggplot(Narea, aes(x=Species, y=Nmass))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  #labs(
  #y = expression(V[cmax] ~ (mu * "mol" ~ m^{-2} ~ s^{-1}))
  #) +
  labs(title = "Nmass",
       y='Nmass (g/m2)')+
  theme_bw()
plot4<-ggplot(Narea, aes(x=Species, y=CNmass))+
  geom_boxplot(aes(color=Treatment))+
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  #labs(
  #y = expression(V[cmax] ~ (mu * "mol" ~ m^{-2} ~ s^{-1}))
  #) +
  labs(title = "C:N ratio",
       y='C:N ratio')+
  theme_bw()

combined_plot <- plot1 + plot2 + plot3 + plot4 +
  plot_layout(ncol = 2)
print(combined_plot)

#Stats leaf area
morpho$log_area_m <- log(morpho$area_m)
Narea$log_LMA <- log(Narea$LMA_gm2)
Narea$log_Nmass <- log(Narea$Nmass)
Narea_clean$log_CNmass <- log(Narea_clean$CNmass)

kruskal.test(log_area_m ~ Species, data = morpho)
kruskal.test(log_area_m ~ Treatment, data = morpho)
dunnTest(log_area_m ~ Treatment, data = morpho, method = "bonferroni")
subset <- subset(morpho, Species == "Borlotti")
wilcox.test(log_area_m ~ Treatment, data = subset)

#Stats C:N Ratio
model<- lm(log(CNmass_mg_g) ~ Species*Treatment, data = Narea_clean)

Narea_clean <- Narea[-60, ]
Narea_clean <- Narea_clean[-69, ]

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Anova(model, type=2)

Narea_clean$log_CNmass<-log(Narea_clean$CNmass_mg_g)
model <- lm(log_CNmass ~ Species*Treatment, data = Narea_clean, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=3)

eta_squared <- etaSquared(model)
print(eta_squared)

#Posthoc
emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#Summary table
summary_table <- morpho %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean = mean(area_m, na.rm = TRUE),
    sd = sd(area_m, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

area_wide <- summary_table %>%
  select(Species, Treatment, mean) %>%
  pivot_wider(names_from = Treatment, values_from = mean)

area_wide <- area_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, area_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

#Stats LMA
Narea$log_CN <- log(Narea$CNmass)
Narea_clean$log_CNmass <- log(Narea_clean$CNmass)

model<- lm(LMA_gm2~ Species*Treatment, data = Narea_clean)
model<- lm(log_CN~ Species*Treatment, data = Narea_clean)

model<- lm(log(CNmass)~ Species*Treatment, data = Narea_clean)

model<- lm(Nmass~ Species*Treatment, data = Narea_clean)


Narea_clean <- Narea[-10, ]
Narea_clean <- Narea_clean[-56, ]

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Anova(model, type=2)

model <- lm(LMA_gm2 ~ Species*Treatment, data = Narea_clean, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=3)

eta_squared <- etaSquared(model)
print(eta_squared)

#Posthoc
emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")
emm <- emmeans(model, ~ Species | Treatment)
pairs(emm, adjust = "tukey")

#Summary table
summary_table <- Narea_clean %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_LMA = mean(Nmass, na.rm = TRUE),
    sd_LMA = sd(Nmass, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

area_wide <- summary_table %>%
  select(Species, Treatment, mean_LMA) %>%
  pivot_wider(names_from = Treatment, values_from = mean_LMA)

area_wide <- area_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, area_wide %>% select(Species, percent_change), by = "Species")

print(final_table)

############################Asat#############################################
dataset <- read_excel("~/Data_masterfile.xlsx", 
                    sheet = "Asat")

#Prepare dataset
dataset <- dataset %>%
  filter(Amax != "NA")  
dataset <- dataset %>%
  mutate(Amax = as.numeric(Amax))
dataset <- dataset %>%
  mutate(Species = as.factor(Species)) 
dataset <- dataset %>%
  mutate(Treatment = as.factor(Treatment)) 
dataset <- dataset %>%
  mutate(Measurement_CO2 = as.factor(Measurement_CO2)) 
dataset <- dataset %>%
  mutate(Amax = as.numeric(Amax)) 

#Figure to check
ggplot(dataset, aes(x = Species, y = Amax)) +
  geom_boxplot(aes(linetype = Treatment)) +
  facet_wrap(~Measurement_CO2)+
  labs(
    title = "Asat",
    x = "Species",
    y = expression(paste("A (", mmol ~ m^{-2} ~ s^{-1}, ")"))
  )+
  theme_bw()

dataset$Combined <- paste0("M", dataset$Measurement_CO2, "-T", dataset$Treatment)
dataset$Combined <- factor(dataset$Combined, levels = c("MAC-TAC", "MAC-THC", "MHC-THC"))

annotation_data <- data.frame(
  x = c(1, 2, 3),
  y = rep(-0.5, 3),
  label = c("400", "1000", "1000")
)

#Figure 1
ggplot(dataset, aes(x = Combined, y = Amax)) +
  geom_boxplot(aes(color = Treatment)) +
  geom_point(aes(color = Treatment), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  facet_grid(~ Species) +
  scale_x_discrete(
    name = "Measurement CO2",
    labels = c("400", "400", "1000")
  ) +
  theme(axis.text.x = element_text(size = 10)) +
  ylab(expression(A[sat] ~ (mu * mol ~ CO[2] ~ m^{-2} ~ s^{-1}))) +
  theme_bw()+
  ggtitle(expression(A[sat] ~ "measurements per species, treatment, and measurement CO2 level"))+
  geom_text(data = annotation_data, aes(x = x, y = y, label = label), size = 4)+
  labs(color = "Growth CO2")


#Stats
dataset_400 <- subset(dataset, Condition_Treatment == 'Amax_native_AC' | Condition_Treatment == 'Amax_400')
dataset_native<-subset(dataset, Condition=='Amax_native')

#Stats Asat native
model<- lm(Amax ~ Species * Treatment, data = dataset_native)

outlierTest(model)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)

Anova(model, type=2)
model<- lm(Amax ~ Species * Treatment, data = dataset_native, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=3)
eta_squared <- etaSquared(model)
print(eta_squared)

#Posthoc
emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")

#Summary table
summary_table <- dataset_native %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_Asat = mean(Amax, na.rm = TRUE),
    sd_Asat = sd(Amax, na.rm = TRUE),
  ) %>%
  ungroup()

Asat_wide <- summary_table %>%
  select(Species, Treatment, mean_Asat) %>%
  pivot_wider(names_from = Treatment, values_from = mean_Asat)

Asat_wide <- Asat_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, Asat_wide %>% select(Species, percent_change), by = "Species")

#Stats Asat 400
dataset_400 <- dataset_400%>%
  filter(Species != "Buckwheat")

model<- lm(Amax ~ Species * Treatment, data = dataset_400)

qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)
outlierTest(model)

Anova(model, type=2)
model<- lm(Amax ~ Species * Treatment, data = dataset_400, contrasts=list(Species=contr.sum, Treatment=contr.sum))
eta_squared <- etaSquared(model)
print(eta_squared)
Anova(model, type=3)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")

#Summary table
summary_table <- dataset_400%>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_Asat = mean(Amax, na.rm = TRUE),
  ) %>%
  ungroup()

print(summary_table)

Asat_wide <- summary_table %>%
  select(Species,Treatment, mean_Asat) %>%
  pivot_wider(names_from = Treatment, values_from = mean_Asat)

Asat_wide <- Asat_wide %>%
  mutate(
    percent_decrease_Asat = 100 * (HC - AC) / HC
  )

final_table <- left_join(summary_table, Asat_wide %>% select(Species, percent_decrease_Asat), by = "Species")

print(final_table)

############################Gsmax###################################################

dataset_gsmax<- read_excel("~/Data_masterfile.xlsx", 
                    sheet = "gsmax")

dataset_gs<- read_excel("~/Data_masterfile.xlsx", 
                           sheet = "GasExchange")

dataset_gsmax$gsmax_total <- as.numeric(dataset_gsmax$gsmax_total)

merged<- merge(dataset_gsmax, dataset_gs, 
                by = c("Species", "Treatment", "Sample"), all=TRUE) 

merged$gsgsmax_gop <- (merged$gop / merged$gsmax_total)
merged$gsgsmax_gint <- (merged$gs_int / merged$gsmax_total)

merged_long <- pivot_longer(merged,
                            cols = c(gsgsmax_gop, gsgsmax_gint),
                            names_to = "measure",
                            values_to = "value")
merged_long_ab<-subset(merged_long, Side =='Abaxial')
merged_long_ad<-subset(merged_long, Side =='Adaxial')

merged_long$measure <- factor(
  merged_long$measure,
  levels = c("gsgsmax_gop", "gsgsmax_gint")
)

merged_long$Species <- factor(merged_long$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))

#Figure to check
ggplot(merged_long, aes(x = measure, y =
                          value, color = Treatment)) +
  geom_boxplot() +
  facet_wrap(~Species, scales = "free_y", 
             labeller = labeller(Condition = c("gsgsmax_gop" = "gs(op)/gsmax", 
                                               "gsgsmax_gint" = "gs(int)/gsmax"
             ))) +
  labs(
    x = "Species",
    y = expression(paste("gs (", mmol ~ m^{-2} ~ s^{-1}, ")"))
  ) +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 12, face = "bold")
  )

dataset_gsop <- merged_long %>%
  filter(measure == "gsgsmax_gop")
dataset_gsint <- merged_long %>%
  filter(measure == "gsgsmax_gint")

#Set species order
dataset_gsmax$Species <- factor(dataset_gsmax$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))
dataset_gsop$Species <- factor(dataset_gsop$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))
dataset_gsint$Species <- factor(dataset_gsint$Species, levels = c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize"))

#Figure 5
plot_gsmax<-ggplot(dataset_gsmax, aes(x = Species, y = gsmax_total)) +
  geom_boxplot(aes(color = Treatment)) +
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  labs(
    x = "Species",
    y = expression(paste("gsmax (mol*m-2*s-1)")),
    fill = "Treatment"     # <-- And here
  )+
  theme_bw()+
  scale_fill_manual(values = c( "#7C4D79", "#E9BFDD","#2E5B88", "#B9DDF1"))+
  scale_y_continuous(trans='log10')
plot_ratio<-ggplot(dataset_gsmax, aes(x = Species, y = stomatal_ratio_UT)) +
  geom_boxplot(aes(color=Treatment)) +
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  labs(
    x = "Species",
    y = expression(paste("Stomatal ratio")),
    fill = "Treatment"     # <-- And here
  )+
  theme_bw()+
  scale_fill_manual(values = c( "#7C4D79", "#E9BFDD","#2E5B88", "#B9DDF1"))

plot_gsgsmax1<-ggplot(dataset_gsop, aes(x = Species, y = value)) +
  geom_boxplot(aes(color = Treatment)) +
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    x = "Species",
    y = expression(paste("gs:gsmax ratio"))   # <-- And here
  )+
  theme_bw()+
  ylim(0,0.4)+
  scale_fill_manual(values = c( "#7C4D79", "#E9BFDD","#2E5B88", "#B9DDF1"))
plot_gsgsmax2<-ggplot(dataset_gsint, aes(x = Species, y = value)) +
  geom_boxplot(aes(color = Treatment)) +
  #geom_point(aes(color = "grey"), alpha = 0.4, position = position_jitterdodge(jitter.width = 0)) +
  geom_point(aes(color=Treatment), alpha=0.4, position = position_jitterdodge(jitter.width = 0),)+
  labs(
    x = "Species",
    y = expression(paste("gs:gsmax ratio"))
  )+
  ylim(0,0.4)+
  theme_bw()

combined_plot <- plot_gsmax + plot_ratio + plot_gsgsmax1 + plot_gsgsmax2 +
  plot_layout(ncol=2)
print(combined_plot)


#Stats gsmax
model<-lm(log(gsmax_total) ~ Species * Treatment, data=dataset_gsmax)

outlierTest(model)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)

gsmax_clean <- dataset_gsmax[-74, ]

model<-lm(log(gsmax_total) ~ Species * Treatment, data=gsmax_clean)

kruskal.test(log(gsmax_total) ~ Species, data = gsmax_clean)
kruskal.test(log(gsmax_total) ~ Treatment, data = gsmax_clean)

dunn_results <- lapply(split(gsmax_clean, gsmax_clean$Species), function(df) {
  dunnTest(log(gsmax_total)~ Treatment, data = df, method = "bonferroni")
})

names(dunn_results) <- unique(gsmax_clean$Species)
print(dunn_results)


#Summary table#
summary_table <- merged %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_gsmax = mean(gsmax_total, na.rm = TRUE),
    sd_gsmax = sd(gsmax_total, na.rm = TRUE),

  ) %>%
  ungroup()

gsmax_wide <- summary_table %>%
  select(Species, Treatment, mean_gsmax) %>%
  pivot_wider(names_from = Treatment, values_from = mean_gsmax)

gsmax_wide <- gsmax_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)

final_table <- left_join(summary_table, gsmax_wide %>% select(Species, percent_change), by = "Species")
print(final_table)


#Stats stomatal ratio
merged_clean <- merged %>%
  filter(!is.na(stomatal_ratio_UT))

model<-lm(stomatal_ratio_UT ~ Species * Treatment, data=merged)

outlierTest(model)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)

Anova(model, type=2)
model<-lm(stomatal_ratio_UT ~ Species * Treatment, data=merged, contrasts=list(Species=contr.sum, Treatment=contr.sum))
Anova(model, type=3)

eta_squared <- etaSquared(model)
print(eta_squared)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")

#summary table#
summary_table <- merged %>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_ratio = mean(stomatal_ratio_UT, na.rm = TRUE),
    sd_gsmax = sd(stomatal_ratio_UT, na.rm = TRUE),
    
  ) %>%
  ungroup()
ratio_wide <- summary_table %>%
  select(Species, Treatment, mean_ratio) %>%
  pivot_wider(names_from = Treatment, values_from = mean_ratio)
ratio_wide <- ratio_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)
final_table <- left_join(summary_table, ratio_wide %>% select(Species, percent_change), by = "Species")
print(final_table)

#stats gs:gsmax gs(op)
model<- lm(log_gop_gsmaxtotal ~ Species*Treatment, data = merged)

outlierTest(model)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)

merged$log_gop_gsmaxtotal <- log(merged$gop_gsmaxtotal)

Anova(model, type=2)
eta_squared <- etaSquared(model)
print(eta_squared)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")

#summary table#
summary_table <- merged%>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_gop = mean(gop_gsmaxtotal, na.rm = TRUE),
    sd_gop = sd(gop_gsmaxtotal, na.rm = TRUE),
  ) %>%
  ungroup()
gop_wide <- summary_table %>%
  select(Species, Treatment, mean_gop) %>%
  pivot_wider(names_from = Treatment, values_from = mean_gop)
gop_wide <- gop_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)
final_table <- left_join(summary_table, gop_wide %>% select(Species, percent_change), by = "Species")
print(final_table)

#stats gs:gsmax gs(int)
model<- lm(log_gsgsmax_gint ~ Species*Treatment, data = merged)

outlierTest(model)
qqnorm(residuals(model))
qqline(residuals(model))
shapiro.test(rstandard(model))
leveneTest(model)
check_normality(model)

merged$log_gsgsmax_gint <- log(merged$gsgsmax_gint)

Anova(model, type=2)
eta_squared <- etaSquared(model)
print(eta_squared)

emm <- emmeans(model, ~ Treatment | Species)
pairs(emm, adjust = "tukey")

#Summary table#
summary_table <- merged%>%
  group_by(Species, Treatment) %>%
  dplyr::summarise(
    mean_gop = mean(gsgsmax_gint, na.rm = TRUE),
    sd_gop = sd(gsgsmax_gint, na.rm = TRUE),
  ) %>%
  ungroup()
gop_wide <- summary_table %>%
  select(Species, Treatment, mean_gop) %>%
  pivot_wider(names_from = Treatment, values_from = mean_gop)
gop_wide <- gop_wide %>%
  mutate(
    percent_change = 100 * (HC - AC) / AC)
final_table <- left_join(summary_table, gop_wide %>% select(Species, percent_change), by = "Species")
print(final_table)

############################cica modelled##################################################
dataset <- read_excel("~/Data_masterfile.xlsx", 
                              sheet = "cica_simulation")

#Gop_native
dataset <- dataset[!is.na(dataset$Species), ]
dataset <- dataset[!is.na(dataset$gs_op), ]
dataset <- dataset[!is.na(dataset$Vcmax), ]

dataset_calc_gop <- data.frame(matrix(ncol = 0, nrow = 0))

for (index in seq_along(dataset$Vcmax)) {
  i <- dataset$Vcmax[index]
  j <- dataset$Jmax[index]
  k <- dataset$gs_op[index]
  Treatment <- dataset$Treatment[index]
  Species <- dataset$Species[index] 
  Sample <- dataset$Sample[index]   
  
  if (Treatment == "HC") {
    Ca <- 1000
  } else if (Treatment == "AC") {
    Ca <- 400
  } else {
    stop("Error") 
  }
  
  calc <- Photosyn(Ca = Ca, PPFD = 700, Tleaf = 30, Vcmax = i, Jmax = j, GS=k)
  
  calc$Species <- Species
  calc$Sample <- Sample
  calc$Treatment <- Treatment
  
  dataset_calc_gop <- rbind(dataset_calc_gop, calc)
}

dataset_calc_gop$cica_ratio <- dataset_calc_gop$Ci / dataset_calc_gop$Ca

ggplot(dataset_calc_gop, aes(x=Species, y=cica_ratio))+
  geom_boxplot(aes(color=Treatment))+
  ggtitle("cica gop midday modelled")+
  labs(x="Species", y="cica")+
  theme_bw()

#ci:ca with gs(int)
dataset <- read_excel("~/Data_masterfile.xlsx", 
                      sheet = "cica_simulation")

#Gop_native
dataset <- dataset[!is.na(dataset$Species), ]
dataset <- dataset[!is.na(dataset$gs_int), ]
dataset <- dataset[!is.na(dataset$Vcmax), ]

dataset_calc_AUC <- data.frame(matrix(ncol = 0, nrow = 0))

for (index in seq_along(dataset$Vcmax)) {
  if (is.na(dataset$Vcmax[index])) {
    next
  }
  
  i <- dataset$Vcmax[index]
  j <- dataset$Jmax[index]
  m <- dataset$gs_int[index]
  Treatment <- dataset$Treatment[index]
  Species <- dataset$Species[index]
  Sample <- dataset$Sample[index]
  
  if (Treatment == "HC") {
    Ca <- 1000
  } else if (Treatment == "AC") {
    Ca <- 400
  } else {
    stop("Error")
  }
  
  calc <- Photosyn(Ca = Ca, PPFD = 700, Tleaf = 30, Vcmax = i, Jmax = j, GS=m)
  

  calc$Species <- Species
  calc$Sample <- Sample
  calc$Treatment <- Treatment
  
  dataset_calc_AUC <- rbind(dataset_calc_AUC, calc)
}

dataset_calc_AUC$cica_ratio <- dataset_calc_AUC$Ci / dataset_calc_AUC$Ca

ggplot(dataset_calc_AUC, aes(x=Species, y=cica_ratio))+
  geom_boxplot(aes(color=Treatment))+
  ggtitle("cica gs(int) modelled")+
  labs(x="Species", y="cica")+
  theme_bw()+
  ylim(0,1)

combined_cica$Method <- factor(combined_cica$Method)
combined_cica$Treatment <- factor(combined_cica$Treatment)

#Combine cicas
combined_cica <- bind_rows(
  dataset_calc_gop %>% mutate(Method = "gop_midday"),
  dataset_calc_AUC %>% mutate(Method = "gs_int")
)

combined_cica$Method[combined_cica$Method == "gop_midday"] <- "gs(op)"
combined_cica$Method[combined_cica$Method == "gs_int"] <- "gs(avg)"

#Plots
ggplot(combined_cica, aes(x = Species, y = cica_ratio, color = Method)) +
  geom_boxplot(aes(group = interaction(Species, Method)),
               position = position_dodge(width = 0.8)) +
  facet_wrap(~Treatment) +
  theme_bw() 

#Set species order
combined_cica$Species <- as.character(combined_cica$Species)

# Rename Borlotti to Common bean
combined_cica$Species[combined_cica$Species == "Borlotti"] <- "Common bean"

# Set factor and order
combined_cica$Species <- factor(
  combined_cica$Species,
  levels = c("Common bean", "Buckwheat", "Soybean", "Wheat", "Maize")
)

ggplot(combined_cica, aes(x = Species, y = cica_ratio, fill = Method)) +
  geom_boxplot(
    aes(group = interaction(Species, Method)),
    position = position_dodge(width = 0.8),
  ) +
  geom_point(
    aes(group = interaction(Species, Method)),
    position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15),
    alpha = 0.3
  ) +
  theme_bw() +
  labs(x="Species", y="ci:ca ratio", title="Simulated ci:ca ratios using gs(op) or gs(avg) per treatment ")+
  ylim(0,1)+
  facet_wrap(~Treatment)

# Create a combined variable
combined_cica <- combined_cica %>%
  mutate(Method_Treatment = paste(Method, Treatment, sep = "_"))

combined_cica$Method_Treatment <- factor(combined_cica$Method_Treatment)

# Plots
ggplot(combined_cica, aes(x = Species, y = cica_ratio, color = Method_Treatment)) +
  geom_boxplot(
    aes(group = interaction(Species, Method_Treatment)),
    position = position_dodge(width = 0.8),
    outlier.shape = NA
  ) +
  geom_point(
    aes(group = interaction(Species, Method_Treatment)),
    position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15),
    alpha = 0.6
  ) +
  theme_bw() +
  labs(
    x = "Species",
    y = "ci:ca ratio",
    title = "ci:ca ratios by Treatment and Method",
    color = "Method - Treatment"
  ) +
  ylim(0,1)


############################Response ratios###################################

Aci <- read_excel("~/UWA_PCAFile.xlsx",
                  sheet = "ACi")
Photosynthesis <- read_excel("~/UWA_PCAFile.xlsx",
                             sheet = "Photosynthesis")
Morphology <- read_excel("~/UWA_PCAFile.xlsx",
                         sheet = "Morphology")
Chi <- read_excel("~/UWA_PCAFile.xlsx",
                  sheet = "Chi")
Gsmax <- read_excel("~/UWA_PCAFile.xlsx",
                    sheet = "Gsmax")

merged <- merge(Aci, Photosynthesis, 
                by = c("Species", "Treatment", "Sample"), all=TRUE)

merged <- merge(merged, Morphology, 
                by = c("Species", "Treatment", "Sample"), all=TRUE)
merged <- merge(merged, Chi, 
                by = c("Species", "Treatment", "Sample"), all=TRUE)
merged <- merge(merged, Gsmax, 
                by = c("Species", "Treatment", "Sample"), all=TRUE)


numeric_cols <- names(merged)[5:ncol(merged)][sapply(merged[5:ncol(merged)], is.numeric)]


merged$Jmax_Vcmax <- merged$Jmax / merged$Vcmax
merged$log_Jmax_Vcmax <- log10(merged$Jmax_Vcmax)

df_avg <- merged %>%
  dplyr::group_by(Species, Treatment) %>%
  dplyr::summarise(
    # Average numeric columns
    across(all_of(numeric_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

df_long <- pivot_wider(df_avg, names_from=Treatment, values_from=where(is.numeric))

df_long_avg <- df_long %>%
  pivot_longer(
    cols = where(is.numeric),
    names_to = "Treatment",
    values_to = "Trait"
  )

numeric_cols <- names(merged)[5:ncol(merged)][sapply(merged[5:ncol(merged)], is.numeric)]


colnames(merged)
cols_to_select <- c("Species", "Treatment", "Vcmax", "Jmax", "gs_op", "LMA_gm2", 
                    "isotope_chi","gsmax_total", "N_area","Amax_native", "cica", 
                    "Cnmass_mg_g", "Area_m", "gop_gsmaxtotal", "Jmax_Vcmax", "Stomatal_ratio")

cols_to_select[!cols_to_select %in% colnames(merged)]
merged <- merged[, c("Species", "Treatment", "Vcmax", "Jmax", "Jmax_Vcmax", "gs_op", "LMA_gm2", "isotope_chi","gsmax_total","Stomatal_ratio", "N_area","Amax_native", "cica", "Cnmass_mg_g", "Area_m", "gop_gsmaxtotal")]

merged_c3 <- merged %>%
  dplyr::filter(Species != "Maize")
merged_c4 <- merged %>%
  dplyr::filter(Species == "Maize")

trait_cols <-  c( "Vcmax", "Jmax", "gs_op","Stomatal_ratio", "Jmax_Vcmax", "gop_gsmaxtotal", "LMA_gm2", "isotope_chi","gsmax_total", "N_area","Amax_native", "cica", "Cnmass_mg_g", "Area_m")
#Pivot data to long format
long_df <- merged %>%
  pivot_longer(cols = all_of(trait_cols),
               names_to = "Trait", values_to = "Value")


#Mean & SE per species×treatment×trait
species_trait_means <- long_df %>%
  dplyr::group_by(Species, Trait, Treatment) %>%
  dplyr::summarise(
    mean = mean(Value, na.rm=TRUE),
    se   = sd(Value, na.rm=TRUE)/sqrt(n()),
    .groups = "drop"
  )



#Pivot to wide for response ratio per species
wide_means <- species_trait_means %>%
  select(Species, Trait, Treatment, mean, se) %>%
  pivot_wider(names_from = Treatment, values_from = c(mean, se))

#RR per species×trait
species_rr <- wide_means %>%
  dplyr::mutate(RR = log10(mean_HC / mean_AC)) # Use your treatment column names

species_rr_no_maize <- species_rr %>%
  dplyr::filter(Species != "Maize")

#Mean & SE of RR across species for each trait
rr_summary_all <- rr_species_points %>%
  dplyr::group_by(Trait) %>%
  dplyr::summarise(
    mean_RR = mean(RR, na.rm = TRUE),
    se_RR   = sd(RR, na.rm = TRUE) / sqrt(n()),
    n_species = n(),
    .groups = "drop"
  )

rr_summary_overall <- rr_summary %>%
  dplyr::group_by(Trait) %>%
  dplyr::summarise(
    mean_RR = mean(mean_RR, na.rm = TRUE),
    se_RR = se_RR,
    Species = "Mean across species"   # dummy label for plotting
  )

rr_summary_all <- species_rr_no_maize %>%
  dplyr::group_by(Trait) %>%
  dplyr::summarise(
    mean_RR = mean(RR, na.rm = TRUE),
    se_RR   = sd(RR, na.rm = TRUE) / sqrt(n()),
    n_species = n(),
    .groups = "drop"
  )


rr_summary_all <- rr_summary_all %>%
  mutate(
    TraitClass = case_when(
      Trait %in% c("Vcmax", "Jmax", "N_area", "Jmax_Vcmax") ~ "Photosynthetic biochemistry",
      Trait %in% c("LMA_gm2", "Cnmass_mg_g", "Area_m") ~ "Morphology",
      Trait %in% c("gs_op", "gsmax_total", "gop_gsmaxtotal", "Stomatal_ratio") ~ "Stomatal conductance",
      Trait %in% c("Amax_native", "isotope_chi", "cica") ~ "Photosynthesis",
      TRUE ~ "Other"
    ),
    TraitClass = factor(TraitClass,
                        levels = c("Photosynthesis",
                                   "Photosynthetic biochemistry",
                                   "Stomatal conductance",
                                   "Morphology"))
  )


desired_order <- c("Amax_native","cica","isotope_chi","Vcmax","Jmax",
                   "Jmax_Vcmax","N_area","gs_op","gsmax_total","gop_gsmaxtotal",
                   "Stomatal_ratio","Area_m","LMA_gm2","Cnmass_mg_g")

rr_summary_all$Trait <- factor(rr_summary_all$Trait, levels = rev(desired_order))
desired_species_order <- c("Borlotti", "Buckwheat", "Soybean", "Wheat", "Maize", "Optimal", "Optimal_AC_VPD")

class_colors <- c(
  "Photosynthesis" = "black",
  "Photosynthetic biochemistry" = "red",
  "Stomatal conductance" = "dodgerblue1",
  "Morphology" = "springgreen3"
)

species_rr_plot <- rr_summary %>%
  filter(
    !(Species == "Maize" & Trait %in% c("cica", "Vcmax", "Jmax", "Jmax_Vcmax"))
  ) %>%
  mutate(
    Species = factor(Species, levels = desired_species_order),
    Trait = factor(Trait, levels = rev(desired_order))
  )

trait_labels <- c(
  "cica" = expression(underline(c[i]:c[a]~"ratio")),
  "Amax_native" = expression(underline(A[sat])),
  "Vcmax" = expression(underline(V[cmax])),
  "Jmax" = expression(underline(J[max])),
  "Jmax_Vcmax" = expression(J[max]:V[cmax]~"ratio"),
  "LMA_gm2" = "LMA",
  "N_area" = expression(underline(N[area])),
  "Cnmass_mg_g" = expression(underline("C:N ratio")),
  "gs_op" = expression(underline(g[s(op)])),
  "gsmax_total" = expression(underline(g[smax])),
  "gop_gsmaxtotal" = expression(g[s(op)]:g[smax]),
  "isotope_chi" = expression(underline("Isotope chi")),
  "Ci_av.x" = "Ci",
  "Area_m" = expression(underline("Leaf size")),
  "Stomatal_ratio" = "Stomatal ratio"
)

#Plot
ggplot() +
  geom_errorbarh(
    data = rr_summary_all,
    aes(y = Trait,
        xmin = mean_RR - se_RR,
        xmax = mean_RR + se_RR,
        color = TraitClass),
    height = 0.4,
    linewidth = 1.1,
    alpha = 0.5
  ) +
  
  geom_point(
    data = rr_summary_all,
    aes(y = Trait, x = mean_RR, color = TraitClass),
    size = 3,
    shape = 16,
    alpha=0.5
  ) +
  
  scale_color_manual("Trait class", values = class_colors) +
  
  ggnewscale::new_scale_color() +
  
  geom_point(
    data = species_rr_plot,
    aes(y = Trait, x = mean_RR, shape = Species),
    color = "black",
    size = 2
  ) +
  
  scale_shape_manual(
    name = "Species",
    values = c(
      "Borlotti" = 15,
      "Buckwheat" = 16,
      "Soybean" = 17,
      "Wheat" = 18,
      "Maize" = 25,
      "Optimal" = 4,
      "Optimal_AC_VPD" = 8
    )
  ) +
  
  scale_y_discrete(labels = trait_labels) +
  labs(
    x = "log10 response ratio (HC / AC)",
    y = "Trait",
    shape = "Species",
    title= "Response ratios per trait"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40")+
  
  theme_bw()

#Combine with PCA below for figure 6
combined_plot <- plot_RR + plot_PCA + plot_layout(ncol = 2)
print(combined_plot)

############################PCA##############################################
library("devtools")
install_github("kassambara/factoextra")
library("factoextra")

deltas <- read_excel("~/Data_masterfile.xlsx", 
                     sheet = "PCA_delta_values")

deltas[ , -1] <- log10(deltas[ , -1])

deltas <- deltas[, c("Species", "Vcmax", "Jmax","Amax_native", "gs_op", "gsmax_total", "cica", "Area_m", "N_area", "Cnmass_mg_g")]
deltas<-subset(deltas, Species!='Maize')
deltas <- na.omit(deltas)

numerical_data <- deltas[,2:10]
head(numerical_data)

data_normalized <- scale(numerical_data)
head(data_normalized)
biplot(data.pca, scale = 0)
data.pca <- prcomp(data_normalized, center = TRUE, scale. = TRUE)
summary(data.pca)

fviz_pca_var(data.pca, col.var = "black")
fviz_cos2(data.pca, choice = "var", axes = 1:2)
fviz_cos2(data.pca, choice = "var", axes = 2:2)
data.pca$rotation[, 1:2]
data.pca$rotation

# Get loadings for PC1 and PC2
loadings <- data.pca$rotation[, 1:2]

pc1_sorted <- sort(loadings[, "PC1"], decreasing = TRUE)
pc1_sorted

pc2_sorted <- sort(loadings[, "PC2"], decreasing = TRUE)
pc2_sorted

loadings<-rbind(pc1_sorted, pc2_sorted)

trait_groups <- c("Photosynthetic biochemistry","Photosynthetic biochemistry","Photosynthesis", "Stomatal conductance", "Stomatal conductance", "Photosynthesis","Morphology","Photosynthetic biochemistry", "Morphology")

names(trait_groups) <- colnames(data_normalized)  # Ensure the order matches your data
trait_groups <- factor(trait_groups, levels = c("Photosynthesis","Photosynthetic biochemistry", "Stomatal conductance", 
                                                "Morphology"))

trait_labels <- c(
  "cica"  = "ci:ca ratio",
  "Amax_native" = "Asat",
  "Vcmax"     = "Vcmax",
  "Jmax"        = "J1000",
  "N_area"    = "Narea",
  "CN_ratio"      = "C:N ratio",
  "gs_op"  = "gs(op)",
  "gsmax_total" = "gsmax",
  "Area_m" = "Leaf size",
  "Cnmass_mg_g" = "C:N ratio",
  "LMA_gm2" = "LMA"
)

new_var_names <- trait_labels[rownames(data.pca$rotation)]
new_var_names[is.na(new_var_names)] <- rownames(data.pca$rotation)[is.na(new_var_names)]
rownames(data.pca$rotation) <- new_var_names

fviz_pca_var(
  data.pca,
  col.var = trait_groups,
  palette = c('black',"red", "dodgerblue1","springgreen3"),
  legend.title = "Trait category",
  labelsize = 4,
  repel = TRUE,
  title = "PCA on the C3 species response ratios",
  axes = c(1,2)
) 

#Combine with RR for figure 6
combined_plot <- plot_RR + plot_PCA + plot_layout(ncol = 2)
print(combined_plot)


