#NUDI - GLM Analysis

library(MASS)          # glm.nb (Negative Binomial)
library(pscl)          # zeroinfl (Zero Inflated models)
library(performance)   # check_overdispersion, compare_performance
library(ggplot2)       # graphs
library(DHARMa)        # residual simulation

#ABUNDANCE MODEL
cat("\n=== STATISTIC OF ABUNDANCE - ABU ===\n")
summary(NUDI2$ABU)

prop_zero <- mean(NUDI$ABU == 0, na.rm = TRUE)
cat("\nZero proportion in ABU:", round(prop_zero, 3), "\n")

ggplot(NUDI, aes(x = ABU)) +
  geom_histogram(binwidth = 1, fill = "steelblue", alpha = 0.7) +
  labs(title = "Distribution of variable ABU (count)",
       x = "ABU (Abundance)", y = "Frequence") +
  theme_minimal()

#Variables tests - association
cor.test(NUDI2$TEMP, NUDI2$SAL, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$Depth, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$QDOM, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$TEMP, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$SAL, NUDI2$Depth, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$QDOM, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$SAL, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$Depth, NUDI2$QDOM, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$Depth, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$QDOM, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$QDOM, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$Nst, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$Nst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$MEst, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$MEst, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$MEst, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$MEst, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$MEst, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$MEst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$MDst, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$MDst, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$MDst, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$MDst, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$MDst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$Rst, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$Rst, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$Rst, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$Rst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$DPst, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$DPst, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$DPst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$SAstREL, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$SAstREL, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$RICSst, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$ABU, NUDI2$TEMP, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$SAL, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$Depth, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$QDOM, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$ABU, NUDI2$SIMSst, method = "pearson")

cor.test(NUDI2$RIC, NUDI2$TEMP, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$SAL, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$Depth, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$QDOM, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$Nst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$MEst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$MDst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$Rst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$DPst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$SAstREL, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$RICSst, method = "pearson")
cor.test(NUDI2$RIC, NUDI2$SIMSst, method = "pearson")

lam <- lm(NUDI2$RIC~NUDI2$BEACH)
lam <- lm(NUDI2$ABU~NUDI2$BEACH)

lam <- lm(NUDI2$TEMP~NUDI2$BEACH)
#
lam <- lm(NUDI2$RIC~NUDI2$TEMP)
lam <- lm(NUDI2$ABU~NUDI2$TEMP)
#
lam <- lm(NUDI2$SAL~NUDI2$BEACH)
#
lam <- lm(NUDI2$RIC~NUDI2$SAL)
lam <- lm(NUDI2$ABU~NUDI2$SAL)
#
lam <- lm(NUDI2$Depth~NUDI2$BEACH)
#
lam <- lm(NUDI2$RIC~NUDI2$Depth)
lam <- lm(NUDI2$ABU~NUDI2$Depth)
#
lam <- lm(NUDI2$QDOM~NUDI2$BEACH)
lam <- lm(NUDI2$Nst~NUDI2$BEACH)
lam <- lm(NUDI2$MEst~NUDI2$BEACH)
lam <- lm(NUDI2$MDst~NUDI2$BEACH)
#
lam <- lm(NUDI2$RIC~NUDI2$MDst)
lam <- lm(NUDI2$ABU~NUDI2$MDst)
#
lam <- lm(NUDI2$Rst~NUDI2$BEACH)
lam <- lm(NUDI2$DPst~NUDI2$BEACH)
lam <- lm(NUDI2$SAstREL~NUDI2$BEACH)
lam <- lm(NUDI2$RICSst~NUDI2$BEACH)
#
lam <- lm(NUDI2$RIC~NUDI2$RICSst)
lam <- lm(NUDI2$ABU~NUDI2$RICSst)
#
lam <- lm(NUDI2$SIMSst~NUDI2$BEACH)
summary(lam)

# ============================================================
# TABELLA 1+2: Regressioni lineari semplici per ABU e RIC
# Mostra R², coefficiente, p-value per ogni predittore
# ============================================================

# Lista di tutti i predittori (escludendo BEACH che è fattore)
predictors <- c("BEACH", "TEMP", "SAL", "Depth", "QDOM", "Nst", "MEst", "MDst", 
                "Rst", "DPst", "SAstREL", "RICSst", "SIMSst")

# Funzione per estrarre risultati da lm
get_lm_results <- function(data, response, predictor) {
  formula <- as.formula(paste(response, "~", predictor))
  model <- lm(formula, data = data)
  summary_m <- summary(model)
  
  data.frame(
    Response = response,
    Predictor = predictor,
    R_squared = round(summary_m$r.squared, 3),
    Coefficient = round(coef(summary_m)[2, 1], 3),
    P_value = coef(summary_m)[2, 4],
    Significance = ifelse(coef(summary_m)[2, 4] < 0.001, "***",
                          ifelse(coef(summary_m)[2, 4] < 0.01, "**",
                                 ifelse(coef(summary_m)[2, 4] < 0.05, "*", "ns")))
  )
}

# Applica per ABU e RIC
results_list <- list()
for (pred in predictors) {
  results_list[[length(results_list)+1]] <- get_lm_results(NUDI2, "ABU", pred)
  results_list[[length(results_list)+1]] <- get_lm_results(NUDI2, "RIC", pred)
}

# Unisci risultati
table_abundance_richness <- do.call(rbind, results_list)

# Formatta p-value per visualizzazione
table_abundance_richness$P_value_fmt <- ifelse(
  table_abundance_richness$P_value < 0.001, "<0.001",
  sprintf("%.3f", table_abundance_richness$P_value)
)

# Tabella finale
final_table_12 <- table_abundance_richness[, c("Response", "Predictor", "R_squared", 
                                               "Coefficient", "P_value_fmt", "Significance")]

# Visualizza
print(final_table_12)

# Salva come CSV
write.csv(final_table_12, "table_abundance_richness_regressions.csv", row.names = FALSE)

# Versione più bella con formattazione (se vuoi esportare in HTML/Word)
if (require(knitr)) {
  kable(final_table_12, format = "markdown", 
        caption = "Table 1: Simple linear regressions of ABU and RIC against each predictor",
        col.names = c("Response", "Predictor", "R²", "Coefficient", "p-value", "Signif."))
}

# Versione con formattazione condizionale dei p-value (per R Markdown/HTML)
if (require(DT)) {
  datatable(final_table_12,
            caption = "Table 1: Simple linear regressions of ABU and RIC against each predictor",
            options = list(pageLength = 24, dom = 'Bfrtip')) %>%
    formatStyle("P_value_fmt",
                backgroundColor = styleEqual(c("<0.001", "<0.01", "<0.05"), 
                                             c("#FF9999", "#FFCC99", "#FFFF99")))
}

# Installa se necessario
if (!require(writexl)) install.packages("writexl")

library(writexl)

# Crea lista di fogli
tables_list <- list( "Regressions_ABU_RIC" = final_table_12)

# Salva come Excel
write_xlsx(tables_list, "egressions_ABU_RIC.xlsx")

cat("✅ File 'statistical_tables.xlsx' creato!\n")


#MODELS
# Model 1: Poisson
mod_poisABU <- glm(ABU ~ BEACH + TEMP + SAL + Depth + QDOM + MDst + Rst + SAstREL 
                + SIMSst, family = poisson, data = NUDI2)

cat("\n=== DIAGNOSTICS FOR OVERDISPERSION ===\n")
overdisp_result <- tryCatch({
  check_overdispersion(mod_poisABU)
}, error = function(e) {
  cat("Erro no diagnóstico:", e$message, "\n")
  NULL
})
overdisp_result

drop1(mod_poisABU, test="Chi")
simulationOutput <- simulateResiduals(fittedModel = mod_poisABU)
plot(simulationOutput, asFactor = F)
#Residuals OK

#Model Selection Package MuMln
library(MuMIn)
options(na.action = "na.fail")
res <- dredge(mod_poisABU, trace=2)
summary(model.avg(res, revised.var=FALSE))
result <- dredge(mod_poisABU)
sw(result)

#59         3 -32.00 70.93  0.00   0.08 Rst + TEMP
library(sjPlot)
mod_ABU1 <- glm(ABU ~ TEMP + Rst, family = poisson, data = NUDI2)
drop1(mod_ABU1, test="Chi")
simulationOutputABU1 <- simulateResiduals(fittedModel = mod_ABU1)
plot(simulationOutputABU1, asFactor = F)
tab_model(mod_ABU1)
summary(mod_ABU1)
#0.45 Resid. OK

#459        4 -31.19 71.97  1.04   0.05 QDOM + Rst + TEMP
mod_ABU2 <- glm(ABU ~ QDOM + TEMP + Rst, family = poisson, data = NUDI2)
drop1(mod_ABU2, test="Chi")
simulationOutputABU2 <- simulateResiduals(fittedModel = mod_ABU2)
plot(simulationOutputABU2, asFactor = F)
tab_model(mod_ABU2)
summary(mod_ABU2)
#0.50 Resid. OK

#259        4 -31.62 72.83  1.90   0.03 Depth + Rst + TEMP
mod_ABU3 <- glm(ABU ~ Depth + TEMP + Rst, family = poisson, data = NUDI2)
drop1(mod_ABU3, test="Chi")
simulationOutputABU3 <- simulateResiduals(fittedModel = mod_ABU3)
plot(simulationOutputABU3, asFactor = F)
tab_model(mod_ABU3)
summary(mod_ABU3)
#0.47 Resid. OK



#RICHNESS MODEL
cat("\n=== STATISTIC OF RICHNESS - RIC ===\n")
summary(NUDI2$RIC)

prop_zero <- mean(NUDI$RIC == 0, na.rm = TRUE)
cat("\nZero proportion in RIC:", round(prop_zero, 3), "\n")

ggplot(NUDI, aes(x = RIC)) +
  geom_histogram(binwidth = 1, fill = "steelblue", alpha = 0.7) +
  labs(title = "Distribution of variable RIC (count)",
       x = "RIC (Richness)", y = "Frequence") +
  theme_minimal()

#MODELS
# Model 1: Poisson
mod_poisRIC <- glm(RIC ~ BEACH + TEMP + SAL + Depth + QDOM + MDst + Rst + SAstREL 
                + SIMSst, family = poisson, data = NUDI2)

cat("\n=== OVERDISPERSION DIAGNOSTICS ===\n")
overdisp_result <- tryCatch({
  check_overdispersion(mod_poisRIC)
}, error = function(e) {
  cat("Error in diagnostics:", e$message, "\n")
  NULL
})
overdisp_result

drop1(mod_poisRIC, test="Chi")
simulationOutputRIC <- simulateResiduals(fittedModel = mod_poisRIC)
plot(simulationOutputRIC, asFactor = F)
#Residuals No Graph 1No 2Ok

#Model Selection Package MuMln
options(na.action = "na.fail")
res <- dredge(mod_poisRIC, trace=2)
summary(model.avg(res, revised.var=FALSE))
result <- dredge(mod_poisRIC)
sw(result)
#Null model selected among good models


## GRAPHS ##
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(dplyr)


# Effect of temperature on abundance
p1 <- plot_model(mod_ABU3, type = "pred", terms = "TEMP", 
                 title = "Temperature effect on abundance",
                 axis.title = c("Standardized water temperature", "Expected abundance")) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(size = 14)) +
  scale_y_continuous(limits = c(0, 7)) 
  

# Effect of Rst on abundance
p2 <- plot_model(mod_ABU3, type = "pred", terms = "Rst", 
                 title = "Rock area range effect on abundance",
                 axis.title = c("Standardized rock area range (Rst)", "")) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(size = 14)) +
  scale_y_continuous(limits = c(0, 7)) 

p1 + p2

#temperature - beach
dati_boxplot <- NUDI[, c("BEACH", "TEMP", "SAL", "Depth")]
dati_boxplot <- na.omit(dati_boxplot)
dati_boxplot <- dati_boxplot %>%
  mutate(Depth = -Depth)
variabili <- c("TEMP", "SAL", "Depth")
titoli <- c("Water temperature (°C)", "Salinity", "Depth (m)")
etichette_y <- c("Water temperature (°C)", "Salinity", "Depth (m)")

colori <- c("#E69F00", "#56B4E9")  # Viola e verde-bluastro

for (i in seq_along(variabili)) {
  
  variabile <- variabili[i]
  titolo_y <- titoli[i]
  etichetta_y <- etichette_y[i]
  
  b <- ggplot(dati_boxplot, aes(x = BEACH, y = .data[[variabile]], fill = BEACH)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
    geom_jitter(width = 0.2, size = 2, alpha = 0.6, color = "black") +
    scale_fill_manual(values = colori) +
    scale_color_manual(values = colori) +
    labs(x = "Beach",
         y = etichetta_y) +
    theme_classic(base_size = 12) +  
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
  
  print(b)
  
}

