## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  echo       = TRUE,
  fig.align  = "center",
  out.width  = "85%",
  fig.width  = 5.5,
  fig.height = 4.0
)

## ----workflow, echo=FALSE, out.width="100%", fig.cap="Workflow of the rmsBMA package. Dashed arrows mark internal steps that are not called directly by the user."----
knitr::include_graphics("fig_workflow.png")

## ----eval=FALSE---------------------------------------------------------------
# install.packages("rmsBMA")

## -----------------------------------------------------------------------------

library(rmsBMA)

## ----eval=FALSE---------------------------------------------------------------
# ?migration_panel

## -----------------------------------------------------------------------------

migration_panel[1:10,1:7]

## -----------------------------------------------------------------------------

data <- data_preparation(migration_panel,
                         time = "Year_0",
                         id = "Pair_ID",
                         fixed_effects = TRUE,
                         effect = "twoway",
                         standardize = TRUE)
data[1:10,1:6]

## -----------------------------------------------------------------------------

data <- data_preparation(Trade_data,
                         standardize = TRUE)
data[1:10,1:6]

## ----eval=FALSE---------------------------------------------------------------
# ?Trade_data

## ----eval=FALSE---------------------------------------------------------------
# modelSpace10 <- model_space(Trade_data, M = 10, g = "Benchmark")

## ----eval=FALSE---------------------------------------------------------------
# modelSpace10_none <- model_space(Trade_data, M = 10, g = "None", HC = TRUE)

## ----eval=FALSE---------------------------------------------------------------
# modelSpace <- model_space(Trade_data_small, M = 7, g = "UIP")

## -----------------------------------------------------------------------------
modelSpace

## -----------------------------------------------------------------------------
summary(modelSpace)

## -----------------------------------------------------------------------------
set.seed(1)
mc3Space <- model_space(Trade_data, mc3 = TRUE, draws = 50000, burn = 25000, g = "UIP")

## -----------------------------------------------------------------------------
mc3_results <- bma(mc3Space, EMS = 5, round = 4)
mc3_results[[1]]

## -----------------------------------------------------------------------------
is.null(mc3_results[[3]])

## -----------------------------------------------------------------------------
mc3Space

## -----------------------------------------------------------------------------
exact_red   <- model_space(Trade_data_small, M = 5, g = "UIP")
exact_bma   <- bma(exact_red, EMS = 5, round = 6)

set.seed(4)
sampled_red <- model_space(Trade_data_small, M = 5, mc3 = TRUE,
                           draws = 50000, burn = 25000, g = "UIP")
sampled_bma <- bma(sampled_red, EMS = 5, round = 6)

round(cbind(Enumerated = exact_bma[[1]][, "PIP"],
            MC3        = sampled_bma[[1]][, "PIP"]), 4)

## ----include=FALSE------------------------------------------------------------
boundary_mass <- function(w, tab) sum(w[rowSums(tab[, 1:10, drop = FALSE]) == 5])
bm_exact <- boundary_mass(exact_bma[[10]][, 11], exact_bma[[10]])
bm_mc3   <- boundary_mass(sampled_red[[6]]$visits / sum(sampled_red[[6]]$visits),
                          sampled_bma[[10]])
nbd_size <- ifelse(rowSums(exact_bma[[10]][, 1:10]) < 5, 10, 5)
bm_uncor <- bm_exact * 5 / sum(exact_bma[[10]][, 11] * nbd_size)

## -----------------------------------------------------------------------------

bma_results <- bma(modelSpace, round = 3)

## -----------------------------------------------------------------------------
summary(bma_results)

## -----------------------------------------------------------------------------
coef(bma_results)

## -----------------------------------------------------------------------------

bma_results[[1]]

## -----------------------------------------------------------------------------

bma_results[[2]]

## -----------------------------------------------------------------------------

bma_results[[3]]

## -----------------------------------------------------------------------------

bma_results[[4]]

## -----------------------------------------------------------------------------

for_models <- model_pmp(bma_results)

## -----------------------------------------------------------------------------

for_models <- model_pmp(bma_results, top = 10, type = "histogram")

## -----------------------------------------------------------------------------

size_graphs <- model_sizes(bma_results)

## -----------------------------------------------------------------------------
size_bars <- model_sizes(bma_results, type = "histogram")

## -----------------------------------------------------------------------------

best_8_models <- best_models(bma_results, criterion = 1, best = 8)
best_8_models[[1]]

## -----------------------------------------------------------------------------

best_3_models <- best_models(bma_results, criterion = 2, best = 3)
best_3_models[[4]]

## -----------------------------------------------------------------------------

best_3_models <- best_models(bma_results, criterion = 2, best = 3)
grid::grid.draw(best_3_models[[6]])

## -----------------------------------------------------------------------------

jointness(bma_results)[1:9,1:9]

## ----warning=FALSE------------------------------------------------------------
jointness(bma_results, measure = "LS")[1:9,1:9]

## ----warning=FALSE------------------------------------------------------------
jointness(bma_results, measure = "DW")[1:9,1:9]

## -----------------------------------------------------------------------------

bin_sizes <- matrix(80, nrow = 11, ncol = 1)
coef_plots <- coef_hist(bma_results, BN = 1, num = bin_sizes)
coef_plots[[3]]

## -----------------------------------------------------------------------------

coef_plots2 <- coef_hist(bma_results, kernel = 1)
coef_plots2[[5]]

## -----------------------------------------------------------------------------

library(gridExtra)
grid.arrange(coef_plots[[3]], coef_plots[[5]], coef_plots2[[3]],
             coef_plots2[[5]], nrow = 2, ncol = 2)

## -----------------------------------------------------------------------------

coef_plots3 <- coef_hist(bma_results, weight = "beta", BN = 1, num = bin_sizes)
coef_plots3[[5]]

## -----------------------------------------------------------------------------

distPlots <- posterior_dens(bma_results, prior = "binomial")
grid.arrange(distPlots[[3]], distPlots[[5]], nrow = 2, ncol = 1)

## -----------------------------------------------------------------------------

bma_results2 <- bma(modelSpace, round = 3, EMS = 2)

## -----------------------------------------------------------------------------

bma_results2[[4]]

## -----------------------------------------------------------------------------

size_graphs2 <- model_sizes(bma_results2)

## -----------------------------------------------------------------------------

model_graphs2 <- model_pmp(bma_results2)

## -----------------------------------------------------------------------------

bma_results2[[1]]

## -----------------------------------------------------------------------------

bma_results2[[2]]

## -----------------------------------------------------------------------------

jointness(bma_results2, measure = "HCGHM", rho = 0.5, round = 3)[1:9,1:9]

## -----------------------------------------------------------------------------

bma_results8 <- bma(modelSpace, round = 3, EMS = 8)
bma_results8[[4]]

## -----------------------------------------------------------------------------

size_graphs8 <- model_sizes(bma_results8)

## -----------------------------------------------------------------------------

model_graphs8 <- model_pmp(bma_results8)

## -----------------------------------------------------------------------------

bma_results8[[1]]

## -----------------------------------------------------------------------------

bma_results8[[2]]

## -----------------------------------------------------------------------------

jointness(bma_results8, measure = "HCGHM", rho = 0.5, round = 3)[1:9,1:9]

## -----------------------------------------------------------------------------

bma_results_dil <- bma(
  modelSpace = modelSpace,
  round       = 3,
  dilution    = 1
  )

## -----------------------------------------------------------------------------

size_graphs_dil <- model_sizes(bma_results_dil)

## -----------------------------------------------------------------------------

bma_results_dil01 <- bma(
  modelSpace = modelSpace,
  round       = 3,
  dilution    = 1,
  dil.Par     = 0.1
)
size_graphs_dil01 <- model_sizes(bma_results_dil01)

## -----------------------------------------------------------------------------

bma_results_dil2 <- bma(
  modelSpace = modelSpace,
  round       = 3,
  dilution    = 1,
  dil.Par     = 2
)
size_graphs_dil2 <- model_sizes(bma_results_dil2)

## -----------------------------------------------------------------------------

bma_results_dil2[[2]]

## -----------------------------------------------------------------------------

group_vec <- c(1,0,1,0,0,0,2,2,3,3)

## -----------------------------------------------------------------------------

cbind(modelSpace$x_names, group_vec)

## -----------------------------------------------------------------------------

par_vec <- c(0.8,0.6,0.4)

## -----------------------------------------------------------------------------

bma_results_dil3 <- bma(
  modelSpace = modelSpace,
  Narrative  = 1,
  Nar_vec    = group_vec,
  p          = par_vec,
  round      = 3
)
bma_results_dil3[[1]]

## -----------------------------------------------------------------------------

bma_results_dil3[[2]]

