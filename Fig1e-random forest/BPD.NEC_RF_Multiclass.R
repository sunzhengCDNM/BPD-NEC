###############################################################################
# BPD/NEC project: Multiclass ML (4 outcomes) by Week × Site × FeatureSet × Model     --------------      多分类
## =========================
## 0) Packages
## =========================
pkgs <- c("data.table","dplyr","caret","glmnet","randomForest","pROC","ggplot2","tidyr","purrr")
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if(length(to_install) > 0) install.packages(to_install)

library(data.table)
library(dplyr)
library(caret)
library(glmnet)
library(randomForest)
library(pROC)
library(ggplot2)
library(tidyr)
library(purrr)

## =========================
## 1) Global params
## =========================
meta_file  <- "metadata.tsv"
micro_file <- "feature-table_merged_genus.otu.tsv"
out_root   <- "ML_ROC_outputs-genus.otu_multiclass"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

# ---- non-fixed seed per run (logged) ----
RUN_SEED <- as.integer((as.numeric(Sys.time()) * 1000) %% .Machine$integer.max)
set.seed(RUN_SEED)
writeLines(as.character(RUN_SEED), con = file.path(out_root, "RUN_SEED.txt"))

# Models
MODELS_TO_RUN <- c("Random Forest")

# CV
N_REPEATS <- 20
K_FOLDS   <- 10
SEED_BASE <- RUN_SEED

# Multiclass outcomes (fixed order)
OUTCOME_LEVELS <- c("CON","BPD","NEC","BPD_NEC")

# Subsetting
week_levels <- c("Week1","Week2")
site_levels <- c("NPA","Skin","Stool")
REQUIRE_ALL_CLASSES <- FALSE
MIN_N_PER_CLASS     <- 3

# Microbiome preprocessing
PREV_CUT <- 0.30

# RF feature selection (same as your v1.4: variance TopN)
RF_MICRO_TOPN_VAR <- 300
RF_NTREE          <- 500
RF_KEEP_PHENOTYPE         <- TRUE
RF_FORCE_PHENO_CANDIDATES <- FALSE
RF_LOG_FEATURE_USAGE      <- TRUE

# Smooth ROC
SMOOTH_ROC       <- TRUE
SMOOTH_METHOD    <- "density"  # "binormal" / "density" / "fitdistr"
X_AXIS_STEP      <- 0.002
POST_SPLINE      <- TRUE
POST_SPLINE_SPAR <- 0.08

feature_sets <- c("Phenotype","Microbiome","Pheno+Micro")
roc_colors <- c(
  "Phenotype"  = "#F59B7B",
  "Microbiome" = "#A4DDD3",
  "Pheno+Micro"= "#8D73BA"
)

## =========================
## 2) Read data
## =========================
meta <- fread(meta_file, sep = "\t", header = TRUE, check.names = FALSE)
names(meta) <- trimws(names(meta))
stopifnot(all(c("SampleID","Time","Site","Outcome") %in% names(meta)))
meta$SampleID <- as.character(meta$SampleID)

micro <- fread(micro_file, sep = "\t", header = TRUE, check.names = FALSE)
if(!("SampleID" %in% names(micro))) setnames(micro, 1, "SampleID")
micro$SampleID <- as.character(micro$SampleID)

## =========================
## 3) Helpers: phenotype preprocessing
## =========================
minmax <- function(x){
  x <- as.numeric(x)
  rng <- range(x, na.rm = TRUE)
  if(!is.finite(rng[1]) || !is.finite(rng[2]) || diff(rng) == 0) return(rep(0, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

to01 <- function(x, yes = c("yes","y","1","true","male","b"), no = c("no","n","0","false","female","a")){
  x0 <- tolower(trimws(as.character(x)))
  out <- rep(NA_real_, length(x0))
  out[x0 %in% yes] <- 1
  out[x0 %in% no]  <- 0
  out
}

make_pheno_df <- function(meta_sub){
  out <- meta_sub %>%
    transmute(
      SampleID = SampleID,
      GA = minmax(GA),
      BW = minmax(BW),
      Sex = to01(Sex, yes=c("male"), no=c("female")),
      TFType = to01(TFType, yes=c("b"), no=c("a")),
      Antibiotic = to01(Antibiotic, yes=c("yes"), no=c("no")),
      RDS = to01(RDS, yes=c("yes"), no=c("no")),
      AntibioticGroup = as.factor(AntibioticGroup)
    )
  
  mm <- model.matrix(~ AntibioticGroup - 1, data = out)
  mm <- as.data.frame(mm)
  out2 <- bind_cols(out %>% select(-AntibioticGroup), mm)
  
  for(j in names(out2)){
    if(j == "SampleID") next
    if(any(is.na(out2[[j]]))){
      med <- suppressWarnings(median(out2[[j]], na.rm = TRUE))
      if(!is.finite(med)) med <- 0
      out2[[j]][is.na(out2[[j]])] <- med
    }
  }
  out2
}

ensure_numeric_df <- function(df){
  df2 <- df
  for(col in setdiff(names(df2), "SampleID")){
    df2[[col]] <- suppressWarnings(as.numeric(df2[[col]]))
    df2[[col]][is.na(df2[[col]])] <- 0
  }
  df2
}

## =========================
## 4) Helpers: microbiome preprocessing
## =========================
prevalence_filter <- function(df_features, cutoff = 0.10){
  x <- df_features %>% select(-SampleID)
  prev <- colMeans(x != 0, na.rm = TRUE)
  keep <- names(prev)[prev >= cutoff]
  df_features %>% select(SampleID, all_of(keep))
}

nzv_filter <- function(df_features){
  x <- df_features %>% select(-SampleID)
  nzv <- caret::nearZeroVar(x, saveMetrics = TRUE)
  drop_cols <- rownames(nzv)[nzv$zeroVar]
  if(length(drop_cols) > 0){
    df_features <- df_features %>% select(-all_of(drop_cols))
  }
  df_features
}

## =========================
## 5) Metrics helpers (multiclass)
## =========================
macro_f1 <- function(y_true, y_pred, levels_all){
  y_true <- factor(y_true, levels = levels_all)
  y_pred <- factor(y_pred, levels = levels_all)
  f1s <- c()
  for(cl in levels_all){
    tp <- sum(y_true == cl & y_pred == cl, na.rm = TRUE)
    fp <- sum(y_true != cl & y_pred == cl, na.rm = TRUE)
    fn <- sum(y_true == cl & y_pred != cl, na.rm = TRUE)
    prec <- if((tp+fp) == 0) NA_real_ else tp/(tp+fp)
    rec  <- if((tp+fn) == 0) NA_real_ else tp/(tp+fn)
    f1 <- if(is.na(prec) || is.na(rec) || (prec+rec)==0) NA_real_ else 2*prec*rec/(prec+rec)
    f1s <- c(f1s, f1)
  }
  mean(f1s, na.rm = TRUE)
}

macro_auc_ovr <- function(y_true, prob_mat, levels_all){
  out <- c()
  for(cl in levels_all){
    if(!(cl %in% colnames(prob_mat))) next
    yy <- factor(ifelse(y_true == cl, cl, paste0("not_", cl)), levels = c(paste0("not_", cl), cl))
    if(length(unique(yy)) < 2) { out <- c(out, NA_real_); next }
    rr <- try(pROC::roc(yy, prob_mat[, cl], quiet = TRUE), silent = TRUE)
    if(inherits(rr, "try-error")) out <- c(out, NA_real_) else out <- c(out, as.numeric(pROC::auc(rr)))
  }
  mean(out, na.rm = TRUE)
}

## =========================
## 6) Multiclass repeated CV (EN/RF)
## =========================
run_repeated_cv_multiclass <- function(df_in, y_by_id, dataset_label,
                                       models_to_run = c("Elastic Net","Random Forest"),
                                       n_repeats = 10, k_folds = 10,
                                       rf_micro_topn = 300, rf_ntree = 500,
                                       rf_keep_pheno = TRUE,
                                       rf_force_pheno_candidates = FALSE,
                                       rf_log_usage = TRUE,
                                       seed_base = 123,
                                       outcome_levels = OUTCOME_LEVELS){
  
  stopifnot("SampleID" %in% names(df_in))
  y <- y_by_id[df_in$SampleID]
  if(any(is.na(y))) stop("y_by_id 缺少某些 SampleID")
  y <- factor(as.character(y), levels = outcome_levels)
  
  model_data <- df_in %>%
    mutate(y = y) %>%
    select(-SampleID)
  model_data[is.na(model_data)] <- 0
  
  nzv <- caret::nearZeroVar(model_data %>% select(-y), saveMetrics = TRUE)
  if(any(nzv$zeroVar)){
    drops <- rownames(nzv)[nzv$zeroVar]
    model_data <- model_data %>% select(-all_of(drops))
  }
  
  pred_out <- data.frame()
  err_out  <- data.frame()
  featlog_out <- data.frame()
  perf_out <- data.frame()
  auc_class_out <- data.frame()
  
  for(r in seq_len(n_repeats)){
    set.seed(seed_base + r)
    k_use <- min(k_folds, as.integer(min(table(model_data$y))))
    if(is.na(k_use) || k_use < 2){
      err_out <- rbind(err_out, data.frame(Dataset=dataset_label, Repeat=paste0("Rep",r), Fold="NA",
                                           Model="Both", Stage="fold", Message="k too small"))
      next
    }
    
    folds <- caret::createFolds(model_data$y, k = k_use, list = TRUE, returnTrain = FALSE)
    
    for(i in seq_along(folds)){
      test_idx  <- folds[[i]]
      train_dat <- model_data[-test_idx, , drop=FALSE]
      test_dat  <- model_data[ test_idx, , drop=FALSE]
      
      y_train <- droplevels(train_dat$y)
      y_test  <- droplevels(test_dat$y)
      
      if(length(levels(y_train)) < 2){
        err_out <- rbind(err_out, data.frame(
          Dataset=dataset_label, Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
          Model="Both", Stage="train", Message="Too few classes in training fold"
        ))
        next
      }
      
      x_train <- as.matrix(train_dat %>% select(-y))
      x_test  <- as.matrix(test_dat  %>% select(-y))
      
      ## ---- Elastic Net (multinomial) ----
      if("Elastic Net" %in% models_to_run){
        tryCatch({
          cv_fit <- glmnet::cv.glmnet(
            x_train, y_train,
            family = "multinomial",
            alpha = 0.5,
            type.measure = "class",
            nfolds = min(5, as.integer(min(table(y_train))))
          )
          
          pr <- predict(cv_fit, newx = x_test, s = "lambda.min", type = "response")
          if(length(dim(pr)) == 3) pr <- pr[, , 1]
          pr <- as.matrix(pr)
          
          prob_full <- matrix(0, nrow=nrow(pr), ncol=length(outcome_levels))
          colnames(prob_full) <- outcome_levels
          common <- intersect(colnames(pr), outcome_levels)
          prob_full[, common] <- pr[, common, drop=FALSE]
          
          dfp <- data.frame(
            Dataset=dataset_label, Model="Elastic Net",
            Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            obs=as.character(y_test),
            prob_full,
            stringsAsFactors = FALSE
          )
          pred_out <- rbind(pred_out, dfp)
        }, error = function(e){
          err_out <<- rbind(err_out, data.frame(
            Dataset=dataset_label, Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            Model="Elastic Net", Stage="fit/predict", Message=as.character(e$message)
          ))
        })
      }
      
      ## ---- Random Forest (multiclass) ----
      if("Random Forest" %in% models_to_run){
        tryCatch({
          Xtr <- as.data.frame(train_dat %>% select(-y))
          Xte <- as.data.frame(test_dat  %>% select(-y))
          
          micro_cols <- grep("__Micro$", colnames(Xtr), value = TRUE)
          pheno_cols <- setdiff(colnames(Xtr), micro_cols)
          
          # feature selection (variance TopN; keep phenotype if asked)
          if(isTRUE(rf_keep_pheno) && length(pheno_cols) > 0 && length(micro_cols) > 0){
            vars_micro <- apply(Xtr[, micro_cols, drop=FALSE], 2, var, na.rm = TRUE)
            vars_micro[!is.finite(vars_micro)] <- 0
            ord <- order(vars_micro, decreasing = TRUE)
            topn <- min(rf_micro_topn, length(micro_cols))
            sel_micro <- micro_cols[ord][seq_len(topn)]
            feats <- unique(c(pheno_cols, sel_micro))
            n_pheno_selected <- length(pheno_cols)
            n_micro_selected <- length(sel_micro)
          } else {
            vars_all <- apply(Xtr, 2, var, na.rm = TRUE)
            vars_all[!is.finite(vars_all)] <- 0
            ord <- order(vars_all, decreasing = TRUE)
            topn <- min(rf_micro_topn, ncol(Xtr))
            feats <- colnames(Xtr)[ord][seq_len(topn)]
            n_pheno_selected <- sum(feats %in% pheno_cols)
            n_micro_selected <- sum(feats %in% micro_cols)
          }
          
          if(length(feats) < 2) stop("Too few features for RF after selection.")
          
          Xtr2 <- Xtr[, feats, drop=FALSE]
          Xte2 <- Xte[, feats, drop=FALSE]
          
          p <- ncol(Xtr2)
          if(isTRUE(rf_force_pheno_candidates) && length(pheno_cols) > 0 && length(micro_cols) > 0){
            mtry <- p
          } else {
            mtry <- max(1, floor(sqrt(p)))
          }
          
          rf_fit <- randomForest::randomForest(
            x = Xtr2,
            y = y_train,
            ntree = rf_ntree,
            mtry  = mtry
          )
          
          pr <- predict(rf_fit, newdata = Xte2, type = "prob")
          pr <- as.matrix(pr)
          
          prob_full <- matrix(0, nrow=nrow(pr), ncol=length(outcome_levels))
          colnames(prob_full) <- outcome_levels
          common <- intersect(colnames(pr), outcome_levels)
          prob_full[, common] <- pr[, common, drop=FALSE]
          
          dfp <- data.frame(
            Dataset=dataset_label, Model="Random Forest",
            Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            obs=as.character(y_test),
            prob_full,
            stringsAsFactors = FALSE
          )
          pred_out <- rbind(pred_out, dfp)
          
          if(isTRUE(rf_log_usage)){
            bestvar <- as.vector(rf_fit$forest$bestvar)
            bestvar <- bestvar[bestvar > 0]
            used_names <- if(length(bestvar) > 0) unique(colnames(Xtr2)[bestvar]) else character(0)
            used_pheno <- intersect(used_names, pheno_cols)
            used_micro <- intersect(used_names, micro_cols)
            
            featlog_out <- rbind(featlog_out, data.frame(
              Dataset = dataset_label,
              Repeat  = paste0("Rep", r),
              Fold    = paste0("Fold", i),
              p_total = p,
              mtry    = mtry,
              pheno_total_in_matrix = length(pheno_cols),
              micro_total_in_matrix = length(micro_cols),
              pheno_selected = n_pheno_selected,
              micro_selected = n_micro_selected,
              pheno_used_in_splits = length(used_pheno),
              micro_used_in_splits = length(used_micro),
              pheno_used_names = paste(head(used_pheno, 30), collapse=";"),
              stringsAsFactors = FALSE
            ))
          }
          
        }, error = function(e){
          err_out <<- rbind(err_out, data.frame(
            Dataset=dataset_label, Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            Model="Random Forest", Stage="fit/predict", Message=as.character(e$message)
          ))
        })
      }
    } # folds
    
    # ---- performance per repeat (per model) using OOF preds of this repeat ----
    for(model_name in intersect(models_to_run, unique(pred_out$Model))){
      df_rep_model <- pred_out %>% filter(Dataset==dataset_label, Repeat==paste0("Rep",r), Model==model_name)
      if(nrow(df_rep_model) == 0) next
      
      prob_mat <- as.matrix(df_rep_model[, outcome_levels, drop=FALSE])
      pred_class <- outcome_levels[max.col(prob_mat, ties.method="first")]
      obs_class  <- df_rep_model$obs
      
      acc <- mean(pred_class == obs_class, na.rm = TRUE)
      cm <- try(caret::confusionMatrix(
        factor(pred_class, levels=outcome_levels),
        factor(obs_class, levels=outcome_levels)
      ), silent = TRUE)
      
      bal_acc <- NA_real_
      if(!inherits(cm, "try-error")){
        sens <- cm$byClass[, "Sensitivity"]
        bal_acc <- mean(sens, na.rm = TRUE)
      }
      
      f1m  <- macro_f1(obs_class, pred_class, outcome_levels)
      aucm <- macro_auc_ovr(obs_class, prob_mat, outcome_levels)
      
      perf_out <- rbind(perf_out, data.frame(
        Dataset=dataset_label, Model=model_name, Repeat=paste0("Rep",r),
        Accuracy=acc, BalancedAccuracy=bal_acc, MacroF1=f1m, MacroAUC=aucm,
        stringsAsFactors = FALSE
      ))
      
      for(cl in outcome_levels){
        yy <- factor(ifelse(obs_class == cl, cl, paste0("not_", cl)), levels=c(paste0("not_", cl), cl))
        if(length(unique(yy)) < 2) next
        rr <- try(pROC::roc(yy, prob_mat[, cl], quiet=TRUE), silent=TRUE)
        if(!inherits(rr, "try-error")){
          auc_class_out <- rbind(auc_class_out, data.frame(
            Dataset=dataset_label, Model=model_name, Repeat=paste0("Rep",r),
            Class=cl, AUC=as.numeric(pROC::auc(rr)),
            stringsAsFactors = FALSE
          ))
        }
      }
    }
  } # repeats
  
  list(pred=pred_out, err=err_out, featlog=featlog_out, perf=perf_out, auc_class=auc_class_out)
}

## =========================
## 7) Macro ROC per repeat (OVR macro-average)
## =========================
smooth_vec <- function(x, y, spar = 0.35){
  fit <- try(stats::smooth.spline(x = x, y = y, spar = spar), silent = TRUE)
  if(inherits(fit, "try-error")) return(y)
  as.numeric(predict(fit, x)$y)
}

macro_roc_curve_one_repeat <- function(df_rep, outcome_levels, x_axis,
                                       smooth_roc = TRUE, smooth_method = "density"){
  prob_mat <- as.matrix(df_rep[, outcome_levels, drop=FALSE])
  obs <- df_rep$obs
  
  sens_list <- list()
  for(cl in outcome_levels){
    yy <- factor(ifelse(obs == cl, cl, paste0("not_", cl)), levels=c(paste0("not_", cl), cl))
    if(length(unique(yy)) < 2) next
    rr <- try(pROC::roc(yy, prob_mat[, cl], quiet=TRUE), silent=TRUE)
    if(inherits(rr, "try-error")) next
    if(isTRUE(smooth_roc)){
      rr2 <- try(pROC::smooth.roc(rr, method=smooth_method), silent=TRUE)
      if(!inherits(rr2, "try-error")) rr <- rr2
    }
    sens <- try(pROC::coords(rr, x=x_axis, input="specificity", ret="sensitivity", transpose=TRUE), silent=TRUE)
    if(inherits(sens, "try-error")) next
    sens_list[[cl]] <- as.numeric(sens)
  }
  if(length(sens_list) < 1) return(NULL)
  
  sens_mat <- do.call(cbind, sens_list)
  macro_sens <- rowMeans(sens_mat, na.rm=TRUE)
  data.frame(specificity=x_axis, sensitivity=macro_sens)
}

## =========================
## 8) MAIN: loop by Time × Site
## =========================
x_axis <- seq(0, 1, by = X_AXIS_STEP)

all_pred <- list()
all_err  <- list()
all_featlog <- list()
all_perf <- list()
all_auc_class <- list()
skip_log <- data.frame()

for(week in week_levels){
  for(site in site_levels){
    
    meta_sub <- meta %>%
      filter(Time == week, Site == site, Outcome %in% OUTCOME_LEVELS)
    
    tab <- table(meta_sub$Outcome)
    
    if(isTRUE(REQUIRE_ALL_CLASSES)){
      ok <- all(OUTCOME_LEVELS %in% names(tab)) && all(tab[OUTCOME_LEVELS] >= MIN_N_PER_CLASS)
      if(!ok){
        skip_log <- rbind(skip_log, data.frame(
          Time=week, Site=site,
          Reason=paste0("Missing/too-few classes. Counts: ", paste(names(tab), as.integer(tab), collapse=","))
        ))
        next
      }
    } else {
      if(length(unique(meta_sub$Outcome)) < 2){
        skip_log <- rbind(skip_log, data.frame(Time=week, Site=site, Reason="Only one class present"))
        next
      }
    }
    
    samp <- meta_sub$SampleID
    y_by_id <- setNames(as.character(meta_sub$Outcome), meta_sub$SampleID)
    
    # phenotype
    pheno_df <- make_pheno_df(meta_sub) %>%
      mutate(.ord = match(SampleID, samp)) %>% arrange(.ord) %>% select(-.ord) %>%
      ensure_numeric_df()
    
    # microbiome align
    micro_sub <- micro %>% filter(SampleID %in% samp)
    micro_sub <- micro_sub[match(samp, micro_sub$SampleID), , drop=FALSE]
    if(any(is.na(micro_sub$SampleID))){
      miss <- samp[is.na(micro_sub$SampleID)]
      skip_log <- rbind(skip_log, data.frame(Time=week, Site=site, Reason=paste0("Missing in microbiome: ", paste(miss, collapse=","))))
      next
    }
    
    micro_sub2 <- prevalence_filter(micro_sub, cutoff = PREV_CUT)
    micro_sub2 <- nzv_filter(micro_sub2)
    if(ncol(micro_sub2) > 1){
      feat_cols <- setdiff(names(micro_sub2), "SampleID")
      names(micro_sub2)[match(feat_cols, names(micro_sub2))] <- paste0(feat_cols, "__Micro")
    }
    micro_sub2 <- ensure_numeric_df(micro_sub2)
    
    ds_list <- list()
    ds_list[["Phenotype"]] <- pheno_df
    datasets_to_run <- c("Phenotype")
    
    if(ncol(micro_sub2) > 1){
      datasets_to_run <- c("Phenotype","Microbiome","Pheno+Micro")
      ds_list[["Microbiome"]] <- micro_sub2
      ds_list[["Pheno+Micro"]] <- pheno_df %>% inner_join(micro_sub2, by="SampleID") %>% ensure_numeric_df()
    } else {
      skip_log <- rbind(skip_log, data.frame(Time=week, Site=site, Reason="Microbiome removed by prevalence/NZV"))
    }
    
    for(fs in datasets_to_run){
      df_in <- ds_list[[fs]]
      dataset_label <- paste(week, site, fs, sep="|")
      
      out <- run_repeated_cv_multiclass(
        df_in = df_in,
        y_by_id = y_by_id,
        dataset_label = dataset_label,
        models_to_run = MODELS_TO_RUN,
        n_repeats = N_REPEATS,
        k_folds   = K_FOLDS,
        rf_micro_topn = RF_MICRO_TOPN_VAR,
        rf_ntree = RF_NTREE,
        rf_keep_pheno = RF_KEEP_PHENOTYPE,
        rf_force_pheno_candidates = RF_FORCE_PHENO_CANDIDATES,
        rf_log_usage = RF_LOG_FEATURE_USAGE,
        seed_base = SEED_BASE,
        outcome_levels = OUTCOME_LEVELS
      )
      
      if(nrow(out$pred) > 0){
        all_pred[[dataset_label]] <- out$pred %>%
          mutate(Time=week, Site=site, FeatureSet=fs)
      }
      if(nrow(out$err) > 0){
        all_err[[dataset_label]] <- out$err %>%
          mutate(Time=week, Site=site, FeatureSet=fs)
      }
      if(nrow(out$featlog) > 0){
        all_featlog[[dataset_label]] <- out$featlog %>%
          mutate(Time=week, Site=site, FeatureSet=fs)
      }
      if(nrow(out$perf) > 0){
        all_perf[[dataset_label]] <- out$perf %>%
          mutate(Time=week, Site=site, FeatureSet=fs)
      }
      if(nrow(out$auc_class) > 0){
        all_auc_class[[dataset_label]] <- out$auc_class %>%
          mutate(Time=week, Site=site, FeatureSet=fs)
      }
    }
  }
}

pred_df <- bind_rows(all_pred)
err_df  <- bind_rows(all_err)
featlog_df <- bind_rows(all_featlog)
perf_df <- bind_rows(all_perf)
auc_class_df <- bind_rows(all_auc_class)

fwrite(skip_log, file.path(out_root, "skip_log.tsv"), sep="\t")
fwrite(err_df,  file.path(out_root, "model_error_log.tsv"), sep="\t")
fwrite(featlog_df, file.path(out_root, "rf_feature_usage.tsv"), sep="\t")
fwrite(pred_df, file.path(out_root, "predictions_long.tsv"), sep="\t")
fwrite(perf_df, file.path(out_root, "performance_by_repeat.tsv"), sep="\t")
fwrite(auc_class_df, file.path(out_root, "auc_by_class.tsv"), sep="\t")

# Summary for labels
perf_sum <- perf_df %>%
  group_by(Time, Site, FeatureSet, Model) %>%
  summarise(
    MeanAcc = mean(Accuracy, na.rm=TRUE),
    MeanBalAcc = mean(BalancedAccuracy, na.rm=TRUE),
    MeanMacroF1 = mean(MacroF1, na.rm=TRUE),
    MeanMacroAUC = mean(MacroAUC, na.rm=TRUE),
    n = n(),
    .groups="drop"
  )
fwrite(perf_sum, file.path(out_root, "performance_summary.tsv"), sep="\t")

## =========================
## 9) Macro ROC with CI ribbons (previous style)
## =========================
if(nrow(pred_df) > 0){
  
  # 9.1 build macro ROC per repeat
  roc_rep_list <- list()
  keys <- pred_df %>% distinct(Time, Site, FeatureSet, Model, Repeat)
  
  for(ii in seq_len(nrow(keys))){
    k <- keys[ii,]
    df_rep <- pred_df %>%
      filter(Time==k$Time, Site==k$Site, FeatureSet==k$FeatureSet, Model==k$Model, Repeat==k$Repeat)
    
    sm <- macro_roc_curve_one_repeat(
      df_rep = df_rep,
      outcome_levels = OUTCOME_LEVELS,
      x_axis = x_axis,
      smooth_roc = SMOOTH_ROC,
      smooth_method = SMOOTH_METHOD
    )
    if(is.null(sm)) next
    
    roc_rep_list[[ii]] <- sm %>%
      mutate(Time=k$Time, Site=k$Site, FeatureSet=k$FeatureSet, Model=k$Model, Repeat=k$Repeat)
  }
  
  roc_rep <- bind_rows(roc_rep_list)
  if(nrow(roc_rep) == 0){
    message("No macro ROC points generated; check predictions_long.tsv")
  } else {
    
    # 9.2 summarise across repeats: mean ± 1.96*SD  (same as your previous style)
    roc_sum <- roc_rep %>%
      group_by(Time, Site, FeatureSet, Model, specificity) %>%
      summarise(
        mean_sens = mean(sensitivity, na.rm=TRUE),
        sd_sens   = ifelse(dplyr::n() >= 2, sd(sensitivity, na.rm=TRUE), 0),
        n_rep     = dplyr::n(),
        .groups="drop"
      ) %>%
      mutate(
        sd_sens = ifelse(is.na(sd_sens), 0, sd_sens),
        lower = pmax(0, mean_sens - 1.96 * sd_sens),
        upper = pmin(1, mean_sens + 1.96 * sd_sens)
      )
    
    # 9.3 optional post spline (on mean/CI curves)
    if(isTRUE(POST_SPLINE)){
      roc_sum <- roc_sum %>%
        group_by(Time, Site, FeatureSet, Model) %>%
        arrange(specificity) %>%
        mutate(
          mean_sens = pmin(1, pmax(0, smooth_vec(specificity, mean_sens, spar=POST_SPLINE_SPAR))),
          lower     = pmin(1, pmax(0, smooth_vec(specificity, lower,     spar=POST_SPLINE_SPAR))),
          upper     = pmin(1, pmax(0, smooth_vec(specificity, upper,     spar=POST_SPLINE_SPAR)))
        ) %>%
        ungroup()
    }
    
    fwrite(roc_sum, file.path(out_root, "roc_macro_smooth.tsv"), sep="\t")
    
    # Labels (MacroAUC)
    lab_df <- perf_sum %>%
      mutate(
        label = sprintf("%s: %.3f", FeatureSet, MeanMacroAUC),
        x = 0.05,
        y = dplyr::recode(FeatureSet,
                          "Phenotype"=0.25, "Microbiome"=0.15, "Pheno+Micro"=0.05) %>% as.numeric()
      )
    
    for(model_name in unique(roc_sum$Model)){
      p <- ggplot(roc_sum %>% filter(Model==model_name),
                  aes(x=specificity, y=mean_sens, group=FeatureSet)) +
        geom_ribbon(aes(ymin=lower, ymax=upper, fill=FeatureSet), alpha=0.22, color=NA) +
        geom_line(aes(color=FeatureSet), linewidth=1.0, lineend="round", linejoin="round") +
        geom_abline(slope=1, intercept=0, linetype="dashed", color="grey55") +
        facet_grid(Time ~ Site) +
        scale_x_reverse(limits=c(1,0)) +
        scale_y_continuous(limits=c(0,1)) +
        scale_color_manual(values=roc_colors, drop=FALSE) +
        scale_fill_manual(values=roc_colors, drop=FALSE) +
        # keep only one legend (like previous style; ribbon still shown)
        guides(fill="none") +
        geom_text(
          data = lab_df %>% filter(Model==model_name),
          aes(x=x, y=y, label=label, color=FeatureSet),
          inherit.aes = FALSE,
          size=3.2,
          fontface="bold",
          hjust=1
        ) +
        theme_bw(base_size=12) +
        theme(
          strip.background = element_rect(fill="black"),
          strip.text = element_text(color="white", face="bold"),
          legend.position="bottom",
          panel.grid.minor = element_blank()
        ) +
        labs(
          title = paste0("Multiclass (CON/BPD/NEC/BPD_NEC) — Macro ROC — ", model_name),
          subtitle = paste0("Repeated CV macro-avg ROC; shaded = 95% CI (mean ± 1.96*SD). RUN_SEED=", RUN_SEED),
          x="Specificity", y="Sensitivity",
          color="Feature set"
        )
      
      ggsave(file.path(out_root, paste0("ROC_Multiclass_Macro_", gsub(" ","", model_name), ".pdf")),
             p, width=12, height=7.5)
      ggsave(file.path(out_root, paste0("ROC_Multiclass_Macro_", gsub(" ","", model_name), ".png")),
             p, width=12, height=7.5, dpi=300)
    }
  }
}

message("DONE. Outputs saved under: ", out_root)