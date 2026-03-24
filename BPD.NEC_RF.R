###############################################################################
# BPD/NEC project: ML ROC benchmarking by Week × Site × FeatureSet × Model      -----------     随机SEED ROC统计检验
# v1.4-randseed + AUC stats/tests  2026-02-28

###############################################################################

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
## 1) I/O paths & global params
## =========================
setwd("C:/Users/asus/Desktop/aDist/ChildHospital/")

meta_file  <- "data/metadata.tsv"
micro_file <- "data/feature-table_merged_genus.otu.tsv"
out_root   <- "output/7 Test_EN.RF/ML_ROC_outputs-genus.otu"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

# ---- random seed per run (logged) ----
RUN_SEED <- as.integer((as.numeric(Sys.time()) * 1000) %% .Machine$integer.max)
set.seed(RUN_SEED)
writeLines(as.character(RUN_SEED), con = file.path(out_root, "RUN_SEED.txt"))

# Run which models?
MODELS_TO_RUN <- c("Random Forest")   # c("Elastic Net") / c("Random Forest") / both

# Repeated CV
N_REPEATS <- 20
K_FOLDS   <- 10
SEED_BASE <- RUN_SEED

# Microbiome preprocessing
PREV_CUT  <- 0.30

# RF settings
RF_MICRO_TOPN_VAR <- 300
RF_NTREE          <- 500

# phenotype controls
RF_KEEP_PHENOTYPE         <- FALSE
RF_FORCE_PHENO_CANDIDATES <- FALSE
RF_LOG_FEATURE_USAGE      <- TRUE

# Smooth ROC (visual)
SMOOTH_ROC       <- TRUE
SMOOTH_METHOD    <- "density"  # "binormal" / "density" / "fitdistr"
X_AXIS_STEP      <- 0.002
POST_SPLINE      <- TRUE
POST_SPLINE_SPAR <- 0.08

week_levels <- c("Week1","Week2")
site_levels <- c("NPA","Skin","Stool")
feature_sets <- c("Phenotype","Microbiome","Pheno+Micro")

roc_colors <- c(
  "Phenotype"  = "#F59B7B",
  "Microbiome" = "#A4DDD3",
  "Pheno+Micro"= "#8D73BA"
)

## =========================
## 2) Comparisons
## =========================
build_comparisons <- function() {
  list(
    BPD_alone_vs_CON = list(A = c("BPD"),     B = c("CON")),
    NEC_alone_vs_CON = list(A = c("NEC"),     B = c("CON")),
    BPD_vs_NEC       = list(A = c("BPD"),     B = c("NEC")),
    BPD_NEC_vs_CON   = list(A = c("BPD_NEC"), B = c("CON"))
  )
}
comparisons <- build_comparisons()

## =========================
## 3) Read data
## =========================
meta <- fread(meta_file, sep = "\t", header = TRUE, check.names = FALSE)
names(meta) <- trimws(names(meta))
stopifnot(all(c("SampleID","Time","Site","Outcome") %in% names(meta)))
meta$SampleID <- as.character(meta$SampleID)

micro <- fread(micro_file, sep = "\t", header = TRUE, check.names = FALSE)
if(!("SampleID" %in% names(micro))) setnames(micro, 1, "SampleID")
micro$SampleID <- as.character(micro$SampleID)

## =========================
## 4) Helpers: phenotype preprocessing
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
## 5) Helpers: microbiome preprocessing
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
## 6) Core modeling: repeated CV
## =========================
run_repeated_cv_models <- function(df_in, status_by_id, dataset_label,
                                   models_to_run = c("Elastic Net","Random Forest"),
                                   n_repeats = 5, k_folds = 10,
                                   rf_micro_topn = 300, rf_ntree = 500,
                                   rf_keep_pheno = TRUE,
                                   rf_force_pheno_candidates = TRUE,
                                   rf_log_usage = TRUE,
                                   seed_base = 123){
  
  stopifnot("SampleID" %in% names(df_in))
  st <- status_by_id[df_in$SampleID]
  if(any(is.na(st))) stop("status_by_id 缺少某些 SampleID：", paste(df_in$SampleID[is.na(st)], collapse=","))
  st <- factor(st, levels = c("0","1"))
  
  model_data <- df_in %>%
    mutate(status = st) %>%
    select(-SampleID)
  model_data[is.na(model_data)] <- 0
  
  cls <- table(model_data$status)
  k <- min(k_folds, as.integer(min(cls)))
  if(is.na(k) || k < 2){
    return(list(pred=data.frame(), err=data.frame(), featlog=data.frame()))
  }
  
  nzv <- caret::nearZeroVar(model_data %>% select(-status), saveMetrics = TRUE)
  if(any(nzv$zeroVar)){
    drops <- rownames(nzv)[nzv$zeroVar]
    model_data <- model_data %>% select(-all_of(drops))
  }
  
  pred_out <- data.frame()
  err_out  <- data.frame()
  featlog_out <- data.frame()
  
  for(r in seq_len(n_repeats)){
    set.seed(seed_base + r)
    folds <- caret::createFolds(model_data$status, k = k, list = TRUE, returnTrain = FALSE)
    
    for(i in seq_len(k)){
      test_idx  <- folds[[i]]
      train_dat <- model_data[-test_idx, , drop=FALSE]
      test_dat  <- model_data[ test_idx, , drop=FALSE]
      
      y_train <- train_dat$status
      y_test  <- test_dat$status
      
      if(length(unique(y_train)) < 2){
        err_out <- rbind(err_out, data.frame(
          Dataset=dataset_label, Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
          Model="Both", Stage="train", Message="Only one class in training fold"
        ))
        next
      }
      
      x_train <- as.matrix(train_dat %>% select(-status))
      x_test  <- as.matrix(test_dat  %>% select(-status))
      
      ## ---- Elastic Net ----
      if("Elastic Net" %in% models_to_run){
        tryCatch({
          cv_fit <- glmnet::cv.glmnet(
            x_train, y_train,
            family = "binomial",
            alpha = 0.5,
            type.measure = "auc",
            nfolds = min(5, as.integer(min(table(y_train))))
          )
          pred_en <- as.numeric(predict(cv_fit, newx = x_test, s = "lambda.min", type = "response"))
          pred_out <- rbind(pred_out, data.frame(
            Dataset=dataset_label, Model="Elastic Net",
            Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            obs=as.character(y_test), pred=pred_en
          ))
        }, error = function(e){
          err_out <<- rbind(err_out, data.frame(
            Dataset=dataset_label, Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            Model="Elastic Net", Stage="fit/predict", Message=as.character(e$message)
          ))
        })
      }
      
      ## ---- Random Forest ----
      if("Random Forest" %in% models_to_run){
        tryCatch({
          Xtr <- as.data.frame(train_dat %>% select(-status))
          Xte <- as.data.frame(test_dat  %>% select(-status))
          
          micro_cols <- grep("__Micro$", colnames(Xtr), value = TRUE)
          pheno_cols <- setdiff(colnames(Xtr), micro_cols)
          
          # feature selection (variance TopN)
          if(isTRUE(rf_keep_pheno) && length(pheno_cols) > 0 && length(micro_cols) > 0){
            vars_micro <- apply(Xtr[, micro_cols, drop=FALSE], 2, var, na.rm = TRUE)
            vars_micro[!is.finite(vars_micro)] <- 0
            ord <- order(vars_micro, decreasing = TRUE)
            
            topn <- min(rf_micro_topn, length(micro_cols))
            if(topn < 1) topn <- length(micro_cols)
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
          pred_rf <- as.numeric(pr[, "1"])
          
          pred_out <- rbind(pred_out, data.frame(
            Dataset=dataset_label, Model="Random Forest",
            Repeat=paste0("Rep",r), Fold=paste0("Fold",i),
            obs=as.character(y_test), pred=pred_rf
          ))
          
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
    }
  }
  
  list(pred=pred_out, err=err_out, featlog=featlog_out)
}

## =========================
## 7) AUC / ROC helpers
## =========================
safe_auc <- function(obs, pred){
  r <- try(pROC::roc(obs, pred, levels = c("0","1"), quiet = TRUE), silent = TRUE)
  if(inherits(r, "try-error")) return(NA_real_)
  as.numeric(pROC::auc(r))
}

smooth_vec <- function(x, y, spar = 0.35){
  fit <- try(stats::smooth.spline(x = x, y = y, spar = spar), silent = TRUE)
  if(inherits(fit, "try-error")) return(y)
  as.numeric(predict(fit, x)$y)
}

calculate_smooth_roc <- function(df_rep, x_axis,
                                 smooth_roc = TRUE, smooth_method = "binormal"){
  r <- try(pROC::roc(df_rep$obs, df_rep$pred, levels = c("0","1"), quiet = TRUE), silent = TRUE)
  if(inherits(r, "try-error")) return(NULL)
  
  if(isTRUE(smooth_roc)){
    r2 <- try(pROC::smooth.roc(r, method = smooth_method), silent = TRUE)
    if(!inherits(r2, "try-error")) r <- r2
  }
  
  sens <- try(pROC::coords(r, x = x_axis, input = "specificity",
                           ret = "sensitivity", transpose = TRUE), silent = TRUE)
  if(inherits(sens, "try-error")) return(NULL)
  data.frame(specificity = x_axis, sensitivity = as.numeric(sens))
}

plot_roc_grid <- function(smooth_df, auc_stats, model_name, title_text){
  y_pos_map <- c("Phenotype"=0.25, "Microbiome"=0.15, "Pheno+Micro"=0.05)
  
  labs_df <- auc_stats %>%
    filter(Model == model_name) %>%
    mutate(
      FeatureSet = factor(FeatureSet, levels = feature_sets),
      label = sprintf("%s: %.3f", FeatureSet, Mean_AUC),
      x = 0.05,
      y = y_pos_map[as.character(FeatureSet)]
    )
  
  ggplot(smooth_df %>% filter(Model == model_name),
         aes(x = specificity, y = sensitivity, group = FeatureSet)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = FeatureSet), alpha = 0.18) +
    geom_line(aes(color = FeatureSet), linewidth = 1.0, lineend="round", linejoin="round") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
    facet_grid(Time ~ Site) +
    scale_x_reverse(limits = c(1,0)) +
    scale_y_continuous(limits = c(0,1)) +
    scale_color_manual(values = roc_colors, drop = FALSE) +
    scale_fill_manual(values = roc_colors, drop = FALSE) +
    geom_text(
      data = labs_df,
      aes(x = x, y = y, label = label, color = FeatureSet),
      inherit.aes = FALSE,
      size = 3.2,
      fontface = "bold",
      hjust = 1
    ) +
    theme_bw(base_size = 12) +
    theme(
      strip.background = element_rect(fill = "black"),
      strip.text = element_text(color = "white", face = "bold"),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    ) +
    labs(
      title = title_text,
      subtitle = "Repeated CV ROC; shaded area = 95% CI (mean ± 1.96*SD across repeats)",
      x = "Specificity",
      y = "Sensitivity",
      color = "Feature set",
      fill  = "Feature set"
    )
}

## =========================
## 7.1) NEW: stats tests on AUC vectors (paired by Repeat)
## =========================
paired_tests_one_subset <- function(auc_rep_subset){
  # auc_rep_subset: columns Repeat, FeatureSet, AUC (plus grouping columns)
  dfw <- auc_rep_subset %>%
    mutate(rep_num = as.integer(gsub("^Rep","",Repeat))) %>%
    select(rep_num, FeatureSet, AUC) %>%
    tidyr::pivot_wider(names_from = FeatureSet, values_from = AUC) %>%
    arrange(rep_num)
  
  pairs <- list(
    c("Phenotype","Microbiome"),
    c("Phenotype","Pheno+Micro"),
    c("Microbiome","Pheno+Micro")
  )
  
  out <- list()
  for(p in pairs){
    a <- p[1]; b <- p[2]
    if(!(a %in% names(dfw) && b %in% names(dfw))){
      out[[paste(a,b,sep="_vs_")]] <- data.frame(
        Pair=paste(a,b,sep="_vs_"), n=0,
        t_stat=NA_real_, t_p=NA_real_,
        w_stat=NA_real_, w_p=NA_real_,
        mean_diff=NA_real_, median_diff=NA_real_
      )
      next
    }
    
    d <- dfw %>% filter(!is.na(.data[[a]]), !is.na(.data[[b]]))
    if(nrow(d) < 3){
      out[[paste(a,b,sep="_vs_")]] <- data.frame(
        Pair=paste(a,b,sep="_vs_"), n=nrow(d),
        t_stat=NA_real_, t_p=NA_real_,
        w_stat=NA_real_, w_p=NA_real_,
        mean_diff=NA_real_, median_diff=NA_real_
      )
      next
    }
    
    x <- d[[a]]; y <- d[[b]]
    td <- try(t.test(x, y, paired = TRUE), silent = TRUE)
    wd <- try(wilcox.test(x, y, paired = TRUE, exact = FALSE), silent = TRUE)
    
    out[[paste(a,b,sep="_vs_")]] <- data.frame(
      Pair=paste(a,b,sep="_vs_"),
      n=length(x),
      t_stat=if(inherits(td,"try-error")) NA_real_ else unname(td$statistic),
      t_p   =if(inherits(td,"try-error")) NA_real_ else td$p.value,
      w_stat=if(inherits(wd,"try-error")) NA_real_ else unname(wd$statistic),
      w_p   =if(inherits(wd,"try-error")) NA_real_ else wd$p.value,
      mean_diff=mean(x - y, na.rm=TRUE),
      median_diff=median(x - y, na.rm=TRUE)
    )
  }
  bind_rows(out)
}

collapse_auc_string <- function(df){
  df %>%
    mutate(rep_num = as.integer(gsub("^Rep","",Repeat))) %>%
    arrange(rep_num) %>%
    summarise(AUCs = paste(sprintf("%.4f", AUC), collapse=";")) %>%
    pull(AUCs)
}

## =========================
## 8) Main loop
## =========================
x_axis <- seq(0, 1, by = X_AXIS_STEP)

# global collectors (across all comparisons)
GLOBAL_AUC_REP   <- list()
GLOBAL_AUC_SUM   <- list()
GLOBAL_TESTS     <- list()
GLOBAL_MASTER    <- list()

for(comp_name in names(comparisons)){
  A_levels <- comparisons[[comp_name]]$A
  B_levels <- comparisons[[comp_name]]$B
  
  comp_dir <- file.path(out_root, comp_name)
  dir.create(comp_dir, showWarnings = FALSE, recursive = TRUE)
  
  message("=== ", comp_name, " ===")
  
  pred_all <- list()
  err_all  <- list()
  featlog_all <- list()
  skip_log <- data.frame()
  
  for(week in week_levels){
    for(site in site_levels){
      
      meta_sub <- meta %>%
        filter(Time == week, Site == site, Outcome %in% c(A_levels, B_levels)) %>%
        mutate(status = ifelse(Outcome %in% A_levels, "1", "0"))
      
      tab <- table(meta_sub$status)
      if(length(tab) < 2 || any(tab < 3)){
        skip_log <- rbind(skip_log, data.frame(
          Comparison=comp_name, Time=week, Site=site,
          Reason=paste0("Too few samples per class: ", paste(names(tab), tab, collapse=","))
        ))
        next
      }
      
      samp <- meta_sub$SampleID
      status_by_id <- setNames(meta_sub$status, meta_sub$SampleID)
      
      pheno_df <- make_pheno_df(meta_sub) %>%
        mutate(.ord = match(SampleID, samp)) %>%
        arrange(.ord) %>% select(-.ord) %>%
        ensure_numeric_df()
      
      micro_sub <- micro %>% filter(SampleID %in% samp)
      micro_sub <- micro_sub[match(samp, micro_sub$SampleID), , drop=FALSE]
      if(any(is.na(micro_sub$SampleID))){
        miss <- samp[is.na(micro_sub$SampleID)]
        skip_log <- rbind(skip_log, data.frame(
          Comparison=comp_name, Time=week, Site=site,
          Reason=paste0("Missing in microbiome table: ", paste(miss, collapse=","))
        ))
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
        skip_log <- rbind(skip_log, data.frame(
          Comparison=comp_name, Time=week, Site=site,
          Reason="Microbiome features removed by prevalence/NZV filter"
        ))
      }
      
      for(fs in datasets_to_run){
        df_in <- ds_list[[fs]]
        dataset_label <- paste(week, site, fs, sep="|")
        
        out <- run_repeated_cv_models(
          df_in = df_in,
          status_by_id = status_by_id,
          dataset_label = dataset_label,
          models_to_run = MODELS_TO_RUN,
          n_repeats = N_REPEATS,
          k_folds   = K_FOLDS,
          rf_micro_topn = RF_MICRO_TOPN_VAR,
          rf_ntree = RF_NTREE,
          rf_keep_pheno = RF_KEEP_PHENOTYPE,
          rf_force_pheno_candidates = RF_FORCE_PHENO_CANDIDATES,
          rf_log_usage = RF_LOG_FEATURE_USAGE,
          seed_base = SEED_BASE
        )
        
        if(nrow(out$pred) > 0){
          pred_all[[paste(dataset_label, "pred", sep="|")]] <- out$pred %>%
            mutate(Comparison=comp_name, Time=week, Site=site, FeatureSet=fs, RUN_SEED=RUN_SEED)
        }
        if(nrow(out$err) > 0){
          err_all[[paste(dataset_label, "err", sep="|")]] <- out$err %>%
            mutate(Comparison=comp_name, Time=week, Site=site, FeatureSet=fs, RUN_SEED=RUN_SEED)
        }
        if(nrow(out$featlog) > 0){
          featlog_all[[paste(dataset_label, "featlog", sep="|")]] <- out$featlog %>%
            mutate(Comparison=comp_name, Time=week, Site=site, FeatureSet=fs, RUN_SEED=RUN_SEED)
        }
      }
    }
  }
  
  pred_df <- bind_rows(pred_all)
  err_df  <- bind_rows(err_all)
  featlog_df <- bind_rows(featlog_all)
  
  fwrite(skip_log,  file.path(comp_dir, "skip_log.tsv"), sep="\t")
  fwrite(err_df,    file.path(comp_dir, "model_error_log.tsv"), sep="\t")
  fwrite(featlog_df,file.path(comp_dir, "rf_feature_usage.tsv"), sep="\t")
  
  if(nrow(pred_df) == 0){
    message("No results for ", comp_name, " (see logs)")
    next
  }
  
  fwrite(pred_df, file.path(comp_dir, "predictions_long.tsv"), sep="\t")
  
  ## =========================
  ## AUC by Repeat
  ## =========================
  auc_rep <- pred_df %>%
    group_by(Comparison, Time, Site, FeatureSet, Model, Repeat, RUN_SEED) %>%
    summarise(AUC = safe_auc(obs, pred), .groups="drop")
  
  ## Average across repeats (mean/sd/se/ci)
  auc_sum <- auc_rep %>%
    group_by(Comparison, Time, Site, FeatureSet, Model, RUN_SEED) %>%
    summarise(
      n = sum(!is.na(AUC)),
      Mean_AUC = mean(AUC, na.rm=TRUE),
      SD_AUC   = sd(AUC, na.rm=TRUE),
      SE_AUC   = SD_AUC / sqrt(pmax(n,1)),
      CI95_L   = Mean_AUC - 1.96 * SE_AUC,
      CI95_U   = Mean_AUC + 1.96 * SE_AUC,
      .groups="drop"
    )
  
  fwrite(auc_rep, file.path(comp_dir, "auc_by_repeat.tsv"), sep="\t")
  fwrite(auc_sum, file.path(comp_dir, "auc_summary.tsv"), sep="\t")
  
  ## =========================
  ## Pairwise tests within each (Comparison×Time×Site×Model)
  ## =========================
  tests <- auc_rep %>%
    group_by(Comparison, Time, Site, Model, RUN_SEED) %>%
    group_modify(~{
      tt <- paired_tests_one_subset(.x)
      tt
    }) %>%
    ungroup()
  
  fwrite(tests, file.path(comp_dir, "auc_pairwise_tests.tsv"), sep="\t")
  
  ## =========================
  ## ROC smoothing (unchanged)
  ## =========================
  smooth_list <- list()
  grp_keys <- pred_df %>% distinct(Comparison, Time, Site, FeatureSet, Model)
  
  for(ii in seq_len(nrow(grp_keys))){
    key <- grp_keys[ii,]
    df_g <- pred_df %>%
      filter(Comparison==key$Comparison, Time==key$Time, Site==key$Site,
             FeatureSet==key$FeatureSet, Model==key$Model)
    
    reps <- unique(df_g$Repeat)
    rocs <- list()
    
    for(rp in reps){
      df_r <- df_g %>% filter(Repeat == rp)
      sm <- calculate_smooth_roc(df_r, x_axis, smooth_roc = SMOOTH_ROC, smooth_method = SMOOTH_METHOD)
      if(!is.null(sm)) rocs[[rp]] <- sm$sensitivity
    }
    if(length(rocs) < 2) next
    
    sens_mat <- do.call(cbind, rocs)
    mean_sens <- rowMeans(sens_mat, na.rm=TRUE)
    sd_sens   <- apply(sens_mat, 1, sd, na.rm=TRUE)
    
    lower <- pmax(0, mean_sens - 1.96*sd_sens)
    upper <- pmin(1, mean_sens + 1.96*sd_sens)
    
    if(isTRUE(POST_SPLINE)){
      mean_sens <- pmin(1, pmax(0, smooth_vec(x_axis, mean_sens, spar = POST_SPLINE_SPAR)))
      lower     <- pmin(1, pmax(0, smooth_vec(x_axis, lower,     spar = POST_SPLINE_SPAR)))
      upper     <- pmin(1, pmax(0, smooth_vec(x_axis, upper,     spar = POST_SPLINE_SPAR)))
    }
    
    smooth_list[[ii]] <- data.frame(
      Comparison = key$Comparison,
      Time = key$Time,
      Site = key$Site,
      FeatureSet = key$FeatureSet,
      Model = key$Model,
      RUN_SEED = RUN_SEED,
      specificity = x_axis,
      sensitivity = mean_sens,
      lower = lower,
      upper = upper
    )
  }
  
  smooth_all <- bind_rows(smooth_list)
  fwrite(smooth_all, file.path(comp_dir, "roc_smooth.tsv"), sep="\t")
  
  for(model_name in MODELS_TO_RUN){
    if(!(model_name %in% unique(smooth_all$Model))) next
    
    # for plot labels we reuse auc_sum (mean AUC)
    p <- plot_roc_grid(
      smooth_df = smooth_all,
      auc_stats = auc_sum,
      model_name = model_name,
      title_text = paste0(
        "BPD/NEC ROC — ", comp_name, " — ", model_name,
        " (", basename(micro_file), "); ",
        "KEEP_PHENO=", RF_KEEP_PHENOTYPE,
        "; FORCE_PHENO_CANDIDATES=", RF_FORCE_PHENO_CANDIDATES,
        "; RUN_SEED=", RUN_SEED
      )
    )
    
    out_base <- ifelse(model_name == "Elastic Net", "ROC_ElasticNet", "ROC_RandomForest")
    ggsave(file.path(comp_dir, paste0(out_base, ".pdf")), p, width=12, height=7.5)
    ggsave(file.path(comp_dir, paste0(out_base, ".png")), p, width=12, height=7.5, dpi=300)
  }
  
  ## =========================
  ## Collect to GLOBAL
  ## =========================
  GLOBAL_AUC_REP[[comp_name]] <- auc_rep
  GLOBAL_AUC_SUM[[comp_name]] <- auc_sum
  GLOBAL_TESTS[[comp_name]]   <- tests
  
  ## =========================
  ## Build MASTER table rows (one row per subset × model)
  ## =========================
  # 1) wide mean/sd
  sum_wide <- auc_sum %>%
    select(Comparison, Time, Site, Model, FeatureSet, n, Mean_AUC, SD_AUC, SE_AUC, CI95_L, CI95_U, RUN_SEED) %>%
    pivot_wider(
      names_from = FeatureSet,
      values_from = c(n, Mean_AUC, SD_AUC, SE_AUC, CI95_L, CI95_U),
      names_sep = "__"
    )
  
  # 2) AUC vectors as strings
  auc_strings <- auc_rep %>%
    group_by(Comparison, Time, Site, Model, FeatureSet, RUN_SEED) %>%
    summarise(AUCs = collapse_auc_string(cur_data()), .groups="drop") %>%
    pivot_wider(names_from = FeatureSet, values_from = AUCs, names_prefix = "AUCs__")
  
  # 3) tests wide (p-values & stats)
  tests_wide <- tests %>%
    select(Comparison, Time, Site, Model, RUN_SEED, Pair, n, t_stat, t_p, w_stat, w_p, mean_diff, median_diff) %>%
    pivot_wider(
      names_from = Pair,
      values_from = c(n, t_stat, t_p, w_stat, w_p, mean_diff, median_diff),
      names_sep = "__"
    )
  
  master <- sum_wide %>%
    left_join(auc_strings, by=c("Comparison","Time","Site","Model","RUN_SEED")) %>%
    left_join(tests_wide,  by=c("Comparison","Time","Site","Model","RUN_SEED")) %>%
    mutate(
      N_REPEATS_TARGET = N_REPEATS,
      K_FOLDS = K_FOLDS,
      MicroFile = basename(micro_file)
    )
  
  GLOBAL_MASTER[[comp_name]] <- master
  
  message("Done: ", comp_name, " -> ", comp_dir)
}

## =========================
## 9) Final export (all comparisons together)
## =========================
AUC_REP_ALL <- bind_rows(GLOBAL_AUC_REP)
AUC_SUM_ALL <- bind_rows(GLOBAL_AUC_SUM)
TESTS_ALL   <- bind_rows(GLOBAL_TESTS)
MASTER_ALL  <- bind_rows(GLOBAL_MASTER)

fwrite(AUC_REP_ALL, file.path(out_root, "ALL_auc_by_repeat.tsv"), sep="\t")
fwrite(AUC_SUM_ALL, file.path(out_root, "ALL_auc_summary.tsv"), sep="\t")
fwrite(TESTS_ALL,   file.path(out_root, "ALL_auc_pairwise_tests.tsv"), sep="\t")

# One “clear & structured” master table
# - One row per (Comparison × Time × Site × Model)
# - Contains: mean/sd/se/CI per FeatureSet, AUC vectors (20 repeats) as strings, paired tests
fwrite(MASTER_ALL, file.path(out_root, "MASTER_AUC_ROC_stats_table.tsv"), sep="\t")

message("All comparisons finished. Master table written to: ",
        file.path(out_root, "MASTER_AUC_ROC_stats_table.tsv"))