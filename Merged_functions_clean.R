# LIBRERÍAS ####
library(vegan)          
library(proxy)
library(tidyverse)
library(patchwork)
library(zCompositions)
library(compositions)
library(fossil)


# COMPUTE_METRICS ####

  ## MÉTRICAS ALFA ####
  
  # Pielou's Evenness
  alpha_pielou <- function(x){
    H <- diversity(x, index = "shannon")
    S <- rowSums(x > 0)
    J <- H / log(S)
    return(J)
  }
  
  # 1D = exp(Shannon)
  alpha_1D <- function(x){
    H <- diversity(x, index = "shannon")
    return(exp(H))
  }
  
  # 1E
  alpha_1E <- function(x){
    D1 <- alpha_1D(x)
    S <- rowSums(x > 0)
    return(D1 / S)
  }
  
  alpha_chao1 <- function(x){
    x <- as.matrix(x)
    
    # aplicar chao1 por fila
    ch <- apply(x, 1, function(row){
      suppressWarnings(fossil::chao1(row, taxa.row = FALSE))
    })
    
    return(ch)
  }
  
  ## MÉTRICAS BETA ####
  
  # Bray–Curtis
  beta_braycurtis <- function(x){
    return(vegdist(x, method = "bray"))
  }
  
  # Aitchison distance
  beta_aitchison <- function(x){
    # X_imp <- cmultRepl(x, method = "GBM", output = "prop",z.warning = 0.8,suppress.print = TRUE)
    # X_clr <- clr(X_imp)
    X_clr <- clr(x+1e-6) # mejora tiempo, respuestas similares
    aitch <- dist(X_clr)
    return(aitch)
  }
  
  # Jaccard
  beta_jaccard<-function(x){
    return(proxy::dist(x,method="Jaccard"))
  }
  
  ## RESUMEN ####
  
  compute_metrics <- function(asv_table){
    
    x <- as.matrix(asv_table)   # samples x ASVs
    
    ### ALFA (vectores por muestra)
    pielou_vals <- alpha_pielou(x)
    oneD_vals   <- alpha_1D(x)
    oneE_vals <- alpha_1E(x)
    chao1_vals <- alpha_chao1(x)
    
    ### BETA (matrices de distancias)
    bray_vals  <- beta_braycurtis(x)
    aitch_vals <- beta_aitchison(x)
    jaccard_vals <- beta_jaccard(x)
    
    ### RESUMEN POR MEDIA
    alpha_means <- list(
      pielou_mean = mean(pielou_vals, na.rm = TRUE),
      oneD_mean   = mean(oneD_vals, na.rm = TRUE),
      oneE_mean = mean(oneE_vals, na.rm =TRUE),
      chao1_mean = mean(chao1_vals, na.rm=TRUE)
    )
    
    beta_means <- list(
      bray_mean  = mean(bray_vals, na.rm = TRUE),
      aitch_mean = mean(aitch_vals, na.rm = TRUE),
      jaccard_mean = mean(jaccard_vals, na.rm=TRUE)
    )
    
    return(list(
      alpha = alpha_means,
      beta  = beta_means,
      raw   = list(  
        alpha = list(pielou = pielou_vals, oneD = oneD_vals, oneE = oneE_vals, chao1=chao1_vals),
        beta  = list(bray = bray_vals, aitchison = aitch_vals, jaccard=jaccard_vals)
      )
    ))
  }
  
  


# ADD-ONE ####
 
## FILTROS ####
filtering_ASV <- function(ASV) {
  # ASV: samples x ASVs (data.frame o matrix)
  asv <- as.data.frame(ASV)
  asv[] <- lapply(asv, function(col) as.numeric(col))
  
  num_samples <- nrow(asv)
  num_asv     <- ncol(asv)
  
  keep <- character(0)
  bin  <- character(0)
  
  scores <- numeric(num_asv)
  names(scores) <- colnames(asv)
  
  # precálculos para normalización
  total_sum <- sum(asv)
  if (total_sum == 0) total_sum <- 1
  asv_totals <- colSums(asv)
  asv_rel_abundances <- asv_totals / total_sum
  max_rel_abundance <- max(asv_rel_abundances)
  if (max_rel_abundance == 0) max_rel_abundance <- 1e-6
  
  all_vars <- apply(asv, 2, var)
  max_var <- max(all_vars)
  if (max_var == 0) max_var <- 1
  
  all_cvs <- apply(asv, 2, function(v) sd(v) / (mean(v) + 1e-6))
  max_cv <- max(all_cvs)
  if (max_cv == 0) max_cv <- 1
  
  # loop
  for (i in seq_len(num_asv)) {
    seq_count <- asv[[i]]
    
    # ASV con todas las abundancias en 0
    if (sum(seq_count) == 0) {
      scores[i] <- 1
      bin <- c(bin, colnames(asv)[i])
      next
    }
    
    total_reads <- sum(seq_count)
    rel_abundance <- total_reads / total_sum
    samples_with_reads <- sum(seq_count > 0)
    samples_with_10plus <- sum(seq_count >= 10)
    prop_samples_10plus <- samples_with_10plus / num_samples
    
    # criterio de filtro
    filter_condition <-
      (prop_samples_10plus < 0.05) ||
      (rel_abundance < 0.00005) ||
      (samples_with_reads < 2)
    
    if (filter_condition) {
      bin <- c(bin, colnames(asv)[i])
    } else {
      keep <- c(keep, colnames(asv)[i])
    }
    
    # scores continuos
    score_low_reads <- 1 - prop_samples_10plus
    score_rel_abund <- 1 - (rel_abundance / max_rel_abundance)
    score_prevalence <- 1 - (samples_with_reads / num_samples)
    cv_counts <- sd(seq_count) / (mean(seq_count) + 1e-6)
    score_dispersion <- cv_counts / max_cv
    score_variance <- var(seq_count) / max_var
    scores[i] <- (
      0.3 * score_low_reads +
        0.3 * score_rel_abund +
        0.3 * score_prevalence +
        0.1 * score_dispersion 
    )
  }
  
  
  bin_sorted <- bin[order(scores[bin], decreasing = FALSE)]
  
  list(keep = keep, bin = bin_sorted, scores = scores)
}

## K FORMULAR ####
K_calculator <- function(metrics, 
                         weights = list(J = 1, BC = 1, oneD = 1, oneE = 1, Ait = 1, Jaccard = 1)) {
  
  #### ALFA ####
  mean_J      <- metrics$alpha$pielou_mean
  mean_1D     <- metrics$alpha$oneD_mean
  mean_1E     <- metrics$alpha$oneE_mean
  mean_Chao1  <- metrics$alpha$chao1_mean
  
  #### BETA ####
  mean_BC       <- metrics$beta$bray_mean
  mean_Ait      <- metrics$beta$aitch_mean
  mean_Jaccard  <- metrics$beta$jaccard_mean
  
  #### Ks ####
  K_old <- (mean_J ^ weights$J) * (mean_BC ^ weights$BC)
  
  # Tu K_new se define como: 1E × Aitchison
  K_new <- (mean_Chao1 ^ weights$oneE) * (mean_Ait ^ weights$Ait)
  
  #### OUTPUT ####
  list(
    K_old = K_old,
    K_new = K_new,
    mean_J = mean_J,
    mean_1D = mean_1D,
    mean_1E = mean_1E,
    mean_Chao1 = mean_Chao1, 
    mean_BC = mean_BC,
    mean_Ait = mean_Ait,
    mean_Jaccard = mean_Jaccard
  )
}

## ALGORITMO ####
  k_finetune_sequential <- function(ASV) {
    
    start.time <- Sys.time()
    
    asv <- ASV |>
      dplyr::mutate(across(where(is.integer), as.numeric)) |>
      dplyr::select(dplyr::where(is.numeric))
    
    ## MÉTRICAS SIN FILTRAR
    mets_unfiltered <- compute_metrics(asv)
    Ks_unfiltered <- K_calculator(mets_unfiltered)
    
    ## FILTRADO
    filt <- filtering_ASV(asv)
    discarded_asv <- filt$bin
    keep_asv <- filt$keep
    
    ## TABLA BASE FILTRADA
    asv0_table <- asv |>
      dplyr::mutate(across(where(is.integer), as.numeric)) |>
      dplyr::select(dplyr::all_of(keep_asv))
    
    
    mets_filtered <- compute_metrics(asv0_table)
    Ks_filtered <- K_calculator(mets_filtered)
    
    ## STORAGE PARA LA REINTRODUCCIÓN SECUENCIAL
    added_asv <- character(0)
    K_old_vals <- numeric(0)
    K_new_vals <- numeric(0)
    mean_J_vals <- numeric(0)
    mean_1D_vals <- numeric(0)
    mean_1E_vals <- numeric(0)
    mean_Chao1_vals <- numeric(0)
    mean_BC_vals <- numeric(0)
    mean_Ait_vals <- numeric(0)
    mean_Jaccard_vals <- numeric(0)
    
    ## LOOP PRINCIPAL — SEQUENTIAL ADD-BACK
    for (asv_name in discarded_asv) {
      
      asv_table_i <- cbind(asv0_table, asv[, asv_name, drop = FALSE])
      mets_i <- compute_metrics(asv_table_i)
      Ks_i <- K_calculator(mets_i)
      
      added_asv <- c(added_asv, asv_name)
      K_old_vals <- c(K_old_vals, Ks_i$K_old)
      K_new_vals <- c(K_new_vals, Ks_i$K_new)
      mean_J_vals <- c(mean_J_vals, Ks_i$mean_J)
      mean_1D_vals <- c(mean_1D_vals, Ks_i$mean_1D)
      mean_1E_vals <- c(mean_1E_vals, Ks_i$mean_1E)
      mean_Chao1_vals <- c(mean_Chao1_vals, Ks_i$mean_Chao1)
      mean_BC_vals <- c(mean_BC_vals, Ks_i$mean_BC)
      mean_Ait_vals <- c(mean_Ait_vals, Ks_i$mean_Ait)
      mean_Jaccard_vals <- c(mean_Jaccard_vals, Ks_i$mean_Jaccard)
      
      asv0_table <- asv_table_i
    }
    
    ## DATAFRAME DE SECUENCIA
    df_results <- tibble(
      step = seq_along(added_asv),
      added_asv = added_asv,
      score = filt$scores[added_asv],
      K_old = K_old_vals,
      K_new = K_new_vals,
      mean_J = mean_J_vals,
      mean_1D = mean_1D_vals,
      mean_1E = mean_1E_vals,
      mean_Chao1 = mean_Chao1_vals,
      mean_BC = mean_BC_vals,
      mean_Ait = mean_Ait_vals,
      mean_Jaccard = mean_Jaccard_vals
    )
    
    ## VALORES BASE
    filtered_values <- tibble(
      K_old = Ks_filtered$K_old,
      K_new = Ks_filtered$K_new,
      mean_J = Ks_filtered$mean_J,
      mean_1D = Ks_filtered$mean_1D,
      mean_1E = Ks_filtered$mean_1E,
      mean_Chao1 = Ks_filtered$mean_Chao1,
      mean_BC = Ks_filtered$mean_BC,
      mean_Ait = Ks_filtered$mean_Ait,
      mean_Jaccard = Ks_filtered$mean_Jaccard
    )
    
    unfiltered_values <- tibble(
      K_old = Ks_unfiltered$K_old,
      K_new = Ks_unfiltered$K_new,
      mean_J = Ks_unfiltered$mean_J,
      mean_1D = Ks_unfiltered$mean_1D,
      mean_1E = Ks_unfiltered$mean_1E,
      mean_Chao1 = Ks_unfiltered$mean_Chao1,
      mean_BC = Ks_unfiltered$mean_BC,
      mean_Ait = Ks_unfiltered$mean_Ait,
      mean_Jaccard = Ks_unfiltered$mean_Jaccard
    )
    
    effects_list <- list()
    Ks_base_ind <- Ks_filtered
    
    ## LOOP: efecto individual por ASV
    for (asv_name in discarded_asv) {
      
      asv_table_ind <- cbind(
        asv |> dplyr::select(dplyr::all_of(keep_asv)),
        asv[, asv_name, drop = FALSE]
      )
      
      mets_ind <- compute_metrics(asv_table_ind)
      Ks_ind <- K_calculator(mets_ind)
      
      ## DELTAS ABSOLUTAS
      delta_J       <- abs((Ks_ind$mean_J - Ks_base_ind$mean_J) / Ks_base_ind$mean_J) * 100
      delta_1D      <- abs((Ks_ind$mean_1D - Ks_base_ind$mean_1D) / Ks_base_ind$mean_1D) * 100
      delta_1E      <- abs((Ks_ind$mean_1E - Ks_base_ind$mean_1E) / Ks_base_ind$mean_1E) * 100
      delta_chao1 <- abs((Ks_ind$mean_Chao1 - Ks_base_ind$mean_Chao1) / Ks_base_ind$mean_Chao1) * 100
      
      delta_BC      <- abs((Ks_ind$mean_BC - Ks_base_ind$mean_BC) / Ks_base_ind$mean_BC) * 100
      delta_Ait     <- abs((Ks_ind$mean_Ait - Ks_base_ind$mean_Ait) / Ks_base_ind$mean_Ait) * 100
      delta_Jaccard <- abs((Ks_ind$mean_Jaccard - Ks_base_ind$mean_Jaccard) / Ks_base_ind$mean_Jaccard) * 100
      
      delta_K_old   <- abs((Ks_ind$K_old - Ks_base_ind$K_old) / Ks_base_ind$K_old) * 100
      delta_K_new   <- abs((Ks_ind$K_new - Ks_base_ind$K_new) / Ks_base_ind$K_new) * 100
      
      effects_list[[asv_name]] <- tibble(
        ASV = asv_name,
        score = filt$scores[asv_name],
        delta_J, delta_1D, delta_1E, delta_chao1,
        delta_BC, delta_Ait, delta_Jaccard,
        delta_K_old, delta_K_new
      )
    }
    
    ## UNIR TODOS LOS EFECTOS
    df_individual_effects <- dplyr::bind_rows(effects_list)
    
    ## NORMALIZACIÓN GLOBAL POR MÉTRICA (min–max)
    delta_cols <- c(
      "delta_J", "delta_1D", "delta_1E","delta_chao1",
      "delta_BC", "delta_Ait", "delta_Jaccard",
      "delta_K_old", "delta_K_new"
    )
    
    for (col in delta_cols) {
      
      col_min <- min(df_individual_effects[[col]], na.rm = TRUE)
      col_max <- max(df_individual_effects[[col]], na.rm = TRUE)
      if (col_max == col_min) col_max <- col_min + 1
      
      df_individual_effects[[col]] <-
        (df_individual_effects[[col]] - col_min) / (col_max - col_min)
    }
    
    ## TIEMPO
    end.time <- Sys.time()
    time.take <- round(as.numeric(difftime(end.time, start.time, units = "secs")), 2)
    
    ## RETURN FINAL
    list(
      df_results = df_results,
      filtered_values = filtered_values,
      unfiltered_values = unfiltered_values,
      individual_effects = df_individual_effects,
      time.take = time.take,
      filter_scores = tibble(ASV = names(filt$scores), score = filt$scores),
      extra = list(filtered_metrics = mets_filtered, unfiltered_metrics = mets_unfiltered),
      discarded_order = discarded_asv
    )
  }

## PLOTS ####

  ### Plot K ####
  plot_all_K_panels <- function(res) {
    
    if (!"individual_effects" %in% names(res)) {
      stop("res$individual_effects no existe.")
    }
    
    df <- res$individual_effects
    df$step <- seq_len(nrow(df))
    
    library(ggplot2)
    library(tidyr)
    library(patchwork)
    

    df_K <- df[, c("step", "delta_K_old", "delta_K_new")]
    df_K_long <- pivot_longer(df_K, -step, names_to = "K_type", values_to = "delta")
    

    df_diff <- transform(df, delta_K_diff = delta_K_new - delta_K_old)
    
    
    p1 <- ggplot(df_K_long, aes(step, delta, color = K_type)) +
      geom_line(alpha = 0.25) +
      geom_smooth(se = FALSE, size = 1.3) +
      theme_minimal(14) +
      labs(title = "Tendencias de K_old y K_new",
           x = "ASV (orden de reintroducción)",
           y = "ΔK (%)") +
      scale_color_brewer(palette = "Dark2") +
      theme(legend.title = element_blank())
    final_plot <- p1
    return(final_plot)
  }
  
  ### Plot Alfa ####
  plot_alpha <- function(res){
    
    pielou_unfil <- res$extra$unfiltered_metrics$raw$alpha$pielou
    oneD_unfil <- res$extra$unfiltered_metrics$raw$alpha$oneD
    oneE_unfil <- res$extra$unfiltered_metrics$raw$alpha$oneE
    chao1_unfil <- res$extra$unfiltered_metrics$raw$alpha$chao1
    pielou_fil <- res$extra$filtered_metrics$raw$alpha$pielou
    oneD_fil <- res$extra$filtered_metrics$raw$alpha$oneD
    oneE_fil <- res$extra$filtered_metrics$raw$alpha$oneE
    chao1_fil <- res$extra$filtered_metrics$raw$alpha$chao1
    
    df_unfiltered <- tibble(
      sample = seq_along(pielou_unfil),
      Pielou = pielou_unfil,
      `1D`   = oneD_unfil,
      `1E`   = oneE_unfil,
      Chao1  = chao1_unfil,
      group  = "Unfiltered"
    )
    
    df_filtered <- tibble(
      sample = seq_along(pielou_fil),
      Pielou = pielou_fil,
      `1D`   = oneD_fil,
      `1E`   = oneE_fil,
      Chao1  = chao1_fil,
      group  = "Filtered"
    )
    
    df <- bind_rows(df_unfiltered, df_filtered)
   
    df$group <- factor(df$group, levels = c("Unfiltered", "Filtered"))
    
    
    df_long <- df %>%
      pivot_longer(
        cols = c("Pielou", "1D", "1E", "Chao1"),
        names_to = "metric",
        values_to = "value"
      )
    

    
    p<- ggplot(df_long, aes(x = group, y = value, fill = group)) +
      geom_boxplot(alpha = 0.8, outlier.alpha = 0.3) +
      facet_wrap(~metric, scales = "free_y") +
      theme_minimal(base_size = 14) +
      labs(
        title = "Comparación de métricas Alfa",
        x = "",
        y = "Valor"
      ) +
      scale_fill_brewer(palette = "Set2") +
      theme(legend.position = "none")
    
    return(p)
  }
  
  ### Plot Beta ####
pcoa_beta <- function(res){
  
  beta_unfilt  <- res$extra$unfiltered_metrics$raw$beta
  beta_filt <- res$extra$filtered_metrics$raw$beta
  compute_pcoa_df <- function(dist_unfilt, dist_filt, metric_name){
    mat_unfilt  <- as.matrix(dist_unfilt)
    mat_filt <- as.matrix(dist_filt)
    
    # Chequeo dimensiones
    if(!all(rownames(mat_unfilt) == rownames(mat_filt))){
      stop("Los nombres de muestras en unfiltered y filtered NO coinciden")
    }
    
    # PCoA para cada estado
    pcoa_unfilt  <- cmdscale(dist_unfilt,  k = 2, eig = TRUE)
    pcoa_filt <- cmdscale(dist_filt, k = 2, eig = TRUE)
    
    df_unfilt <- data.frame(
      sample = rownames(dist_unfilt),
      Dim1 = pcoa_unfilt$points[,1],
      Dim2 = pcoa_unfilt$points[,2],
      estado = "Unfiltered",
      metric = metric_name
    )
    
    df_filt <- data.frame(
      sample = rownames(dist_filt),
      Dim1 = pcoa_filt$points[,1],
      Dim2 = pcoa_filt$points[,2],
      estado = "Filtered",
      metric = metric_name
    )
    
    bind_rows(df_unfilt, df_filt)
  }
  df_bray <- compute_pcoa_df(beta_unfilt$bray,     beta_filt$bray,     "Bray–Curtis")
  df_ait  <- compute_pcoa_df(beta_unfilt$aitchison, beta_filt$aitchison, "Aitchison")
  df_jac  <- compute_pcoa_df(beta_unfilt$jaccard,  beta_filt$jaccard,  "Jaccard")
  
  df_all <- bind_rows(df_bray, df_ait, df_jac)
  df_all$estado <- factor(df_all$estado,
                          levels = c("Unfiltered", "Filtered"))
  
  # Plot PCoA multipanel
  p <- ggplot(df_all, aes(Dim1, Dim2, color = estado)) +
    geom_point(size = 3, alpha = 0.8) +
    facet_wrap(~ metric, scales = "free") +
    theme_minimal(base_size = 14) +
    scale_color_brewer(palette = "Dark2") +
    labs(
      title = "PCoA de distancias Beta",
      x = "PCoA 1",
      y = "PCoA 2",
      color = ""
    ) +
    theme(
      strip.text = element_text(size = 14, face = "bold"),
      legend.position = "top"
    )
  
  return(p)
}

  #### Plot comparación beta ####
plot_multiple_beta <- function(...){
  
  res_list <- list(...)
  if (length(res_list) == 0) stop("Debes pasar al menos un res.")
  
  arg_names <- as.character(match.call(expand.dots = FALSE)$...)
  for (i in seq_along(arg_names)) {
    if (arg_names[i] == "") {
      arg_names[i] <- deparse(substitute(...()))[i]
    }
  }
  
  to_num <- function(x) as.numeric(x)
  all_df <- list()
  
  for (i in seq_along(res_list)) {
    
    res <- res_list[[i]]
    res_id <- arg_names[i]
    
    beta_unfil <- res$extra$unfiltered_metrics$raw$beta
    beta_fil   <- res$extra$filtered_metrics$raw$beta
    
    beta_list_to_long <- function(beta_list, estado) {
      
      if (!is.list(beta_list))
        stop("Se esperaba una lista de métricas beta en ", res_id)
      
      df_list <- list()
      
      for (metric_name in names(beta_list)) {
        
        obj <- beta_list[[metric_name]]
        if (!inherits(obj, "dist"))
          stop("Cada entrada debe ser un 'dist'. Error en: ", metric_name)
        
        vec <- to_num(obj)
        
        df_list[[metric_name]] <- tibble(
          metric = metric_name,
          pair = seq_along(vec),
          value = vec,
          estado = estado,
          res_id = res_id
        )
      }
      
      bind_rows(df_list)
    }
    
    df_unf <- beta_list_to_long(beta_unfil, "Unfiltered")
    df_fil <- beta_list_to_long(beta_fil, "Filtered")
    
    all_df[[i]] <- bind_rows(df_unf, df_fil)
  }
  
  df_all <- bind_rows(all_df)
  df_all$estado <- factor(df_all$estado, levels = c("Unfiltered", "Filtered"))
  
  p <- ggplot(df_all, aes(x = estado, y = value, fill = estado)) +
    geom_boxplot(outlier.alpha = 0.3) +
    facet_grid(metric ~ res_id, scales = "free_y") +
    theme_minimal(base_size = 14) +
    scale_fill_brewer(palette = "Set2") +
    theme(
      legend.position = "none",
      panel.spacing.y = unit(1.5, "lines"),     # <-- MÁS DISTANCIA ENTRE FILAS
      strip.text.y = element_text(margin = margin(t = 10, b = 10))
    ) +
    labs(
      title = "Comparación de métricas Beta",
      x = "",
      y = "Value"
    )
  
  return(p)
}

  #### Plot comparación alfa ####
plot_multiple_alpha <- function(...){
  
  res_list <- list(...)
  n_res <- length(res_list)
  arg_names <- as.character(match.call(expand.dots = FALSE)$...)
  for (i in seq_along(arg_names)) {
    if (arg_names[i] == "") {
      arg_names[i] <- deparse(substitute(...()))[i]
    }
  }
  
  all_df <- list()
  for (i in seq_along(res_list)) {
    
    res <- res_list[[i]]
    res_id <- arg_names[i]
    
    pielou_unfil <- res$extra$unfiltered_metrics$raw$alpha$pielou
    oneD_unfil   <- res$extra$unfiltered_metrics$raw$alpha$oneD
    oneE_unfil   <- res$extra$unfiltered_metrics$raw$alpha$oneE
    chao1_unfil  <- res$extra$unfiltered_metrics$raw$alpha$chao1
    
    pielou_fil <- res$extra$filtered_metrics$raw$alpha$pielou
    oneD_fil   <- res$extra$filtered_metrics$raw$alpha$oneD
    oneE_fil   <- res$extra$filtered_metrics$raw$alpha$oneE
    chao1_fil  <- res$extra$filtered_metrics$raw$alpha$chao1
    
    df_unfiltered <- tibble(
      res_id = res_id,
      Pielou = pielou_unfil,
      `1D`   = oneD_unfil,
      `1E`   = oneE_unfil,
      Chao1  = chao1_unfil,
      estado = "Unfiltered"
    )
    
    df_filtered <- tibble(
      res_id = res_id,
      Pielou = pielou_fil,
      `1D`   = oneD_fil,
      `1E`   = oneE_fil,
      Chao1  = chao1_fil,
      estado = "Filtered"
    )
    
    df_long <- bind_rows(df_unfiltered, df_filtered) %>%
      pivot_longer(
        cols = c("Pielou", "1D", "1E", "Chao1"),
        names_to = "metric",
        values_to = "value"
      )
    
    all_df[[i]] <- df_long
  }
  
  df_all <- bind_rows(all_df)
  df_all$estado <- factor(df_all$estado, levels = c("Unfiltered", "Filtered"))
  
  p <- ggplot(df_all, aes(x = estado, y = value, fill = estado)) +
    geom_boxplot(alpha = 0.8, outlier.alpha = 0.3) +
    facet_grid(metric ~ res_id, scales = "free_y") +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      panel.spacing.y = unit(1.5, "lines"),   # MÁS ESPACIO VERTICAL
      strip.text.y = element_text(margin = margin(t = 10, b = 10))
    ) +
    
    labs(
      title = "Comparación múltiple de métricas Alfa",
      x = "",
      y = "Valor"
    ) +
    scale_fill_brewer(palette = "Set2")
  
  return(p)
}

# SIMULADOR ASV ####
simulate_asv <- function(asv_table, 
                         distr="lognormal_standard",
                         evenness=1, noise=0, richness_factor=1,
                         coms=1,
                         columns=1,
                         shuffle_strength=0.2,        # diferencias entre COMUNIDADES
                         rep_shuffle_strength=0.05,   # diferencias dentro de cada comunidad
                         per_sample_sd=0.3,           # ruido multiplicativo
                         misasv=0,
                         mode="counts",
                         depth=10000,
                         depth.sd=0,
                         NMDS=TRUE) {
  
  ## PRE-PROCESADO TABLA ####
  
  if (any(is.na(asv_table))) stop("La matriz contiene valores faltantes.")
  
  asv_table <- asv_table[rowSums(asv_table) != 0, ]
  asv_table <- asv_table[, colSums(asv_table) != 0]
  
  asv_table <- sweep(asv_table, 2, colSums(asv_table), FUN = "/")
  
  resumen_asv <- as.data.frame(rowSums(asv_table))
  resumen_asv$sim_0 <- resumen_asv[,1] / sum(resumen_asv[,1])
  mod_asv <- resumen_asv["sim_0"]
  
  ## RICHNESS ####
  
  n_asv <- nrow(mod_asv)
  n_target <- round(n_asv * richness_factor)
  
  if (n_target < n_asv) {
    mod_asv <- mod_asv[sample(1:n_asv, n_target), 1, drop=FALSE]
  }
  
  if (n_target > n_asv) {
    extra <- runif(n_target - n_asv, 0, 1e-4)
    extra <- matrix(extra)
    rownames(extra) <- paste0("extra_ASV_", seq_len(nrow(extra)))
    colnames(extra) <- colnames(mod_asv)
    mod_asv <- rbind(mod_asv, extra)
  }
  
  n_asv <- nrow(mod_asv)
  
  ## CREAR PERFILES DE COMUNIDAD ###
  
  total_cols <- coms * columns
  reps_per_com <- columns
  
  community_profiles <- list()
  
  for (c in 1:coms) {
    
    base_c <- mod_asv
    
    # reordenamiento parcial por COMUNIDAD
    k <- round(shuffle_strength * n_asv)
    idx <- sample(seq_len(n_asv), k)
    
    tmp <- base_c[,1]
    tmp[idx] <- sample(tmp[idx])
    tmp <- tmp / sum(tmp)
    
    base_c[,1] <- tmp
    
    community_profiles[[c]] <- base_c
  }
  
  
  ### MATRIZ RESULTADO ####
  
  result <- matrix(NA, nrow=n_asv, ncol=total_cols)
  rownames(result) <- rownames(mod_asv)
  colnames(result) <- paste0("sim_", seq_len(total_cols))
  
  
  ## GENERAR RÉPLICAS ####
  
  for (i in 1:total_cols) {
    
    current_com <- ceiling(i / reps_per_com)
    rel_ab <- community_profiles[[current_com]][,1]
    
    k2 <- round(rep_shuffle_strength * n_asv)
    idx2 <- sample(seq_len(n_asv), k2)
    tmp2 <- rel_ab
    tmp2[idx2] <- sample(tmp2[idx2])
    rel_ab <- tmp2 / sum(tmp2)
    
    #---- DISTRIBUCIONES ####
    
    if(distr == "lognormal_standard"){
      factores <- rlnorm(n_asv, meanlog = 0, sdlog = 1)
      fact_sim_ab <- rel_ab * factores
    }
    
    if(distr == "lognormal_adjusted"){
      rel_ab_nz <- rel_ab[rel_ab > 0]
      mu <- mean(log(rel_ab_nz))
      sigma <- sd(log(rel_ab_nz))
      factores <- rlnorm(n_asv, meanlog = mu, sdlog = sigma)
      fact_sim_ab <- rel_ab * factores
    }
    
    if (distr == "lognormal_adjusted_truncated") {
      rel_ab_nz <- rel_ab[rel_ab > 0]
      mu <- mean(log(rel_ab_nz))
      sigma <- sd(log(rel_ab_nz))
      factores <- rlnorm(n_asv, meanlog = mu, sdlog = sigma)

      trunc_q <- 0.9
      umbral <- quantile(factores, trunc_q)
      factores_trunc <- pmin(factores, umbral)
      
      fact_sim_ab <- rel_ab * factores_trunc
    }
    
    if(distr == "normal_adjusted"){
      mu <- mean(rel_ab)
      sigma <- sd(rel_ab)
      factores <- rnorm(n_asv, mu, sigma)
      fact_sim_ab <- rel_ab * factores
    }
    
    if(distr == "nbinomial_adjusted"){
      mu <- mean(rel_ab)
      sigma <- sd(rel_ab)
      factores <- rnbinom(n_asv, mu, sigma)
      fact_sim_ab <- rel_ab * factores
    }
    
    if(distr == "OG"){
      fact_sim_ab <- rel_ab
    }
    
    
    ## EVENNESS ####
    fact_sim_ab <- fact_sim_ab^evenness
    
    ## ----RUIDO MULTIPLICATIVO ----
    fact_sim_ab <- fact_sim_ab * rlnorm(n_asv, meanlog = 0, sdlog = per_sample_sd)
    
    ## ----RUIDO ADITIVO  ----
    fact_sim_ab <- fact_sim_ab + runif(n_asv, 0, noise)
    
    ## MISASV ----
    if (misasv > 0) {
      n_zero <- round(misasv * n_asv)
      idx_zero <- sample(seq_len(n_asv), n_zero, replace = FALSE)
      fact_sim_ab[idx_zero] <- 0
    }
    
    result[, i] <- fact_sim_ab
  }
  
  # REORDENA #
  result <- result[order(result[,1], decreasing = TRUE), , drop=FALSE]
  
  ##### MODE ####
  
  if (mode == "relative") {
    result <- sweep(result, 2, colSums(result), FUN="/")
  }
  
  if (mode == "counts") {
    sampled_depths <- rnorm(ncol(result), mean=depth, sd=depth.sd)
    sampled_depths[sampled_depths < 10] <- 10
    
    for (j in 1:ncol(result)) {
      result[,j] <- result[,j] / sum(result[,j]) * sampled_depths[j]
    }
    
    result <- round(result)
  }
  
  
  
  ##### NMDS ----
  nmds_plot <- NULL
  
  if (NMDS) {
    if (!requireNamespace("vegan", quietly = TRUE)) stop("Instala 'vegan'")
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Instala 'ggplot2'")
    
    nmds_input <- sweep(result, 2, colSums(result), FUN="/")
    set.seed(123)
    
    # Ocultar mensajes y warnings del análisis NMDS
    nmds <- suppressWarnings(
      suppressMessages(
        vegan::metaMDS(t(nmds_input),
                       distance="bray",
                       k=2,
                       trymax=100,
                       trace=FALSE)
      )
    )
    
    nmds_df <- as.data.frame(nmds$points)
    nmds_df$sample <- rownames(nmds_df)
    nmds_df$community <- rep(paste0("Com_", seq_len(coms)), each = columns)
    
    nmds_plot <- ggplot2::ggplot(
      nmds_df,
      ggplot2::aes(MDS1, MDS2, color = community)
    ) +
      ggplot2::geom_point(size = 4) +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "NMDS de la matriz simulada")
  }
  
  ##### Tabla de parámetros ----
  parametros <- data.frame(
    parametro = c("distr", "evenness", "noise", "richness_factor", "coms",
                  "columns", "shuffle_strength", "rep_shuffle_strength",
                  "per_sample_sd", "misasv", "mode", "depth", "depth.sd",
                  "NMDS"),
    valor = c(distr, evenness, noise, richness_factor, coms,
              columns, shuffle_strength, rep_shuffle_strength,
              per_sample_sd, misasv, mode, depth, depth.sd, NMDS)
  )
  
  ##### TABLA RESUMEN ####
  
  rel_mat <- sweep(result, 2, colSums(result), FUN = "/")
  
  # Total ASVs
  total_asvs <- nrow(result)
  
  # Total muestras
  total_samples <- ncol(result)
  
  # Total comunidades
  total_comunidades <- coms
  
  ###### Rare ASVs ----
  
  filt <- filtering_ASV(t(result))
  rare_asvs <- length(filt$bin)
  
  
  ###### Singletons y doubletons ----
  singletons <- sum(rowSums(result) == 1)
  doubletons <- sum(rowSums(result) == 2)
  missingASVs <- sum(rowSums(result) == 0)
  
  rel_mat <- sweep(t(result), 1, rowSums(t(result)), FUN = "/")
  
  ###### alfa-diversidad ----
  shannon_vals  <- diversity(rel_mat, index = "shannon")
  D1_vals       <- alpha_1D(rel_mat)
  E1_vals       <- alpha_1E(rel_mat)
  pielou_vals   <- alpha_pielou(rel_mat)
  Chao1_vals   <- alpha_chao1(rel_mat)
  richness_vals <- rowSums(rel_mat > 0)
  
  mean_shannon <- mean(shannon_vals)
  mean_D1      <- mean(D1_vals)
  mean_E1      <- mean(E1_vals)
  mean_chao1  <- mean(Chao1_vals)
  mean_pielou  <- mean(pielou_vals)
  
  ###### beta-diversidad ----
  bray     <- beta_braycurtis(rel_mat)
  aitch    <- beta_aitchison(rel_mat)
  jaccard  <- beta_jaccard(rel_mat)
  
  mean_bray      <- mean(bray)
  mean_aitchison <- mean(aitch)
  mean_jaccard   <- mean(jaccard)
  
  ###### tabla resumen ----
  resumen_final <- data.frame(
    metric = c(
      "Total ASVs",
      "Total muestras",
      "Total comunidades",
      "ASVs raros",
      "Singletons",
      "Doubletons",
      "ASVs faltantes",
      "Alfa media (Shannon)",
      "Alfa media (D1)",
      "Alfa media (E1)",
      "Alfa media (Pielou)",
      "Alfa media (Chao1)",
      "Beta media (Bray-Curtis)",
      "Beta media (Aitchison)",
      "Beta media (Jaccard)"
    ),
    value = c(
      total_asvs,
      total_samples,
      total_comunidades,
      rare_asvs,
      singletons,
      doubletons,
      missingASVs,
      mean_shannon,
      mean_D1,
      mean_E1,
      mean_pielou,
      mean_chao1,
      mean_bray,
      mean_aitchison,
      mean_jaccard
    )
  )
  
  ###### ---- Imprimir Resultado final ----
  print(parametros)
  print(nmds_plot)
  print(resumen_final)
  
  return(list(
    simulated_table = as.data.frame(result),
    parameters_used = parametros,
    summary_table = resumen_final,
    nmds_plot = nmds_plot
  ))
}


  
  
  



