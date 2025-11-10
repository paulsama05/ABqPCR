#' qPCR Comparative CT Analysis
#'
#' Function is only compatible with qPCR data in Applied Biosystems formatting. Parses key information (Sample name, target names and CT values) from input data frame, generates mean CT, dCT, ddCT and fold change values, and then returns an updated data frame. If multiple biological replicates are present, also runs appropriate statistical tests depending on sample numbers and user input. Graphs, summary data frames, and statistical analysis results are saved into working directory.
#' @param data Data frame of raw qPCR data (e.g., sample and target names with CT values)
#' @param target_control Control gene name
#' @param sample_control Control sample name
#' @param sep For biological replicates, character between the sample name and replicate information in "Sample Name" column
#' @param paired  Indicates how to run t-test if # samples = 2 and # replicates >= 3
#' @return A data frame with final values from mean CTs through fold change values (fold change-related stats if multiple replicates)
#' @description
#' Processes comparative CT data from Applied Biosystems qPCR output and generates summary data frames, graphs
#'
#' @export
ABcompCT <- function(data, target_control, sample_control, sep = NA, paired = FALSE){
  if(!is.data.frame(data)){
    stop("Input must be data frame.")
  }
  if(is.na(sep)){
    mean_ct <- data %>% dplyr::select(c(Sample.Name,Target.Name,CT)) %>% group_by(Sample.Name, Target.Name) %>% summarize(mean.CT = mean(CT)) %>% ungroup()
    while(!(target_control %in% mean_ct$Target.Name)){
      target_control<-readline(prompt = "Control target gene name not found. Please re-enter. ")
    }
    dCT <- mean_ct %>% group_by(Sample.Name) %>% mutate(dCT = mean.CT - mean.CT[Target.Name==target_control])
    while(!(sample_control %in% mean_ct$Sample.Name)){
      sample_control<-readline(prompt = "Control sample name not found. Please re-enter. ")
    }
    fold_change <- dCT %>% ungroup() %>% group_by(Target.Name) %>% mutate(ddCT = dCT - dCT[Sample.Name==sample_control]) %>% filter(Target.Name != target_control & Sample.Name!=sample_control) %>% mutate(fold_change = 2^(-ddCT)) %>% ungroup()
    ggplot(fold_change, aes(Target.Name, fold_change))+geom_col(position = "dodge",aes(fill = Sample.Name)) + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted")  + theme_minimal()
    ggsave("comp_CT_bargraph.pdf")
    final_summary <- left_join(dCT,fold_change, by = c("Sample.Name", "Target.Name","mean.CT", "dCT"))
    write.csv(final_summary,"comp_CT_summary.csv")
  }else{
    while(sum(grepl(sep,data$Sample.Name)) != length(data$Sample.Name)){
      sep <- readline(prompt = "Indicated separator not found in all sample names. Enter new value or exit function. ")
    }
    mean_ct <- data %>% dplyr::select(c(Sample.Name,Target.Name,CT)) %>% separate(Sample.Name, sep = sep, into = c("Sample.Name","Replicate")) %>%  group_by(Sample.Name, Target.Name, Replicate) %>% summarize(mean.CT = mean(CT))
    while(!(target_control %in% mean_ct$Target.Name)){
      target_control<-readline(prompt = "Control target gene name not found. Please re-enter. ")
    }
    dCT <- mean_ct %>% ungroup() %>% group_by(Sample.Name, Replicate) %>% mutate(dCT = mean.CT - mean.CT[Target.Name==target_control]) %>% ungroup()
    while(!(sample_control %in% mean_ct$Sample.Name)){
      sample_control<-readline(prompt = "Control sample name not found. Please re-enter. ")
    }
    fold_change <- dCT %>% group_by(Target.Name, Replicate) %>% mutate(ddCT = dCT - dCT[Sample.Name==sample_control]) %>% filter(Target.Name != target_control & Sample.Name!=sample_control) %>% mutate(fold_change = 2^(-ddCT)) %>% ungroup()
    fold_change_summaries <- fold_change %>% group_by(Sample.Name,Target.Name) %>% summarise(mean.fc = mean(fold_change), std.dev = sd(fold_change), sdmax = mean(fold_change) + sd(fold_change), sdmin = mean(fold_change)-sd(fold_change))
    final_summary <- dCT %>% left_join(fold_change_2, by = c("Sample.Name", "Target.Name","Replicate", "mean.CT", "dCT")) %>%  left_join(fold_change_summaries, by = c("Sample.Name", "Target.Name"))
    write.csv(final_summary,"comp_CT_summary.csv")
    if(length(unique(mean_ct$Replicate))>2){
      ggplot(fold_change, aes(Target.Name, fold_change))+geom_boxplot(aes(fill = Sample.Name)) + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal()
      ggsave("comp_CT_boxplot.pdf")
      ggplot(fold_change_summaries, aes(Target.Name, mean.fc, fill = Sample.Name))+geom_col(position = "dodge") + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal() + geom_errorbar(position = "dodge", aes(ymin = sdmin, ymax = sdmax))
      ggsave("comp_CT_bargraph.pdf")
      if(length(unique(mean_ct$Sample.Name))==2){
        while(paired!=TRUE & paired!=FALSE){
          paired<- as.logical(readline(prompt = "\"Paired\" parameter must be TRUE or FALSE. "))
        }
        if(paired==TRUE){
          print("Only two unique samples. Paired t-test run as requested")
        }else{
          print("Only two unique samples. Unpaired t-test run by default")
        }
        dCT$Sample.Name <-relevel(as.factor(dCT$Sample.Name), sample_control)
        targets <- unique(dCT$Target.Name)[unique(dCT$Target.Name)!=target_control]
        col_names <- c("target","ddCT","error","pvalues")
        ttest_out <- as.data.frame(matrix(nrow = length(targets), ncol = length(col_names)))
        colnames(ttest_out)<-col_names
        for(i in 1:length(targets)){
          ttest_summary <- t.test(data = dCT[dCT$Target.Name==targets[i],], dCT ~ Sample.Name, paired = paired)
          ttest_out[i,] <- c(targets[i], ttest_summary$estimate[2]-ttest_summary$estimate[1],ttest_summary$stderr,ttest_summary$p.value)
        }
        write.csv(ttest_out,"comp_CT_ttest.csv")
      }else{
        if(paired==T){
          print("Paired t-test requested, but sample number >2. 1-Way ANOVA run instead")
        }else{
          print("Greater than two unique samples. 1-way ANOVA run.")
        }
        dCT$Sample.Name <-relevel(as.factor(dCT$Sample.Name), sample_control)
        targets <- unique(dCT$Target.Name)[unique(dCT$Target.Name)!=target_control]
        col_names <- c("target","Sample A", "Sample B", "ddCT","error","pvalues")
        final_stats <- as.data.frame(matrix(nrow = 1, ncol = length(col_names)))
        colnames(final_stats) <- col_names
        for(i in targets){
          tukey_summary <- summary(glht(lm(data = dCT[dCT$Target.Name==i,], dCT ~ Sample.Name), linfct = mcp(Sample.Name ="Tukey")))$test
          tukey_df <- as.data.frame(cbind(tukey_summary$coefficients,tukey_summary$sigma,tukey_summary$pvalues))
          tukey_df <- tukey_df %>% mutate(comparison = rownames(tukey_df), target = i) %>%  dplyr::select(target, comparison, everything()) %>% separate(comparison, sep = " - ", into = c("Sample A","Sample B"))
          colnames(tukey_df) <- col_names
          final_stats <- rbind(final_stats, tukey_df)
        }
        final_stats <- final_stats %>% slice(2:nrow(final_stats))
        rownames(final_stats)<-1:length(rownames(final_stats))
        write.csv(final_stats, "comp_CT_1way_ANOVA.csv")
      }
    }else{
      ggplot(fold_change_summaries, aes(Target.Name, mean.fc, fill = Sample.Name))+geom_col(position = "dodge") + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal()
      ggsave("comp_CT_bargraph.pdf")
      print("Only 2 replicates; insufficient replicates for statistical analysis (no t-test or ANOVA run)")
    }
  }
  return(final_summary)
}
