#' qPCR Comparative CT Analysis, Guided
#'
#' Function is only compatible with qPCR data in Applied Biosystems formatting that is stored in the working directory as a ".csv". Parses key information (sample name, target names and CT values) from input data frame, generates mean CT, dCT, ddCT and fold change values, and then returns an updated data frame. If multiple biological replicates are present, also runs appropriate statistical tests depending on sample numbers and user input. Graphs, summary data frames, and statistical analysis results are saved into working directory.
#' @param NULL No parameters passed to function; function prompts user for inputs (file name, control names, replicates, pairing)
#' @return A data frame with final values from mean CTs through fold change values (fold change-related stats if multiple replicates)
#' @description
#' Guides user in uploading qPCR data from a system file and processes it in the manner of the function ABcompCT
#'
#' @export
ABcompCTguided <- function(){
  file_name <- readline(prompt = "What is the name of your target file? Enter name EXACTLY and include the \".csv\" extension. ")
  while(!(file_name %in% list.files())){
    file_name <- readline(prompt = paste0("No such file found in this directory (",getwd() ,"). Try new name or back out and reset directory. "))
  }
  replicates <- readline(prompt = "Are there multiple BIOLOGICAL replicates in your data? Y or N? ")
  replicates <- toupper(sub("^(.?).*","\\1",replicates))
  while(replicates!="N" & replicates!="Y"){
    replicates<- readline(prompt = "\"Replicate\" entry must start with \"Y\" or \"N\" ")
    replicates <- toupper(sub("^(.?).*","\\1",replicates))
  }
  if(replicates=="N"){
    dataframe <- read.csv(file_name, skip = 14, header = T)
    mean_ct <- dataframe %>% dplyr::select(c(Sample.Name,Target.Name,CT)) %>% group_by(Sample.Name, Target.Name) %>% summarize(mean.CT = mean(CT)) %>% ungroup()
    target_control <- readline(prompt="What is the name of your control target/housekeeping gene? ")
    while(!(target_control %in% mean_ct$Target.Name)){
      target_control<-readline(prompt = "Gene name not found. Please re-enter. ")
    }
    dCT <- mean_ct %>% group_by(Sample.Name) %>% mutate(dCT = mean.CT - mean.CT[Target.Name==target_control])
    sample_control <- readline(prompt="What is the name of your control sample? ")
    while(!(sample_control %in% mean_ct$Sample.Name)){
      sample_control<-readline(prompt = "Sample name not found. Please re-enter. ")
    }
    fold_change <- dCT %>% ungroup() %>% group_by(Target.Name) %>% mutate(ddCT = dCT - dCT[Sample.Name==sample_control]) %>% filter(Target.Name != target_control & Sample.Name!=sample_control) %>% mutate(fold_change = 2^(-ddCT)) %>% ungroup()
    ggplot(fold_change, aes(Target.Name, fold_change))+geom_col(position = "dodge",aes(fill = Sample.Name)) + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted")  + theme_minimal()
    ggsave(paste0(sub(".csv$","",file_name),"_bargraph.pdf"))
    final_summary <- left_join(dCT,fold_change, by = c("Sample.Name", "Target.Name","mean.CT", "dCT"))
    write.csv(final_summary,paste0(sub(".csv$","",file_name),"_summary.csv"))
  }else{
    dataframe <- read.csv(file_name, skip = 14, header = T)
    separator <- readline(prompt = "In your sample names, what is the separator between the sample type and the replicate number/name? ")
    while(sum(grepl(separator,dataframe$Sample.Name)) != length(dataframe$Sample.Name)){
      separator <- readline(prompt = "Indicated separator not found in all sample names. Enter new value or exit function. ")
    }
    mean_ct <- dataframe %>% dplyr::select(c(Sample.Name,Target.Name,CT)) %>% separate(Sample.Name, sep = separator, into = c("Sample.Name","Replicate")) %>%  group_by(Sample.Name, Target.Name, Replicate) %>% summarize(mean.CT = mean(CT))
    target_control <- readline(prompt="What is the name of your control target/housekeeping gene? ")
    while(!(target_control %in% mean_ct$Target.Name)){
      target_control<-readline(prompt = "Gene name not found. Please re-enter. ")
    }
    dCT <- mean_ct %>% ungroup() %>% group_by(Sample.Name, Replicate) %>% mutate(dCT = mean.CT - mean.CT[Target.Name==target_control]) %>% ungroup()
    sample_control <- readline(prompt="What is the name of your control sample? ")
    while(!(sample_control %in% mean_ct$Sample.Name)){
      sample_control<-readline(prompt = "Sample name not found. Please re-enter. ")
    }
    fold_change <- dCT %>% group_by(Target.Name, Replicate) %>% mutate(ddCT = dCT - dCT[Sample.Name==sample_control]) %>% filter(Target.Name != target_control & Sample.Name!=sample_control) %>% mutate(fold_change = 2^(-ddCT)) %>% ungroup()
    fold_change_summaries <- fold_change %>% group_by(Sample.Name,Target.Name) %>% summarise(mean.fc = mean(fold_change), std.dev = sd(fold_change), sdmax = mean(fold_change) + sd(fold_change), sdmin = mean(fold_change)-sd(fold_change))
    final_summary <- dCT %>% left_join(fold_change_2, by = c("Sample.Name", "Target.Name","Replicate", "mean.CT", "dCT")) %>%  left_join(fold_change_summaries, by = c("Sample.Name", "Target.Name"))
    write.csv(final_summary,paste0(sub(".csv$","",file_name),"_summary.csv"))
    if(length(unique(mean_ct$Replicate))>2){
      ggplot(fold_change, aes(Target.Name, fold_change))+geom_boxplot(aes(fill = Sample.Name)) + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal()
      ggsave(paste0(sub(".csv$","",file_name),"_boxplot.pdf"))
      ggplot(fold_change_summaries, aes(Target.Name, mean.fc, fill = Sample.Name))+geom_col(position = "dodge") + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal() + geom_errorbar(position = "dodge", aes(ymin = sdmin, ymax = sdmax))
      ggsave(paste0(sub(".csv$","",file_name),"_bargraph.pdf"))
      if(length(unique(mean_ct$Sample.Name))==2){
        pairing <- readline(prompt = "Only two distinct sample types identified, so a t-test will be run. Are your samples paired? T or F? ")
        pairing <- toupper(sub("^(.?).*","\\1",pairing))
        while(pairing!="T" & pairing!="F"){
          pairing<- readline(prompt = "\"Pairing\" entry must start with \"T\" or \"F\" ")
          pairing <- toupper(sub("^(.?).*","\\1",pairing))
        }
        pairing <- as.logical(pairing)
        dCT$Sample.Name <-relevel(as.factor(dCT$Sample.Name), sample_control)
        targets <- unique(dCT$Target.Name)[unique(dCT$Target.Name)!=target_control]
        col_names <- c("target","ddCT","error","pvalues")
        ttest_out <- as.data.frame(matrix(nrow = length(targets), ncol = length(col_names)))
        colnames(ttest_out)<-col_names
        for(i in 1:length(targets)){
          ttest_summary <- t.test(data = dCT[dCT$Target.Name==targets[i],], dCT ~ Sample.Name, paired = pairing)
          ttest_out[i,] <- c(targets[i], ttest_summary$estimate[2]-ttest_summary$estimate[1],ttest_summary$stderr,ttest_summary$p.value)
        }
        write.csv(ttest_out,paste0(sub(".csv$","",file_name),"_ttest.csv"))
      }else{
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
        write.csv(final_stats, paste0(sub(".csv$","",file_name),"_1way_ANOVA.csv"))
      }
    }else{
      ggplot(fold_change_summaries, aes(Target.Name, mean.fc, fill = Sample.Name))+geom_col(position = "dodge") + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal()
      ggsave(paste0(sub(".csv$","",file_name),"_bargraph.pdf"))
      print("Only 2 replicates; insufficient replicates for statistical analysis (no t-test or ANOVA run)")
    }
  }
  return(final_summary)
}
