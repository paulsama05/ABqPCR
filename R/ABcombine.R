#' Combine qPCR Summaries, Guided
#'
#' Function is only compatible with summary ".csv" files generated using ABcompCT or ABcompCTguided AND stored in the working directory. Combines individual data frames into a single data frame then uses dCT and fold change data to rerun analysis and output summary data frames and graphs.
#' @param NULL No parameters passed to function; function prompts user to input names of files to be combined
#' @return A data frame with final values from mean CTs through fold change values, including fold change-related stats
#' @description
#' Combines data frames output by ABcompCT/ABcompCTguided into a new data frame and generates updated summary data frames, graphs
#'
#' @export
ABcombine <- function(){
  number_files <- as.numeric(readline(prompt = "How many files do you want to combine? "))
  while(is.na(number_files)){
    number_files <- as.numeric(readline(prompt = "Non-numeric value entered. Please try again. "))
  }
  first_file <- readline(prompt = "Enter first file name EXACTLY and include the \".csv\" extension. ")
  while(!(first_file %in% list.files())){
    first_file <- readline(prompt = paste0("No such file found in this directory (",getwd() ,"). Try new name or back out and reset directory. "))
  }
  dataframe <- read.csv(first_file, header = T, row.names=1)
  for(i in 1:(number_files-1)){
    next_name <- readline(prompt = paste0("Enter name for file #",as.character(i+1) ," as before. "))
    while(!(next_name %in% list.files())){
      next_name <- readline(prompt = paste0("No such file found in this directory (",getwd() ,"). Try new name or back out and reset directory. "))
    }
    next_file <- read.csv(next_name, header = T, row.names=1)
    dataframe <- bind_rows(dataframe, next_file)
  }
  master_df <- dataframe %>% dplyr::select(Sample.Name,Target.Name,mean.CT,dCT, ddCT, fold_change) %>% arrange(Sample.Name,Target.Name)
  target_control <- (master_df %>% filter(dCT == 0))$Target.Name[1]
  sample_control <- (master_df %>% filter(is.na(ddCT) & Target.Name!=target_control))$Sample.Name[1]
  rep.num <- min((master_df %>% group_by(Sample.Name, Target.Name) %>% summarize(rep.num = n()))$rep.num)
  if(rep.num<3){
    print("One or more samples has less than 3 replicates. No statistical analysis will be run ")
    fc_df<- master_df %>% filter(Target.Name!=target_control & Sample.Name!= sample_control) %>% group_by(Sample.Name,Target.Name) %>% summarise(mean.fc = mean(fold_change))
    ggplot(fc_df, aes(Target.Name, mean.fc))+geom_col(position = "dodge",aes(fill = Sample.Name)) + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted")  + theme_minimal()
    ggsave("combo_bargraph.pdf")
    final_summary <- left_join(master_df, fc_df, by = c("Sample.Name","Target.Name"))
    write.csv(final_summary,"combo_summary.csv")
  }else{
    fc_df<- master_df %>% filter(Target.Name!=target_control & Sample.Name!= sample_control) %>% group_by(Sample.Name,Target.Name) %>% summarise(mean.fc = mean(fold_change), std.dev = sd(fold_change),sdmax = mean(fold_change) + sd(fold_change), sdmin = mean(fold_change)-sd(fold_change))
    ggplot(fc_df, aes(Target.Name, mean.fc, fill = Sample.Name))+geom_col(position = "dodge") + labs(title="Fold Change of Target Genes", x = "Target Genes", y = "Fold Change", fill = "Sample Name") + geom_hline(yintercept = 1, linetype = "dotted") + theme_minimal() + geom_errorbar(position = "dodge", aes(ymin = sdmin, ymax = sdmax))
    ggsave("combo_bargraph.pdf")
    final_summary <- left_join(master_df, fc_df, by = c("Sample.Name","Target.Name"))
    write.csv(final_summary,"combo_summary.csv")
    dCT_df <- master_df %>% filter(Target.Name!=target_control)
    dCT_df$Sample.Name <- relevel(as.factor(dCT_df$Sample.Name), sample_control)
    targets <- unique(dCT_df$Target.Name)
    col_names <- c("target","Sample A", "Sample B", "ddCT","error","pvalues")
    final_stats <- as.data.frame(matrix(nrow = 1, ncol = length(col_names)))
    colnames(final_stats) <- col_names
    for(i in targets){
      tukey_summary <- summary(glht(lm(data = dCT_df[dCT_df$Target.Name==i,], dCT ~ Sample.Name), linfct = mcp(Sample.Name ="Tukey")))$test
      tukey_df <- as.data.frame(cbind(tukey_summary$coefficients,tukey_summary$sigma,tukey_summary$pvalues))
      tukey_df <- tukey_df %>% mutate(comparison = rownames(tukey_df), target = i) %>%  dplyr::select(target, comparison, everything()) %>% separate(comparison, sep = " - ", into = c("Sample A","Sample B"))
      colnames(tukey_df) <- col_names
      final_stats <- rbind(final_stats, tukey_df)
    }
    final_stats <- final_stats %>% slice(2:nrow(final_stats))
    rownames(final_stats)<-1:length(rownames(final_stats))
    write.csv(final_stats, "combo_1way_ANOVA.csv")
  }
  return(final_summary)
}
