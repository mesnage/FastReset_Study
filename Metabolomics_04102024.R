library(lmerTest)
library(readxl)
library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(ggembl)

metabolites <- read_excel('/Users/robin/Documents/BUWI/Research/fastreset_study/Lifespin/BUW_24_001_Metabolite_Profiles_Processed_noUS_noGABA.xlsx', 
                          sheet = 1, range = "B1:DJ257", col_types = "numeric")


names_metabolites <- colnames(metabolites)
names_metabolites <- gsub("\\[mmol/L\\]", "", names_metabolites)
names_metabolites <- gsub("\\[au\\]", "", names_metabolites)

colnames(metabolites) <- names_metabolites

names_samples <- read_excel('/Users/robin/Documents/BUWI/Research/fastreset_study/Lifespin/BUW_24_001_Metabolite_Profiles_Processed.xlsx', 
                          sheet = 1, range = "A1:A257")

row.names(metabolites) <- names_samples$`Materialbezeichnung Kunde`
myTheme <- theme(panel.background = element_blank(),
                 axis.line = element_line(color = "black"),
                 text = element_text(color = 'black', size = 12),
                 legend.key=element_blank())


remove_missing_cols <- function(data, threshold = 0.5) {
  missing_values <- colMeans(is.na(data))
  cols_to_remove <- names(missing_values[missing_values > threshold])
  data <- data[, !(names(data) %in% cols_to_remove)]
  return(data)
}


# Remove columns with >50% missing values
metabolites_cleaned <- remove_missing_cols(metabolites, threshold = 0.5)
rm(metabolites)


# Function to replace NA by 1/5 of the minimum positive value
replace_missing_values <- function(data) {
  min_positive_values <- sapply(data, function(x) {
    min_pos <- min(x[which(x > 0)], na.rm = TRUE)
    return(min_pos)
  })
  
  for (col in 1:ncol(data)) {
    data[is.na(data[, col]), col] <- min_positive_values[col] / 5
  }
  
  return(data)
}

# Replace NA by 1/5 of the minimum positive value
metabolites_cleaned_imputed <- replace_missing_values(metabolites_cleaned)
rm(metabolites_cleaned)

# Function to normalize and log-transform peak intensities
normalize_and_log <- function(data) {
  # Normalize to median within-sample peak intensity
  normalized_data <- t(apply(data, 1, function(x) x / median(x)))
  
  # Log transformation
  log_transformed_data <- log10(normalized_data)  
  
  return(log_transformed_data)
}

metabolites_cleaned_imputed_normalised <- normalize_and_log(metabolites_cleaned_imputed)

# Convert to data frame with row and column names preserved
metabolites_cleaned_imputed_normalised <- as.data.frame(metabolites_cleaned_imputed_normalised)
row.names(metabolites_cleaned_imputed_normalised) <- names_samples$`Materialbezeichnung Kunde`

#Load metadata
metadata <- read_excel('/Users/robin/Documents/BUWI/Research/fastreset_study/Lifespin/BUW_24_001_Metadata.xlsx', 
           sheet = 1)

identical(metadata$`Materialbezeichnung Kunde`, row.names(metabolites_cleaned_imputed_normalised)) 


 # Merging the metadata and metabolites data frames by 'id'
 data_merged <- cbind(metadata, metabolites_cleaned_imputed_normalised)

 # Preparing a data frame to store the outputs
 results <- data.frame(
   Metabolite = character(),
   Estimate_GroupMFP = numeric(),
   Std.Error_GroupMFP = numeric(),
   P.value_GroupMFP = numeric(),
   Estimate_TimepointT1_GroupMFP = numeric(),
   Std.Error_TimepointT1_GroupMFP = numeric(),
   P.value_TimepointT1_GroupMFP = numeric(),
   Estimate_TimepointT2_GroupMFP = numeric(),
   Std.Error_TimepointT2_GroupMFP = numeric(),
   P.value_TimepointT2_GroupMFP = numeric(),
   Estimate_TimepointT3_GroupMFP = numeric(),
   Std.Error_TimepointT3_GroupMFP = numeric(),
   P.value_TimepointT3_GroupMFP = numeric(),
   Estimate_TimepointT1 = numeric(),
   Std.Error_TimepointT1 = numeric(),
   P.value_TimepointT1 = numeric(),
   Estimate_TimepointT2 = numeric(),
   Std.Error_TimepointT2 = numeric(),
   P.value_TimepointT2 = numeric(),
   Estimate_TimepointT3 = numeric(),
   Std.Error_TimepointT3 = numeric(),
   P.value_TimepointT3 = numeric()
   
 )
 
 # Assuming the rest of your setup is correct and 'results' dataframe is initialized
 
 # Iterating over each metabolite in the metabolites data frame
 for (metabolite in names(data_merged)[-c(1:7)]) {  # Adjusted to exclude non-metabolite columns correctly
   # Dynamically building the formula with backticks around metabolite names
   # This handles names that aren't syntactically valid variable names in R
   formula_str <- paste("`", metabolite, "` ~ Timepoint*Group + (1|ID)", sep="")
   model_formula <- as.formula(formula_str)
   
   # Attempt to fit the linear mixed model
   # Using tryCatch to gracefully handle any errors that occur during model fitting
   fit_result <- tryCatch({
     model <- lmer(model_formula, data = data_merged)
     summary_model <- summary(model)
     
     # Check if "Timepoint" is a term in the model before trying to extract coefficients
     if("TimepointT1" %in% rownames(summary_model$coefficients)) {
       data.frame(
         Metabolite = metabolite,
         Estimate_GroupMFP = summary_model$coefficients["GroupMFP", "Estimate"],
         Std.Error_GroupMFP = summary_model$coefficients["GroupMFP", "Std. Error"],
         P.value_GroupMFP = summary(summary_model)$coefficients["GroupMFP", "Pr(>|t|)"],
         Estimate_TimepointT1_GroupMFP = summary_model$coefficients["TimepointT1:GroupMFP", "Estimate"],
         Std.Error_TimepointT1_GroupMFP = summary_model$coefficients["TimepointT1:GroupMFP", "Std. Error"],
         P.value_TimepointT1_GroupMFP = summary(summary_model)$coefficients["TimepointT1:GroupMFP", "Pr(>|t|)"],
         Estimate_TimepointT2_GroupMFP = summary_model$coefficients["TimepointT2:GroupMFP", "Estimate"],
         Std.Error_TimepointT2_GroupMFP = summary_model$coefficients["TimepointT2:GroupMFP", "Std. Error"],
         P.value_TimepointT2_GroupMFP = summary(summary_model)$coefficients["TimepointT2:GroupMFP", "Pr(>|t|)"],
         Estimate_TimepointT3_GroupMFP = summary_model$coefficients["TimepointT3:GroupMFP", "Estimate"],
         Std.Error_TimepointT3_GroupMFP = summary_model$coefficients["TimepointT3:GroupMFP", "Std. Error"],
         P.value_TimepointT3_GroupMFP = summary(summary_model)$coefficients["TimepointT3:GroupMFP", "Pr(>|t|)"],
         Estimate_TimepointT1 = summary_model$coefficients["TimepointT1", "Estimate"],
         Std.Error_TimepointT1 = summary_model$coefficients["TimepointT1", "Std. Error"],
         P.value_TimepointT1 = summary(summary_model)$coefficients["TimepointT1", "Pr(>|t|)"],
         Estimate_TimepointT2 = summary_model$coefficients["TimepointT2", "Estimate"],
         Std.Error_TimepointT2 = summary_model$coefficients["TimepointT2", "Std. Error"],
         P.value_TimepointT2 = summary(summary_model)$coefficients["TimepointT2", "Pr(>|t|)"],
         Estimate_TimepointT3 = summary_model$coefficients["TimepointT3", "Estimate"],
         Std.Error_TimepointT3 = summary_model$coefficients["TimepointT3", "Std. Error"],
         P.value_TimepointT3 = summary(summary_model)$coefficients["TimepointT3", "Pr(>|t|)"]
       )
     } else {
       data.frame(
         Metabolite = metabolite,
         Estimate = NA,  # Placeholder if Timepoint is not a term
         Std.Error = NA,
         t.value = NA,
         P.value = NA
       )
     }
   }, error = function(e) {
     # Return NA values if the model fails to fit
     data.frame(
       Metabolite = metabolite,
       Estimate = NA,
       Std.Error = NA,
       t.value = NA,
       P.value = NA,
       ErrorMessage = as.character(e$message)  # Store the error message
     )
   })
   
   # Adding the fit_result to the results data frame
   results <- rbind(results, fit_result)
 }

results$P.value_TimepointT1_GroupMFP <- p.adjust(results$P.value_TimepointT1_GroupMFP, method = 'BH')
results$P.value_TimepointT2_GroupMFP <- p.adjust(results$P.value_TimepointT2_GroupMFP, method = 'BH')
results$P.value_TimepointT3_GroupMFP <- p.adjust(results$P.value_TimepointT3_GroupMFP, method = 'BH')
 
#Make a graphical representation
 
 # PCA
 genPca <- prcomp(data_merged[, 8:ncol(data_merged)])
 genPcaFrame <- data.frame(genPca$x)
 genPcaFrame$Timepoint <- data_merged$Timepoint
 genPcaFrame$Sex <- data_merged$Sex
 genPcaFrame$Group <- data_merged$Group
 genPcaFrame$ID <- data_merged$ID
 genPcaFrame$Timepoint_Group <- paste(data_merged$Timepoint, data_merged$Group)
 
 summary(genPca)
 
 custom_colors <- c("firebrick2", "chartreuse4", "steelblue3", "azure4")  # Add more colors as needed
 
A <- ggplot(genPcaFrame, aes(x = PC1, y = PC2, color = factor(Timepoint), shape = Group)) +
  geom_point(size = 2, alpha = 0.6) + 
  guides(color = guide_legend(ncol = 1)) +
  scale_color_manual(values = custom_colors) + theme_embl() + 
   labs(x = "PC1 (23.5%)", y = "PC2 (7.8%)", color = "Groups")+ facet_wrap(~Group) +
  theme(panel.background = element_blank(),
        axis.line = element_line(color = "black"),
        text = element_text(color = 'black', size = 12),
        legend.key=element_blank(), legend.title=element_blank()) + labs(tag = 'B')
 
 
 
 
 heatmap_figure <- results
 
 cor.mtest <- function(mat, ...) {
   mat <- as.matrix(mat)
   n <- ncol(mat)
   p.mat<- matrix(NA, n, n)
   diag(p.mat) <- 0
   for (i in 1:(n - 1)) {
     for (j in (i + 1):n) {
       tmp <- cor.test(mat[, i], mat[, j], na.action = "na.omit", ...)
       p.mat[i, j] <- p.mat[j, i] <- tmp$p.value
     }  }
   colnames(p.mat) <- rownames(p.mat) <- colnames(mat)
   p.mat
 }

 
 # Create the heatmap
 p <- reshape2::melt(heatmap_figure[,c(1,7,10,13)])
 c <- reshape2::melt(heatmap_figure[,c(1,5,8,11)])
 
 # Convert the matrix to long format
 data_long <- cbind(c, p$value)
 
 colnames(data_long) <- c("Metabolite", "Timepoint", "Estimate", "Significance")
 
 signif.num <- function(x) {
   symnum(x, corr = FALSE, na = FALSE, legend = FALSE,
          cutpoints = c(0, 0.001, 0.01, 0.05, 1), 
          symbols = c("***", "**", "*", " "))
 }
 
 data_long$Significance <- signif.num(data_long$Significance)
 
 data_long <- data_long %>%
   mutate(Timepoint = recode(Timepoint,
                             "Estimate_TimepointT1_GroupMFP" = "T0 vs T1",
                             "Estimate_TimepointT2_GroupMFP" = "T0 vs T2",
                             "Estimate_TimepointT3_GroupMFP" = "T0 vs T3"))
 
 # Capitalize "myo-inositol" and reverse the order of metabolites
 data_long <- data_long %>%
   mutate(Metabolite = ifelse(Metabolite == "myo-Inositol ", "Myo-inositol ", Metabolite)) %>%
   arrange(desc(Metabolite))
 
 # Convert Metabolite to a factor to retain the order in the plot
 data_long$Metabolite <- factor(data_long$Metabolite, levels = unique(data_long$Metabolite))
 
 # Create the plot
 heatmap <- ggplot(data_long, aes(x = Timepoint, y = Metabolite, fill = Estimate)) +
   geom_tile(color = "white") +  # Draw the tiles
   geom_text(aes(label = Significance), color = "black", size = 5, vjust = 0.75, hjust = 0.5) +  # Center the text
   scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0) +
   labs(x = "Timepoint", y = "Metabolite", fill = "Estimate (MFP vs Control)") +
   theme_embl() +
   theme(legend.position = "bottom",                    # Move legend to the bottom
         legend.direction = "horizontal",               # Make the legend horizontal
         legend.title = element_text(hjust = 0.5),      # Center the legend title
         legend.text = element_text(hjust = 0.5),
         legend.key.height = unit(0.5, "cm"),           # Adjust the height of the color bar
         legend.key.width = unit(1, "cm"),            # Adjust the width of the color bar
         legend.box = "horizontal",                     # Ensure horizontal legend
         legend.box.just = "center") +                  # Center the legend box
   guides(fill = guide_colorbar(title.position = "bottom", 
                                title.hjust = 0.5,
                                label.position = "bottom",
                                label.hjust = 0.5,
                                nrow = 2)) + labs(tag = 'A')
  
 
 # Merging the metadata and metabolites data frames by 'id'
 data_merged_plot <- cbind(metadata, metabolites_cleaned_imputed)
 
 data_merged_plot$Timepoint <- factor(data_merged_plot$Timepoint, levels = c('T0', 'T1', 'T2', 'T3'))
 
D <- data_merged_plot %>%
   ggplot(aes(x = Timepoint, y = `3-Hydroxybutyric acid `, color = Group)) +
   geom_boxplot(outlier.size = 0.5) +
   geom_line(aes(x = Timepoint, y = `3-Hydroxybutyric acid `, group = ID), alpha = 0.15) +
   labs(x = "Timepoint", y = "3-Hydroxybutyric \nacid [mmol/L]") + facet_grid(~Group) + theme_embl() +
   myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
   scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = 'C')
 
E <- data_merged_plot %>%
   ggplot(aes(x = Timepoint, y = `Acetone `, color = Group)) +
   geom_boxplot(outlier.size = 0.5) +
   geom_line(aes(x = Timepoint, y = `Acetone `, group = ID), alpha = 0.15) +
   labs(x = "Timepoint", y = "Acetone [mmol/L]") + facet_grid(~Group) + theme_embl() +
  myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = '')
 
G <- data_merged_plot %>%
  ggplot(aes(x = Timepoint, y = `Acetoacetic acid `, color = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_line(aes(x = Timepoint, y = `Acetoacetic acid `, group = ID), alpha = 0.15) +
  labs(x = "Timepoint", y = "Acetoacetic acid [mmol/L]") + facet_grid(~Group) + theme_embl() +
  myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = '')

H <- data_merged_plot %>%
  ggplot(aes(x = Timepoint, y = `Glucose `, color = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_line(aes(x = Timepoint, y = `Glucose `, group = ID), alpha = 0.15) +
  labs(x = "Timepoint", y = "Glucose [mmol/L]") + facet_grid(~Group) + theme_embl() +
  myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = '')

I <- data_merged_plot %>%
  ggplot(aes(x = Timepoint, y = `Dimethylsulfone `, color = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_line(aes(x = Timepoint, y = `Dimethylsulfone `, group = ID), alpha = 0.15) +
  labs(x = "Timepoint", y = "Dimethylsulfone [mmol/L]") + facet_grid(~Group) + theme_embl() +
  myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = '')

J <- data_merged_plot %>%
  ggplot(aes(x = Timepoint, y = `Succinic acid `, color = Group)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_line(aes(x = Timepoint, y = `Succinic acid `, group = ID), alpha = 0.15) +
  labs(x = "Timepoint", y = "Succinic acid [mmol/L]") + facet_grid(~Group) + theme_embl() +
  myTheme + theme(legend.position = "none", axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  scale_color_manual(values = c("MFP" = "firebrick2", "Control" = "black")) + labs(tag = '')


 lay <- rbind(c(1,1,2,2,2), c(1,1,3,4,5), c(1,1,6,7,8))
 
 jpeg('/Users/robin/Documents/BUWI/Research/fastreset_study/Lifespin/Figure.jpeg', units="in", width=11, height=9, res=300)
 
 gridExtra::grid.arrange(heatmap, A,D,E,G, H, I, J, layout_matrix = lay)
 
 dev.off()
 