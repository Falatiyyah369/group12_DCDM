# GROUP 12 DASHBOARD
#setwd("~/Desktop/Datacleaning/Group12_Coursework/Group12_SQL_Final//")
  # 1. LOAD REQUIRED PACKAGES
  library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(tidyr)
library(cluster) 

# 2. IMPORT DATA AND ADD GROUP NAMES
# Relative paths: place groups.csv and results.csv in the same folder as this app file
  group_name <- read.csv("appendix/groups.csv",stringsAsFactors=FALSE)
  raw_data <- read.csv("appendix/results.csv",stringsAsFactors=FALSE)
  
# Keep one copy of each parameter-to-group mapping to avoid unnecessary duplicated rows
group_name <- group_name %>%
  select(parameter_id,group_name) %>%
  distinct()

# Remove an existing group_name column before joining to avoid .x and .y columns
raw_data <- raw_data %>%
  select(-any_of("group_name")) %>%
  left_join(group_name,by="parameter_id")

# Check how many group names could not be matched
cat("Missing group names:",sum(is.na(raw_data$group_name)),"\n")

# Save the joined data for checking and future use
write.csv(raw_data,"raw_data_with_group_name.csv",row.names=FALSE,na="")

# Calculate the total number of unique genes
total_unique_genes <- raw_data %>%
  filter(!is.na(example_gene), example_gene != "") %>%
  summarise(total = n_distinct(example_gene)) %>%
  pull(total)

# Count unique genes in each category
gene_coverage <- raw_data %>%
  filter(
    !is.na(example_gene),
    example_gene != "",
    !is.na(group_name),
    group_name != ""
  ) %>%
  select(example_gene, group_name) %>%
  distinct() %>%
  count(group_name, name = "number_of_genes") %>%
  mutate(
    percentage = round(
      100 * number_of_genes / total_unique_genes,
      2
    )
  ) %>%
  arrange(desc(number_of_genes))

print(gene_coverage)

# Display the results
print(gene_coverage)

# 3. DEFINE THE REQUIRED LACZ TISSUE COLUMNS
tissue_cols <- c(
  "lacz_blood","lacz_brain","lacz_colon","lacz_eye",
  "lacz_heart","lacz_kidney","lacz_liver","lacz_lung",
  "lacz_skeletal_muscle","lacz_skin","lacz_vascular_system"
)

# 4. CHECK REQUIRED COLUMNS
required_cols <- c(
  "example_gene",
  "p_value",
  "mouse_life_stage",
  "parameter_id"
)

missing_required <- setdiff(required_cols,names(raw_data))
if(length(missing_required) > 0){
  stop(
    paste(
      "Missing required columns:",
      paste(missing_required,collapse=", ")
    )
  )
}

# Create missing optional tissue columns as NA
raw_data[setdiff(tissue_cols,names(raw_data))] <- NA
# Create example_gene from the gene identifier supplied in the dataset
raw_data$example_gene <- trimws(as.character(raw_data$example_gene))
# Create missing analysis flags and default them to FALSE 
flag_cols <- c("analysis_id_conflict","analysis_id_anomaly")
raw_data[setdiff(flag_cols,names(raw_data))] <- FALSE
# 5. CONVERT LACZ CATEGORIES INTO NUMERICAL SCORES
# Expression = 1; no expression = 0; other categories = NA
lacz_score <- function(x){
  x <- tolower(trimws(as.character(x)))
  numeric_values <- suppressWarnings(as.numeric(x))
  score <- ifelse(
    !is.na(numeric_values),numeric_values,
    ifelse(x=="expression",1,
           ifelse(x=="no expression",0,NA_real_))
  )
  as.numeric(score)
}
# 6. CONVERT ANALYSIS FLAGS INTO TRUE/FALSE VALUES
# Recognise common text and numeric representations of TRUE
clean_flag <- function(x){
  tolower(trimws(as.character(x))) %in% c("true","t","1","yes")
}
# 7. PREPARE THE DATA FOR ANALYSIS
# Create a unique result ID if the dataset does not already contain one
if(!"result_id" %in% names(raw_data)){
  raw_data$result_id <- seq_len(nrow(raw_data))
}
raw_data$result_id <- as.character(raw_data$result_id)
# double check step: convert p-values to numeric and retain only valid p-values between 0 and 1
raw_data$p_value <- suppressWarnings(as.numeric(raw_data$p_value))
raw_data$p_value[!is.finite(raw_data$p_value) | raw_data$p_value<0 | raw_data$p_value>1] <- NA_real_
# Calculate -log10(p-value); the smallest positive machine value prevents log10(0)
raw_data$neg_log10_p <- ifelse(
  !is.na(raw_data$p_value),
  -log10(pmax(raw_data$p_value,.Machine$double.xmin)),
  NA_real_
)
# Convert tissue categories into numerical scores
raw_data[tissue_cols] <- lapply(raw_data[tissue_cols],lacz_score)
# Convert analysis flags into logical values
raw_data$analysis_id_conflict <- clean_flag(raw_data$analysis_id_conflict)
raw_data$analysis_id_anomaly <- clean_flag(raw_data$analysis_id_anomaly)
# Remove records without a valid gene symbol
clean_data <- raw_data %>%
  filter(!is.na(example_gene),trimws(example_gene)!="")
# Calculate the mean LacZ score across available tissues for each record
clean_data$mean_lacz_score <- rowMeans(clean_data[tissue_cols],na.rm=TRUE)
# Replace NaN values when no tissue scores are available
clean_data$mean_lacz_score[is.nan(clean_data$mean_lacz_score)] <- NA_real_
# Check the processed tissue scores and mean LacZ values
str(clean_data[tissue_cols])
summary(clean_data$mean_lacz_score)
# 8. SUMMARISE LACZ SCORES BY LIFE STAGE
# This provides a descriptive summary and is separate from the p-value visualisations
lacz_by_lifestage <- clean_data %>%
  filter(!is.na(mouse_life_stage),!is.na(mean_lacz_score)) %>%
  group_by(mouse_life_stage) %>%
  summarise(
    mean_lacz_score=mean(mean_lacz_score),
    n=n(),
    .groups="drop"
  )


# 9. PREPARE DASHBOARD SELECTION VALUES
# Obtain the available genes, life stages and phenotypes from the cleaned dataset
available_genes <- sort(unique(na.omit(clean_data$example_gene)))
available_stages <- sort(unique(na.omit(clean_data$mouse_life_stage)))
available_phenotypes <- sort(unique(trimws(as.character(clean_data$group_name))))
available_phenotypes <- available_phenotypes[
  !is.na(available_phenotypes) & available_phenotypes!=""
]
# Stop if no usable genes or phenotypes are available
if(length(available_genes)==0) stop("No valid gene symbols were found.")
if(length(available_phenotypes)==0) stop("No valid group names were found.")
# Set the slider maximum safely, including when all p-values are missing
max_neg_log10 <- suppressWarnings(max(clean_data$neg_log10_p,na.rm=TRUE))
if(!is.finite(max_neg_log10) || max_neg_log10<=0) max_neg_log10 <- 1
# 10. CREATE THE DASHBOARD USER INTERFACE
ui <- fluidPage(
  theme=bs_theme(bootswatch="flatly"),
  titlePanel("Group 12 Statistical Analysis Dashboard"),
  fluidRow(
    column(4,selectInput(
      "selected_gene","Select knockout gene:",
      choices=available_genes,
      selected=available_genes[1]
    )),
    column(4,br(),downloadButton("download_stats","Download statistical results"))
  ),
  hr(),
  uiOutput("gene_analysis_ui")
)
# 11. CREATE THE INTERFACE FOR THE SELECTED GENE
build_gene_ui <- function(){
  div(
    style="padding:15px;border:1px solid #dee2e6;border-radius:6px;margin:15px 0;",
    h3(textOutput("selected_gene_title")),
    wellPanel(
      h4("Analysis Controls"),
      fluidRow(
        column(4,sliderInput(
          "pval_window","-Log10(p-value) range:",
          min=0,max=max_neg_log10,
          value=c(0,max_neg_log10),step=0.1
        )),
        column(4,selectInput(
          "stage","Filter life stage:",
          choices=c("All",available_stages),selected="All"
        )),
        column(4,selectInput(
          "selected_phenotype","Select phenotype for Graph 2:",
          choices=available_phenotypes,
          selected=available_phenotypes[1]
        ))
      ),
      checkboxInput(
        "exclude_flags","Exclude analysis ID conflicts and anomalies",
        value=TRUE
      )
    ),
    h4("Graph 1: Phenotype Statistical Scores for the Selected Knockout Gene"),
    plotOutput("plot1",height="450px"),
    hr(),
    h4("Graph 2: Statistical Scores of All Knockout Genes for the Selected Phenotype"),
    plotOutput("plot2",height="450px"),
    hr(),
    h4("Graph 3: Clustering of Genes by Phenotype Statistical Scores"),
    plotOutput("plot3",height="550px")
  )
}
# 12. DEFINE THE SHINY SERVER
server <- function(input,output,session){
  # Display the dashboard controls and selected gene title
  output$gene_analysis_ui <- renderUI(build_gene_ui())
  output$selected_gene_title <- renderText({
    req(input$selected_gene)
    paste("Analysis for",input$selected_gene)
  })
  # 13. FILTER DATA FOR THE SELECTED GENE
  filtered_df <- reactive({
    req(input$selected_gene)
    # Select records matching the chosen knockout gene
    df <- clean_data %>%
      filter(example_gene==input$selected_gene)
    # Apply the selected -log10(p-value) display range
    if(!is.null(input$pval_window) && length(input$pval_window)==2){
      df <- df %>%
        filter(is.na(neg_log10_p) | between(neg_log10_p,input$pval_window[1],input$pval_window[2]))
    }
    # Apply the selected life-stage filter
    if(!is.null(input$stage) && input$stage!="All"){
      df <- df %>% filter(mouse_life_stage==input$stage)
    }
    # Exclude records flagged as analysis ID conflicts or anomalies
    if(isTRUE(input$exclude_flags)){
      df <- df %>% filter(!analysis_id_conflict,!analysis_id_anomaly)
    }
    df
  })
  # 14. GRAPH 1: PHENOTYPES FOR THE SELECTED KNOCKOUT GENE
  output$plot1 <- renderPlot({
    # Summarise the statistical scores for each phenotype
    df <- filtered_df() %>%
      filter(!is.na(group_name),group_name!="",!is.na(p_value),!is.na(neg_log10_p)) %>%
      group_by(group_name) %>%
      summarise(
        
        
        statistical_score=median(neg_log10_p),
        median_p_value=median(p_value),
        number_of_tests=n(),
        .groups="drop"
      )
    validate(need(nrow(df)>0,"No phenotype statistical results are available for this gene."))
    # Order phenotypes by score; this graph is descriptive and applies no multiple-testing classification
    df <- df %>%
      arrange(statistical_score) %>%
      mutate(group_name=factor(group_name,levels=group_name))
    # Display the phenotype scores; the dashed line marks the nominal p=0.05 score
    ggplot(df,aes(x=statistical_score,y=group_name))+
      geom_col(fill="#6F4E37")+
      geom_vline(xintercept=-log10(0.05),linetype="dashed",color="#6F4E37")+
      theme_minimal(base_size = 16) +
      theme( 
        plot.title = element_text(size = 20, face = "bold"),
        plot.subtitle = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14)
      ) +
      labs(
        title=paste(input$selected_gene,"- Phenotype Statistical Scores"),
        subtitle="Median -log10(p-value) per phenotype; dashed line marks the nominal p-value threshold of 0.05",
        x="-log10(p-value)",y="Phenotype"
      )
  })
  
  # 15. GRAPH 2: ALL KNOCKOUT GENES FOR THE SELECTED PHENOTYPE
  output$plot2 <- renderPlot({
    req(input$selected_phenotype)
    
    # Select records for the chosen phenotype
    df <- clean_data %>%
      filter(
        group_name == input$selected_phenotype,
        !is.na(example_gene),
        !is.na(p_value),
        !is.na(neg_log10_p)
      )
    
    # Apply the selected -log10(p-value) range
    if(!is.null(input$pval_window) && length(input$pval_window)==2){
      df <- df %>%
        filter(
          between(neg_log10_p, input$pval_window[1], input$pval_window[2])
        )
    }
    
    # Apply the selected life-stage filter
    if(!is.null(input$stage) && input$stage!="All"){
      df <- df %>% filter(mouse_life_stage == input$stage)
    }
    
    # Exclude flagged records when requested
    if(isTRUE(input$exclude_flags)){
      df <- df %>% filter(!analysis_id_conflict, !analysis_id_anomaly)
    }
    
    # Check that records remain after filtering
    validate(need(
      nrow(df)>0,
      "No knockout gene results are available for this phenotype and filter selection."
    ))
    
    # Summarise statistical scores for each knockout gene
    df <- df %>%
      group_by(example_gene) %>%
      summarise(
        statistical_score = median(neg_log10_p),
        median_p_value = median(p_value),
        number_of_tests = n(),
        .groups = "drop"
      )
    
    # Order genes by their median statistical scores
    df <- df %>%
      arrange(statistical_score) %>%
      mutate(example_gene = factor(example_gene, levels = example_gene))
    
    # Plot statistical scores for all available knockout genes
    ggplot(df, aes(x = statistical_score, y = example_gene)) +
      geom_col(fill = "#6F4E37") +
      geom_vline(
        xintercept = -log10(0.05),
        linetype = "dashed",
        color = "#6F4E37"
      ) +
      theme_minimal(base_size = 16) +
      theme(
        plot.title = element_text(size = 20, face = "bold"),
        plot.subtitle = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14)
      ) +
      labs(
        title = paste("Knockout Genes -", input$selected_phenotype),
        subtitle = "Median -log10(p-value) per gene; dashed line marks the nominal p-value threshold of 0.05",
        x = "-log10(p-value)",
        y = "Knockout gene"
      )
  })
  
  # 16. GRAPH 3: CLUSTERING GENES BY PHENOTYPE STATISTICAL SCORES
  output$plot3 <- renderPlot({
    
    # Keep all genes and phenotypes, including missing scores
    df <- clean_data %>%
      filter(
        !is.na(example_gene),
        !is.na(group_name),
        group_name != ""
      )
    
    # Apply the selected p-value range while retaining missing scores
    if(!is.null(input$pval_window) && length(input$pval_window) == 2){
      df <- df %>%
        filter(
          is.na(neg_log10_p) |
            between(neg_log10_p, input$pval_window[1], input$pval_window[2])
        )
    }
    
    
    # Apply life-stage filter
    if(!is.null(input$stage) && input$stage != "All"){
      df <- df %>% filter(mouse_life_stage == input$stage)
    }
    
    # Exclude flagged records if requested
    if(isTRUE(input$exclude_flags)){
      df <- df %>% filter(!analysis_id_conflict, !analysis_id_anomaly)
    }
    
    validate(need(nrow(df) > 0, "No data available for the heatmap."))
    
    # Calculate median scores for each gene-phenotype combination
    score_data <- df %>%
      filter(!is.na(neg_log10_p)) %>%
      group_by(example_gene, group_name) %>%
      summarise(
        statistical_score = median(neg_log10_p),
        .groups = "drop"
      )
    
    # Create all gene-phenotype combinations
    # Missing scores remain NA and will appear grey
    heatmap_data <- expand_grid(
      example_gene = sort(unique(df$example_gene)),
      group_name = sort(unique(df$group_name))
    ) %>%
      left_join(score_data, by = c("example_gene", "group_name"))
    
    # Create the complete gene-by-phenotype matrix
    score_matrix <- heatmap_data %>%
      pivot_wider(
        names_from = group_name,
        values_from = statistical_score
      ) %>%
      as.data.frame()
    
    rownames(score_matrix) <- score_matrix$example_gene
    score_matrix$example_gene <- NULL
    score_matrix <- as.matrix(score_matrix)
    storage.mode(score_matrix) <- "numeric"
    
    # Keep the original matrix for heatmap display
    # Create a separate matrix for clustering so imputation does not alter the heatmap
    clustering_matrix <- score_matrix
    
    # Remove phenotype columns with no observed scores from clustering only
    # Phenotype columns with observed scores are retained, including constant columns
    variable_columns <- colSums(!is.na(clustering_matrix)) > 0
    clustering_matrix <- clustering_matrix[, variable_columns, drop = FALSE]
    
    validate(need(
      ncol(clustering_matrix) >= 1,
      "No phenotype columns contain usable scores for clustering."
    ))
    
    # Remove genes with no observed scores from clustering only
    # These genes remain visible in the heatmap
    has_data <- rowSums(!is.na(clustering_matrix)) > 0
    clustering_matrix <- clustering_matrix[has_data, , drop = FALSE]
    
    validate(need(
      nrow(clustering_matrix) >= 2,
      "At least two genes with observed scores are required for clustering."
    ))
    
    # Impute missing values with phenotype medians for clustering only
    for(j in seq_len(ncol(clustering_matrix))){
      column_median <- median(clustering_matrix[, j], na.rm = TRUE)
      clustering_matrix[is.na(clustering_matrix[, j]), j] <- column_median
    }
    
    # Retain genes with identical profiles
    # Identical profiles have zero Euclidean distance and should not be removed
    
    # Perform hierarchical clustering using Euclidean distance and complete linkage
    gene_distance <- dist(clustering_matrix)
    gene_hclust <- hclust(gene_distance, method = "complete")
    
    # Evaluate cluster numbers using silhouette scores
    # A maximum of six clusters is considered, subject to the number of genes
    k_values <- if(nrow(clustering_matrix) >= 3){
      2:min(6, nrow(clustering_matrix) - 1)
    } else {
      integer(0)
    }
    
    silhouette_scores <- sapply(k_values, function(k){
      cluster_assignments <- cutree(gene_hclust, k = k)
      result <- tryCatch(
        silhouette(cluster_assignments, gene_distance),
        error = function(e) NULL
      )
      if(is.null(result)) return(NA_real_)
      mean(result[, "sil_width"])
    })
    
    # Select the cluster number with the highest silhouette score
    if(length(silhouette_scores) > 0 && any(is.finite(silhouette_scores))){
      best_k <- k_values[
        which.max(replace(
          silhouette_scores,
          !is.finite(silhouette_scores),
          -Inf
        ))
      ]
      mean_silhouette <- max(silhouette_scores, na.rm = TRUE)
    } else {
      # Use two clusters for visualisation if silhouette scoring is unavailable
      best_k <- 2
      mean_silhouette <- NA_real_
    }
    
    
    # Assign cluster labels to genes included in clustering
    gene_clusters <- cutree(gene_hclust, k = best_k)
    
    # Order clustered genes according to hierarchical clustering
    gene_order <- rownames(clustering_matrix)[gene_hclust$order]
    
    # Order phenotype columns according to hierarchical clustering
    if(ncol(clustering_matrix) >= 2){
      phenotype_order <- colnames(clustering_matrix)[
        hclust(dist(t(clustering_matrix)), method = "complete")$order
      ]
    } else {
      phenotype_order <- colnames(clustering_matrix)
    }
    
    # Add phenotype columns excluded from clustering back to the heatmap
    # This ensures that phenotypes with entirely missing scores remain visible
    remaining_phenotypes <- setdiff(colnames(score_matrix), phenotype_order)
    phenotype_order <- c(phenotype_order, remaining_phenotypes)
    
    # Prepare all original scores for heatmap display
    # Missing values remain NA and will be displayed in grey
    heatmap_data <- as.data.frame(as.table(score_matrix))
    names(heatmap_data) <- c("example_gene", "phenotype", "statistical_score")
    
    # Add cluster labels to genes included in clustering
    cluster_labels <- setNames(
      paste0(names(gene_clusters), " [Cluster ", gene_clusters, "]"),
      names(gene_clusters)
    )
    
    # Identify genes excluded from clustering because they have no observed scores
    remaining_genes <- setdiff(rownames(score_matrix), names(gene_clusters))
    
    # Create labels for all genes
    all_gene_labels <- setNames(rownames(score_matrix), rownames(score_matrix))
    all_gene_labels[names(cluster_labels)] <- cluster_labels
    all_gene_labels[remaining_genes] <- paste0(
      remaining_genes, " [Not clustered]"
    )
    
    # Arrange all genes and phenotypes in the heatmap
    heatmap_data <- heatmap_data %>%
      mutate(
        gene_label = unname(all_gene_labels[as.character(example_gene)]),
        gene_label = factor(
          gene_label,
          levels = rev(unname(
            all_gene_labels[c(gene_order, remaining_genes)]
          ))
        ),
        phenotype = factor(phenotype, levels = phenotype_order)
      )
    
    # Display clustering information
    cluster_subtitle <- if(is.finite(mean_silhouette)){
      paste0(
        "Hierarchical clustering | k = ", best_k,
        " | Mean silhouette = ", round(mean_silhouette, 3)
      )
    } else {
      paste0(
        "Hierarchical clustering | k = ", best_k,
        " | Silhouette score unavailable"
      )
    }
    
    # Plot all genes and phenotypes, including missing values
    ggplot(
      heatmap_data,
      aes(x = phenotype, y = gene_label, fill = statistical_score)
    ) +
      geom_tile(color = "white", linewidth = 0.3) +
      scale_fill_gradient(
        low = "#F5DEB3",
        high = "#3B2418",
        trans = "sqrt",
        na.value = "#EEEEEE",
        name = "-log10(p-value)"
      ) +
      theme_minimal(base_size = 16) +
      theme(
        plot.title = element_text(size = 20, face = "bold"),
        plot.subtitle = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13),
        panel.grid = element_blank()
      ) +
      labs(
        title = "Gene Clustering by Phenotype Statistical Scores",
        subtitle = cluster_subtitle,
        x = "Phenotype",
        y = "Knockout gene and cluster"
      )
  })
  
  # 17. PREPARE STATISTICAL RESULTS FOR DOWNLOAD
  # Uses filtered_df() so the download reflects the selected gene and the active filters
  get_gene_statistics <- reactive({
    
    # Summarise source p-values for each gene-phenotype combination
    # No multiple-testing adjustment is applied; these are descriptive summaries
    filtered_df() %>%
      filter(
        !is.na(example_gene),
        
        
        !is.na(group_name),
        group_name != "",
        !is.na(p_value)
      ) %>%
      group_by(example_gene, group_name) %>%
      summarise(
        median_p_value = median(p_value, na.rm = TRUE),
        median_neg_log10_p = median(neg_log10_p, na.rm = TRUE),
        mean_lacz_score = if (all(is.na(mean_lacz_score))) {
          NA_real_
        } else {
          mean(mean_lacz_score, na.rm = TRUE)
        },
        number_of_tests = n(),
        .groups = "drop"
      )
  })

  # 18. DOWNLOAD STATISTICAL RESULTS
  output$download_stats <- downloadHandler(
    
    # Generate a filename containing the current date
    filename = function(){
      paste0("Group12_IMPC_phenotype_statistics_", Sys.Date(), ".csv")
    },
    
    # Export the filtered statistical results
    content = function(file){
      stats <- get_gene_statistics()
      
      # Check whether statistical results are available
      if(nrow(stats) == 0){
        stop("No statistical results are available for download.")
      }
      
      # Save the results as a CSV file
      write.csv(stats, file, row.names = FALSE, na = "")
    }
  )
}

# 19. RUN THE SHINY APPLICATION
shinyApp(ui = ui, server = server)
