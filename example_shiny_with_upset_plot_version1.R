source("packages.R")

library(shiny)
library(DT)
library(plotly)
library(vcfR)
library(dplyr)
library(gtools)
library(ggplot2)
library(circlize)
library(shinycssloaders)
library(shinythemes)
library(ggbreak)
library(UpSetR)
library(data.table)

options(shiny.maxRequestSize = 50000 * 1024^2)

# Helper: Convert genotype matrix to binary presence/absence
get_presence_matrix <- function(gt_matrix) {
  apply(gt_matrix, 2, function(x) as.integer(x != "./." & x != "." & !is.na(x)))
}

ui <- fluidPage(
  titlePanel("VCF Viewer: snpEff Annotated vcf file"),
  
  sidebarLayout(
    sidebarPanel(
      fileInput("vcf_file", "Upload VCF File", accept = c(".vcf", ".vcf.gz")),
      textInput("filter_snpEff", "Filter by Gene or Annotation or Transcript_BioType or Annotation_Impact or Feature_Type", 
                placeholder = "e.g. missense, TP53, protein_coding, Modifier, Transcript"),
      downloadButton("download_chr", "Download Chromosome Plot"),
      downloadButton("download_circos", "Download Circos Plot (PDF)"),
      downloadButton("download_snpEff", "Download snpEff Parsed Table"),
      width = 3
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("snpEff Annotations", DTOutput("snpEff_vcf_full")),
        tabPanel("Summary Plots",
                 withSpinner(plotlyOutput("chr_plot")),
                 br(),
                 withSpinner(plotlyOutput("variant_type_plot")),
                 br(),
                 uiOutput("annotation_selector"),  # ⬅ Dynamic checkbox
                 br(),
                 withSpinner(plotlyOutput("variant_classification_plot")),
                 br(),
                 withSpinner(plotlyOutput("exon_variant_plot")),
                 br(),
                 withSpinner(plotlyOutput("snv_class_plot")),
                 br(),
                 withSpinner(plotlyOutput("top_mutated_genes_plot"))
        ),
        tabPanel("Genome Circos Plot", withSpinner(plotOutput("circos_plot"))),
        tabPanel("Annotation Table", withSpinner(DTOutput("annotation_table"))),
        tabPanel("INFO Field Plots",
                 withSpinner(plotlyOutput("af_plot", height = "400px")),
                 withSpinner(plotlyOutput("an_plot", height = "400px")),
                 withSpinner(plotlyOutput("dp_plot", height = "400px"))
        ),
        tabPanel("Genotype Table", DTOutput("genotype_table") %>% withSpinner()),
        tabPanel("Variant Quality Plot", plotlyOutput("qual_plot", height = "400px") %>% withSpinner()),
        tabPanel("Per Sample Variant Count", plotlyOutput("sample_variants_plot", height = "400px") %>% withSpinner()),
        tabPanel("Manhattan Plot",
                 plotlyOutput("manhattan_plot", height = "600px"),
                 br(),
                 h4("Filtered Manhattan Plot (by Gene/Annotation/Transcript BioType/Annotation_Impact/Feature_Type)"),
                 plotlyOutput("filtered_manhattan_plot", height = "400px")
        ),
        tabPanel("UpSet Plot",
                 fluidRow(
                   column(4,
                          radioButtons("group_by", "Group By:",
                                       choices = c("Variants", "Genes"),
                                       selected = "Variants"),
                          uiOutput("sample_selector")
                   ),
                   column(8,
                          plotOutput("upset_plot", height = "600px"),
                          hr(),
                          h4(textOutput("shared_title")),
                          verbatimTextOutput("shared_variants")
                   )
                 )
        )
      ),
      width = 9
    )
  )
)

# ================= SERVER ====================
server <- function(input, output, session) {
  
  vcf_data <- reactive({
    req(input$vcf_file)
    tryCatch({
      read.vcfR(input$vcf_file$datapath, verbose = FALSE)
    }, error = function(e) {
      showNotification(paste("Error reading VCF:", e$message), type = "error")
      NULL
    })
  })
  
  # === Dynamic UI for Annotation Checkbox ===
  output$annotation_selector <- renderUI({
    req(vcf_data())
    
    vcf <- vcf_data()
    ann_raw <- vcf@fix[, "INFO"]
    ann_values <- sub(".*ANN=([^;]+).*", "\\1", ann_raw)
    ann_list <- unlist(strsplit(ann_values, ","))
    annotation_types <- sapply(strsplit(ann_list, "\\|"), function(x) x[2])
    annotation_types <- annotation_types[!is.na(annotation_types) & annotation_types != ""]
    annotation_types <- unique(annotation_types)
    
    tagList(
      h4("Select Annotation Types to Display:"),
      div(style = "column-count: 3;",  # Makes checkboxes side-by-side
          checkboxGroupInput("selected_annotations", NULL,
                             choices = annotation_types,
                             selected = annotation_types)
      )
    )
  })
  
  parsed_ann_df <- reactive({
    vcf <- vcf_data()
    req(vcf)
    
    fix <- vcf@fix
    info <- fix[, "INFO"]
    
    ann_fields <- c("Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID",
                    "Feature_Type", "Feature_ID", "Transcript_BioType", "Rank",
                    "HGVS.c", "HGVS.p", "cDNA.pos / cDNA.length", "CDS.pos / CDS.length",
                    "AA.pos / AA.length", "Distance", "ERRORS / WARNINGS / INFO")
    
    parsed_ann <- lapply(seq_along(info), function(i) {
      ann_match <- regmatches(info[i], regexpr("ANN=[^;]*", info[i]))
      if (length(ann_match) == 0) return(rep(NA, length(ann_fields)))
      
      ann_str <- sub("ANN=", "", ann_match)
      first_ann <- unlist(strsplit(ann_str, ","))[1]
      parts <- strsplit(first_ann, "\\|")[[1]]
      vec <- rep(NA, length(ann_fields))
      vec[1:min(length(parts), length(ann_fields))] <- parts[1:min(length(parts), length(ann_fields))]
      vec
    })
    
    ann_df <- as.data.frame(do.call(rbind, parsed_ann), stringsAsFactors = FALSE)
    colnames(ann_df) <- ann_fields
    
    final_df <- data.frame(
      CHROM = fix[, "CHROM"],
      POS = fix[, "POS"],
      REF = fix[, "REF"],
      ALT = fix[, "ALT"],
      QUAL = as.numeric(fix[, "QUAL"]),
      ann_df,
      stringsAsFactors = FALSE
    )
    
    final_df
  })
  
  # ========== snpEff Table ========== #
  output$snpEff_vcf_full <- renderDT({
    final_df <- parsed_ann_df()
    req(final_df)
    
    if (input$filter_snpEff != "") {
      keyword <- tolower(input$filter_snpEff)
      final_df <- final_df %>%
        filter(grepl(keyword, tolower(Annotation)) 
               | grepl(keyword, tolower(Gene_Name)) 
               | grepl(keyword, tolower(Transcript_BioType))
               | grepl(keyword, tolower(Annotation_Impact))
               | grepl(keyword, tolower(Feature_Type)))
    }
    
    datatable(final_df, options = list(pageLength = 10), filter = "top")
  })
  
  # ========== Manhattan Plot ========== #
  create_manhattan_plot <- function(data) {
    req(nrow(data) > 0)
    chr <- data$CHROM
    pos <- as.numeric(data$POS)
    qual <- data$QUAL
    
    valid <- complete.cases(chr, pos, qual)
    df <- data.frame(CHR = chr[valid], BP = pos[valid], P = qual[valid])
    
    df$CHR <- gsub("^chr", "", df$CHR, ignore.case = TRUE)
    df$CHR <- factor(df$CHR, levels = mixedsort(unique(df$CHR)))
    
    df <- df[order(df$CHR, df$BP), ]
    chr_lengths <- aggregate(BP ~ CHR, data = df, FUN = max)
    chr_lengths$cum_len <- c(0, cumsum(head(chr_lengths$BP, -1)))
    df <- merge(df, chr_lengths[, c("CHR", "cum_len")], by = "CHR")
    df$pos_cum <- df$BP + df$cum_len
    
    df$color <- rep(c("blue", "green", "red"), length.out = nlevels(df$CHR))[as.numeric(df$CHR)]
    
    plot_ly(
      data = df,
      x = ~pos_cum,
      y = ~P,
      type = "scatter",
      mode = "markers",
      marker = list(color = df$color, size = 5),
      text = ~paste("CHR:", CHR, "<br>POS:", BP, "<br>QUAL:", round(P, 3)),
      hoverinfo = "text"
    ) %>%
      layout(
        xaxis = list(title = "Genomic Position", tickvals = chr_lengths$cum_len,
                     ticktext = as.character(chr_lengths$CHR), tickangle = 360),
        yaxis = list(title = "QUAL Score", range = c(0, max(df$P, na.rm = TRUE) + 1)),
        showlegend = FALSE
      )
  }
  
  output$manhattan_plot <- renderPlotly({
    create_manhattan_plot(parsed_ann_df())
  })
  
  output$filtered_manhattan_plot <- renderPlotly({
    data <- parsed_ann_df()
    if (input$filter_snpEff != "") {
      keyword <- tolower(input$filter_snpEff)
      data <- data %>% filter(grepl(keyword, tolower(Annotation)) 
                              | grepl(keyword, tolower(Gene_Name)) 
                              | grepl(keyword, tolower(Transcript_BioType))
                              | grepl(keyword, tolower(Annotation_Impact))
                              | grepl(keyword, tolower(Feature_Type))
      )
    }
    create_manhattan_plot(data)
  })
  
  # ========== Chromosome Summary plot and Genome Circos plot ========== #
  chr_plot_obj <- reactive({
    vcf <- vcf_data()
    chroms <- vcf@fix[, "CHROM"]
    data.frame(Chromosome = chroms) %>%
      count(Chromosome) %>%
      ggplot(aes(x = Chromosome, y = n)) +
      geom_bar(stat = "identity", fill = "steelblue") +
      theme_minimal() +
      labs(title = "Variants per Chromosome", y = "Count", x = "Chromosome") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  
  output$chr_plot <- renderPlotly({
    ggplotly(chr_plot_obj())
  })
  
  # ======= Variant type plot ======== #
  output$variant_type_plot <- renderPlotly({
    req(vcf_data())
    vcf <- vcf_data()
    
    # Extract REF and ALT fields
    ref <- as.character(vcf@fix[, "REF"])
    alt <- as.character(vcf@fix[, "ALT"])
    
    # Classify variant types
    variant_type <- ifelse(nchar(ref) == 1 & nchar(alt) == 1, "SNP",
                           ifelse(nchar(ref) < nchar(alt), "Insertion",
                                  ifelse(nchar(ref) > nchar(alt), "Deletion", "Other")))
    
    # Count each type
    df <- as.data.frame(table(variant_type))
    
    # Plot with plotly
    plot_ly(df, x = ~variant_type, y = ~Freq, type = "bar",
            marker = list(color = c("cyan", "seagreen", "tomato", "gray"))) %>%
      layout(title = "Variant Type Distribution",
             xaxis = list(title = "Variant Type"),
             yaxis = list(title = "Count"))
  })
  
  # ====== Variant Classification Plot ======
  output$variant_classification_plot <- renderPlotly({
    req(vcf_data())
    
    vcf <- vcf_data()
    ann_raw <- vcf@fix[, "INFO"]
    ann_values <- sub(".*ANN=([^;]+).*", "\\1", ann_raw)
    ann_list <- unlist(strsplit(ann_values, ","))
    annotation_types <- sapply(strsplit(ann_list, "\\|"), function(x) x[2])
    annotation_types <- annotation_types[!is.na(annotation_types) & annotation_types != ""]
    
    df <- as.data.frame(table(annotation_types))
    colnames(df) <- c("Annotation", "Count")
    
    # Filter if user has selected annotations
    if (!is.null(input$selected_annotations)) {
      df <- df[df$Annotation %in% input$selected_annotations, ]
    }
    
    p <- ggplot(df, aes(x = reorder(Annotation, -Count), y = Count, fill = Annotation)) +
      geom_bar(stat = "identity") +
      labs(title = "Variant Classification (SnpEff Annotations)",
           x = "Annotation Type", y = "Count") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      scale_y_break(c(500, 160000), scales = 0.3) +
      coord_flip() +
      guides(fill = "none")
    
    ggplotly(p)
  })
  
  # ======= Exon Variant Plot ========= #
  
  output$exon_variant_plot <- renderPlotly({
    req(vcf_data())
    
    vcf <- vcf_data()
    
    # Extract the ANN column from INFO field
    ann_raw <- vcf@fix[, "INFO"]
    
    # Extract values that contain ANN=
    ann_values <- sub(".*ANN=([^;]+).*", "\\1", ann_raw)
    
    # Split annotations (comma-separated) and extract the 2nd field (Annotation)
    ann_list <- unlist(strsplit(ann_values, ","))
    annotation_types <- sapply(strsplit(ann_list, "\\|"), function(x) x[2])
    
    # Filter out any NA values and regions like "INTRON"
    exon_variants <- c("exon_variant", "3_prime_UTR_variant", "5_prime_UTR_variant", 
                       "non_coding_transcript_exon_variant", "5_prime_UTR_premature_start_codon_gain_variant", 
                       "missense_variant", "synonymous_variant", "splice_acceptor_variant", 
                       "splice_donor_variant", "splice_region_variant")
    
    annotation_types <- annotation_types[annotation_types %in% exon_variants]
    
    # Create a data frame for plot
    df <- as.data.frame(table(annotation_types))
    colnames(df) <- c("Annotation", "Count")
    
    # Plot with plotly
    p <- ggplot(df, aes(x = reorder(Annotation, -Count), y = Count, fill = Annotation)) +
      geom_bar(stat = "identity") +
      labs(title = "Exon-related Variants",
           x = "Annotation Type", y = "Count") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      coord_flip() +
      guides(fill = "none")  # Remove this line if you want to keep the legend
    
    ggplotly(p)
  })
  
  # ====== SNV Class plot ====== #
  
  output$snv_class_plot <- renderPlotly({
    req(vcf_data())
    vcf <- vcf_data()
    
    ref <- vcf@fix[, "REF"]
    alt <- vcf@fix[, "ALT"]
    
    # Only keep SNVs (1 base each)
    is_snv <- nchar(ref) == 1 & nchar(alt) == 1
    ref_snv <- ref[is_snv]
    alt_snv <- alt[is_snv]
    
    # Create mutation type labels like "C>T"
    mutation <- paste(ref_snv, ">", alt_snv, sep = "")
    
    # Count mutations
    mutation_counts <- as.data.frame(table(mutation))
    colnames(mutation_counts) <- c("Mutation", "Count")
    
    # Plot
    p <- ggplot(mutation_counts, aes(x = reorder(Mutation, -Count), y = Count, fill = Mutation)) +
      geom_bar(stat = "identity") +
      labs(title = "SNV Classes", x = "Mutation Type", y = "Count") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      guides(fill = "none")  # Hide the legend if not needed
    
    ggplotly(p)
  })
  
  # ========== Top mutated genes plot ============= #
  
  output$top_mutated_genes_plot <- renderPlotly({
    req(vcf_data())
    
    vcf <- vcf_data()
    ann_raw <- vcf@fix[, "INFO"]
    ann_values <- sub(".*ANN=([^;]+).*", "\\1", ann_raw)
    ann_list <- unlist(strsplit(ann_values, ","))
    
    # Extract gene names (field 4 from ANN, i.e. x[4])
    gene_names <- sapply(strsplit(ann_list, "\\|"), function(x) x[4])
    gene_names <- gene_names[!is.na(gene_names) & gene_names != ""]
    
    # Count and take top 20
    gene_table <- as.data.frame(table(gene_names))
    colnames(gene_table) <- c("Gene", "Count")
    gene_table <- gene_table[order(-gene_table$Count), ]
    top20 <- head(gene_table, 20)
    
    # Plot
    p <- ggplot(top20, aes(x = reorder(Gene, Count), y = Count, fill = Gene)) +
      geom_bar(stat = "identity") +
      coord_flip() +
      labs(title = "Top 20 Mutated Genes", x = "Gene", y = "Count") +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggplotly(p)
  })
  
  # ======= Circos plot ========= #
  
  output$circos_plot <- renderPlot({
    vcf <- vcf_data()
    chr <- vcf@fix[, "CHROM"]
    pos <- as.numeric(vcf@fix[, "POS"])
    df <- data.frame(chr = chr, start = pos, end = pos + 1)
    circos.clear()
    circos.initializeWithIdeogram(species = "hg19")
    circos.genomicDensity(df, col = "tomato", track.height = 0.2)
  })
  
  output$download_chr <- downloadHandler(
    filename = function() {"chromosome_plot.png"},
    content = function(file) {
      ggsave(file, plot = chr_plot_obj(), device = "png", width = 8, height = 6)
    }
  )
  
  output$download_circos <- downloadHandler(
    filename = function() {"circos_plot.pdf"},
    content = function(file) {
      pdf(file, width = 8, height = 8)
      vcf <- vcf_data()
      chr <- vcf@fix[, "CHROM"]
      pos <- as.numeric(vcf@fix[, "POS"])
      df <- data.frame(chr = chr, start = pos, end = pos + 1)
      circos.clear()
      circos.initializeWithIdeogram(species = "hg19")
      circos.genomicDensity(df, col = "tomato", track.height = 0.2)
      dev.off()
    }
  )
  
  # INFO field ========== plots ========== (AF, AN, DP) #
  info_values <- reactive({
    vcf <- vcf_data()
    info <- vcf@fix[, "INFO"]
    
    extract_field <- function(info_str, field) {
      match <- sub(paste0(".*\\b", field, "=([^;]+).*"), "\\1", info_str)
      as.numeric(ifelse(grepl(field, info_str), match, NA))
    }
    
    data.frame(
      AF = sapply(info, extract_field, field = "AF"),
      AN = sapply(info, extract_field, field = "AN"),
      DP = sapply(info, extract_field, field = "DP")
    )
  })
  
  output$af_plot <- renderPlotly({
    p <- ggplot(info_values(), aes(x = AF)) +
      geom_histogram(fill = "blue", bins = 30) +
      theme_minimal() +
      labs(title = "Allele Frequency (AF)", x = "AF", y = "Count")
    ggplotly(p)
  })
  
  output$an_plot <- renderPlotly({
    p <- ggplot(info_values(), aes(x = AN)) +
      geom_histogram(fill = "darkgreen", bins = 30) +
      theme_minimal() +
      labs(title = "Allele Number (AN)", x = "AN", y = "Count")
    ggplotly(p)
  })
  
  output$dp_plot <- renderPlotly({
    p <- ggplot(info_values(), aes(x = DP)) +
      geom_histogram(fill = "darkorange", bins = 30) +
      theme_minimal() +
      labs(title = "Read Depth (DP)", x = "DP", y = "Count")
    ggplotly(p)
  })
  
  # ========== Genotype table & qual plot & sample variants plot ========== #
  
  output$genotype_table <- renderDT({
    req(vcf_data())
    gt <- extract.gt(vcf_data(), element = "GT", as.numeric = FALSE)
    datatable(gt, options = list(pageLength = 10))
  })
  
  output$qual_plot <- renderPlotly({
    req(vcf_data())
    qual <- vcf_data()@fix[, "QUAL"]
    qual <- as.numeric(qual)
    
    p <- ggplot(data.frame(Quality = qual), aes(x = Quality)) +
      geom_histogram(binwidth = 20, fill = "darkgreen", color = "black") +
      labs(title = "Distribution of Variant Quality", x = "QUAL", y = "Count") +
      theme_minimal()
    
    ggplotly(p)
  })
  
  output$sample_variants_plot <- renderPlotly({
    req(vcf_data())
    gt <- extract.gt(vcf_data(), element = "GT", as.numeric = FALSE)
    present_counts <- colSums(gt != "0/0" & !is.na(gt))
    df <- data.frame(Sample = names(present_counts), Variants = present_counts)
    
    p <- ggplot(df, aes(x = Sample, y = Variants, fill = Sample)) + 
      geom_col() + 
      labs(title = "Number of Variants per Sample", x = "Sample", y = "Variant Count") + 
      theme_minimal() + 
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggplotly(p)
  })
  
  # ========== Download snpEff parsed table ========== #
  
  output$download_snpEff <- downloadHandler(
    filename = function() { "snpEff_parsed_annotations.tsv" },
    content = function(file) {
      vcf <- vcf_data()
      fix <- vcf@fix
      info <- fix[, "INFO"]
      
      ann_fields <- c("Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID",
                      "Feature_Type", "Feature_ID", "Transcript_BioType", "Rank",
                      "HGVS.c", "HGVS.p", "cDNA.pos / cDNA.length", "CDS.pos / CDS.length",
                      "AA.pos / AA.length", "Distance", "ERRORS / WARNINGS / INFO")
      
      parsed_ann <- lapply(seq_along(info), function(i) {
        ann_match <- regmatches(info[i], regexpr("ANN=[^;]*", info[i]))
        if (length(ann_match) == 0) {
          return(rep(NA, length(ann_fields)))
        }
        ann_str <- sub("ANN=", "", ann_match)
        first_ann <- unlist(strsplit(ann_str, ","))[1]
        parts <- strsplit(first_ann, "\\|")[[1]]
        vec <- rep(NA, length(ann_fields))
        vec[1:min(length(parts), length(ann_fields))] <- parts[1:min(length(parts), length(ann_fields))]
        vec
      })
      
      ann_df <- as.data.frame(do.call(rbind, parsed_ann), stringsAsFactors = FALSE)
      colnames(ann_df) <- ann_fields
      
      final_df <- data.frame(
        CHROM = fix[, "CHROM"],
        POS = fix[, "POS"],
        REF = fix[, "REF"],
        ALT = fix[, "ALT"],
        ann_df,
        stringsAsFactors = FALSE
      )
      
      write.table(final_df, file, sep = "\t", quote = FALSE, row.names = FALSE)
    }
  )
  
  # ========== Annotation table ========== #
  
  output$annotation_table <- renderDT({
    vcf <- vcf_data()
    info <- vcf@fix[, "INFO"]
    chr <- vcf@fix[, "CHROM"]
    pos <- vcf@fix[, "POS"]
    ref <- vcf@fix[, "REF"]
    alt <- vcf@fix[, "ALT"]
    
    ann_fields <- c("Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID",
                    "Feature_Type", "Feature_ID", "Transcript_BioType", "Rank",
                    "HGVS.c", "HGVS.p", "cDNA.pos / cDNA.length", "CDS.pos / CDS.length",
                    "AA.pos / AA.length", "Distance", "ERRORS / WARNINGS / INFO")
    
    all_ann_rows <- lapply(seq_along(info), function(i) {
      ann_match <- regmatches(info[i], regexpr("ANN=[^;]*", info[i]))
      if (length(ann_match) == 0) return(NULL)
      ann_str <- sub("ANN=", "", ann_match)
      ann_entries <- unlist(strsplit(ann_str, ","))
      do.call(rbind, lapply(ann_entries, function(entry) {
        fields <- strsplit(entry, "\\|")[[1]]
        row <- rep(NA, length(ann_fields))
        row[1:min(length(fields), length(ann_fields))] <- fields[1:min(length(fields), length(ann_fields))]
        data.frame(t(row), CHROM = chr[i], POS = pos[i], REF = ref[i], ALT = alt[i], stringsAsFactors = FALSE)
      }))
    })
    
    ann_df <- bind_rows(all_ann_rows)
    if (nrow(ann_df) == 0) {
      return(data.frame(Message = "No ANN annotations found."))
    }
    colnames(ann_df)[1:length(ann_fields)] <- ann_fields
    datatable(ann_df, options = list(scrollX = TRUE, pageLength = 10))
  })
  
  # ==== Upset plot part ==== #
  
  output$sample_selector <- renderUI({
    vcf <- vcf_data()
    samples <- colnames(vcf@gt)[-1]
    checkboxGroupInput("selected_samples", "Select Samples (min 3):",
                       choices = samples, selected = head(samples, 3))
  })
  
  variant_df <- reactive({
    req(input$selected_samples)
    validate(need(length(input$selected_samples) >= 3, "Please select at least 3 samples."))
    
    vcf <- vcf_data()
    gt_matrix <- extract.gt(vcf, element = "GT")
    presence_matrix <- get_presence_matrix(gt_matrix[, input$selected_samples, drop = FALSE])
    
    # Default grouping: CHROM:POS (variant)
    ids <- paste(vcf@fix[, "CHROM"], vcf@fix[, "POS"], sep = ":")
    
    if (input$group_by == "Genes") {
      # Try to parse gene names from INFO (assumes ANN= or CSQ= format)
      info_fields <- vcf@fix[, "INFO"]
      gene_names <- sapply(strsplit(info_fields, ";"), function(x) {
        ann_field <- grep("ANN=|CSQ=", x, value = TRUE)
        if (length(ann_field) == 0) return(NA)
        ann_content <- sub("ANN=|CSQ=", "", ann_field)
        first_ann <- strsplit(ann_content, ",")[[1]][1]
        fields <- strsplit(first_ann, "\\|")[[1]]
        if (length(fields) < 4) return(NA)
        gene <- fields[4]
        ifelse(gene == "", NA, gene)
      })
      ids <- gene_names
    }
    
    df <- data.frame(id = ids, presence_matrix)
    df <- df[!is.na(df$id), ]  # Remove rows with NA IDs
    
    # Aggregate: combine rows with the same ID using logical OR
    df_agg <- aggregate(. ~ id, data = df, FUN = function(x) as.integer(any(x > 0)))
    rownames(df_agg) <- df_agg$id
    df_agg$id <- NULL
    
    df_agg
  })
  
  output$upset_plot <- renderPlot({
    df_unique <- variant_df()
    
    UpSetR::upset(
      df_unique,
      nsets = ncol(df_unique),
      order.by = "freq",
      sets = colnames(df_unique),
      keep.order = TRUE,
      sets.bar.color = "#2c7fb8",
      main.bar.color = "#41ab5d",
      text.scale = 1.5
    )
  })
  
  output$shared_title <- renderText({
    paste(ifelse(input$group_by == "Genes", "Genes", "Variants"),
          "Present in All Selected Samples")
  })
  
  output$shared_variants <- renderPrint({
    df_unique <- variant_df()
    shared <- rownames(df_unique)[rowSums(df_unique) == ncol(df_unique)]
    cat("Number of shared", tolower(input$group_by), "across all selected samples:", length(shared), "\n\n")
    if (length(shared) > 0) {
      print(shared)
    } else {
      cat("None shared across all selected samples.")
    }
  })
  
}

# ========== Run App ========== #
shinyApp(ui = ui, server = server)
