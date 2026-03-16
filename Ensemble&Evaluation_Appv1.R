library(terra)
library(geodata)
library(sp)
library(usdm)
library(shiny)
library(ridigbio)
library(bslib)
library(dismo)
library(mgcv)
library(ecospat)
#install.packages("reactlog")
#Press ctrl + F3 to open up a reactivity diagram that'll show how each reactive expression connects to one another and see the flow from input to output
reactlog::reactlog_enable()
#Change max file size upload (1.5GB)
options(shiny.maxRequestSize = 1.5 * 1024 ^ 3)

ui <- fluidPage(
  theme = bs_theme(bootswatch = "sandstone"),
  tabsetPanel(
    tabPanel("Uploads",
             sidebarLayout(
               sidebarPanel(
                 headerPanel(" "),
                 fileInput("test", "Please input _test.csv"),
                 fileInput("absence", "Please input _absence.csv"),
                 headerPanel(" "),
                 numericInput("seed", "Set Seed for absence points", value = "0"),
                 checkboxInput("filename", "Use (test.csv) file name for Genus and species for Downloads", value = FALSE),
                 headerPanel(" "),
                 headerPanel(" "),
                 fileInput("GAM", "GAM.tif"),
                 fileInput("ME", "ME.tif"),
                 fileInput("BRT", "BRT.tif"),
                 
               ),#barPanel
               mainPanel(
                 tabsetPanel(
                   tabPanel("Test/Absence",
                           plotOutput("test_abs_map")
                            ),#tab
                   tabPanel("GAM",
                           plotOutput("plotGAMPreds")
                   ),#tab
                   tabPanel("Maxent",
                           plotOutput("plotMEPreds")
                   ),#tab
                   tabPanel("BRT",
                           plotOutput("plotBRTPreds")
                   ),#tab
                 )#setPanel
               )#mainPanel
             )#sidebarlayout
             ),#1stPanel
    tabPanel("Model evaluation & Boyce",
             tabsetPanel(
               tabPanel("GAM",
                        tabsetPanel(
                          tabPanel("Evaluation",
                                   headerPanel(" "),
                                   verbatimTextOutput("GAMevals"),
                                   headerPanel(" "),
                                   plotOutput("GAMwhisker")
                                   ),#tabin
                          tabPanel("Kappa, Sensitivity, Specificity",
                                   headerPanel(" "),
                                   textOutput("maxKappaValueGAM"),
                                   plotOutput("kappaPlotGAM"),
                                   headerPanel(" "),
                                   tableOutput("thresholdGAM"),
                                   headerPanel(" "),
                                   textOutput("maxSensSpecGAM")
                          ),#tabin
                          tabPanel("TSS, Boyce & AUC",
                                   headerPanel(" "),
                                   textOutput("TSS_GAM"),
                                   headerPanel(""),
                                   textOutput("boyceIndexGAM"),
                                   headerPanel(" "),
                                   plotOutput("AUC_GAM")
                          )#tabin
                          
                        )#tabsetPanelInner
                        ),#tab
               tabPanel("Maxent",
                        tabsetPanel(
                          tabPanel("Evaluation",
                                   headerPanel(" "),
                                   verbatimTextOutput("MEevals"),
                                   headerPanel(" "),
                                   plotOutput("MEwhisker")
                          ),#tabin
                          tabPanel("Kappa, Sensitivity, Specificity",
                                   headerPanel(" "),
                                   textOutput("maxKappaValueME"),
                                   plotOutput("kappaPlotME"),
                                   headerPanel(" "),
                                   tableOutput("thresholdME"),
                                   headerPanel(" "),
                                   textOutput("maxSensSpecME")
                          ),#tabin
                          tabPanel("TSS, Boyce & AUC",
                                   headerPanel(" "),
                                   textOutput("TSS_ME"),
                                   headerPanel(""),
                                   textOutput("boyceIndexME"),
                                   headerPanel(" "),
                                   plotOutput("AUC_ME")
                          )#tabin
                          
                        )#tabsetPanelInner
               ),#tab
               tabPanel("BRT",
                        tabsetPanel(
                          tabPanel("Evaluation",
                                   headerPanel(" "),
                                   verbatimTextOutput("BRTevals"),
                                   headerPanel(" "),
                                   plotOutput("BRTwhisker")
                          ),#tabin
                          tabPanel("Kappa, Sensitivity, Specificity",
                                   headerPanel(" "),
                                   textOutput("maxKappaValueBRT"),
                                   plotOutput("kappaPlotBRT"),
                                   headerPanel(" "),
                                   tableOutput("thresholdBRT"),
                                   headerPanel(" "),
                                   textOutput("maxSensSpecBRT")
                          ),#tabin
                          tabPanel("TSS, Boyce & AUC",
                                   headerPanel(" "),
                                   textOutput("TSS_BRT"),
                                   headerPanel(""),
                                   textOutput("boyceIndexBRT"),
                                   headerPanel(" "),
                                   plotOutput("AUC_BRT")
                          )#tabin
                          
                        )#tabsetPanelInner
               )#tab
             )#tabsetPanel
             
             ),#2ndPanel
    tabPanel("Ensemble Creation",
             sidebarLayout(
               sidebarPanel(
                 headerPanel(" "),
                 actionButton("createEnsemble", "Create Ensemble"),
                 headerPanel(" "),
                 downloadButton("downENS2", "Download (_ENS.tif)")
               ),#sidebar
               mainPanel(
                 plotOutput("plotENSPreds")
               )#mainPanel
             )#sidebarLayout
             ),#3rdPanel
    tabPanel("Ensemble Evaluation & Boyce",
             tabsetPanel(
               tabPanel("Evaluation",
                        headerPanel(" "),
                        verbatimTextOutput("ENSevals"),
                        headerPanel(" "),
                        plotOutput("ENSwhisker")
               ),#tabin
               tabPanel("Kappa, Sensitivity, Specificity",
                        headerPanel(" "),
                        textOutput("maxKappaValueENS"),
                        plotOutput("kappaPlotENS"),
                        headerPanel(" "),
                        tableOutput("thresholdENS"),
                        headerPanel(" "),
                        textOutput("maxSensSpecENS")
               ),#tabin
               tabPanel("TSS, Boyce & AUC",
                        headerPanel(" "),
                        textOutput("TSS_ENS"),
                        headerPanel(""),
                        textOutput("boyceIndexENS"),
                        headerPanel(" "),
                        plotOutput("AUC_ENS")
               )#tabin
             )       
             ),#5thPanel
    tabPanel("Summary",
             sidebarLayout(
               sidebarPanel(
                 headerPanel(" "),
                 downloadButton("downEvals2", "Download (_evals.csv)")
               ),#barPanel
               mainPanel(
                 DT::DTOutput("evals")
               )
             )#barLayout
             ),#6thPanel
    tabPanel("All Downloads",
             headerPanel(" "),
             downloadButton("downENS", "Download (_ENS.tif)"),
             headerPanel(" "),
             downloadButton("downEvals", "Download (_evals.csv)"),
             headerPanel(" "),
             headerPanel(" "),
             #Prompts user to type genus
             textInput('genus','Genus', value =''),
             #Prompts user to type species
             textInput('species', 'Species', value =''),
             ),#7thPanel
    tabPanel("Preferences",
             selectInput("test_color","Color of testing points", choices = colors(), selected = "red"),
             selectInput("absence_color","Color of absence points", choices = colors(), selected = "blue"),
             selectInput("palette", "Colors for predictors", choices = c("cool", "warm", "infrared", "PINK", "B & W"))
             )#8thPanel
  )#Outer tabsetPanel
  
)

server <- function(input, output){
  #inheirt
  crdref <- reactive({
    CRS('+proj=longlat +datum=WGS84')
  })
  testColor <- reactive({
    return(input$test_color)
  })
  absColor <- reactive({
    return(input$absence_color)
  })
  observeEvent(input$palette,{
    choice <- input$palette
    if(choice == "cool"){
      final <- colorRampPalette(c('gray','lightgreen','darkgreen','darkblue','purple'))
    }else if(choice =="warm"){
      final <- colorRampPalette(c('darkred','red','orange','gold','yellow'))
    }else if(choice == "infrared"){
      final <- colorRampPalette(c('darkblue','purple','red','yellow','ivory'))
    }else if(choice == "PINK"){
      final <- colorRampPalette(c('lightpink','pink','hotpink','salmon','magenta'))
    }else if(choice == "B & W"){
      final <- colorRampPalette(c('white','lightgrey','gray','darkgrey','black'))
    }else{
      final <- colorRampPalette(c('black','darkgrey','gray','lightgrey','white'))
    }
    predColor(final)
  })
  
  #ReativeVals
  genus <- reactiveVal()
  species <- reactiveVal()
  predColor <- reactiveVal()
  
  #For getting name from file or textbox
  name_trigger <- reactive({
    val1 <- input$filename
    val2 <- input$genus
    val3 <- input$species
    
    final <- paste("It is", val1, "that we know where", val2, "and", val3, "are.")
    return(final)
  })
  
  
  observeEvent(name_trigger(),{
    if(input$filename == TRUE){
      req(input$test)
      temp <- getName(input$test$name)
      genus(temp[1])
      species(temp[2])
    }else{
      genus(input$genus)
      species(input$species)
    }
    print(paste(genus(), species()))
  })
  
  output$show_name <- renderText({
    paste0("Genus: ", genus(), ", ", "Species: ", species())
  })
  
  #Test, Pseudoabsence, and Predictors data
  
  pres_test <- reactive({
    req(input$test)
    print("Here, pres_train")
    temp <- read.csv(input$test$datapath)
    columnNames <- c("record", "doi", "phylum","class", "order", "family", "genus", "species", "date",  "country","adm1","lon","lat")
    if(length(columnNames) > length(temp[1,])){
      colnames(temp)<-c("phylum","class", "order", "family", "genus", "species", "date",  "country", "lon","lat")
    }else{
      colnames(temp)<-columnNames
    }
    #and set the collection data
    temp$date<-as.Date(temp$date, "%Y-%m-%d")
    #and retrieve the occurrences
    temp<-cbind(temp$lon, temp$lat)
    final<-data.frame(temp)
    return(final)
  })
  
  pseudoabsence <- reactive({
    req(input$absence)
    print("Here, pseudoabsence")
    final <- read.csv(input$absence$datapath)
    if(length(final[1,])>2){
      final <- final[,-1]
    }
    return(final)
  })
  
  abs_test <- reactive({
    req(pres_test())
    req(pseudoabsence())
    print("Here abs_test")
    set.seed(input$seed)
    abs_index<-sample(1:10000, size=nrow(pres_test()), replace=FALSE)
    abs_test<-pseudoabsence()[abs_index,]
    return(abs_test)
  })
  
  # GAM, ME, and BRT predictions
  
  GAM_preds <- reactive({
    req(input$GAM)
    print("Here GAM")
    final <- rast(input$GAM$datapath)
    return(final)
  })
  ME_preds <- reactive({
    req(input$ME)
    print("Here ME")
    final <- rast(input$ME$datapath)
    return(final)
  })
  BRT_preds <- reactive({
    req(input$BRT)
    print("Here BRT")
    final <- rast(input$BRT$datapath)
    return(final)
  })
  
  
  #Starting Displays
  output$test_abs_map <- renderPlot({
    req(pres_test())
    req(pseudoabsence())
    print("here map")
    selection <- pseudoabsence()
    pres <- pres_test()
    abs <- abs_test()
    extent_data<-SpatialPoints(selection,proj4string = crdref())
    #And then extract the extent
    e<-ext(extent_data)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    world<-world(resolution=5, level=0, path=getwd(), version='latest')
    # and then plot a map and add the points from sdmdata
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    points(abs, col=absColor(), cex=0.75)
    points(pres, col=testColor(), cex=0.75 )
  })
  
  #Model Plots
  output$plotGAMPreds <- renderPlot({
    req(input$GAM)
    print("Here GAMplot")
    plot(GAM_preds(), col=predColor()(100))
  })
  output$plotMEPreds <- renderPlot({
    req(input$ME)
    print("Here MEplot")
    plot(ME_preds(), col=predColor()(100))
  })
  output$plotBRTPreds <- renderPlot({
    req(input$BRT)
    print("Here BRTplot")
    plot(BRT_preds(), col=predColor()(100))
  })
  output$plotENSPreds <- renderPlot({
    req(input$createEnsemble)
    print("Here BRTplot")
    plot(ENS_preds(), col=predColor()(100))
  })
  
  
  #Evaluations
  
  #Reactive Vals
  #GAM
  GAMevals <- reactiveVal()
  GAM_max_kappa <- reactiveVal()
  GAM_max_sens <- reactiveVal()
  GAM_max_spec <- reactiveVal()
  GAM_TSS <- reactiveVal()
  GAM_AUC <- reactiveVal()
  GAM_BI <- reactiveVal()
  GAMboyce <- reactiveVal()
  
  #ME
  MEevals <- reactiveVal()
  ME_max_kappa <- reactiveVal()
  ME_max_sens <- reactiveVal()
  ME_max_spec <- reactiveVal()
  ME_TSS <- reactiveVal()
  ME_AUC <- reactiveVal()
  ME_BI <- reactiveVal()
  MEboyce <- reactiveVal()
  
  #BRT
  BRTevals <- reactiveVal()
  BRT_max_kappa <- reactiveVal()
  BRT_max_sens <- reactiveVal()
  BRT_max_spec <- reactiveVal()
  BRT_TSS <- reactiveVal()
  BRT_AUC <- reactiveVal()
  BRT_BI <- reactiveVal()
  BRTboyce <- reactiveVal()
  
  #GAM
  observeEvent(GAM_preds(),{
    req(abs_test())
    req(pres_test())
    print("Here GAM evaluation")
    preds <- GAM_preds()
    print("past")
    evals <- evaluateModel(preds = preds, abs_test = abs_test(), pres_test = pres_test())
    GAMevals(evals)
    print("Here past eval")
    #print(evals)
    #Kappa
    kappa<-evals@kappa
    print(kappa)
    max_kappa<-max(kappa)
    GAM_max_kappa(max_kappa)
    print("Here past kappa")
    confusion<-evals@confusion
    #and estimate sensitivity for each
    sensitivity<-vector()
    for (i in 1:nrow(confusion)){
      sens<-confusion[i,1]/(confusion[i,1]+confusion[i,3])
      sensitivity[[length(sensitivity)+1]]<-sens
    }
    
    specificity<-vector()
    for (i in 1:nrow(confusion)){
      spec<-confusion[i,4]/(confusion[i,4]+confusion[i,2])
      specificity[[length(specificity)+1]]<-spec
    }
    print("Here past loops")
    sens_spec<-cbind(sensitivity,specificity)
    sum_sens_spec<-sensitivity+specificity
    sens_spec<-data.frame(cbind(sens_spec, sum_sens_spec))
    max_sens<-sens_spec$sensitivity[which.max(sens_spec$sum_sens_spec)]
    max_spec<-sens_spec$specificity[which.max(sens_spec$sum_sens_spec)]
    print("Here past max")
    GAM_max_sens(max_sens)
    GAM_max_spec(max_spec)
    
    #TSS
    
    TSS<-max_sens+max_spec-1
    GAM_TSS(TSS)
    print("Here past TSS")
    AUC<-evals@auc
    GAM_AUC(AUC)
    print("Here past AUC")
    #Boyce
    #ID FALSE DOES WORK, pres_test was incorrectly  set up
    #ID=FALSE is considered an unused argument
    fit<-extract(preds, abs_test(), ID=FALSE)
    fit<-unlist(fit)
    fit<-na.omit(fit)
    #and the predicted values associated with our test points
    obs<-extract(preds, pres_test(), ID=FALSE)
    obs<-unlist(obs)
    obs<-na.omit(obs)
    #and then let's estimate a Boyce object
    boyce<-ecospat.boyce(fit=fit,obs,nclass=0, PEplot = TRUE)
    GAMboyce(boyce)
    print("Here past boyce")
    BI<-boyce$cor
    GAM_BI(BI)
  })
  
  #ME
  observeEvent(ME_preds(),{
    req(abs_test())
    req(pres_test())
    preds <- ME_preds()
    print("Here ME evaluation")
    evals <- evaluateModel(preds = preds, abs_test = abs_test(), pres_test = pres_test())
    MEevals(evals)
    
    #Kappa
    kappa<-evals@kappa
    max_kappa<-max(kappa)
    ME_max_kappa(max_kappa)
    
    confusion<-evals@confusion
    #and estimate sensitivity for each
    sensitivity<-vector()
    for (i in 1:nrow(confusion)){
      sens<-confusion[i,1]/(confusion[i,1]+confusion[i,3])
      sensitivity[[length(sensitivity)+1]]<-sens
    }
    
    specificity<-vector()
    for (i in 1:nrow(confusion)){
      spec<-confusion[i,4]/(confusion[i,4]+confusion[i,2])
      specificity[[length(specificity)+1]]<-spec
    }
    
    sens_spec<-cbind(sensitivity,specificity)
    sum_sens_spec<-sensitivity+specificity
    sens_spec<-data.frame(cbind(sens_spec, sum_sens_spec))
    max_sens<-sens_spec$sensitivity[which.max(sens_spec$sum_sens_spec)]
    max_spec<-sens_spec$specificity[which.max(sens_spec$sum_sens_spec)]
    
    ME_max_sens(max_sens)
    ME_max_spec(max_spec)
    
    #TSS
    
    TSS<-max_sens+max_spec-1
    ME_TSS(TSS)
    
    AUC<-evals@auc
    ME_AUC(AUC)
    
    #Boyce
    
    fit<-extract(preds, abs_test(), ID=FALSE)
    fit<-unlist(fit)
    fit<-na.omit(fit)
    #and the predicted values associated with our test points
    obs<-extract(preds, pres_test(), ID=FALSE)
    obs<-unlist(obs)
    obs<-na.omit(obs)
    #and then let's estimate a Boyce object
    boyce<-ecospat.boyce(fit=fit,obs,nclass=0, PEplot = TRUE)
    MEboyce(boyce)
    
    BI<-boyce$cor
    ME_BI(BI)
  })
  
  #BRT
  observeEvent(BRT_preds(),{
    req(abs_test())
    req(pres_test())
    preds <- BRT_preds()
    print("Here BRT evaluation")
    evals <- evaluateModel(preds = preds, abs_test = abs_test(), pres_test = pres_test())
    BRTevals(evals)
    
    #Kappa
    kappa<-evals@kappa
    max_kappa<-max(kappa)
    BRT_max_kappa(max_kappa)
    
    confusion<-evals@confusion
    #and estimate sensitivity for each
    sensitivity<-vector()
    for (i in 1:nrow(confusion)){
      sens<-confusion[i,1]/(confusion[i,1]+confusion[i,3])
      sensitivity[[length(sensitivity)+1]]<-sens
    }
    
    specificity<-vector()
    for (i in 1:nrow(confusion)){
      spec<-confusion[i,4]/(confusion[i,4]+confusion[i,2])
      specificity[[length(specificity)+1]]<-spec
    }
    
    sens_spec<-cbind(sensitivity,specificity)
    sum_sens_spec<-sensitivity+specificity
    sens_spec<-data.frame(cbind(sens_spec, sum_sens_spec))
    max_sens<-sens_spec$sensitivity[which.max(sens_spec$sum_sens_spec)]
    max_spec<-sens_spec$specificity[which.max(sens_spec$sum_sens_spec)]
    
    BRT_max_sens(max_sens)
    BRT_max_spec(max_spec)
    
    #TSS
    
    TSS<-max_sens+max_spec-1
    BRT_TSS(TSS)
    
    AUC<-evals@auc
    BRT_AUC(AUC)
    
    #Boyce
    
    fit<-extract(preds, abs_test(), ID=FALSE)
    fit<-unlist(fit)
    fit<-na.omit(fit)
    #and the predicted values associated with our test points
    obs<-extract(preds, pres_test(), ID=FALSE)
    obs<-unlist(obs)
    obs<-na.omit(obs)
    #and then let's estimate a Boyce object
    boyce<-ecospat.boyce(fit=fit,obs,nclass=0, PEplot = TRUE)
    BRTboyce(boyce)
    
    BI<-boyce$cor
    BRT_BI(BI)
  })
  
  #Ensemble Creation
  
  ENS_preds <- reactiveVal()
  
  observeEvent(input$createEnsemble,{
    preds<-((GAM_BI()*GAM_preds())+(ME_BI()*ME_preds())+(BRT_BI()*BRT_preds()))/(sum(GAM_BI(),ME_BI(),BRT_BI()))
    ENS_preds(preds)
  })
  
  #Ensemble Evaluation
  
  #ENS
  ENSevals <- reactiveVal()
  ENS_max_kappa <- reactiveVal()
  ENS_max_sens <- reactiveVal()
  ENS_max_spec <- reactiveVal()
  ENS_TSS <- reactiveVal()
  ENS_AUC <- reactiveVal()
  ENS_BI <- reactiveVal()
  ENSboyce <- reactiveVal()
  
  #ALL
  all_evals <- reactiveVal()
  
  #ENS
  observeEvent(ENS_preds(),{
    req(abs_test())
    req(pres_test())
    preds <- ENS_preds()
    
    evals <- evaluateModel(preds = preds, abs_test = abs_test(), pres_test = pres_test())
    ENSevals(evals)
    
    #Kappa
    kappa<-evals@kappa
    max_kappa<-max(kappa)
    ENS_max_kappa(max_kappa)
    
    confusion<-evals@confusion
    #and estimate sensitivity for each
    sensitivity<-vector()
    for (i in 1:nrow(confusion)){
      sens<-confusion[i,1]/(confusion[i,1]+confusion[i,3])
      sensitivity[[length(sensitivity)+1]]<-sens
    }
    
    specificity<-vector()
    for (i in 1:nrow(confusion)){
      spec<-confusion[i,4]/(confusion[i,4]+confusion[i,2])
      specificity[[length(specificity)+1]]<-spec
    }
    
    sens_spec<-cbind(sensitivity,specificity)
    sum_sens_spec<-sensitivity+specificity
    sens_spec<-data.frame(cbind(sens_spec, sum_sens_spec))
    max_sens<-sens_spec$sensitivity[which.max(sens_spec$sum_sens_spec)]
    max_spec<-sens_spec$specificity[which.max(sens_spec$sum_sens_spec)]
    
    ENS_max_sens(max_sens)
    ENS_max_spec(max_spec)
    
    #TSS
    
    TSS<-max_sens+max_spec-1
    ENS_TSS(TSS)
    
    AUC<-evals@auc
    ENS_AUC(AUC)
    
    #Boyce
    
    fit<-extract(preds, abs_test(), ID=FALSE)
    fit<-unlist(fit)
    fit<-na.omit(fit)
    #and the predicted values associated with our test points
    obs<-extract(preds, pres_test(), ID=FALSE)
    obs<-unlist(obs)
    obs<-na.omit(obs)
    #and then let's estimate a Boyce object
    boyce<-ecospat.boyce(fit=fit,obs,nclass=0, PEplot = TRUE)
    ENSboyce(boyce)
    
    BI<-boyce$cor
    ENS_BI(BI)
    
    #ALL EVALS
    model<-c("GAM", "MAxEnt", "BRT", "Ensemble")
    #and of each of the metrics
    Max_sensitivity<-c(GAM_max_sens(),ME_max_sens(),BRT_max_sens(),ENS_max_sens())
    Max_specificity<-c(GAM_max_spec(), ME_max_spec(), BRT_max_spec(), ENS_max_spec())
    Max_kappa<-c(GAM_max_kappa(),ME_max_kappa(),BRT_max_kappa(),ENS_max_kappa())
    Max_TSS<-c(GAM_TSS(), ME_TSS(), BRT_TSS(), ENS_TSS())
    AUC<-c(GAM_AUC(), ME_AUC(), BRT_AUC(), ENS_AUC())
    Boyce<-c(GAM_BI(), ME_BI(), BRT_BI(), ENS_BI())
    #and put them all together
    evals_df<-as.data.frame(cbind(model,Max_sensitivity,Max_specificity,Max_kappa,Max_TSS,AUC, Boyce))
    colnames(evals_df)<-c("Model", "Sensitivity", "Specificity", "Kappa", "TSS", "AUC","Boyce_Index")
    
    all_evals(evals_df)
  })
  
 
  #Outputs
  
  
  #Text
  #GAM
  output$GAMevals <- renderPrint({
    print(GAMevals())
  })
  output$maxKappaValueGAM <- renderText({
    print(paste0("Max Kappa: ", GAM_max_kappa()))
  })
  output$maxSensSpecGAM <- renderText({
    print(paste0("GAM max sensitivity = ",GAM_max_sens(), ";     GAM max specificity = ", GAM_max_spec()))
  })
  output$TSS_GAM <- renderText({
    print(paste0("TSS: ", GAM_TSS()))
  })
  output$boyceIndexGAM <- renderText({
    print(paste0("Boyce Index: ", GAM_BI()))
  })
  
  #ME
  output$MEevals <- renderPrint({
    print(MEevals())
  })
  output$maxKappaValueME <- renderText({
    print(paste0("Max Kappa: ", ME_max_kappa()))
  })
  output$maxSensSpecME <- renderText({
    print(paste0("ME max sensitivity = ",ME_max_sens(), ";     ME max specificity = ", ME_max_spec()))
  })
  output$TSS_ME <- renderText({
    print(paste0("TSS: ", ME_TSS()))
  })
  output$boyceIndexME <- renderText({
    print(paste0("Boyce Index: ", ME_BI()))
  })
  
  #BRT
  output$BRTevals <- renderPrint({
    print(BRTevals())
  })
  output$maxKappaValueBRT <- renderText({
    print(paste0("Max Kappa: ", BRT_max_kappa()))
  })
  output$maxSensSpecBRT <- renderText({
    print(paste0("BRT max sensitivity = ",BRT_max_sens(), ";     BRT max specificity = ", BRT_max_spec()))
  })
  output$TSS_BRT <- renderText({
    print(paste0("TSS: ", BRT_TSS()))
  })
  output$boyceIndexBRT <- renderText({
    print(paste0("Boyce Index: ", BRT_BI()))
  })
  
  #ENS
  output$ENSevals <- renderPrint({
    print(ENSevals())
  })
  output$maxKappaValueENS <- renderText({
    print(paste0("Max Kappa: ", ENS_max_kappa()))
  })
  output$maxSensSpecENS <- renderText({
    print(paste0("BRT max sensitivity = ",ENS_max_sens(), ";     BRT max specificity = ", ENS_max_spec()))
  })
  output$TSS_ENS <- renderText({
    print(paste0("TSS: ", ENS_TSS()))
  })
  output$boyceIndexENS <- renderText({
    print(paste0("Boyce Index: ", ENS_BI()))
  })
  
  
  #Plots
  #GAM
  output$GAMwhisker <- renderPlot({
    boxplot(GAMevals())
  })
  output$kappaPlotGAM <- renderPlot({
    plot(GAMevals(), 'kappa')
  })
  output$AUC_GAM <- renderPlot({
    plot(GAMevals(), 'ROC')
  })
  output$boycePlotGAM <- renderPlot({
    print(GAMboyce())
  })
  
  #ME
  output$MEwhisker <- renderPlot({
    boxplot(MEevals())
  })
  output$kappaPlotME <- renderPlot({
    plot(MEevals(), 'kappa')
  })
  output$AUC_ME <- renderPlot({
    plot(MEevals(), 'ROC')
  })
  output$boycePlotME <- renderPlot({
    print(MEboyce())
  })
  
  #BRT
  output$BRTwhisker <- renderPlot({
    boxplot(BRTevals())
  })
  output$kappaPlotBRT <- renderPlot({
    plot(BRTevals(), 'kappa')
  })
  output$AUC_BRT <- renderPlot({
    plot(BRTevals(), 'ROC')
  })
  output$boycePlotBRT <- renderPlot({
    print(BRTboyce())
  })
  #ENS
  output$ENSwhisker <- renderPlot({
    boxplot(ENSevals())
  })
  output$kappaPlotENS <- renderPlot({
    plot(ENSevals(), 'kappa')
  })
  output$AUC_ENS <- renderPlot({
    plot(ENSevals(), 'ROC')
  })
  output$boycePlotENS <- renderPlot({
    print(ENSboyce())
  })
  
  
  #Table
  #GAM
  output$thresholdGAM <- renderTable({
    threshold(GAMevals())
  })
  
  #ME
  output$thresholdME <- renderTable({
    print("ME Thres")
    print(MEevals())
    threshold(MEevals())
  })
  
  #BRT
  output$thresholdBRT <- renderTable({
    threshold(BRTevals())
  })
  
  #ENS
  output$thresholdENS <- renderTable({
    threshold(ENSevals())
  })
  
  
  output$evals <- DT::renderDataTable({
    DT::datatable(all_evals())
  })
  
  #Downloads
  
  output$downENS <- downloadHandler(
    filename = function(){
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_ENS.tif"))
    },
    content = function(file){
      outdata <- ENS_preds()
      
      writeRaster(outdata, filename = file, filetype='GTiff', overwrite=TRUE)
    }
  )
  
  output$downEvals <- downloadHandler(
    filename = function(){
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_evals.csv"))
    },
    content = function(file){
      outdata <- all_evals()
      print("Here down evals")
      write.csv(outdata, file)
    }
  )
  output$downENS2 <- downloadHandler(
    filename = function(){
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_ENS.tif"))
    },
    content = function(file){
      outdata <- ENS_preds()
      
      writeRaster(outdata, filename = file, filetype='GTiff', overwrite=TRUE)
    }
  )
  
  output$downEvals2 <- downloadHandler(
    filename = function(){
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_evals.csv"))
    },
    content = function(file){
      outdata <- all_evals()
      
      write.csv(outdata, file)
    }
  )
  
}


#Functions
getName <- function(name){
  start <- strsplit(name, "_")
  temp <- c()
  for (i in start) {
    temp <- c(temp, i)
  }
  g1<- temp[1]
  s1<- temp[2]
  final <- c(g1, s1)
  return(final)
}

evaluateModel <- function(preds, abs_test, pres_test){#Returns (model)Eval
  print("Here in func")
  #ID=FALSE
  abs_test_data<-(extract(preds,abs_test, ID=FALSE))
  pres_test_data<-(extract(preds, pres_test, ID=FALSE))
  print("Here past func extract")
  a<-as.vector(abs_test_data[,1])
  p<-as.vector(pres_test_data[,1])
  
  evals<-evaluate(p=p, a=a)
  return(evals)
}

shinyApp(ui = ui, server = server)