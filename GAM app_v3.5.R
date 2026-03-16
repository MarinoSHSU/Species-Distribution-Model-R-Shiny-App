library(terra)
library(geodata)
library(sp)
library(usdm)
library(shiny)
library(ridigbio)
library(bslib)
library(dismo)
library(mgcv)
#install.packages("reactlog")
#Press ctrl + F3 to open up a reactivity diagram that'll show how each reactive expression connects to one another and see the flow from input to output
reactlog::reactlog_enable()
#Change max file size upload (1.5GB)
options(shiny.maxRequestSize = 1.5 * 1024 ^ 3)

ui <- fluidPage(
  #Input and Download files
  theme = bs_theme(bootswatch = "sandstone"),
  titlePanel("GAM"),
  sidebarLayout(
    #User inputs and file download
    sidebarPanel(
      tabsetPanel(
        tabPanel("File",
                 fileInput("train", "Please input _train.csv"),
                 fileInput("absence", "Please input _absence.csv"),
                 fileInput("predictors", "Please input _predictors.tif"),
                 
                 checkboxInput("filename", "Use (train.csv) file name for Genus and species", value = FALSE),
                 textOutput("show_name"),
                 #Prompts user to type genus
                 textInput('genus','Please type in Genus', value =''),
                 #Prompts user to type species
                 textInput('species', 'Please type in Species', value =''),
                 
                 downloadButton("mod_down", "_GAM.mod"),
                 downloadButton("gam_down", "_GAM.tif")
                 ),
        tabPanel("GAM settings",
                  selectInput("family", "Select family link", choices = c("logit", "probit", "cauchit")),
                  actionButton("generate", "Create Model")
                 ),
        tabPanel("Preferences",
                 selectInput("train_color","Color of training points", choices = colors(), selected = "red"),
                 selectInput("absence_color","Color of absence points", choices = colors(), selected = "blue"),
                 selectInput("palette", "Colors for predictors", choices = c("cool", "warm", "infrared", "PINK", "B & W"))
                 )
        
      ),
    ),
    #Displays Outputs
    mainPanel(
      tabsetPanel(
        tabPanel("Files",
                 tabsetPanel(
                   tabPanel("Training and Absence points",
                            plotOutput("train_abs_map")
                   ),
                   tabPanel("Predictors",
                            plotOutput("pred_map")
                   )
                 )
                 ),
        tabPanel("GAM",
                 tabsetPanel(
                   #tabPanel("Fit",
                  #          plotOutput("fit")
                   #),
                   tabPanel("Summary",
                            verbatimTextOutput("summary")
                            ),
                   tabPanel("Predictions",
                            #fileInput("biotif", "Please Input bioclim_elev.tif file for global prediction"),
                            #radioButtons("localGlobal", label = NULL, choices = c("local", "global") ),
                            plotOutput("predictions")),
                  # tabPanel("World_Predictors",
                 #           plotOutput("worldPlot"))
                 )
                 )
                 
      )
      
    )
  )
  
)

server <- function(input, output){
  #inheirt
  crdref <- reactive({
    CRS('+proj=longlat +datum=WGS84')
  })
  trainColor <- reactive({
    return(input$train_color)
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
      req(input$train)
      temp <- getName(input$train$name)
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
  
  #Training, Pseudoabsence, and Predictors data
  
  env_train <- reactive({
    req(input$train)
    print("Here, env_train")
    temp <- read.csv(input$train$datapath)
    columnNames <-c("record", "doi", "phylum","class", "order", "family", "genus", "species", "date",  "country","adm1","lon","lat")
    if(length(columnNames) > length(temp[1,])){
      colnames(temp)<-c("phylum","class", "order", "family", "genus", "species", "date",  "country", "lon","lat")
    }else{
      colnames(temp)<-columnNames
    }
    #and set the collection data
    temp$date<-as.Date(temp$date, "%Y-%m-%d")
    #and retrieve the occurrences
    final<-cbind(temp$lon, temp$lat)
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
  
  predictors <- reactive({
    req(input$predictors)
    print("Here, predictors")
    final <- stack(input$predictors$datapath)
    return(final)
  })
  
  #biotif <- reactive({
  #  req(input$biotif)
  #  print("Here biotif")
 #   final <- rast(input$biotif$datapath)
#    return(final)
 # })
  
  #Starting Displays
  output$train_abs_map <- renderPlot({
    req(env_train())
    req(pseudoabsence())
    print("here map")
    selection <- pseudoabsence()
    preds <- env_train()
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
    points(selection, col=absColor(), cex=0.75)
    points(preds, col=trainColor(), cex=0.75 )
  })
  
  output$pred_map <- renderPlot({
    req(predictors())
    plot(predictors(), col=predColor()(100))
  })
  
  #GAM
  
  #Data Prep
  abs_trainGAM <- reactiveVal()
  pres_train_data <- reactiveVal()
  abs_train_data <- reactiveVal()
  train_data <- reactiveVal()
  
  data_trigger <- reactive({
    val1 <- input$train
    val2 <- input$absence
    val3 <- input$predictors
    
    return(paste0(val1, val2, val3))
  })
  
  observeEvent(data_trigger(),{
    
    req(env_train())
    req(pseudoabsence())
    req(predictors())
    
    print("Here, trainGAM")
    print(env_train())
    twice_length<-2*nrow(env_train())
    abs_train <- pseudoabsence()[1:twice_length,]
    abs_trainGAM(abs_train)
    print(abs_trainGAM())
    
    print("Here, pres_train_data")
    pres_train<-extract(predictors(),env_train())
    complete_p<-complete.cases(pres_train)
    pres_train<-pres_train[complete_p,]
    pa<-c(replicate(nrow(pres_train),1))
    pres_train<-cbind(pres_train,pa)
    pres_train_data(pres_train)
    print(pres_train_data())
    
    print("Here, abs_train_data")
    abs_train<-extract(predictors(),abs_trainGAM())
    print(1)
    #remove rows with NA values
    complete_a<-complete.cases(abs_train)
    print(2)
    abs_train<-abs_train[complete_a,]
    print(3)
    #print(abs_train)
    #print("inter")
    #print(pres_train_data())
    #and select a number of rows equal to the presence training data
    
    tryCatch({
      abs_train<-abs_train[1:nrow(pres_train_data()),]
    },
    error = function(msg){
      print("Alternative method")
      abs_train<-extract(predictors(),pseudoabsence())
      #print(1)
      #remove rows with NA values
      complete_a<-complete.cases(abs_train)
      #print(2)
      abs_train<-abs_train[complete_a,]
      
      abs_train<-abs_train[1:nrow(pres_train_data()),]
    }
    )
    
    
    
    #print(4)
    #and add a column of zeros to the end.
    pa<-c(replicate(nrow(abs_train),0))
    #print(5)
    abs_train<-cbind(abs_train,pa)
    #print(6)
    abs_train_data(abs_train)
    
    print("Here, train_data")
    train<-rbind(pres_train_data(),abs_train_data())
    train<-data.frame(train)
    train_data(train)
  })
  
  
  #Model Creation
  current_GAM <- reactiveVal()
  observeEvent(input$generate,{
    req(train_data())
    print("Here, current_GAM")
    print(paste("pred:", nlayers(predictors()), "train:", ncol(train_data())))
    
    formula_str <- paste("pa ~", paste(names(predictors()), collapse=" + "))
    dynamic_formula <- as.formula(formula_str)
    
    withProgress(message = "Creating Model", value = 0, {
      gam <- gam(dynamic_formula, family = binomial(link = input$family), data=train_data())
    })
    
    current_GAM(gam)
    #print(current_GAM())
    
    print("Model done")
    })
  
  #Predictions
  GAMpreds <- reactive({
    print("Here, GAMpreds")
    #if(input$localGlobal == "global"){
    #  bands <- names(predictors())
    #  print(1)
     # print(bands)
    #  world_predictors <- biotif()[[bands]]
      #print(2)
     # print(world_predictors)
    #  preds <- world_predictors
   # }else{
  #    preds <- predictors()
   # }
    
    preds <- predictors()
    withProgress(message = "Creating Predictions", value = 0, {
      final <- predict(preds, current_GAM(), type='response')
    })
    
    return(final)
  })
    
    
  
  
  #Outputs
  
  output$summary <- renderPrint({
    #print("Here, summary")
    summary(current_GAM())
  })
  
  output$predictions <- renderPlot({
    print("Here, predictions")
    plot(GAMpreds(), zlim=c(0,1), col=predColor()(100))
  }
  )
  
  output$worldPlot <- renderPlot({
    print("Here world predicitors")
    plot(biotif())
  })
  
  #output$fit <- renderPlot({
  #  plot(current_GAM())
  #})
    
    
  #Downloads
  output$mod_down <- downloadHandler(
    filename = function(){
      print("here mod_down")
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_GAM.mod"))
    },
    content = function(file){
      outdata <- current_GAM()
      saveRDS(outdata, file)
    })
    
    output$gam_down <- downloadHandler(
      filename = function(){
        print("here gam_down")
        species <- species()
        genus <- genus()
        
        return(paste0(genus,"_",species,"_GAM.tif"))
      },
      content = function(file){
        outdata <- GAMpreds()
        writeRaster(outdata, file)
      })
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


shinyApp(ui = ui, server = server)