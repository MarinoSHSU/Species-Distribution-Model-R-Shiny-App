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
  titlePanel("Maxent"),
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
                 
                 
                 ),
        tabPanel("Maxent",
                 headerPanel(" "),
                 actionButton("generate", "Create Model"),
                 headerPanel(" "),
                 downloadButton("mod_down", "_ME.mod"),
                 downloadButton("mnt_down", "_ME.tif"),
                 headerPanel(" "),
                 actionButton("html_button", "Open html page of Model")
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
                   ),
                   tabPanel("Predictor_stack",
                            plotOutput("stack_map")
                            )
                 )
                 ),
        tabPanel("MAXENT",
                 tabsetPanel(
                   tabPanel("Response",
                            plotOutput("response")
                   ),
                   tabPanel("Contribution",
                            plotOutput("contribution")
                            ),
                   tabPanel("Predictions",
                            plotOutput("predictions")),
                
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
  
  pres_train <- reactive({
    req(input$train)
    print("Here, pres_train")
    temp <- read.csv(input$train$datapath)
    columnNames <- c("record", "doi", "phylum","class", "order", "family", "genus", "species", "date",  "country","adm1","lon","lat")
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
  
  pseudoabsence_data <- reactive({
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
    final <- rast(input$predictors$datapath)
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
    req(pres_train())
    req(pseudoabsence_data())
    print("here map")
    selection <- pseudoabsence_data()
    preds <- pres_train()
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
    points(selection, col=absColor(), cex=0.2)
    points(preds, col=trainColor(), cex=0.75 )
  })
  
  output$pred_map <- renderPlot({
    req(predictors())
    plot(predictors(), col=predColor()(100))
  })
  
  #GAM
  
  #Data Prep
  abs_data <- reactiveVal()
  pseudoabsence <- reactiveVal()
  predictor_stack <- reactiveVal()
  names_n <- reactiveVal()
  
  data_trigger <- reactive({
    val1 <- input$train
    val2 <- input$absence
    val3 <- input$predictors
    
    return(paste0(val1, val2, val3))
  })
  
  observeEvent(data_trigger(),{
    
    req(pres_train())
    req(pseudoabsence_data())
    req(predictors())
    
    abs_data(extract(predictors(), pseudoabsence_data()))
    complete<-complete.cases(abs_data())
    pseudoabsence(pseudoabsence_data()[complete,])
    
    names<-names(predictors())
    predictor_stack(stack(input$predictors$datapath))
    temp <- predictor_stack()
    names(temp)<-names
    names_n(names)
    predictor_stack(temp)
  })
  
  
  #Model Creation
  current_MNT <- reactiveVal()
  observeEvent(input$generate,{
    print("Here, current_MNT")
    withProgress(message = "Creating Model", value = 0, {
      me_model <- maxent(predictor_stack(), p=pres_train(), a=pseudoabsence(), path=getwd())
    })
    
    current_MNT(me_model)
    print("Model done")
    })
  
  #Predictions
  MNTpreds <- reactive({
    print("Here, GAMpreds")
    withProgress(message = "Creating Predictions", value = 0, {
      final<-predict(predictor_stack(), current_MNT(), type='response')
    })
    
    return(final)
  })
    
    
  
  
  #Outputs
    observeEvent(input$html_button,{
      print(current_MNT())
    })
  
  output$contribution <- renderPlot({
    #print("Here, contribution")
    par(mfrow=c(1,1))
    plot(current_MNT())
  })
  
  output$response <- renderPlot({
    print("Here, response")
    response(current_MNT(), var=names_n())
  })
  
  output$predictions <- renderPlot({
    print("Here, predictions")
    plot(MNTpreds(), col=predColor()(100))
  }
  )
  
  output$worldPlot <- renderPlot({
    print("Here world predicitors")
    plot(biotif())
  })
  
  output$stack_map <- renderPlot({
    print("Here stack map")
    plot(predictor_stack(), col=predColor()(100))
  })
    
    
  #Downloads
  output$mod_down <- downloadHandler(
    filename = function(){
      print("here mod_down")
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_ME.mod"))
    },
    content = function(file){
      par(mfrow=c(1,1))
      outdata <- current_MNT()
      saveRDS(outdata, file)
    })
    
    output$mnt_down <- downloadHandler(
      filename = function(){
        print("here mnt_down")
        species <- species()
        genus <- genus()
        
        return(paste0(genus,"_",species,"_ME.tif"))
      },
      content = function(file){
        outdata <- MNTpreds()
        writeRaster(outdata, filename = file,format="GTiff", overwrite=TRUE)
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