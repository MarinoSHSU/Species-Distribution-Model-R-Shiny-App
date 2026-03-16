library(terra)
library(geodata)
library(sp)
library(usdm)
library(shiny)
library(ridigbio)
library(bslib)
library(dismo)
#install.packages("reactlog")
#Press ctrl + F3 to open up a reactivity diagram that'll show how each reactive expression connects to one another and see the flow from input to output
reactlog::reactlog_enable()
#Change max file size upload (1.5GB)
options(shiny.maxRequestSize = 1.5 * 1024 ^ 3)

ui <- fluidPage(
  theme = bs_theme(bootswatch = "sandstone"),
  sidebarLayout(
    sidebarPanel(
      tabsetPanel(
        tabPanel("File",
                 fileInput("predictors", "Please input _predictors.tif"),
                 fileInput("clean", "Please input _clean.csv"),
                 checkboxInput("filename", "Use (clean.csv) file name for Genus and species", value = FALSE),
                 textOutput("show_name"),
                 #Prompts user to type genus
                 textInput('genus','Please type in Genus', value =''),
                 #Prompts user to type species
                 textInput('species', 'Please type in Species', value =''),
                 
                 downloadButton("predictors_down", "_predictors.tif")
        ),
        tabPanel("Collinearity",
                 actionButton("remove", "Remove all exluded layers"),
                 selectInput("layer_select", "Remove layer manually", choices = NULL),
                 actionButton("remove_manual", "Remove")
                 )
      )
      
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("File",
                 tabsetPanel(
                   tabPanel("Plots",
                            plotOutput("sdm_map"),
                            plotOutput("rasters_map"),
                            textOutput("rasters_names")
                            ),
                   tabPanel("Layers w/Points",
                            plotOutput("point_map"),
                            selectInput("point_layers", "Select Layers", choices = NULL)
                            )
                 )
        ),
        tabPanel("Collinearity",
                 tabsetPanel(
                   tabPanel("Extract",
                            DT::dataTableOutput("extract_table")
                            ),
                   tabPanel("Pairs Plot",
                            plotOutput("pairs_plot")
                            ),
                   tabPanel("VIF",
                            textOutput("excluded_vif")
                            ),
                   tabPanel("Final Predictors",
                            plotOutput("final_plot")
                            )
                 )
        
        ),
        tabPanel("Prefrences",
                 selectInput("point_color","Color of points", choices = colors(), selected = "red")
        )
      )
    )
  )
)

server <- function(input, output){
  crdref <- reactive({
    CRS('+proj=longlat +datum=WGS84')
  })
  pointColor <- reactive({
    return(input$point_color)
  })
  #Reactive Vals
  genus <- reactiveVal()
  species <- reactiveVal()
  #Choice of data to be displayed in Collinearity section
  final <- reactiveVal()
  
  
  #gets raster from predictors tif
  predictors <- reactive({
    pred <- rast(input$predictors$datapath)
    return(pred)
  })
  output$rasters_map <- renderPlot({
    req(input$predictors)
    plot(predictors())
  })
  output$rasters_names <- renderText({
    req(input$predictors)
    name <- names(predictors())
    print(paste0(name, "// "))
  })
  
  
  #sdmdata and map
  sdmdata <- reactive({
    data <- read.csv(file=input$clean$datapath)
    data$collection_date<-as.Date(data$collection_date, "%Y-%m-%d")
    return(data)
  })
  output$sdm_map <- renderPlot({
    req(input$clean)
    print("here map")
    selection <- sdmdata()
    lon<-as.numeric(selection$lon)
    lat<-as.numeric(selection$lat)
    lonlat<-cbind(lon,lat)
    data <- subset(selection, select = -lat )
    data<- subset(data, select = -lon)
    sdmdataSPDF<-SpatialPointsDataFrame(lonlat, data, proj4string = crdref())
    #And then extract the extent
    e<-ext(sdmdataSPDF)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    # and then plot a map and add the points from sdmdata
    world <- world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    points(selection$lon, selection$lat, col=pointColor(), cex=0.75)
  })
  
  #Point and Layers
  observeEvent(input$predictors,{
    name <- names(predictors())
    final(predictors())
    updateSelectInput(session = getDefaultReactiveDomain(),"point_layers",label = NULL, choices = name)
    updateSelectInput(session = getDefaultReactiveDomain(),"layer_select",label = NULL, choices = name)
  })
  output$point_map <- renderPlot({
    layer <- input$point_layers
    pred <- predictors()
    sdmdata <-sdmdata()
    
    #and convert this into a spatial points data frame
    coordinates(sdmdata)<- ~lon + lat
    crs(sdmdata)<-crs(pred)
    
    plot(pred[[layer]], main=layer)
    points(sdmdata, pch=20, col=pointColor(), cex=0.4)
  })
  
  
  #gets name from file and makes decsion to use that name or name typed in UI
  name_trigger <- reactive({
    val1 <- input$filename
    val2 <- input$genus
    val3 <- input$species
    val4 <- input$predictors
    
    final <- paste("It is", val1, "that we know where", val2, "and", val3, "are.", val4)
    return(final)
  })
  
  observeEvent(name_trigger(),{
    if(input$filename == TRUE){
      req(input$clean)
      temp <- getName(input$clean$name)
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
  
  
  #Collinearity
  coords <- reactive({
    final <- cbind(sdmdata()$lon,sdmdata()$lat)
    return(final)
  })
  
  env_data <- reactive({
    req(coords())
    final <- extract(final(), coords())
    return(final)
  })
  
  excluded <- reactive({
    vif <- vifstep(env_data())
    final <- vif@excluded
    return(final)
  })
  
  observeEvent(input$remove,{
    pred <- final()
    
    bands<-names(pred)
    included <- bands[!bands %in% excluded()] 
    #and then select only those that are included from our predictor set.
    final<-subset(pred, included)
    final(final)
    name <- names(final())
    updateSelectInput(session = getDefaultReactiveDomain(), "layer_select", label = NULL, choices = name)
  })
  
  observeEvent(input$remove_manual,{
    pred <- final()
    select <- input$layer_select
    
    bands <- names(pred)
    included <- bands[!bands %in% select] 
    #and then select only those that are included from our predictor set.
    final<-subset(pred, included)
    final(final)
    name <- names(final())
    updateSelectInput(session = getDefaultReactiveDomain(), "layer_select", label = NULL, choices = name)
    
  })
  
  
  
  
  
  
  #Collinearity Outputs
  #Extract
  output$extract_table <- DT::renderDataTable({
    DT::datatable(head(final()))
  })
  #Pairs Plot
  output$pairs_plot <- renderPlot({
    terra::pairs(final(),cex=0.1)
  })
  
  #Excluded VIF
  output$excluded_vif <- renderText({
    
    paste(excluded(),"//")
  })
  
  #Final Plot
  output$final_plot <- renderPlot({
    plot(final())
  })
  
  #Download
  output$predictors_down <- downloadHandler(
    filename = function(){
      print("here pred_down")
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_predictors.tif"))
    },
    content = function(file){
      outdata <- final()
      writeRaster(outdata, file)
    }
  )
  
}

#FUNCTIONS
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