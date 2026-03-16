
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

#---6/5/2025---
#---6/6/2025---
#FIND A WAY TO GET THE LAYERS / OTHER THINGS A DATASET REQUIRES TO SORT THEM W/O Having to manually assigning the layers/ other factors
#---6/9/2025---
#SOIL WORLD!!!!!!!
#---6/11/2025---
#"Redo/flesh out" how stacks are stored
#---6/18/25---
#Layer selection needs to be updated with stack selection
#Figure out issue with insert all button not displaying layers in layer selection
#Figure out how to remove Stacks
#---6/20/25---
#There may be a problem with crop_spam when it comes to combining with other rasters as it comes in multiple rasters when downloaded.
#Soil-world selection needs to be fixed
#Figure out how to display more layers in the combined raster

ui <- fluidPage(
  theme = bs_theme(bootswatch = "sandstone"),
  tabsetPanel(
    tabPanel("Upload for Crop",
             sidebarLayout(
               sidebarPanel(
                 fileInput("sdmdata_clean","Please input _clean.csv"),
               ),#sp
               mainPanel(
                 plotOutput("sdm_map"),
               )#mp
             )#sbl
    ), 
              
    tabPanel("Predictor Layers",
             sidebarLayout(
               sidebarPanel(
                 headerPanel(" "),
                 selectInput("dataset_list","Select dataset", choices = c("bioclim", "elevation","bio_oracle", "cropland", "crop_spam", "footprint", "landcover", "soil_world")),
                 selectInput("layer_list", "Select layer", choices = NA),
                 selectInput("add_option", "Additional options", choices = NA),
                 selectInput("soil_stat", "soil world stat", choices = NA),
                 selectInput("soil_name", "soil world name if wrb", choices = NA),
                 headerPanel(" "),
                 actionButton("add_layer", "Add selected layer"),
                 actionButton("remove_layer", "Remove selected layer"),
                 headerPanel(" "),
                 actionButton("all_insert", "Insert all layers within dataset")
               ),#sp
               mainPanel(
                 tabsetPanel(
                   tabPanel("Current Predictors",
                            textOutput("name_of_all_predictors"),
                            DT::DTOutput("everything_in_stack")
                   ),#tp
                   tabPanel("Map of Predictors",
                            plotOutput("layer_map"),
                            selectInput("all_layers", "Select Layer", choices = NULL)
                   )#tp
                 )#tsp 
               )#mp
             ),#sbl
    ),#tp
             
             
             
             
             
    tabPanel("Combine Predictors and Crop",
             sidebarLayout(
               sidebarPanel(
                 actionButton("combine_raster", "Combine Predictors"), 
                 actionButton("crop", "Crop to Sdmdata")
               ),#sp
               mainPanel(
                 textOutput("wait"),
                 plotOutput("predictors"),
                 textOutput("predictors_names")
               )#mp
             )#sbL
             ),#tp
    tabPanel("Download",
             downloadButton("predictors_down", "predictors.tif"),
             textOutput("show_name"),
             checkboxInput("filename", "Use (clean.csv) file name for Download name", value = FALSE),
             #Prompts user to type genus
             headerPanel(" "),
             headerPanel("Manual naming for download file"),
             textInput('genus','Please type in Genus'),
             #Prompts user to type species
             textInput('species', 'Please type in Species'),
    ),
    tabPanel("Prefrences",
             selectInput("point_color","Color of points", choices = colors(), selected = "red")
             )#tp
  )#tabset
)#UI

server <- function(input, output) {
  #Constants / PREFS
  crdref <- reactive({
    CRS('+proj=longlat +datum=WGS84')
  })
  pointColor <- reactive({
    return(input$point_color)
  })
  
  #NAME from file
  genus <- reactiveVal()
  species <- reactiveVal()
  name_trigger <- reactive({
    val1 <- input$filename
    val2 <- input$genus
    val3 <- input$species
    
    final <- paste("It is", val1, "that we know where", val2, "and", val3, "are.")
    return(final)
  })
  
  
  observeEvent(name_trigger(),{
    if(input$filename == TRUE){
      req(input$sdmdata_clean)
      temp <- getName(input$sdmdata_clean$name)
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

  #FILE PAGE
  
  #clean file
  sdmdata <- reactive({
    data <- read.csv(file=input$sdmdata_clean$datapath)
    data$collection_date<-as.Date(data$collection_date, "%Y-%m-%d")
    return(data)
  })
  
  #elevation file
  #elevation <- reactive({
   # elev <- rast(input$elevation$datapath)
    #print("here elev")
    #print(elev)
    #return(elev)
  #})
  
  #bioclim
  bioclim <- reactive({
    req(input$elevation)
    print("here bioclim")
    final <- worldclim_global(var='bio', path=getwd(), res=5)
    print(final)
    return(final)
  })
  
  
  
  
  #MAPS
  
  output$sdm_map <- renderPlot({
    req(input$sdmdata_clean)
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
  
  #ERROR DISPLAY
  #Reactive Val that will hold error text
  error_text <- reactiveVal()
  
  
  #Dataset and layers
  
  #Reactive Vals
  stack_list <- reactiveVal()
  name_list <- reactiveVal()
  all_predictors <- reactiveVal(data.frame(Database = NA, Layer = NA, add_op = NA, soil_stat = NA, soil_name = NA))
  increment <- reactiveVal(1)
  realLayers <- reactiveVal()
  curr_Index <- reactiveVal()
  #ava_layers <- reactiveVal()
  
  
  
  
  
  
  #Gets selection from UI and puts it into a dataframe
  
  #Promblem os probably happens when 
  current_layer <- reactive({
    dataset <- input$dataset_list
    layer <- input$layer_list
    add_op <- input$add_option
    soil_stat <- input$soil_stat
    soil_name <- input$soil_name
    print("Here layers get")
    print(paste(dataset, layer, add_op, soil_stat, soil_name))
    final <- data.frame(Database = dataset, Layer = layer, add_op = add_op, soil_stat = soil_stat, soil_name = soil_name)
    print(final)
    return(final)
  })
  
  
  
  #Updates UI as Data set is selected
  observeEvent(input$dataset_list,{
    print("Here Set layer UI")
    choice <- input$dataset_list
    layers <- layerSelect(choice)
    updateSelectInput(session = getDefaultReactiveDomain(), inputId = "layer_list", label = NULL, choices = layers )
    
    add_op <- getAddOp(choice)
    updateSelectInput(session = getDefaultReactiveDomain(), inputId = "add_option", label = NULL, choices = add_op )
    updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_stat", label = NULL, choices = NA)
    updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_name", label = NULL, choices = NA)
    if(choice == "soil_world"){
      print("is soil_world")
      stat <- c("mean", "uncertainty", "Q0.05", "Q0.5", "Q0.95")
      updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_stat", label = NULL, choices = stat )
    }
  })
  
  observeEvent(input$layer_list,{
    choice <- input$dataset_list
    if (choice == "soil_world"){
      if(input$layer_list == "wrb"){
        print("is wrb")
        name <- c("Acrisols", "Albeluvisols", "Alisols", "Andosols", "Arenosols", "Calcisols", "Cambisols", "Chernozems", "Cryosols", "Durisols", "Ferralsols", "Fluvisols", "Gleysols", "Gypsisols", "Histosols", "Kastanozems", "Leptosols", "Lixisols", "Luvisols", "Nitisols", "Phaeozems", "Planosols", "Plinthosols", "Podzols", "Regosols", "Solonchaks", "Solonetz", "Stagnosols", "Umbrisols", "Vertisols")
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_name", label = NULL, choices = name )
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "add_option", label = NULL, choices = NA)
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_stat", label = NULL, choices = NA)
      }else{
        stat <- c("mean", "uncertainty", "Q0.05", "Q0.5", "Q0.95")
        add_op <- getAddOp(choice)
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "add_option", label = NULL, choices = add_op )
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_stat", label = NULL, choices = stat )
        updateSelectInput(session = getDefaultReactiveDomain(), inputId = "soil_name", label = NULL, choices = NA)
      }
    }
    
  })
  
  #ADDING, REMOVING, INCLUDE ALL, TO STACK
  
  #Adding
  observeEvent(input$add_layer,{
    print("Here add")
    print(paste("ADD", current_layer()[1,], "to", all_predictors()[1,]))
    if (is.na(all_predictors()$Database[1])){
      print("Here replace")
      all_predictors(current_layer())
    }else{
      print("here add for real")
      all_predictors(unique(rbind(all_predictors(), current_layer())))
    }
  })
  
  #Remove
  observeEvent(input$remove_layer,{
    print("Here remove")
    rem <- current_layer()
    print(paste("Remove", rem))
    temp <- subset(all_predictors(), subset = !(Database== rem$Database & Layer == rem$Layer & add_op == rem$add_op & soil_stat == rem$soil_stat & soil_name == rem$soil_name))
    print(temp)
    row.names(temp) <- c(1:nrow(temp))
    all_predictors(temp)
  })
  
  #Insert All
  #WHY SOIL WORLD WHY?
  observeEvent(input$all_insert,{
    print("Here insert")
    dataset <- input$dataset_list
    layers <- layerSelect(dataset = dataset)
    add_op <- getAddOp(dataset = dataset)
    print(layers)
    print(add_op)
    if(dataset == "soil_world"){
      stat <- c("mean", "uncertainty", "Q0.05", "Q0.5", "Q0.95")
      name = c("Acrisols", "Albeluvisols", "Alisols", "Andosols", "Arenosols", "Calcisols", "Cambisols", "Chernozems", "Cryosols", "Durisols", "Ferralsols", "Fluvisols", "Gleysols", "Gypsisols", "Histosols", "Kastanozems", "Leptosols", "Lixisols", "Luvisols", "Nitisols", "Phaeozems", "Planosols", "Plinthosols", "Podzols", "Regosols", "Solonchaks", "Solonetz", "Stagnosols", "Umbrisols", "Vertisols")
    }
    for (i in layers) {
      if (i == "wrb"){
        for (g in name) {
          print(paste(i, "will get", g))
          curr <- data.frame(Database = dataset, Layer = i, add_op = "NA", soil_stat = "NA", soil_name = g)
          curr <- rbind(all_predictors(),curr)
          all_predictors(curr)
        }
        break
      }
      for (x in add_op) {
        if (dataset == "soil_world"){
          for (y in stat) {
            print(paste(x, "gets", y))
            curr <- data.frame(Database = dataset, Layer = i, add_op = x, soil_stat = y, soil_name = "NA")
            curr <- rbind(all_predictors(),curr)
            print(curr)
            all_predictors(curr)
          }
        }else{
          curr <- data.frame(Database = dataset, Layer = i, add_op = x, soil_stat = "NA", soil_name = "NA")
          curr <- rbind(all_predictors(),curr)
          all_predictors(curr)
        }
      }
    }
    if(is.na(all_predictors()$Database[1]) || all_predictors()$Database[1] == "NA"){
      print(paste("Get rid of", all_predictors()[1,]))
      all_predictors(all_predictors()[-c(1),])
      temp <- all_predictors()
      row.names(temp) <- c(1:nrow(all_predictors()))
      all_predictors(temp)
    }
    all_predictors(unique(all_predictors()))
    
    print("Here insert end")
  })
  
  
  
  #Plotting Layers
  #"Database", "Layer", "add_op", "soil_stat", "soil_name"
  #Layer Selection
  #ava_layers <- 
  trigger <- reactive({
    val1 <- input$add_layer
    val2 <- input$remove_layer
    val3 <- input$all_insert
    val4 <- input$curr_stack
    
    total <- val1+val2+val3
    withStack <- val4
    print(paste("Layer Triggers:", total, "current stack:", withStack))
    return(total)
  })
  
  #IT WORKS
  #REMEMBER THAT YOU CAN NOT CHANGE THE UI IN A REACTIVE
  #Creates a list of all the layers in a stack and stores that in a reactiveVal realLayers()
  #Updates UI to have a list of all the Layers in the stack
  #realLayers is needed to find the index of the layer in the UI
  observeEvent(trigger() ,{
    
    print("Here layer selection")
    req(trigger())
    stepComb(1)
    layers <- c()
    #other <- current_layer()
    data <- all_predictors()
    #layers <- c(1:nrow(data))
    print("Before Loop")
    realLayers(c())
    for(i in 1:nrow(data)){
      print("Start Loop")
      print(i)
      layer <- data[i,]$Layer
      add <- data[i,]$add_op
      stat <- data[i,]$soil_stat
      name <- data[i,]$soil_name
      final<- layerNamer(layer, add, stat, name)
      realLayers(unique(c(realLayers(), final)))
      print(realLayers())
      layers <- append(layers, final)
      #print(layers)
      #print(layers[2])
      print("End Loop")
      #print(i)
    }
    print("After Loop")
    updateSelectInput(session = getDefaultReactiveDomain(), inputId = "all_layers", label = NULL, choices = layers)
    #return(layers)
  })
  
  #Select Plot
  layer_plot <- reactive({
    #req(ava_layers)
    print("Here layer plot")
    plotMe <- NA
    
    layers <- all_predictors()
    
    #ind <- input$all_layers
    print(realLayers())
    ind <- match(input$all_layers, realLayers())
    print(ind)
    print(ind)
    selection <- layers[ind,]
    print(paste(selection$Database, selection$Layer, selection$add_op, selection$soil_stat, selection$soil_name))
    
    plotMe <- getRaster(selection = selection)
    
    print(plotMe)
    return(plotMe)
  })
  
  
  #Output Plot
  
  #Show everything in a Stack
  output$everything_in_stack <- DT::renderDT({
    print("Here everything")
    print(all_predictors())
    DT::datatable(all_predictors())
  })
  #Layer map
  output$layer_map <- renderPlot({
    req(layer_plot())
    print("Here layer map")
    plot(layer_plot())
  })
  
  
  #Rasterizing, Combining, Cropping and file uploading predictors
  onRaster <- reactiveVal(" ")
  stepComb <- reactiveVal(1)
  output$wait <- renderText({
    if(stepComb() == 1){
      paste0("WAIT, Combine Rasters First" )
    }else if (stepComb() == 2){
      paste0("WAIT, ", onRaster()," is loading" )
    }else if (stepComb() == 3){
      paste0("WAIT, it's DONE" )
    }else{
      paste0("SOMETHING WENT WRONG")
    }
    
  })
  
  #Reactive Vals
  combined_raster <- reactiveVal()
  final <- reactiveVal()
  #combine into a single raster
  observeEvent(input$combine_raster,{
    print("Here Combine Raster")
    #updateTextInput(session = getDefaultReactiveDomain(), inputId = "wait", label = NULL, value =  paste0("WAIT, ", onRaster()," is loading" ))
    all_rasters <- all_predictors()
    total_names <- c()
    complete_raster <- getRaster(all_rasters[1,])
    onRaster(" ")
    stepComb(2)
    #update
    if(all_predictors()$Database[1] == "crop_spam"){
      first_name <- names(complete_raster)
    }else{
      first_name <- realLayers()[1]
    }
    total_names <- c(total_names, first_name)
    withProgress(message = "Combining Rasters", value = 0, {
      for(i in 2:nrow(all_rasters)){
        
        new_raster <- getRaster(all_rasters[i,])
        print(paste("This is new raster", i,",", new_raster))
        if(all_predictors()$Database[i] == "crop_spam"){
          name <- names(new_raster)
        }else{
          name <- realLayers()[i]
        }
        total_names <- c(total_names, name)
        onRaster(name)
        print(name)
        print(total_names)
        complete_raster <- fullRaster(ras1 = complete_raster, ras2 = new_raster, name = total_names)
        print(paste("This is complete raster ", i-1,",", complete_raster))
      }
    })
    
    combined_raster(complete_raster)
    #print()
    stepComb(3)
    #updateTextInput(session = getDefaultReactiveDomain(), inputId = "wait", label = "DONE")
    final(combined_raster())
  })
  
  #crop raster
  observeEvent(input$crop,{
    req(input$sdmdata_clean)
    sdm <- sdmdata()
    
    
    coords<-cbind(sdm$lon,sdm$lat)
    #convert this into a spatial points data frame
    coordinates(sdm)<- ~lon + lat
    crs(sdm)<-crs(combined_raster())
    e <- ext(sdm)
    
    final(crop(combined_raster(),e))
  })
  
  #Downloads
  #Predictors download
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
  
  
  #Display raster
  output$predictors <- renderPlot({
    print("here predictors plot")
    req(input$combine_raster)
    plot(final())
  })
  output$predictors_names <- renderText({
    final <- names(final())
    print(paste0(final, "// "))
  })
  
}



#FUNCTIONS
#Finds raster with higher resolution and resamples that raster to the raster with lower resolution returns changed raster
resampleRaster <- function(ras1, ras2, method = 'bilinear'){
  res1<-res(ras1)
  res2<-res(ras2)
  #print(res1)
  #print(res2)
  if(res1[1] == res2[1]){
    change = NULL
    print("Equal resolution")
  }else if(res1[1] < res2[1]){
    print("ras1 has higher resolution")
    change <- ras1
    become <- ras2
    change<-resample(change, become, method=method, threads=TRUE)
  }else if(res2[1] < res1[1]){
    print("ras2 has higher resolution")
    change <- ras2
    become <- ras1
    change<-resample(change, become, method=method, threads=TRUE)
  }
  #print(become)
  
  #print(change)
  return(change)
}

#combine two rasters and names layers
combineRaster <- function(ras1, ras2, name = NULL){
  #tryCatch({
    #Code that will try to execute
    combined <- c(ras1, ras2)
    names(combined) <- name
    print(combined)
    return(combined)
    #},
    #error = function(msg){
     # message(print("Extents do not match"))
      #print(ras1)
      #print(ras2)
    #}
  #)
   
}


#Layer Select
layerSelect <- function(dataset){
  layers <- NA
  if(dataset == "bioclim"){
    layers <- c("Ann_Mean_Temp", "Mean_Diurnal_Range", "Isothermality", "Temp_Seasonality", "Max_Temp_Warm_Month", "Min_Temp_Cold_Month", "Temp_Ann_Range", "Mean_Temp_Wet_Q", "Mean_Temp_Dry_Q", "Mean_Temp_Warm_Q", "Mean_Temp_Cold_Q", "Ann_Precip", "Precip_Wet_Month", "Precip_Dry_Month", "Precip_Seasonality", "Precip_Wet_Q", "Precip_Dry_Q", "Precip_Warm_Q", "Precip_Cold_Q")
  }
  if(dataset == "elevation"){
    layers <- c(10, 5, 2.5, 0.5)
  }
  if(dataset == "bio_oracle"){
    layers <- c('Calcite', 'Chlorophyll', 'Cloud.cover', 'Current.Velocity', 'Diffuse.attenuation', 'Dissolved.oxygen', 'Ice.cover', 'Ice.thickness', 'Iron', 'Light.bottom', 'Nitrate', 'Par', 'pH', 'Phosphate', 'Phytoplankton', 'Primary.productivity', 'Salinity', 'Silicate', 'Temperature')
  }
  if(dataset == "cropland"){
    layers <- c("WorldCover", "GLAD", "QED")
  }
  if(dataset == "crop_spam"){
    layers <- spamCrops()[,2]
  }
  if(dataset == "footprint"){
    layers <- c(1993, 2009)
  }
  if(dataset == "landcover"){
    layers <- c("trees", "grassland", "shrubs", "cropland", "built", "bare", "snow", "water", "wetland", "mangroves", "moss")
  }
  if(dataset == "soil_world"){
    layers <- c("bdod", "cfvo", "clay", "nitrogen", "ocd", "ocs", "phh2o", "sand", "silt", "soc", "wrb")
  }
  return(layers)
}

#GetsAddOp
getAddOp <- function(dataset){
  if(dataset == "bio_oracle"){
    param <- c("", 'Lt.max', 'Lt.min', 'Max', 'Mean', 'Min', 'Range')
  }
  else if(dataset == "cropland"){
    param <- c(character(0), 2003, 2007, 2011, 2015, 2019)
  }
  else if(dataset == "crop_spam"){
    param <- c("yield", "harv_area", "phys_area", "prod", "val_prod")
  }
  else if(dataset == "soil_world"){
    param <- c(5, 15, 30, 60, 100, 200)
  } else {
    param = "NA"
  }
  return(param)
}

layerNamer <- function(layer, addOp = NA, stat = NA, name = NA){
  ad <- NULL
  st <- NULL
  na <- NULL
  if(!is.na(addOp) && addOp != "NA"){
    ad <- paste0("_", addOp)
  }
  if(!is.na(stat) && stat != "NA"){
    st <- paste0("_", stat)
  }
  if(!is.na(name) && name != "NA"){
    na <- paste0("_", name)
  }
  return(paste0(layer, ad, st, na))
}

#GET RASTER
getRaster <- function(selection){
  dataset <- selection$Database
  layer <- selection$Layer
  addOp <- selection$add_op
  stat <- selection$soil_stat
  name <- selection$soil_name
  print(dataset)
  
  if(dataset == "bioclim"){
    #print("Is bio")
    bio <- worldclim_global(var='bio', path=getwd(), res=5)
    print(bio)
    names(bio) <- c("Ann_Mean_Temp", "Mean_Diurnal_Range", "Isothermality", "Temp_Seasonality", "Max_Temp_Warm_Month", "Min_Temp_Cold_Month", "Temp_Ann_Range", "Mean_Temp_Wet_Q", "Mean_Temp_Dry_Q", "Mean_Temp_Warm_Q", "Mean_Temp_Cold_Q", "Ann_Precip", "Precip_Wet_Month", "Precip_Dry_Month", "Precip_Seasonality", "Precip_Wet_Q", "Precip_Dry_Q", "Precip_Warm_Q", "Precip_Cold_Q")
    myRaster <- bio[[layer]]
  }
  if(dataset == "elevation"){
    myRaster <-elevation_global(res = layer, path = getwd())
  }
  if(dataset == "bio_oracle"){
    myRaster <- bio_oracle(path=getwd(), var=layer, stat=addOp)
  }
  if(dataset == "cropland"){
    myRaster <- cropland(source=layer, path=getwd(), year = addOp)
  }
  if(dataset == "crop_spam"){
    myRaster <- crop_spam(crop=layer, var=addOp, path=getwd())
  }
  if(dataset == "footprint"){
    myRaster <- footprint(year=layer, path=getwd())
  }
  if(dataset == "landcover"){
    myRaster <- landcover(var=layer, path=getwd())
  }
  if(dataset == "soil_world"){
    addOp <- as.numeric(addOp)
    myRaster <- soil_world(var=layer, depth=addOp, stat=stat, name = name, path=getwd())
  }
  return(myRaster)
}

#Resample and combine raster

fullRaster <- function(ras1, ras2, name = NULL, method = "bilinear"){
  
  print("start")
  changed<-resampleRaster(ras1=ras1, ras2 = ras2, method = method)
  if(!is.null(changed)){
    if(res(changed)[1]==res(ras1)[1]){
      ras2 <- changed
    }else if(res(changed)[1]==res(ras2)[1]){
      ras1 <- changed
    }
  }
  print("here Changed")
  print(ras1)
  print(ras2)
  
  combined <- combineRaster(ras1, ras2, name = name)
  print("here combine")
  print(combined)
  return(combined)
}

#For file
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

# Run the application 
shinyApp(ui = ui, server = server)
