#Libraries and reactlog
library(shiny)
library(sp)
library(terra)
library(geodata)
library(ridigbio)
library(bslib)
library(dismo)
#install.packages("reactlog")
#Press ctrl + F3 to open up a reactivity diagram that'll show how each reactive expression connects to one another and see the flow from input to output
reactlog::reactlog_enable()

#Objectives: Create Pseudoabsence data from clean.csv
#Make app easy to use

#---6/2/2025---
#---6/3/2025---
#There is an issue where small datasets will crash seemingly randomly, it seems the crash happens when a cluster houses only 1 point
#---6/4/2025---
#Kinda found a fix for small data sets though still can break app if you push the amount of clusters two far (most likely from mutltiple clusters having one data point)
#If using upload bioclim data the default data cap is reached

#UI

ui <- fluidPage(
  theme = bs_theme(bootswatch = "sandstone"),
  titlePanel("Pseudoabsence"),
  fluidRow(
    #MAIN INPUTS
    #MAIN UPLOAD AND DOWNLOAD
    tabsetPanel(
      tabPanel("Upload",
               sidebarLayout(
                 sidebarPanel(
                   headerPanel(" "),
                   fileInput('sdmdata_clean', 'Please select clean.csv'),
                   checkboxInput("filename", "Use (clean.csv) file name for Download name", value = FALSE),
                              #Prompts user to type genus
                   headerPanel(" "),
                   headerPanel("Manual naming for download file"),
                   textInput('genus','Please type in Genus'),
                              #Prompts user to type species
                   textInput('species', 'Please type in Species'),
                              ),
                 mainPanel(
                   tabsetPanel(
                     tabPanel("Map of Clean Data",
                              plotOutput("sdm_map")
                              ),
                     tabPanel("Table of Clean Data",
                              DT::DTOutput('bind_data')
                              )
                   )#Tabset Panel
                 )#Main Panel
               )#sidebar Layout
               ),#Outer tab panel1
      tabPanel("Pseudoabsence",
               tabsetPanel(
                 tabPanel("Clusters",
                          sidebarLayout(
                            sidebarPanel(
                              plotOutput("num_clusters"),
                              numericInput("nclusters", "Total Clusters", min = 1, max = 15, value = 2)
                            ),
                            mainPanel(
                              plotOutput("poly_map"),
                              plotOutput("abs_raw_map")
                            )
                              
                          )
                          ),#tabPanel
                 tabPanel("Point Generation",
                          sidebarLayout(
                            sidebarPanel(
                              radioButtons("map_choice", "Display Map", choices = c("all points", "sampled points")),
                              numericInput("amount", "Number of pseudoabsence points", value = "10000"),
                              numericInput("seed", "Set Seed", value = "0"),
                            ),
                            mainPanel(
                              plotOutput("pseudoabsence_map2")
                            )
                          )
                          ),
                 tabPanel("(Optional) Use different raster to mask absence points than default",
                          sidebarLayout(
                            sidebarPanel(
                              fileInput("bio_data", "Upload raster to mask absence points"),
                              checkboxInput("use_file", "Mask points with raster")
                            ),
                            mainPanel(
                              plotOutput("pseudoabsence_map")
                            )
                          )
                          )
               )#tabsetPanel
               ),#Outer tab panel2
      tabPanel("Downloads",
               headerPanel(" "),
               textOutput("show_name"),
               headerPanel(" "),
               downloadButton('test_down', 'Download test.csv'),
               downloadButton('train_down', 'Download train.csv'),
               headerPanel(" "),
               downloadButton('abs_down', 'Download absence.csv')
              ),#Outer tab panel3
      tabPanel("Preference",
               selectInput("point_color","Color of points", choices = colors(), selected = "red"))
              ),#Outer tab panel4
    )#Outer tabsetPanel
  
)

#SERVER

server = function(input, output, session){
  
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
  
  #Pref's
  pointColor <- reactive({
    return(input$point_color)
  })
  
  #Initialize file
  init_clean <- observeEvent(input$sdmdata_clean,{
    print("here init")
    data <- read.csv(file=input$sdmdata_clean$datapath)
    tryCatch({
      data$collection_date<-as.Date(data$collection_date, "%Y-%m-%d")
    },
    error = function(msg){
      print("Collection date is not in the right format")
      }
    )
    
    
    sdmdata(data)
  })
  
  
  #Reactive Val's and non changing reactives
  sdmdata <- reactiveVal()
  group <- reactiveVal()
  pres_test <- reactiveVal()
  pres_train <- reactiveVal()
  pres_train_lonlat <- reactiveVal()
  variance <- reactiveVal()
  
  crdref <- reactive({
    CRS('+proj=longlat +datum=WGS84')
    })
  
  color <- reactive({
    c("red","blue","yellow","purple","orange","green","pink","cyan","lavender","violet","gold","grey","salmon","magenta")
  })
  
  #Expressions
  divTrainTest <- observeEvent(input$sdmdata_clean, {
    sdmdata <- sdmdata()
    print("here TT")
    #make a list as long as the number of rows in presence consisting of a random series of integers from 1-5
    group(kfold(sdmdata, 5))
    #and select only the rows for which group = 1 for or testing data
    pres_test(sdmdata[group() ==1,])
    #and those for which group does not equal 1 for our training data
    pres_train(sdmdata[group() != 1, ])
    
    pres_train_lonlat((cbind(pres_train()$lon,pres_train()$lat)))
    
    variance(apply(pres_train_lonlat(),2,var))
    
  })
  
  #Sum of squares
  SS <- reactive({
    req(input$sdmdata_clean)
    final <- (nrow(pres_train_lonlat())-1)*sum(variance())
    print("here SS")
    for (i in 2:15) {
      clusters <- kmeans(pres_train_lonlat(), centers=i)
      final[i] <- sum(clusters$withinss)
    }
    
    return(final)
  })
  
  #Cluster to Pseudoabsence data
  
  clusterInfo <- reactive({
    req(pres_train_lonlat())
    print("here clustinfo")
    stats::kmeans(pres_train_lonlat(), input$nclusters)
  })
  
  by_cluster <- reactive({
    req(clusterInfo())
    print("here byclust_s")
    by <- c()
    cluster_assignments <- clusterInfo()$cluster
    cluster_index <- vector()
    nclusters = input$nclusters
    print("here byclust_1")
    print(nclusters)
    #and loop...so for every integer 1-5, we create an index of samples in that cluster, and then sample that cluster and append it to the cluster + 1 slot of the list
    for (i in 1:nclusters){
      cluster_index<-cluster_assignments==i
      cluster<-pres_train_lonlat()[cluster_index,]
      by[[length(by)+1]]<-cluster
    }
    print("here byclust_2")
    print(by)
    print(nclusters)
    
    #Removes clusters that have one data point
    for(i in 1:nclusters){
      print("initial")
      print(by[i])
      print(length(by[[i]]))
      if(length(by[[i]]) <= 2){
        nclusters <- nclusters - 1
        by <- by[-i]
        i <- i - 1
        break
        print("end")
        print(by)
        print("new")
        print(nclusters)
      }
    }
    
    #removes blank elements from by 
    #by <- by[lapply(by,length)>0]
    #lapply applys a function to all elements of a list
    by<-base::lapply(by, SpatialPoints)
    print("here byclust_3")
    #and apply the approriate crs to each cluster in the list
    for (i in 1:nclusters){
      terra::crs(by[[i]])<-crdref()
    }
    print("here byclust_e")
    updateSliderInput(session = getDefaultReactiveDomain(), "nclusters", label = NULL, value = nclusters )
    return(by)
  })
  
  #Distance matrices expression and reactive Val's
  dists <- reactiveVal()
  mean_dists <- reactiveVal()
  
  observeEvent(by_cluster(),{
    print("here distmean")
    dists_v <- lapply(by_cluster(),spDists,longlat=TRUE)
    dists(lapply(dists_v,function(x) replace(x,x==0,NA)))
    
    mean_dists_v <- lapply(dists(), mean, na.rm=TRUE)
    mean_dists(lapply(mean_dists_v, function(x) x*1000))
  })
  
  #circles to polygons
  circles_r <- reactive({
    print("here circles_s")
    circles_v<-list()
    circle<-vector()
    nclusters <- input$nclusters
    bclusters <- by_cluster()
    
    for (i in 1:nclusters){
      circle<-circles(bclusters[[i]], d=mean_dists()[[i]], lonlat=TRUE)
      circles_v[[length(circles_v)+1]]<-circle
    }
    print("here circles_e")
    return(circles_v)
  })
  
  #POLYGONS
  pol <- reactive({
    print("here pol")
    c <- circles_r()
    #cir <- c[lapply(c,length)>0]
    final <- lapply(c, polygons)
    #print(final)
    #print("here")
    return(final)
  })
  
  spol <- reactive({
    print("here spol")
    poly <- pol()
    sp <- bind(poly)
    sp <- SpatialPolygonsDataFrame(sp, data.frame(id=1:length(sp)))
    return(sp)
  })
  
  #absence raw
  
  abs_raw<-reactive({
    req(by_cluster())
    abs<-list()
    nclusters <- input$nclusters
    for (i in 1:nclusters){
      samp <- spsample(pol()[[i]], nrow(coordinates(by_cluster()[[i]]))*1000, type='random', iter=25)
      abs[[length(abs)+1]]<-samp
    }
    return(abs)
  })
  #absence DF
  abs_train_df <- reactive({
    req(abs_raw())
    abs_raw_df <-do.call(rbind,abs_raw())
    abs_train_df_v<-as.data.frame(abs_raw_df)
    return(abs_train_df_v)
  })
  
  #SAMPLE ENVIRONMENT 
  sample_environment <- reactive({
    if(input$use_file == TRUE){
      final <- rast(input$bio_data$datapath)
    }else {
      final <- worldclim_global(var='tmin', res=10, path=getwd(), version="2.1")
    }
    
    return(final)
  })
  
  #Absence training
  
  abs_train <- reactive({
    data<-terra::extract(sample_environment()[[1]], abs_train_df())
    
    #and then select only those points that have associated data
    complete<-complete.cases(data)
    abs_train_v<-abs_train_df()[complete,]
    return(abs_train_v)
  })
  
  #Pseudoabsence data
  
  pseudoabsence <- reactive({
    req(abs_train())
    amount <- input$amount
    sd <- input$seed
    #First let's go ahead and set a random seed
    set.seed(sd)
    #and create a random vector of numbers with as many points as are in abs_train_df 
    random_index<-sample(nrow(abs_train()))
    #and select the rows of abs_train_df using that random index
    abs_train_random<-abs_train()[random_index,]
    #and finally sample the first 10,000 rows.
    pseudoabsence_v<-abs_train_random[1:amount,]
    
    
    return(pseudoabsence_v)
  })
  
  
    
    
  #DOWNLOADS
  output$train_down <- downloadHandler(
    filename = function(){
      print("here traindown")
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_train.csv"))
    },
    content = function(file){
      req(input$sdmdata_clean)
      
      outdata<-data.frame(pres_train())
      colnames(outdata)<-c("phylum", "class", "order", "family", "genus", "species", "collection_date", "country", "lon","lat")
      
      write.csv(outdata, file, row.names = FALSE)
    }
  )
  
  output$test_down <- downloadHandler(
    filename = function(){
      print("here testdown")
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_test.csv"))
      
    },
    content = function(file){
      req(input$sdmdata_clean)
      
      outdata<-data.frame(pres_test())
      colnames(outdata)<-c("phylum", "class", "order", "family", "genus", "species", "collection_date", "country", "lon","lat")
      
      write.csv(outdata, file, row.names = FALSE)
    }
  )
  
  output$abs_down <- downloadHandler(
    filename = function(){
      req(pseudoabsence())
      species <- species()
      genus <- genus()
      
      return(paste0(genus,"_",species,"_absence.csv"))
      
    },
    content = function(file){
      req(pseudoabsence())
      write.csv(pseudoabsence(), file, row.names = FALSE)
    }
  )
  
  #Outputs
  
  #Binddata
  output$bind_data <- DT::renderDT({
    req(input$sdmdata_clean)
    print("here bind")
    selection <- sdmdata()
    DT::datatable(selection)
  })
  
  #cluster plot
  
  output$num_clusters <- renderPlot({
    print("here clust")
    req(SS())
    plot(1:15, SS(), type="b", xlab="Number of Clusters",ylab="Within groups sum of squares")
  })
  
  #BIOCLIM
  
  #MAPS
  #MAP OF CLEAN DATA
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
  #MAP OF CLUSTERS
  output$poly_map <- renderPlot({
    req(input$sdmdata_clean)
    print("here polymap")
    sp <- spol()
    
    e<-ext(sp)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    
    world <- world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    plot(sp, lwd=2, add=TRUE)
    points(pres_train_lonlat(), col=pointColor(),  cex=0.1)
  })
  #ABS RAW MAP
  output$abs_raw_map <- renderPlot({
    req(input$sdmdata_clean)
    print("here abs_raw_map")
    sp <- spol()
    nclusters <- input$nclusters
    
    e<-ext(sp)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    
    world <- world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    plot(sp, lwd=2, add=TRUE)
    for(i in 1:nclusters){
      points(abs_raw()[[i]], col=color()[i], cex=0.2)
    }
  })
  
  #Climate data map
  output$bio_map <- renderPlot({
    plot(sample_environment()[[1]])
  })
  
  output$pseudoabsence_map <- renderPlot({
    req(input$sdmdata_clean)
    print("here pseudoabsence_map")
    sp <- spol()
    if(input$map_choice == "all points"){
      selection <- abs_train()
      print("is abs")
    }else if(input$map_choice == "sampled points"){
      print("is pseudo")
      selection <- pseudoabsence()
    }
    
    
    e<-ext(sp)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    
    world <- world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    plot(sp, lwd=2, add=TRUE)
    points(selection, col=pointColor(), cex=0.2)
  })
  output$pseudoabsence_map2 <- renderPlot({
    req(input$sdmdata_clean)
    print("here pseudoabsence_map")
    sp <- spol()
    if(input$map_choice == "all points"){
      selection <- abs_train()
      print("is abs")
    }else if(input$map_choice == "sampled points"){
      print("is pseudo")
      selection <- pseudoabsence()
    }
    
    
    e<-ext(sp)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    
    world <- world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    plot(sp, lwd=2, add=TRUE)
    points(selection, col=pointColor(), cex=0.2)
  })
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
#APP START
shinyApp(ui = ui, server = server)

