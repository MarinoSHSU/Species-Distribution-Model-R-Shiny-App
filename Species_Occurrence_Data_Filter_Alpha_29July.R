#Species Occurrence Data Filter

#Helpfull package
#install.packages("reactlog")
#Press ctrl + F3 to open up a reactivity diagram that'll show how each reactive expression connects to one another and see the flow from input to output
reactlog::reactlog_enable()

library(shiny)
library(sp)
library(terra)
library(geodata)
library(ridigbio)
library(bslib)

#Change max file size upload (5GB)
options(shiny.maxRequestSize = 5 * 1024 ^ 3)

ui <- fluidPage(
  #Title panel describe function of App/script
  titlePanel('Species Occurrence Data Filter (GBif Sanitizer)'),
  theme = bs_theme(bootswatch = "sandstone"),
  
  sidebarLayout(
    #User Inputs
    sidebarPanel(
      tabsetPanel(
        tabPanel("Get data from file",
                 textOutput("dataFromFileNote"),
                 headerPanel(""),
                 #Prompts user to type DOI
                 #note: if we implement direct downloads from GBif, this input should be unneccesary 
                 textInput('DOI', 'GBIF DOI', value =''),
                 
                 #Prompts user to upload file (ideally the raw GBif data for desired species),
                 #checkboxInput("fromQ", "Check this if data has been processed in QGIS", value = FALSE),
                 fileInput('sdmdata_raw', 'Please select raw GBIF csv file (“simple” download)'),
                 actionButton('getData', "Get sdmdata from file"),
                 checkboxInput("filename", "Use raw GBIF csv file name for Genus and species", value = FALSE),
                 
                 textOutput("show_name2"),
                 downloadButton('download', 'Download cleaned csv'),
                 #checkboxInput("forQ", "...forQGIS.csv", value = FALSE)
                 
          ),
        tabPanel("Get data from database",
                 textOutput("fromDatabaseNote"),
                 headerPanel(""),
                 #Prompts user to type genus
                 textInput('genus','Genus', value =''),
                 
                 #Prompts user to type species
                 textInput('species', 'Specific epithet', value =''),
                 #textOutput('harmInfo'),
                 checkboxInput("humanObv", 'Filter out occurrences solely based on human observation', value = FALSE),
                 
                 actionButton('start', 'Get sdmdata from database'),
                 headerPanel(""),
                 downloadButton("dataKey", "Get Data set Key"),
                 textOutput("show_name"),
                 downloadButton('download', 'Download cleaned csv'),
                 
                 
        ),
        tabPanel("Filter",
                 #radioButtons("filter","Level of Filter", choices = c("None", "Present Occurrences", "Remove Duplicate Corrdinates","All")),
                 #Country Selection
                 fluidRow(
                   column(11, 
                          "Country Selection",
                          textInput("country", "Type Country Code"),
                          textOutput('typed_countries'),
                          #Update/Reset Buttons
                          fluidRow(
                            column(4,
                                   actionButton("update", "Update")
                                   ),
                            column(4,
                                   actionButton("reset", "Reset")
                            )
                          ),
                          tags$a(href="https://en.wikipedia.org/wiki/ISO_3166-1_alpha-2",
                                 "A list of countries and their codes")
                          ),
                   #Include/Exclude
                   column(2,
                     radioButtons("ie_select",NULL,choices = c("included","exclude"))
                   )
                   ),
                 #Stratification Settings
                 titlePanel("Stratification"),
                 checkboxInput("enable", label = "Enable", value = TRUE),
                 sliderInput("strat", "Pick Decimal Place", min = 0, max = 5, value = 1)
                ),
        
      ),
        ),
      
     
    #Display results
    
    mainPanel(
      tabsetPanel(
        tabPanel("Collection Dates",tableOutput('collect_table')),
        tabPanel("SDM Data",DT::DTOutput('sdmdata_table')),
        tabPanel("Map", 
                 plotOutput('world_map'),
                 textOutput('current_countries')
                 ),
        tabPanel("Stratification Info",
                 textOutput('total_dups'),
                 textOutput('dim_sdmdata'),
                 textOutput('strat_results')
                 )
        #tabPanel("Debug",renderTable('test'))
      )
    )
  )
)

server = function(input, output, session){
  #INFO
  output$harmInfo <- renderPrint({
    paste("Must have Species and Genus filled")
  })
  
  output$fromDatabaseNote <- renderText({
    
    paste0("Facilitates download of occurrence data from GBIF and iDigBio databases, automatic removal of records without coordinates, and removal of duplicate points.      ")
    
  })
  
  output$dataFromFileNote <- renderText({
    
    paste0("If you have already downloaded a csv from GBIF in the “simple” format, you can upload it here for filtering.      ")
    
  })
  
  #Reactive Vals for file name
  genus <- reactiveVal("Lorem")
  species <- reactiveVal("Ipusm")
  
  #APP STATE will chose to use file or harmonizer data (Defaults to use file data (Seen in sdmdata))
  appState <- reactiveVal(TRUE) 
  
  #initialize file
  raw <- reactiveVal()
  
  observeEvent(input$getData,{
    req(input$sdmdata_raw)
    #Will set appstate to true in order to work from the file
    appState(TRUE)
    #Will get data from file entered in UI, if from Qgis is selected use the method to open true .csv's
    #if(input$fromQ == FALSE){
    #  final <- read.table(input$sdmdata_raw$datapath, check.names = FALSE, sep="\t", header=TRUE, fill=TRUE, )
    #}else{
    #  final <- read.table(input$sdmdata_raw$datapath, check.names = FALSE, sep="\t", header=TRUE, fill=TRUE, quote='', comment.char="")
    #}
    final <- read.table(input$sdmdata_raw$datapath, check.names = FALSE, sep="\t", header=TRUE, fill=TRUE, )
    raw(final)
  })
  
  #Code for getting name from uploaded file
  name_trigger <- reactive({
    val1 <- input$filename
    val2 <- input$genus
    val3 <- input$species
    val4 <- input$sdmdata_raw
    
    final <- paste("It is", val1, "that we know where", val2, "and", val3, "are.", val4)
    return(final)
  })
  
  observeEvent(name_trigger(),{
    if(input$filename == TRUE){
      req(input$sdmdata_raw)
      temp <- getName(input$sdmdata_raw$name)
      genus(temp[1])
      species(temp[2])
    }else{
      genus(input$genus)
      species(input$species)
    }
    print(paste(genus(), species()))
  })
  
  output$show_name <- renderText({
    paste0(genus(),"_",species(),"_clean.csv")
  })
  output$show_name2 <- renderText({
    paste0(genus(),"_",species(),"_clean.csv")
  })
  
  #Reactive Expressions
  
  
  #Harmonizer
  initHarm <- reactiveVal()
  datasetKey <- reactiveVal()
  gbifRaw <- reactiveVal()
  
  observeEvent(input$start,{
    genus <- input$genus
    species <- input$species
    
    gbif_raw<-sp_occurrence(genus, species, ext=NULL, args=NULL, geo=TRUE, removeZeros=FALSE, download=TRUE, ntries=5)
    if(input$humanObv == TRUE){
      index<-which(is.na(gbif_raw$datasetName) & gbif_raw$basisOfRecord=="HUMAN_OBSERVATION")
      gbif_raw<-gbif_raw[-index,]
    }
    gbifRaw(gbif_raw)
    #first, let's make a vector indicating that the source of the data is gbif
    source<-replicate(nrow(gbif_raw), "gbif")
    #print(source)
    
    #collection date will be added later
    gbif<-data.frame(source, gbif_raw$basisOfRecord, gbif_raw$phylum, gbif_raw$class, gbif_raw$order, gbif_raw$family, gbif_raw$genus, gbif_raw$species, gbif_raw$country, gbif_raw$adm1, gbif_raw$lon, gbif_raw$lat)
    #print(gbif)
    colnames(gbif)<-c("source","record","phylum","class", "order", "family", "genus", "species", "country", "adm1", "lon", "lat")
    #print(gbif)
    
    #iDigBio
    name<-paste0(genus," ", species)
    idigbio.list<-idig_search_records(rq=list(scientificname=name, geopoint=list(type="exists")),fields = 'all')
    print(idigbio.list)
    #Checks if there's any data in datecollected
    if(length(which(idigbio.list[,22]))==0){
      print("idignone")
      idigbio.list <- NA
    }
    
    #Checks if any results where given by idigbio and combines data accordingly
    if(is.na(idigbio.list)){
      final <- gbif
      #print(final)
    }else{
      print("iDigBio data exist")
      idigbio.list$datecollected <- as.character(idigbio.list$datecollected)
      split<-strsplit(idigbio.list$datecollected, "-")
      print("1")
      split <- as.character(idigbio.list$datecollected)
      print(split)
      df<-data.frame(do.call(rbind, split), stringsAsFactors = FALSE)
      year<-as.numeric(df[,1])
      month<-as.numeric(df[,2])
      print("2")
      
      df$X3 <- as.character(df$X3)
      split<-strsplit(df$X3,"T")
      df<-data.frame(do.call(rbind, split), stringsAsFactors = FALSE)
      day<-as.numeric(df[,1])
      source<-replicate(length(idigbio.list[[1]]), "idigbio")
      print("3")
      
      #combine raw data
      final <- rbind(gbif, source, year, mounth, day)
    }
    
    initHarm(final)
    
    #Get Dataset key
    key<-gbif_raw$datasetKey[2]
    datasetKey(key)
    
    #set app state false
    appState(FALSE)
  })
  
  output$dataKey <- downloadHandler(
    filename = function(){
      print("here pred_down")
      species <- species()
      genus <- genus()
      return(paste0(genus,'_',species,'_key_',Sys.time(),'.txt'))
    },
    content = function(file){
      outdata <- datasetKey()
      writeLines(outdata, file)
    }
  )
  
  
  #Filters
  sdmdata <- reactive({
    print("Here, sdmdata")
    if(appState()==TRUE){
      data <- raw()
      final <- subset(data, data$occurrenceStatus=="PRESENT")
    }else if(appState()==FALSE){
      data <- initHarm()
      final <- data
    }
    
    #print(final)
    return(final)
  })
  
  #uses default DOI
  
  doi_vect <- reactiveVal()
  #will wait until user places doi in the doi text box
  observeEvent(input$DOI,{
    print("Here, doi_vect")
    req(sdmdata())
    final <- c(replicate(nrow(sdmdata()), input$DOI))
    doi_vect(final)
  })
  
  #SDMDATA
  
  collection_date_df <- reactiveVal()
  sdmdata_named <- reactiveVal()
  sdmdata_lonlat <- reactiveVal()
    
  observeEvent(sdmdata(),{
    req(ccCombined)
    b <- sdmdata()
    if(appState()==FALSE){
      d <- gbifRaw() 
    }else{
      d <- sdmdata()
    }
    
    #create collection date
    print("collection date")
    collection_date <- as.Date(paste(d$day,d$month,d$year, sep='-'), "%d-%m-%Y")
    collection_date <- as.data.frame(collection_date)
    collection_date_df(collection_date)
    
    #creates sdmdata
    print("Here, named")
    print(collection_date_df())
    c <- collection_date_df()
    #print(c$collection_date)
    if(appState() == FALSE){
      print("app is false")
      #print(b)
      names <- c("phylum","class", "order", "family", "genus", "species", "collection_date","country", "lon", "lat")
      final <- data.frame(cbind(b$phylum, b$class, b$order, b$family, b$genus, b$species, c, b$country, b$lon, b$lat))
      #print(final)
    }else{
      a <- doi_vect()
      print("app is true")
      names <- c("doi","phylum","class", "order", "family", "genus", "species", "collection_date","country", "adm1", "lon", "lat")
      final <- data.frame(cbind(a,b$phylum, b$class, b$order, b$family, b$genus, b$species, c, b$country, b$stateProvince, b$decimalLongitude, b$decimalLatitude))
      #print(final)
    }
    colnames(final) <- names
    #final includes the dataframe and there names and is put into the sdmdata_named reactiveVal
    sdmdata_named(final)
    
    print("Here, sdmLONLAT")
    lonLat <- subset(sdmdata_named(), !is.na(lon) & !is.na(lat))
    sdmdata_lonlat(lonLat)
    
    print("Here, Current count")
    if(appState()==FALSE){
      currCountries(country_name_compare(unique(sdmdata_named()$country), ccCombined()))
    }else{
      currCountries(country_code_compare(unique(sdmdata_named()$country), ccCombined()))
    }
    
    #Gets included contries from sdmdata
    icc(currCountries()$CC)
    
    print(currCountries())
  })
  
  
  #Country Selection
  cc <- reactive({
    c("AF" ,"AX" ,"AL" ,"DZ" ,"AS" ,"AD" ,"AO" ,"AI" ,"AQ" ,"AG" ,"AR" ,"AM" ,"AW" ,"AU" ,"AT" ,"AZ" ,"BS" ,"BH" ,"BD" ,"BB" ,"BY" ,"BE" ,"BZ" ,"BJ" ,"BM" ,"BT" ,"BO" ,"BQ" ,"BA" ,"BW" ,"BV" ,"BR" ,"IO" ,"BN" ,"BG" ,"BF" ,"BI" ,"CV" ,"KH" ,"CM" ,"CA" ,"KY" ,"CF" ,"TD" ,"CL" ,"CN" ,"CX" ,"CC" ,"CO" ,"KM" ,"CG" ,"CD" ,"CK" ,"CR" ,"CI" ,"HR" ,"CU" ,"CW" ,"CY" ,"CZ" ,"DK" ,"DJ" ,"DM" ,"DO" ,"EC" ,"EG" ,"SV" ,"GQ" ,"ER" ,"EE" ,"SZ" ,"ET" ,"FK" ,"FO" ,"FJ" ,"FI" ,"FR" ,"GF" ,"PF" ,"TF" ,"GA" ,"GM" ,"GE" ,"DE" ,"GH" ,"GI" ,"GR" ,"GL" ,"GD" ,"GP" ,"GU" ,"GT" ,"GG" ,"GN" ,"GW" ,"GY" ,"HT" ,"HM" ,"VA" ,"HN" ,"HK" ,"HU" ,"IS" ,"IN" ,"ID" ,"IR" ,"IQ" ,"IE" ,"IM" ,"IL" ,"IT" ,"JM" ,"JP" ,"JE" ,"JO" ,"KZ" ,"KE" ,"KI" ,"KP" ,"KR" ,"KW" ,"KG" ,"LA" ,"LV" ,"LB" ,"LS" ,"LR" ,"LY" ,"LI" ,"LT" ,"LU" ,"MO" ,"MG" ,"MW" ,"MY" ,"MV" ,"ML" ,"MT" ,"MH" ,"MQ" ,"MR" ,"MU" ,"YT" ,"MX" ,"FM" ,"MD" ,"MC" ,"MN" ,"ME" ,"MS" ,"MA" ,"MZ" ,"MM" ,"NA" ,"NR" ,"NP" ,"NL" ,"NC" ,"NZ" ,"NI" ,"NE" ,"NG" ,"NU" ,"NF" ,"MK" ,"MP" ,"NO" ,"OM" ,"PK" ,"PW" ,"PS" ,"PA" ,"PG" ,"PY" ,"PE" ,"PH" ,"PN" ,"PL" ,"PT" ,"PR" ,"QA" ,"RE" ,"RO" ,"RU" ,"RW" ,"BL" ,"SH" ,"KN" ,"LC" ,"MF" ,"PM" ,"VC" ,"WS" ,"SM" ,"ST" ,"SA" ,"SN" ,"RS" ,"SC" ,"SL" ,"SG" ,"SX" ,"SK" ,"SI" ,"SB" ,"SO" ,"ZA" ,"GS" ,"SS" ,"ES" ,"LK" ,"SD" ,"SR" ,"SJ" ,"SE" ,"CH" ,"SY" ,"TW" ,"TJ" ,"TZ" ,"TH" ,"TL" ,"TG" ,"TK" ,"TO" ,"TT" ,"TN" ,"TR" ,"TM" ,"TC" ,"TV" ,"UG" ,"UA" ,"AE" ,"GB" ,"US" ,"UM" ,"UY" ,"UZ" ,"VU" ,"VE" ,"VN" ,"VG" ,"VI" ,"WF" ,"EH" ,"YE" ,"ZM" ,"ZW")
    })
  countries <- reactive({
    c("Afghanistan" ,"Åland Islands" ,"Albania" ,"Algeria" ,"American Samoa" ,"Andorra" ,"Angola" ,"Anguilla" ,"Antarctica" ,"Antigua and Barbuda" ,"Argentina" ,"Armenia" ,"Aruba" ,"Australia" ,"Austria" ,"Azerbaijan" ,"Bahamas" ,"Bahrain" ,"Bangladesh" ,"Barbados" ,"Belarus" ,"Belgium" ,"Belize" ,"Benin" ,"Bermuda" ,"Bhutan" ,"Bolivia, Plurinational State of" ,"Bonaire, Sint Eustatius and Saba" ,"Bosnia and Herzegovina" ,"Botswana" ,"Bouvet Island" ,"Brazil" ,"British Indian Ocean Territory" ,"Brunei Darussalam" ,"Bulgaria" ,"Burkina Faso" ,"Burundi" ,"Cabo Verde" ,"Cambodia" ,"Cameroon" ,"Canada" ,"Cayman Islands" ,"Central African Republic" ,"Chad" ,"Chile" ,"China" ,"Christmas Island" ,"Cocos (Keeling) Islands" ,"Colombia" ,"Comoros" ,"Congo" ,"Congo, Democratic Republic of the" ,"Cook Islands" ,"Costa Rica" ,"Côte d'Ivoire" ,"Croatia" ,"Cuba" ,"Curaçao" ,"Cyprus" ,"Czechia" ,"Denmark" ,"Djibouti" ,"Dominica" ,"Dominican Republic" ,"Ecuador" ,"Egypt" ,"El Salvador" ,"Equatorial Guinea" ,"Eritrea" ,"Estonia" ,"Eswatini" ,"Ethiopia" ,"Falkland Islands (Malvinas)" ,"Faroe Islands" ,"Fiji" ,"Finland" ,"France" ,"French Guiana" ,"French Polynesia" ,"French Southern Territories" ,"Gabon" ,"Gambia" ,"Georgia" ,"Germany" ,"Ghana" ,"Gibraltar" ,"Greece" ,"Greenland" ,"Grenada" ,"Guadeloupe" ,"Guam" ,"Guatemala" ,"Guernsey" ,"Guinea" ,"Guinea-Bissau" ,"Guyana" ,"Haiti" ,"Heard Island and McDonald Islands" ,"Holy See" ,"Honduras" ,"Hong Kong" ,"Hungary" ,"Iceland" ,"India" ,"Indonesia" ,"Iran, Islamic Republic of" ,"Iraq" ,"Ireland" ,"Isle of Man" ,"Israel" ,"Italy" ,"Jamaica" ,"Japan" ,"Jersey" ,"Jordan" ,"Kazakhstan" ,"Kenya" ,"Kiribati" ,"Korea, Democratic People's Republic of" ,"Korea, Republic of" ,"Kuwait" ,"Kyrgyzstan" ,"Lao People's Democratic Republic" ,"Latvia" ,"Lebanon" ,"Lesotho" ,"Liberia" ,"Libya" ,"Liechtenstein" ,"Lithuania" ,"Luxembourg" ,"Macao" ,"Madagascar" ,"Malawi" ,"Malaysia" ,"Maldives" ,"Mali" ,"Malta" ,"Marshall Islands" ,"Martinique" ,"Mauritania" ,"Mauritius" ,"Mayotte" ,"Mexico" ,"Micronesia, Federated States of" ,"Moldova, Republic of" ,"Monaco" ,"Mongolia" ,"Montenegro" ,"Montserrat" ,"Morocco" ,"Mozambique" ,"Myanmar" ,"Namibia" ,"Nauru" ,"Nepal" ,"Netherlands, Kingdom of the" ,"New Caledonia" ,"New Zealand" ,"Nicaragua" ,"Niger" ,"Nigeria" ,"Niue" ,"Norfolk Island" ,"North Macedonia" ,"Northern Mariana Islands" ,"Norway" ,"Oman" ,"Pakistan" ,"Palau" ,"Palestine, State of" ,"Panama" ,"Papua New Guinea" ,"Paraguay" ,"Peru" ,"Philippines" ,"Pitcairn" ,"Poland" ,"Portugal" ,"Puerto Rico" ,"Qatar" ,"Réunion" ,"Romania" ,"Russian Federation" ,"Rwanda" ,"Saint Barthélemy" ,"Saint Helena, Ascension and Tristan da Cunha" ,"Saint Kitts and Nevis" ,"Saint Lucia" ,"Saint Martin (French part)" ,"Saint Pierre and Miquelon" ,"Saint Vincent and the Grenadines" ,"Samoa" ,"San Marino" ,"Sao Tome and Principe" ,"Saudi Arabia" ,"Senegal" ,"Serbia" ,"Seychelles" ,"Sierra Leone" ,"Singapore" ,"Sint Maarten (Dutch part)" ,"Slovakia" ,"Slovenia" ,"Solomon Islands" ,"Somalia" ,"South Africa" ,"South Georgia and the South Sandwich Islands" ,"South Sudan" ,"Spain" ,"Sri Lanka" ,"Sudan" ,"Suriname" ,"Svalbard and Jan Mayen" ,"Sweden" ,"Switzerland" ,"Syrian Arab Republic" ,"Taiwan, Province of China" ,"Tajikistan" ,"Tanzania, United Republic of" ,"Thailand" ,"Timor-Leste" ,"Togo" ,"Tokelau" ,"Tonga" ,"Trinidad and Tobago" ,"Tunisia" ,"Türkiye" ,"Turkmenistan" ,"Turks and Caicos Islands" ,"Tuvalu" ,"Uganda" ,"Ukraine" ,"United Arab Emirates" ,"United Kingdom of Great Britain and Northern Ireland" ,"United States of America" ,"United States Minor Outlying Islands" ,"Uruguay" ,"Uzbekistan" ,"Vanuatu" ,"Venezuela, Bolivarian Republic of" ,"Viet Nam" ,"Virgin Islands (British)" ,"Virgin Islands (U.S.)" ,"Wallis and Futuna" ,"Western Sahara" ,"Yemen" ,"Zambia" ,"Zimbabwe")
    })
  ccCombined <- reactive({
    combine <- data.frame(cbind(cc(),countries()))
    names <- c("CC", "Country")
    colnames(combine) <- names
    return(combine)
  })
  
  #Included Country List
  icc <- reactiveVal()
  #Exluded Country List
  ecc <- reactiveVal()
  
  listofCountries <- reactive({
    a <- input$country
    b <- unique(strsplit(a, " "))
    c <- c()
    for(x in b){
      c <- x
    }
    
    for (i in c){
      validate(
        need(i %in% cc(), message =  paste(i,"is not a valid Country code. Please type valid country code"), input$countries)
      )
    }
    return(c)
  })
  
  #Will get countries that are included in the data
  #Check where sdmdata_named is
  currCountries <- reactiveVal()
  
  #Will get countries that the user type in the text box
  typedCountries <-reactive({
    return(country_code_compare(listofCountries(), ccCombined()))
  })
  
  
  #Should included/exclude countries in sdmdata when update button is pressed
  #updateIE
  observeEvent(input$update,{
    req(typedCountries())
    print(typedCountries())
    data <- typedCountries()$CC
    print("UPDATE")
    if(input$ie_select == "included"){
      icc(data)
      print(icc())
    }else if(input$ie_select == "exclude"){
      ecc(data)
      print(ecc())
    }
    print("COMPLETE")
  })
  updateCountries_i <- reactive({
    data <- sdmdata_named()
    print("ICC")
    included <- subset(ccCombined(), ccCombined()$CC %in% icc())
    data <- subset(data, data$country %in% included$Country)
    #print(paste("I cont,",data))
    return(data)
  })
  updateCountries_e <- reactive({
    data <- sdmdata_named()
    print("ECC")
    #print(ecc())
    excluded <- subset(ccCombined(), ccCombined()$CC %in% ecc())
    #print(data$country %in% excluded$country)
    data <- subset(data, !(data$country %in% excluded$Country))
    #print(paste("E cont,",data))
    return(data)
  })
  updateCountries <- reactive({
    print("Here update count")
    final <- subset(updateCountries_e(), country %in% updateCountries_i()$country)
    #print(paste("This:", final))
    return(final)
  })
  
  #Reset
  resetCountries <- observeEvent(input$reset, {
    icc(currCountries()$CC)
    ecc(c())
  })
  
  
  
  #Duplication Removal
  strat_trigger <- reactive({
    val1 <- sdmdata()
    val2 <- input$strat
    
    return(paste0(val1, "With", val2))
  })
  
  #Stratification
  dups <- reactiveVal()
  sdmdata_dup <- reactiveVal()
  lon_s <- reactiveVal()
  lat_s <- reactiveVal()
  sdmdata_s <- reactiveVal()
  dups_s <- reactiveVal()
  sdmdata_strat <- reactiveVal()
  
  observeEvent(strat_trigger(),{
    
    print("Here, dup removal")
    data_named <- sdmdata_named()
    final_dups <- duplicated(data_named[,c('lon', 'lat')])
    dups(final_dups)
    
    print("Here, sdmdup")
    sdmdata_dup(sdmdata_lonlat()[!dups(),])
    
    print("Here, lons")
    long <- as.numeric(sdmdata_dup()$lon)
    long <- round(long, digits=input$strat)
    lon_s(long)
    
    print("Here, lats")
    lati <- as.numeric(sdmdata_dup()$lat)
    lati <- round(lati, digits=input$strat)
    lat_s(lati)
    
    print("Here, sdmdata_S")
    data <- cbind(lon_s(),lat_s())
    names <- c("lon", "lat")
    colnames(data) <- names
    sdmdata_s(data)
    
    print("Here, dup_s")
    #print(sdmdata_s())
    data_s <- sdmdata_s()
    dups_s(duplicated(data_s[ ,c('lon', 'lat')]))
    
    print("Here sdmdata_strat")
    dup <-dups_s()
    data_dup <-sdmdata_dup()
    sdmdata_strat(data_dup[!dup,])
    
  })
  
  #Combination
  sdmdata_combined <- reactive({
    print("Here combined")
    if(input$enable == TRUE){
      print("Here combined_strat")
      strat <- sdmdata_strat()
      print(strat)
    }else{
      print("Here combined_named")
      strat <- sdmdata_named()
      print(strat)
    }
    print("Here combined2")
    final <- subset(strat, country %in% updateCountries()$country)
    print(final)
    return(final)
  })
  
  #Download
  output$download <- downloadHandler(
    filename = function(){
      species <- species()
      genus <- genus()
      DOI <- input$DOI
      #if(input$forQ == TRUE){
        #ender <- "_forQGIS.csv"
      #}else{
        #ender <- "_clean.csv"
      #}
      return(paste0(genus,"_",species,"_clean.csv"))
    },
    content = function(file){
      data <- sdmdata_combined()
      write.csv(data, file, row.names = FALSE)
    }
  )
  
  
  #Outputs
  
  #Country Feedback
  output$current_countries <- renderText({
    #Get countries from data
    paste0(currCountries()$CC, "-", currCountries()$Country, " //")
  })
  output$typed_countries <- renderText({
    #Debug: print(typedCountries()$Country)
    paste0(typedCountries()$Country)
  })
  
  #Duplication Feedback
  output$total_dups <- renderText({
    paste("Duplicated points removed without stratification: ", sum(dups()))
  })
  output$dim_sdmdata <- renderText({
    paste("Size: ", dim(sdmdata_dup()))
  })
  
  #Stratification Feedback
  output$strat_results <-  renderText({
    paste("If you remove duplicates at", input$strat, "decimals you will have", 
           nrow(sdmdata_dup())-sum(dups_s())+1, "records left.")
  })
  
  #Tables
  output$collect_table <- renderTable({
    print("Here, collecttable")
    table(collection_date_df())
    })
  output$sdmdata_table <- DT::renderDT({
    #print(sdmdata())
    selection <- sdmdata_combined()
    DT::datatable(selection)
  })
  
  #Map
  output$world_map <- renderPlot({
    #sdmdata_strat(), updateCountries(), sdmdata_combined()
    selection <- sdmdata_combined()
    lon<-as.numeric(selection$lon)
    lat<-as.numeric(selection$lat)
    lonlat<-cbind(lon,lat)
    data <- subset(selection, select = -lat )
    data<- subset(data, select = -lon)
    crdref<-CRS('+proj=longlat +datum=WGS84')
    sdmdataSPDF<-SpatialPointsDataFrame(lonlat, data, proj4string = crdref)
    #And then extract the extent
    e<-ext(sdmdataSPDF)
    xmin<-e[1]
    xmax<-e[2]
    ymin<-e[3]
    ymax<-e[4]
    # and then plot a map and add the points from sdmdata
    world<-world(resolution=5, level=0, path=getwd(), version="latest")
    plot(world, xlim=c(xmin,xmax), ylim=c(ymin,ymax), axes=TRUE, col="light yellow")
    points(selection$lon, selection$lat, col='red', cex=0.75)
    #print(sdmdata_strata())
  })

  
  
}

#FUNCTIONS

#Country compare
#Takes a data set and gets the countries that match the compare variable
country_code_compare <- function(data, compare){
  final <- compare[compare$CC %in% c(data),]
  return(final)
}
country_name_compare <- function(data, compare){
  final <- compare[compare$Country %in% c(data),]
  return(final)
}

#Aids in getting name from standardized file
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