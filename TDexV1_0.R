library(shiny)
library(stringr)
library(tidyr)
library(plotly)
library(DT)
#CalibrationGraphs <- readRDS("LinearandQuadraticGraphs.rds")
js <- "
function(settings) {
  var table = this.api();
  table.rows().nodes().to$().css('height', '5px');
}
"


logSolve <- function (y, m, b) {
  suppressWarnings({
    Solved2<-10^(((log10(y))-b)/m)
  })
  return(Solved2)
}

logSolve10 <- function (y, m, b) {
  suppressWarnings({
    Solved2<-10^((((y))-b)/m)
  })
  return(Solved2)
}

QuadSolve <- function (a, b, c) {
  Solved2 <- 5
  suppressWarnings({
    if (length(c) > 1) {
      for (loop in 1:length(c)) {
        if (a > 0) {
          Solved <- (max(c((-b + sqrt(b ^ 2 - (4 * a * c[loop]))) / (2 * a), (-b - sqrt(b ^
                                                                                          2 - (4 * a * c[loop]))) / (2 * a)
          )))
        } else{
          Solved <- min(c((-b + sqrt(
            b ^ 2 - (4 * a * c[loop])
          )) / (2 * a), (-b - sqrt(
            b ^ 2 - (4 * a * c[loop])
          )) / (2 * a)))
        }
        if (is.nan(Solved)) {
          Solved <- NA
        }
        Solved2 <- c(Solved2, Solved)
      }
    } else{
      if (a > 0) {
        Solved2[2] <- (max(c((-b + sqrt(b ^ 2 - (4 * a * c))) / (2 * a), (-b - sqrt(b ^
                                                                                      2 - (4 * a * c))) / (2 * a)
        )))
      } else{
        Solved2[2] <- min(c((-b + sqrt(b ^ 2 - (
          4 * a * c
        ))) / (2 * a), (-b - sqrt(b ^ 2 - (
          4 * a * c
        ))) / (2 * a)))
      }
      if (is.nan(Solved2[2])) {
        Solved2[2] <- NA
      }
    }
    Solved2 <- Solved2[-1]
  })
  return(Solved2)
}

LogPRE <- function (IS, Target, x, w=0) {
  dummy <- (Target/ IS)
  w2 <- x ^ w
  x10<-log10(x)
  reg <- lm(dummy ~ x10,weights = w2)
  
  PRE<-((logSolve(dummy,reg$coefficients[2],reg$coefficients[1])- x) / x)
  MAPRE <-c(summary(reg)$r.squared, mean(abs(PRE)))
  return(MAPRE)
}

LinPRE <- function (a, b, x, w = 0) {
  suppressWarnings({
    dummy <- b / a
    w2 <- x ^ w
    reg <- lm(dummy ~ x, weights = w2)
    
    PRE <- ((((dummy - reg$coefficients[1]) / reg$coefficients[2]
    ) - x) / x)
    MAPRE <- mean(abs(PRE))
  })
  return(MAPRE)
}

QuadPRE <- function (a, b, x, w = 0) {
  suppressWarnings({
    
    
    dummy <- b / a
    w2 <- x ^ w
    x2<-x^2
    reg <- lm(dummy ~ x+x2, weights = w2)
    
    PRE  <- (QuadSolve(reg$coefficients[3], reg$coefficients[2], (dummy - reg$coefficients[1])) - x) / x
    MAPRE <-c(summary(reg)$r.squared, mean(abs(PRE)),summary(reg)$coefficients[3,4])
  })
  return(MAPRE)
}

AAQ <- function (IS5,Target5,x) {
  #IS5<-IS[,1]
  #Target5<-Target[,1]
  AAQ<-c()
  usedvec<-!is.na(x)&!is.na(IS5)&!is.na(Target5)
  
  dummy <- (log10(Target5[usedvec]/ IS5[usedvec]))
  conchat<-x[usedvec]
  nois<-log10(Target5[usedvec])
  #Barea2<-log10(Target[Batch==Batchnum[loop]])
  x10<-log10(conchat)
  regguess<-lm(dummy~x10 )
  regnone<-lm(nois~x10)
  PRE<-logSolve10(dummy,regguess$coefficients[2],regguess$coefficients[1])
  PRENOIS<-logSolve10(nois,regnone$coefficients[2],regnone$coefficients[1])
  AAQ<-(10^(abs(log10(PRENOIS/conchat))))/(10^(abs(log10(PRE/conchat))))
  Target5[!usedvec]<-NA
  Target5[usedvec]<-AAQ
  
  return(Target5)
}


ui<-fluidPage(
  title = "Shiny Application",
  theme = bslib::bs_theme(4),
  tabsetPanel(
    type = "tabs",
    tabPanel(
    
      title = "RT",
      value = "RT",
      
      inputPanel(
      fileInput(
        inputId = "RTFile",
        label = "Retention Time File",
        accept = c(".csv")
      ),
      selectInput(
        inputId = "FComp",
        label = "First Compound",
        choices = NULL
      )
      
      ),
      
      plotlyOutput(
        outputId = "RTPlot",
        height = "100%"
      
      )
    ),
    tabPanel(
      title = "AAQ",
      value = "AAQ",
      inputPanel(
        fileInput(
          inputId = "PAreas",
          label = "Peak Area File",
          accept = c(".csv")
        ),
        actionButton("prev_btn2", "Previous"),
        actionButton("next_btn2", "Next"),
        textInput(
          inputId = "Cal",
          label = "Calibration String Key",
          value = "Cal"
        ),
        selectInput(
          inputId = "Targname",
          label = "Target Compound",
          choices = NULL
        ),
        selectInput(
          inputId = "Conc",
          label = "Concentration",
          choices = NULL
        ),
        selectInput(
          inputId = "Sample",
          label = "Sample Name",
          choices = NULL
        ),
        selectInput(
          inputId = "FirstT",
          label = "First Target",
          choices = NULL
        ),
        selectInput(
          inputId = "FirstIS",
          label = "First IS",
          choices = NULL
        )
        
      ),
      plotlyOutput(
        outputId = "AAQRatioPlot"
      )
    ),
    tabPanel(
      title = "Plot",
      value = "Plot",
      inputPanel(
        selectInput(
          inputId = "ISeval",
          label = "IS evaluated",
          choices = NULL
        ),
        actionButton("prev_btn3", "Previous"),
        actionButton("next_btn3", "Next"),
        selectInput(
          inputId = "FitMethod",
          label = "Method",
          choices = c("Log-Log","Linear","Quadratic")
        ),
        textInput(
          inputId = "SpikeS",
          label = "Matrix Spike String key",
          value = "SPIKE"
        ),
        textInput(
          inputId = "nSpikeS",
          label = "non Spiked String key",
          value = "NON"
        ),
        textInput(
          inputId = "CCC",
          label = "CCC String key",
          value = "CCC"
        )
      ),
      fluidRow(
        column(
          width = 4,
          plotlyOutput(
            outputId = "CalPlot"
          ),
          plotlyOutput(
            outputId = "NoIS"
          )
        ),
        column(
          width = 4,
          
          
          plotlyOutput(
            outputId = "PRE"
          ),
         div(
            dataTableOutput("StatTable"), 
              style = "font-size: 70%;")
        ),
        column(
          width = 4,
          plotlyOutput(
            outputId = "Recovery"
          ),
          plotlyOutput(
            outputId = "CCCPlot"
          )
        )
      )
      
    ),
  )
)

server <- function(input, output, session) {
  # Reactive expression to read the uploaded file for the retention time document
  data <- reactive({
    req(input$RTFile)  # Ensure a file is uploaded
    read.csv(input$RTFile$datapath)
  })
  
  #reactive list of IS in the order 
  ISChoice<-reactive({
    req(AAQdata(),input$FirstT,input$FirstIS,input$Targname,input$Cal,input$Sample,input$Conc)
    
    #pull in IS columns
    IS<-AAQdata()[,(which(names(AAQdata())==input$FirstIS):length(AAQdata()[1,]))]
    
    #Things get weird if IS choices aren't numbers due to the defaults being selected
    vec<-sum(sapply(IS,is.numeric))
    #Pulls out the Concentrations of the Calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    #if statement to set the tab 3 is selection into AAQ order. Is only done for Log Log
    if(vec==length(names(IS))&sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      #Pulls out the Concentrations of the Calibration curve
      CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
      #finds all AAQ ratio values
      AAQValues <- sapply(IS[CalVec,], 
                          AAQ, 
                          Target5 = AAQdata()[CalVec,input$Targname], 
                          x = AAQdata()[CalVec,input$Conc])
      
      
      #Finds medians and orders selections.
      AAQ <- AAQValues %>%
        as.data.frame()%>%
        sapply(FUN = mean, na.rm=TRUE)
      
      choices <- names(IS[order(AAQ,decreasing = TRUE)])
    }else{
      #in case of non numeric input
      choices <- names(AAQdata()[,(which(names(AAQdata())==input$FirstIS):length(AAQdata()[1,]))])
    }
    choices
  })
  # Update select Input choices based on uploaded data. this is to choose the first location of 
  # the first chemical species column
  observe({
    req(data())
    updateSelectInput(session, "FComp", choices = names(data()))
    
  })
  
  #Retention time plot
  output$RTPlot<-renderPlotly({
    req(input$FComp)
    l<-data()[]%>%
      #pivots to long for the rt plot. it is selecting every column that appears
      #after the selection in FComp
    pivot_longer(names(data())[which(names(data())==input$FComp):length(names(data()))], 
                 names_to = "Chemical", values_to = "Retention Time")%>%
    #boxplot with an adjusted x axis label. It makes the axis easier to read when chemical names get long
     ggplot( aes(x=Chemical, y=`Retention Time`
    )) +    theme(
      axis.text.y = element_text(angle = 0, hjust = 1),
      axis.text.x = element_text(angle = -45, hjust = .1)
    ) +
      geom_boxplot()
      ggplotly(l)
  })
  
  #upload for the aaq data.
  AAQdata <- reactive({
    req(input$PAreas)  # Ensure a file is uploaded
    read.csv(input$PAreas$datapath)
  })
  # Update selectInput choices based on uploaded data 2nd tab AAQ
  observe({
    req(AAQdata())
    
    updateSelectInput(session, "FirstT", choices = names(AAQdata()))
    updateSelectInput(session, "FirstIS", choices = names(AAQdata()))
    updateSelectInput(session, "Sample", choices = names(AAQdata()))
    updateSelectInput(session, "Conc", choices = names(AAQdata()))
  })
  #update the selection of targets to exclude the IS
  observe({
    req(AAQdata(),input$FirstT,input$FirstIS)
    updateSelectInput(session, "Targname", choices = names(AAQdata())[which(names(AAQdata())==input$FirstT):(which(names(AAQdata())==input$FirstIS)-1)])
  })
  
  #Next Target button
  observeEvent(input$next_btn2, {
    current <- input$Targname
    choices <- names(AAQdata())[which(names(AAQdata())==input$FirstT):(which(names(AAQdata())==input$FirstIS)-1)]
    next_index <- match(current, choices) + 1
    if (next_index <= length(choices)) {
      updateSelectInput(session, "Targname", selected = choices[next_index])
    }
  })
  
  #prev target button
  observeEvent(input$prev_btn2, {
    current <- input$Targname
    choices <- names(AAQdata())[which(names(AAQdata())==input$FirstT):(which(names(AAQdata())==input$FirstIS)-1)]
    next_index <- match(current, choices) - 1
    if (next_index >= 1) {
      updateSelectInput(session, "Targname", selected = choices[next_index])
    }
  })
  
  #AAQ plot
  output$AAQRatioPlot<-renderPlotly({
    req(input$Cal,input$Targname,input$FirstT,input$FirstIS,input$Conc,input$Sample)
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    #Uses the first IS to pick out all IS assuming the order has them split with all
    #IS happening 2nd until the final column which is an IS
    IS<-AAQdata()[,(which(names(AAQdata())==input$FirstIS):length(AAQdata()[1,]))]
    
    #Pulls out the Concentrations of the Calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    #finds all AAQ ratio values
    AAQValues <- sapply(IS[CalVec,], 
                  AAQ, 
                  Target5 = AAQdata()[CalVec,input$Targname], 
                  x = AAQdata()[CalVec,input$Conc])
      #appends a column to allow a pivot
      AAQRatio <- cbind(AAQdata()[CalVec,1],AAQValues) %>%
        as.data.frame()%>%
        pivot_longer(-1, names_to = "IS", values_to = "AAQ")
      #adds a dummy column that will be completely replaced
      AAQRatio$pval<-1
      
      #Runs and replaces the dummy value based on the IS with
      #the one tailed wilcox test
      for(loop in unique(AAQRatio$IS)){
      AAQRatio$pval[AAQRatio$IS==loop]<-wilcox.test(AAQRatio$AAQ[AAQRatio$IS==loop], mu=1,alternative="greater")$p.value
      }
      
      #Replaces the p-values with a categorical representation for
      #the color fill in the boxplot
      AAQRatio$pval<-ifelse(as.numeric(AAQRatio$pval)>.05,'>0.05',
                     ifelse(as.numeric(AAQRatio$pval)>.01,'0.05-.01','<.01'))
      
      #boxplot of the AAQ ratios
      AAQboxplot<-AAQRatio %>%
        ggplot( aes(x=IS, y=AAQ,fill=pval
        )) +  
        #line for 1. the bare minimum that needs to be cleared for a
        # IS to be selected. if all values are beneath this line
        # this will mean that it is worse than selectin no IS
        geom_hline(yintercept = 1.00,
                         linetype = 'dashed',
                         color = 'black') +
        #angling adjusting axis text
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -45, hjust = .1)
        ) +
        #adjust the colors for clarifying recommendations
        scale_fill_manual(values = c(">0.05" = "red", "0.05-.01" = "blue", "<.01" = "green")) +
        
        ylab('AAQ Ratio')+
        xlab('Internal Standard')+
        geom_boxplot()
      ggplotly(AAQboxplot)
    }
  })
  
  #Tab3 IS selection dropdown
  observe({
    req(ISChoice(),AAQdata(),input$FirstT,input$FirstIS,input$Targname,input$Cal,input$Sample,input$Conc)
    

    updateSelectInput(session, "ISeval", choices = ISChoice())

    
  })
  
  #
  observeEvent(input$next_btn3, {
    current <- input$ISeval
    choices<-ISChoice()
    next_index <- match(current, choices) + 1
    if (next_index <= length(choices)) {
      updateSelectInput(session, "ISeval", selected = choices[next_index])
    }
  })
  
  observeEvent(input$prev_btn3, {
    current <-  input$ISeval
    choices <-  ISChoice()
      
    next_index <- match(current, choices) - 1
    if (next_index >=1) {
      updateSelectInput(session, "ISeval", selected = choices[next_index])
    }
  })
  
  
  #Render the plot of the calibration curve with the IS selected
  output$CalPlot<-renderPlotly({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval)
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    #this picks out the calibration curve from tab2's selection
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    #finds the ratio of Target/IS
    dummy <- AAQdata()[CalVec,input$Targname]/AAQdata()[CalVec,input$ISeval]
    
    #supplies the concentration
    x<-AAQdata()[CalVec,input$Conc]
    
    
    #Create accurate name for the y axis in the regression plots
    YLabel <- paste(paste(input$Targname, '/'), input$ISeval)
    
    #create linear models of the weightings of interest, and supply the predicted ys to the lines
    #data frame to create the linear regression plots
    #no weight
    if(input$FitMethod=="Linear"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x))
      Lines[1:length(x), 3] <- "1"
      #StatTable[1, 1] <- summary(w0)$r.squared
      
      
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      #StatTable[1, 2] <- summary(w1)$r.squared
      
      
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <-"x^-2"
      #StatTable[1, 3] <- summary(w2)$r.squared
      
      #create scatter plot points of the cal curve points
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      
      #Create accurate name for the y axis in the regression plots
      YLabel <- paste(paste(input$Targname, '/'), input$ISeval)
      
      
      a5 <- Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        
        geom_line(aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +
       
        labs(y = YLabel)
      
      
    } else if(input$FitMethod=="Quadratic"){
      
      
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      
      #create the unweighted quadratic fit
      #creates the x squared term used for the fit
      X2 <- x ^ 2
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(1:length(x)), 2] <- predict(Q0, as.data.frame(cbind(x, X2)))
      Lines[(1:length(x)), 3] <- "1"
      
      #1/x weighting
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(Q1, as.data.frame(cbind(x, X2)))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      
      #1/x2 weighting
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(Q2, as.data.frame(cbind(x, X2)))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "x^-2"
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      a5<-Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        geom_smooth(method = "lm",
                    formula = y ~ x + I(x ^ 2),
                    aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +
        labs(y = YLabel)
      
      
      #LogLog fit
    } else {
      x10<-log10(x)
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x10
      
      
      #create linear models of the weightings of interest, and supply the predicted ys to the lines
      #data frame to create the linear regression plots
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      w0 <- lm(dummy10 ~ x10)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x10))
      Lines[1:length(x), 3] <- "1"
      
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x10))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x10))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "x^-2"
      
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x10, dummy10))
      colnames(PointDframe) <- c("X", "Y")
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      

      #full regression plot
      a5 <- Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        geom_line(aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +
        labs(y = YLabel)
    }
    ggplotly(a5)
    }
  })
  
  #duplicate of above except IS correction wasn't used
  output$NoIS<-renderPlotly({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval,input$FitMethod)
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    dummy <- AAQdata()[CalVec,input$Targname]
    
    x<-AAQdata()[CalVec,input$Conc]
    
    
    #Create accurate name for the y axis in the regression plots
    YLabel <- paste(input$Targname, ' NoIS')
    
    #create linear models of the weightings of interest, and supply the predicted ys to the lines
    #data frame to create the linear regression plots
    #no weight
    if(input$FitMethod=="Linear"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x))
      Lines[1:length(x), 3] <- "1"
      #StatTable[1, 1] <- summary(w0)$r.squared
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      #StatTable[1, 2] <- summary(w1)$r.squared
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <-"x^-2"
      #StatTable[1, 3] <- summary(w2)$r.squared
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      

      
      a5 <- Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        
        geom_line(aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +
        
        labs(y = YLabel)
    } else if(input$FitMethod=="Quadratic"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      
      X2 <- x ^ 2
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(1:length(x)), 2] <- predict(Q0, as.data.frame(cbind(x, X2)))
      Lines[(1:length(x)), 3] <- "1"
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(Q1, as.data.frame(cbind(x, X2)))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(Q2, as.data.frame(cbind(x, X2)))
      
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "x^-2"
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      a5<-Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        geom_smooth(method = "lm",
                    formula = y ~ x + I(x ^ 2),
                    aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +

        labs(y = YLabel)
      
    } else {
      x10<-log10(x)
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x10
      
      
      #create linear models of the weightings of interest, and supply the predicted ys to the lines
      #data frame to create the linear regression plots
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x10))
      Lines[1:length(x), 3] <- "1"
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x10))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x10))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "x^-2"
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x10, dummy10))
      colnames(PointDframe) <- c("X", "Y")
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      
      
      
      
      
      #bug checking can ignore
      #print(loop)
      
      #full regression plot
      a5 <- Lines  %>%
        ggplot(aes(x = Concentration, y = Y)) +
        
        geom_line(aes(colour = Weighting)) +
        geom_point(data = PointDframe, aes(x = X, y = Y)) +
        
        labs(y = YLabel)
    }
    ggplotly(a5)
}
  })
  
  
  output$PRE<-renderPlotly({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval,input$FitMethod)
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    #Target2 IS3 ratio for this loop
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    dummy <- AAQdata()[CalVec,input$Targname]/AAQdata()[CalVec,input$ISeval]
    
    x<-AAQdata()[CalVec,input$Conc]
    
    
    #Create accurate name for the y axis in the regression plots
    YLabel <- paste(paste(input$Targname, '/'), input$ISeval)
    
    #create linear models of the weightings of interest, and supply the predicted ys to the lines
    #data frame to create the linear regression plots
    #no weight
    if(input$FitMethod=="Linear"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x))
      Lines[1:length(x), 3] <- "1"
      #StatTable[1, 1] <- summary(w0)$r.squared
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      #StatTable[1, 2] <- summary(w1)$r.squared
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <-"x^-2"
      #StatTable[1, 3] <- summary(w2)$r.squared
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      
      #Create accurate name for the y axis in the regression plots
      YLabel <- paste(paste(input$Targname, '/'), input$ISeval)
      
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      
      #calculate the percent residual recovery based on the fitted regressions
      PRE0 <- ((((dummy - w0$coefficients[1]) / w0$coefficients[2]
      ) - x) / x)
      PRE1 <- ((((dummy - w1$coefficients[1]) / w1$coefficients[2]
      ) - x) / x)
      PRE2 <- ((((dummy - w2$coefficients[1]) / w2$coefficients[2]
      ) - x) / x)
      Bardata2[, 2] <- c(PRE0, PRE1, PRE2)
      
      #convert concentration numbers to a factor so the graphs would look better
      Bardata2[, 1] <- as.factor(x)
      
      #weighing labels
      Bardata2[, 3] <- '1'
      Bardata2[((length(x) + 1):(2 * length(x))), 3] <- 'x^-1'
      Bardata2[(((2 * length(x)) + 1):(3 * length(x))), 3] <- 'x^-2'
      
      colnames(Bardata2) <- c('Concentration', 'Residual Error', 'Weighting')
      
      a5 <- Bardata2 %>%
        ggplot(aes(x = Concentration, y = `Residual Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.50,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .50,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-1, 1)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
    } else if(input$FitMethod=="Quadratic"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x
      
      X2 <- x ^ 2
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(1:length(x)), 2] <- predict(Q0, as.data.frame(cbind(x, X2)))
      Lines[(1:length(x)), 3] <- "1"
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(Q1, as.data.frame(cbind(x, X2)))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(Q2, as.data.frame(cbind(x, X2)))
      
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "1/x^2"
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      PointDframe <- as.data.frame(cbind(x, dummy))
      colnames(PointDframe) <- c("X", "Y")
      
      
      a <- Q0$coefficients[3]
      b <- Q0$coefficients[2]
      c <- Q0$coefficients[1] - dummy
      
      
      PRE0 <- (QuadSolve(a, b, c) - x) / x
      a <- Q1$coefficients[3]
      b <- Q1$coefficients[2]
      c <- Q1$coefficients[1] - dummy
      
      PRE1 <- (QuadSolve(a, b, c) - x) / x
      
      
      a <- Q2$coefficients[3]
      b <- Q2$coefficients[2]
      c <- Q2$coefficients[1] - dummy
      
      
      PRE2 <- (QuadSolve(a, b, c) - x) / x
      
      Bardata2[, 2] <- c(PRE0, PRE1, PRE2)
      
      #convert concentration numbers to a factor so the Graphs2 would look better
      Bardata2[, 1] <- as.factor(x)
      
      #weighing labels
      Bardata2[, 3] <- '1'
      Bardata2[((length(x) + 1):(2 * length(x))), 3] <- 'x^-1'
      Bardata2[(((2 * length(x)) + 1):(3 * length(x))), 3] <- 'x^-2'
      
      colnames(Bardata2) <- c('Concentration', 'Residual Error', 'Weighting')
      
      
      a5<-Bardata2 %>%
        ggplot(aes(x = Concentration, y = `Residual Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.50,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .50,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-1, 1)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
      
    } else {
      x10<-log10(x)
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x10
      
      
      #create linear models of the weightings of interest, and supply the predicted ys to the lines
      #data frame to create the linear regression plots
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x10))
      Lines[1:length(x), 3] <- "1"
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x10))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x10))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "1/x^2"
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x10, dummy10))
      colnames(PointDframe) <- c("X", "Y")
      
      
      #rename columns to more accurate descriptions
      colnames(Lines) <- c("Concentration", "Y", "Weighting")
      
      #calculate the percent residual recovery based on the fitted regressions
      PRE0 <- ((logSolve(dummy,w0$coefficients[2],w0$coefficients[1]) - x) / x)
      PRE1 <- ((logSolve(dummy,w1$coefficients[2],w1$coefficients[1]) - x) / x)
      PRE2 <- ((logSolve(dummy,w2$coefficients[2],w2$coefficients[1]) - x) / x)
      Bardata2[, 2] <- c(PRE0, PRE1, PRE2)
      
      #convert concentration numbers to a factor so the graphs would look better
      Bardata2[, 1] <- as.factor(x)
      
      #weighing labels
      Bardata2[, 3] <- '1'
      Bardata2[((length(x) + 1):(2 * length(x))), 3] <- 'x^-1'
      Bardata2[(((2 * length(x)) + 1):(3 * length(x))), 3] <- 'x^-2'
      
      colnames(Bardata2) <- c('Concentration', 'Residual Error', 'Weighting')
      
      
      
      #bug checking can ignore
      #print(loop)
      
      #full regression plot
      a5 <- Bardata2 %>%
        ggplot(aes(x = Concentration, y = `Residual Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.50,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .50,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-1, 1)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
    }
    ggplotly(a5)
    }
  })
  
  output$Recovery<-renderPlotly({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval,
        input$FitMethod, input$SpikeS,input$nSpikeS)
    
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    #Target2 IS3 ratio for this loop
    #Target2 IS3 ratio for this loop
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    dummy <- AAQdata()[CalVec,input$Targname]/AAQdata()[CalVec,input$ISeval]
    
    x<-AAQdata()[CalVec,input$Conc]
    
    
    #Create accurate name for the y axis in the regression plots
    YLabel <- paste(paste(input$Targname, '/'), input$ISeval)
    
    #create linear models of the weightings of interest, and supply the predicted ys to the lines
    #data frame to create the linear regression plots
    #no weight
    if(input$FitMethod=="Linear"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      
      #concentrations as the first column
      Lines[, 1] <- x
      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x))
      Lines[1:length(x), 3] <- "1"
      #StatTable[1, 1] <- summary(w0)$r.squared
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "x^-1"
      #StatTable[1, 2] <- summary(w1)$r.squared
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <-"x^-2"
      #StatTable[1, 3] <- summary(w2)$r.squared
      #scatter plot points
      multi<-sum(str_detect(AAQdata()[[input$Sample]],input$SpikeS))
      BarData <- as.data.frame(matrix(-10000, nrow = multi * 3, ncol = 3))
      
      #go through recovery calculation for each of the lfsm sample
      for (lfsmsample in 1:multi) {
      
        
        
        
        
        # LFSMAmount[(make.names(LFSMAmount$Compound)==make.names(rownamefinal[loop2])),'X400']
        
        #Grabs the lfsm data
        LFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                              input$Targname][lfsmsample]
        
        #grabs the sample data. this is done based on matching the strings with lfsm. This assumes the lfsm would always be the
        #higher amount
        SampleArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$Targname][lfsmsample]
        
        #the internal standard area
        ISLFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                input$ISeval][lfsmsample]
        
        ISSampleArea<-AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$ISeval][lfsmsample]
        
        
        #Find relevant concentations for the different regression weighting
        LFSMConcw0 <- ((LFSMArea / ISLFSMArea) - w0$coefficients[1]) / w0$coefficients[2]
        SampleConcw0 <- ((SampleArea / ISSampleArea) - w0$coefficients[1]) / w0$coefficients[2]
        LFSMConcw1 <- ((LFSMArea / ISLFSMArea) - w1$coefficients[1]) / w1$coefficients[2]
        SampleConcw1 <- ((SampleArea / ISSampleArea) - w1$coefficients[1]) / w1$coefficients[2]
        LFSMConcw2 <- ((LFSMArea / ISLFSMArea) - w2$coefficients[1]) / w2$coefficients[2]
        SampleConcw2 <- ((SampleArea / ISSampleArea) - w2$coefficients[1]) / w2$coefficients[2]
        
        #percent recovery calculations
        if(is.na(SampleArea)){
          l0 <-( (LFSMConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          
          
        }else{
          l0 <-( (LFSMConcw0 - SampleConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1 - SampleConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2 - SampleConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
        }
        
        #fill in the Bar graph data for the recovery plot
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 1] <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                                                           input$Sample][lfsmsample]
        if(length(l0)>0){
          BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 2] <- (c(l0, l1, l2) *
                                                                      1) - 1
        }
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 3] <- c('1', 'x^-1', 'x^-2')
        
        
      }
      #rename columns
      names(BarData) <- c('Sample', 'Recovery Error', 'Weighting')
      a5 <- BarData %>%
        ggplot(aes(x = Sample, y = `Recovery Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.30,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .30,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-.5, 2)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
    } else if(input$FitMethod=="Quadratic"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x
      
      X2 <- x ^ 2
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(1:length(x)), 2] <- predict(Q0, as.data.frame(cbind(x, X2)))
      Lines[(1:length(x)), 3] <- "1"
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(Q1, as.data.frame(cbind(x, X2)))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      
      multi<-sum(str_detect(AAQdata()[[input$Sample]],input$SpikeS))
      BarData <- as.data.frame(matrix(-10000, nrow = multi * 3, ncol = 3))
      
      #go through recovery calculation for each of the lfsm sample
      for (lfsmsample in 1:multi) {
        
        
        
        
        
        # LFSMAmount[(make.names(LFSMAmount$Compound)==make.names(rownamefinal[loop2])),'X400']
        
        #Grabs the lfsm data
        LFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                              input$Targname][lfsmsample]
        
        #grabs the sample data. this is done based on matching the strings with lfsm. This assumes the lfsm would always be the
        #higher amount
        SampleArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$Targname][lfsmsample]
        
        #the internal standard area
        ISLFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                input$ISeval][lfsmsample]
        
        ISSampleArea<-AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$ISeval][lfsmsample]
        
        
        #the internal standard area
        
        a <- Q0$coefficients[3]
        b <- Q0$coefficients[2]
        c <- Q0$coefficients[1] - (LFSMArea / ISLFSMArea)
        
        
        
        LFSMConcw0 <- QuadSolve(a, b, c)
        
        c <- Q0$coefficients[1] - (SampleArea / ISSampleArea)
        SampleConcw0 <- QuadSolve(a, b, c)
        #Find relevant concentations for the different regression weighting
        
        a <- Q1$coefficients[3]
        b <- Q1$coefficients[2]
        c <- Q1$coefficients[1] - (LFSMArea / ISLFSMArea)
        
        
        LFSMConcw1 <- QuadSolve(a, b, c)
        
        c <- Q0$coefficients[1] - (SampleArea / ISSampleArea)
        SampleConcw1 <- QuadSolve(a, b, c)
        
        a <- Q2$coefficients[3]
        b <- Q2$coefficients[2]
        c <- Q2$coefficients[1] - (LFSMArea / ISLFSMArea)
        
        
        LFSMConcw2 <- QuadSolve(a, b, c)
        
        c <- Q0$coefficients[1] - (SampleArea / ISSampleArea)
        SampleConcw2 <- QuadSolve(a, b, c)
        
        #percent recovery calculations
        if(is.na(SampleArea)){
          l0 <-( (LFSMConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          
          
        }else{
          l0 <-( (LFSMConcw0 - SampleConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1 - SampleConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2 - SampleConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
        }
        
        #fill in the Bar graph data for the recovery plot
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 1] <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                                                           input$Sample][lfsmsample]
        if(length(l0)>0){
          BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 2] <- (c(l0, l1, l2) *
                                                                      1) - 1
        }
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 3] <- c('1', 'x^-1', 'x^-2')
        
        
      }
      #rename columns
      names(BarData) <- c('Sample', 'Recovery Error', 'Weighting')
      a5 <- BarData %>%
        ggplot(aes(x = Sample, y = `Recovery Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.30,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .30,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-.5, 2)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
      
    } else {
      x10<-log10(x)
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x10
      
      
      #create linear models of the weightings of interest, and supply the predicted ys to the lines
      #data frame to create the linear regression plots
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x10))
      Lines[1:length(x), 3] <- "1"
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x10))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x10))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "1/x^2"
      #scatter plot points
      PointDframe <- as.data.frame(cbind(x10, dummy10))
      colnames(PointDframe) <- c("X", "Y")
      
      
      multi<-sum(str_detect(AAQdata()[[input$Sample]],input$SpikeS))
      BarData <- as.data.frame(matrix(-10000, nrow = multi * 3, ncol = 3))
      
      #go through recovery calculation for each of the lfsm sample
      for (lfsmsample in 1:multi) {
        
        
        
        
        
        # LFSMAmount[(make.names(LFSMAmount$Compound)==make.names(rownamefinal[loop2])),'X400']
        
        #Grabs the lfsm data
        LFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                              input$Targname][lfsmsample]
        
        #grabs the sample data. this is done based on matching the strings with lfsm. This assumes the lfsm would always be the
        #higher amount
        SampleArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$Targname][lfsmsample]
        
        #the internal standard area
        ISLFSMArea <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                input$ISeval][lfsmsample]
        
        ISSampleArea<-AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$nSpikeS)),
                                input$ISeval][lfsmsample]
        
        
        #Find relevant concentations for the different regression weighting
        LFSMConcw0 <- logSolve((LFSMArea / ISLFSMArea) , w0$coefficients[2], w0$coefficients[1])
        SampleConcw0 <- logSolve((SampleArea / ISSampleArea) , w0$coefficients[2] , w0$coefficients[1])
        LFSMConcw1 <- logSolve((LFSMArea / ISLFSMArea) , w1$coefficients[2] , w1$coefficients[1])
        SampleConcw1 <- logSolve((SampleArea / ISSampleArea) , w1$coefficients[2] , w1$coefficients[1])
        LFSMConcw2 <- logSolve((LFSMArea / ISLFSMArea) , w2$coefficients[2] , w2$coefficients[1])
        SampleConcw2 <- logSolve((SampleArea / ISSampleArea) , w2$coefficients[2], w2$coefficients[1])
        
        #percent recovery calculations
        if(is.na(SampleArea)){
          l0 <-( (LFSMConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          
          
        }else{
          l0 <-( (LFSMConcw0 - SampleConcw0) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l1 <- ((LFSMConcw1 - SampleConcw1) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
          l2 <-( (LFSMConcw2 - SampleConcw2) /
                   AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                             input$Conc][lfsmsample])
        }
        
        #fill in the Bar graph data for the recovery plot
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 1] <- AAQdata()[(str_detect(AAQdata()[[input$Sample]],input$SpikeS)),
                                                                           input$Sample][lfsmsample]
        if(length(l0)>0){
          BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 2] <- (c(l0, l1, l2) *
                                                                      1) - 1
        }
        BarData[((lfsmsample * 3) - 2):((lfsmsample * 3)), 3] <- c('1', 'x^-1', 'x^-2')
        
        
      }
      #rename columns
      names(BarData) <- c('Sample', 'Recovery Error', 'Weighting')
      a5 <- BarData %>%
        ggplot(aes(x = Sample, y = `Recovery Error`, fill = Weighting)) +
        geom_bar(stat = "identity", position = position_dodge()) +
        geom_hline(
          yintercept = -.30,
          linetype = 'dashed',
          color = 'red'
        ) +
        geom_hline(yintercept = .30,
                   linetype = 'dashed',
                   color = 'red') +
        coord_cartesian(ylim = c(-.5, 2)) +
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
    }
    ggplotly(a5)
    }
  })
  
  #Continuing calibration plot
  output$CCCPlot<- renderPlotly({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval,
        input$FitMethod, input$CCC)
    
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
    #Target2 IS3 ratio for this loop
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    dummy <- AAQdata()[CalVec,input$Targname]/AAQdata()[CalVec,input$ISeval]
    CCCRows<-str_detect(AAQdata()[[input$Sample]],input$CCC)
    x<-AAQdata()[CalVec,input$Conc]
    cccx<-AAQdata()[CCCRows,input$Conc]
    
    
    #Create accurate name for the y axis in the regression plots
    YLabel <- ''
    
    #create linear models of the weightings of interest, and supply the predicted ys to the lines
    #data frame to create the linear regression plots
    #no weight
    if(input$FitMethod=="Linear"){


      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)


      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)


      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)

      Bardata3 <- as.data.frame(matrix(-10000, nrow = sum(CCCRows) * 3, ncol =
                                      3))


      CCCY <- AAQdata()[CCCRows,input$Targname]/AAQdata()[CCCRows,input$ISeval]


      #
          CCC0 <- ((CCCY - w0$coefficients[1]) / w0$coefficients[2]) /
            cccx
          CCC1 <- ((CCCY - w1$coefficients[1]) / w1$coefficients[2]) /
              cccx
          CCC2 <- ((CCCY - w2$coefficients[1]) / w2$coefficients[2]) /
                    cccx
      Bardata3[, 3] <- '1'
      Bardata3[( sum(CCCRows) + 1):(2 *  sum(CCCRows)), 3] <- 'x^-1'
      Bardata3[(((2 * ( sum(CCCRows))) + 1):(3 *  sum(CCCRows))), 3] <- 'x^-2'
      Bardata3[, 1] <- AAQdata()[CCCRows,input$Sample]
      Bardata3[, 2] <- CCC0
      Bardata3[(( sum(CCCRows) + 1):(2 *  sum(CCCRows))), 2] <- CCC1
      Bardata3[(((2 *  sum(CCCRows)) + 1):(3 *  sum(CCCRows))), 2] <- CCC2
      colnames(Bardata3) <- c('Sample', 'Concentration', 'Weighting')
     
      a5<- Bardata3 %>%
          ggplot(aes(x = Sample, y = Concentration, group = Weighting)) +
          geom_line(aes(x = Sample, y = Concentration, colour  = Weighting)) +
          geom_hline(yintercept = .70,
                     linetype = 'dashed',
                     color = 'red') +
          geom_hline(yintercept = 1.30,
                     linetype = 'dashed',
                     color = 'red') +

          theme(
            axis.text.y = element_text(angle = 0, hjust = 1),
            axis.text.x = element_text(angle = -30, hjust = .1)
          ) +
          scale_y_continuous(labels = scales::percent)
    } else if(input$FitMethod=="Quadratic"){
      #lines is the data frame that holds the information for the plots we
      #will be creating. Specifically the regression fit
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x
      
      X2 <- x ^ 2
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      Lines[(1:length(x)), 2] <- predict(Q0, as.data.frame(cbind(x, X2)))
      Lines[(1:length(x)), 3] <- "1"
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(Q1, as.data.frame(cbind(x, X2)))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      
      multi<-sum(str_detect(AAQdata()[[input$Sample]],input$SpikeS))
      Bardata3 <- as.data.frame(matrix(-10000, nrow = sum(CCCRows) * 3, ncol =
                                         3))
      
      
      CCCY <- AAQdata()[CCCRows,input$Targname]/AAQdata()[CCCRows,input$ISeval]
      
      

          a <- Q0$coefficients[3]
          b <- Q0$coefficients[2]
          c <- Q0$coefficients[1] - CCCY


          CCC0 <- QuadSolve(a, b, c) /
            cccx

          a <- Q1$coefficients[3]
          b <- Q1$coefficients[2]
          c <- Q1$coefficients[1] - CCCY
          CCC1 <- QuadSolve(a, b, c) /
          cccx

          a <- Q2$coefficients[3]
          b <- Q2$coefficients[2]
          c <- Q2$coefficients[1] - CCCY
          CCC2 <- QuadSolve(a, b, c) /
          cccx
      Bardata3[, 3] <- '1'
      Bardata3[( sum(CCCRows) + 1):(2 *  sum(CCCRows)), 3] <- 'x^-1'
      Bardata3[(((2 * ( sum(CCCRows))) + 1):(3 *  sum(CCCRows))), 3] <- 'x^-2'
      Bardata3[, 1] <- AAQdata()[CCCRows,input$Sample]
      Bardata3[, 2] <- CCC0
      Bardata3[(( sum(CCCRows) + 1):(2 *  sum(CCCRows))), 2] <- CCC1
      Bardata3[(((2 *  sum(CCCRows)) + 1):(3 *  sum(CCCRows))), 2] <- CCC2
      colnames(Bardata3) <- c('Sample', 'Concentration', 'Weighting')
      
      a5<- Bardata3 %>%
        ggplot(aes(x = Sample, y = Concentration, group = Weighting)) +
        geom_line(aes(x = Sample, y = Concentration, colour  = Weighting)) +
        geom_hline(yintercept = .70,
                   linetype = 'dashed',
                   color = 'red') +
        geom_hline(yintercept = 1.30,
                   linetype = 'dashed',
                   color = 'red') +
        
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
      
    } else {
      x10<-log10(x)
      Lines <- as.data.frame(array(-10000, dim = c(length(x) * 3, 3)))
      Bardata2 <- as.data.frame(matrix(-10000, nrow = length(x) * 3, ncol =
                                         3))
      
      #concentrations as the first column
      Lines[, 1] <- x10
      
      
      #create linear models of the weightings of interest, and supply the predicted ys to the lines
      #data frame to create the linear regression plots
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
      Lines[1:length(x), 2] <- predict(w0, as.data.frame(x10))
      Lines[1:length(x), 3] <- "1"
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(length(x) + 1):(2 * length(x)), 2] <- predict(w1, as.data.frame(x10))
      Lines[(length(x) + 1):(2 * length(x)), 3] <- "1/x"
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      Lines[(2 * length(x) + 1):(3 * length(x)), 2] <- predict(w2, as.data.frame(x10))
      Lines[(2 * length(x) + 1):(3 * length(x)), 3] <- "1/x^2"
      Bardata3 <- as.data.frame(matrix(-10000, nrow = sum(CCCRows) * 3, ncol =
                                         3))
      
      
      CCCY <- AAQdata()[CCCRows,input$Targname]/AAQdata()[CCCRows,input$ISeval]
      
      

      CCC0 <- logSolve(CCCY,w0$coefficients[2],w0$coefficients[1]) /
        cccx
      CCC1 <- logSolve(CCCY,w1$coefficients[2],w1$coefficients[1]) /
        cccx
      CCC2 <-logSolve(CCCY,w2$coefficients[2],w2$coefficients[1]) /
        cccx
      Bardata3[, 3] <- '1'
      Bardata3[( sum(CCCRows) + 1):(2 *  sum(CCCRows)), 3] <- 'x^-1'
      Bardata3[(((2 * ( sum(CCCRows))) + 1):(3 *  sum(CCCRows))), 3] <- 'x^-2'
      Bardata3[, 1] <- AAQdata()[CCCRows,input$Sample]
      Bardata3[, 2] <- CCC0
      Bardata3[(( sum(CCCRows) + 1):(2 *  sum(CCCRows))), 2] <- CCC1
      Bardata3[(((2 *  sum(CCCRows)) + 1):(3 *  sum(CCCRows))), 2] <- CCC2
      colnames(Bardata3) <- c('Sample', 'Concentration', 'Weighting')
      
      a5<- Bardata3 %>%
        ggplot(aes(x = Sample, y = Concentration, group  = Weighting,colour  = Weighting)) +
        geom_line(aes(x = Sample, y = Concentration, colour  = Weighting)) +
        geom_hline(yintercept = .70,
                   linetype = 'dashed',
                   color = 'red') +
        geom_hline(yintercept = 1.30,
                   linetype = 'dashed',
                   color = 'red') +
        
        theme(
          axis.text.y = element_text(angle = 0, hjust = 1),
          axis.text.x = element_text(angle = -30, hjust = .1)
        ) +
        scale_y_continuous(labels = scales::percent)
      
    }
    ggplotly(a5)
    }
  })
  
  #render a table of statistics
  output$StatTable <- renderDataTable({
    req(AAQdata(),input$Targname,input$Sample,input$Conc,input$FirstIS,input$Cal,input$ISeval,input$FitMethod)
    #select the calibration curve
    CalVec<-str_detect(AAQdata()[[input$Sample]],input$Cal)
    
    if(sum(!is.na(AAQdata()[CalVec,input$Targname]))>=3){
      
   
    #read in the normalized areas
    dummy <- AAQdata()[CalVec,input$Targname]/AAQdata()[CalVec,input$ISeval]
    
    #read in the concentrations in the calibration curves
    x<-AAQdata()[CalVec,input$Conc]
    
    
    #Stat table
    StatTable <- as.data.frame(array(-10000, dim = c(8, 3)))
    
    #reads in all of the IS
    IS3<-AAQdata()[CalVec,names(AAQdata())[which(names(AAQdata())==input$FirstIS):length(AAQdata()[1,])]]
    
    #create linear models of the weightings of interest

    if(input$FitMethod=="Linear"){

      
      #no weight fit
      weighting <- x ^ 0
      w0 <- lm(dummy ~ x)
      StatTable[1, 1] <- summary(w0)$r.squared
      
      #1/x weight
      weighting <- x ^ -1
      w1 <- lm(dummy ~ x, weights = weighting)
      StatTable[1, 2] <- summary(w1)$r.squared
      
      #1/x2 weighting
      weighting <- x ^ -2
      w2 <- lm(dummy ~ x, weights = weighting)
      StatTable[1, 3] <- summary(w2)$r.squared
      
      #find PRE for all weights
      PR0 <- sapply(IS3,
                    LinPRE,
                    b = AAQdata()[CalVec,input$Targname],
                    x = x)
      PR1 <- sapply(IS3,
                    LinPRE,
                    b =AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -1)
      PR2 <- sapply(IS3,
                    LinPRE,
                    b = AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -2)
      
      #creates ranking
      P0order <- order(PR0)
      P1order <- order(PR1)
      P2order <- order(PR2)
      
      #correlation ranking
      R0 <- order(cor((AAQdata()[CalVec,input$Targname] / IS3), x) , decreasing = TRUE)
      R1 <- order(cor((AAQdata()[CalVec,input$Targname]/ IS3), x) , decreasing = TRUE)
      R2 <- order(cor((AAQdata()[CalVec,input$Targname]/ IS3), x) , decreasing = TRUE)
      
      #AAQs
      PRE0 <- na.omit((((dummy - w0$coefficients[1]) / w0$coefficients[2]
      ) ) / x)
      PRE1 <- na.omit((((dummy - w1$coefficients[1]) / w1$coefficients[2]
      ) ) / x)
      PRE2 <- na.omit((((dummy - w2$coefficients[1]) / w2$coefficients[2]
      ) ) / x)
      APRE0<- 10^abs(log10(PRE0))
      APRE1<- 10^abs(log10(PRE1))
      APRE2<- 10^abs(log10(PRE2))
      StatTable[2, 1] <- mean(APRE0)
      StatTable[2, 2] <- mean(APRE1)
      StatTable[2, 3] <- mean(APRE2)
      
      #MAPRE
      StatTable[3, 1] <- mean(na.omit((abs(((dummy - w0$coefficients[1]) / w0$coefficients[2]
      ) -x) / x)))
      StatTable[3, 2] <- mean(na.omit(abs(((dummy - w1$coefficients[1]) / w1$coefficients[2]
      ) -x) / x))
      StatTable[3, 3] <- mean(na.omit(abs(((dummy - w2$coefficients[1]) / w2$coefficients[2]
      ) -x) / x))
      StatTable[1:4, ] <- round(as.numeric(unlist(StatTable[1:4, ])), 3)
      StatTable[3, ] <- paste(unlist(StatTable[3, ]) * 100, '%')
      
      #Equation of the cal curve
      StatTable[5, 1] <- paste(
        'Y=',
        formatC(w0$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w0$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[5, 2] <- paste(
        'Y=',
        formatC(w1$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w1$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[5, 3] <- paste(
        'Y=',
        formatC(w2$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w2$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      #Finds current selection in rankings
      StatTable[6, 1] <- which(names(IS3)[R0]==input$ISeval)
      StatTable[6, 2] <- which(names(IS3)[R1]==input$ISeval)
      StatTable[6, 3] <- which(names(IS3)[R2]==input$ISeval)
      StatTable[7, 1] <- which(names(IS3)[P0order]==input$ISeval)
      StatTable[7, 2] <- which(names(IS3)[P1order]==input$ISeval)
      StatTable[7, 3] <- which(names(IS3)[P2order]==input$ISeval)
      
      #excess row
      StatTable<-StatTable[-8,]
      
      #rename rows
      row.names(StatTable) <- c(
        'Correlation',
        'AAQ',
        'MA PRE',
        'MA CC Concentration',
        'Equation',
        'R Ranking',
        'PRE Ranking'
      )
      #rename columns
      colnames(StatTable) <- c( '1', 'x^-1', 'x^-2')
      
      
      StatTable<-StatTable[-4,]
    
    } else if(input$FitMethod=="Quadratic"){
      #create x2 for the quad equation
      X2 <- x ^ 2
      
      
      #Find PREs for quad
      PR0 <- sapply(IS3,
                    QuadPRE,
                    b = AAQdata()[CalVec,input$Targname],
                    x = x)
      PR1 <- sapply(IS3,
                    QuadPRE,
                    b = AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -1)
      PR2 <- sapply(IS3,
                    QuadPRE,
                    b = AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -2)
      
      #PRE order
      P0order <- order(PR0[2,],decreasing = FALSE)
      P1order <- order(PR1[2,],decreasing = FALSE)
      P2order <- order(PR2[2,],decreasing = FALSE)
      
      
      #r order
      R0 <- order(PR0[1,], decreasing = TRUE)
      R1 <- order(PR1[1,], decreasing = TRUE)
      R2 <- order(PR2[1,], decreasing = TRUE)
      
      
      #Find cal curve equations
      weighting <- x ^ 0
      Q0 <- lm(dummy ~ x + X2, weights = weighting)
      StatTable[1,1]<-summary(Q0)$r.squared
      
      weighting <- x ^ -1
      Q1 <- lm(dummy ~ x + X2, weights = weighting)
      StatTable[1,2]<-summary(Q1)$r.squared
      
      weighting <- x ^ -2
      Q2 <- lm(dummy ~ x + X2, weights = weighting)
      StatTable[1,3]<-summary(Q2)$r.squared
      
      a <- Q0$coefficients[3]
      b <- Q0$coefficients[2]
      c <- Q0$coefficients[1] - dummy
      
      #MAPRE
      PRE0 <-na.omit( (QuadSolve(a, b, c) ) / x)
      StatTable[3,1] <- mean(na.omit(abs((QuadSolve(a, b, c) -x) / x)))
      
      a <- Q1$coefficients[3]
      b <- Q1$coefficients[2]
      c <- Q1$coefficients[1] - dummy
      
      #MAPRE
      PRE1 <- na.omit((QuadSolve(a, b, c) ) / x)
      StatTable[3,2] <- mean(na.omit(abs((QuadSolve(a, b, c) -x) / x),))
      
      a <- Q2$coefficients[3]
      b <- Q2$coefficients[2]
      c <- Q2$coefficients[1] - dummy
      
      #MAPRE
      PRE2 <- na.omit((QuadSolve(a, b, c) ) / x)
      StatTable[3,3] <- mean(na.omit(abs((QuadSolve(a, b, c) -x) / x)))
      
      #AAQ
      APRE0<- 10^abs(log10(PRE0))
      APRE1<- 10^abs(log10(PRE1))
      APRE2<- 10^abs(log10(PRE2))
      StatTable[2, 1] <- mean(APRE0)
      StatTable[2, 2] <- mean(APRE1)
      StatTable[2, 3] <- mean(APRE2)
      
      #round and write as a %
      StatTable[1:4, ] <- round(as.numeric(unlist(StatTable[1:4, ])), 3)
      StatTable[3, ] <- paste(unlist(StatTable[3, ]) * 100, '%')
      
      
      #write equations
      StatTable[5, 1] <- paste(
        'Y=',
        formatC(Q0$coefficients[3], format = "e", digits = 1),
        'x^2+ ',
        formatC(Q0$coefficients[2], format = "e", digits = 1),
        'x+',
        formatC(Q0$coefficients[1], format = "e", digits = 1),
        sep = ''
      )
      StatTable[5, 2] <- paste(
        'Y=',
        formatC(Q1$coefficients[3], format = "e", digits = 1),
        'x^2+ ',
        formatC(Q1$coefficients[2], format = "e", digits = 1),
        'x+',
        formatC(Q1$coefficients[1], format = "e", digits = 1),
        sep = ''
      )
      StatTable[5, 3] <- paste(
        'Y=',
        formatC(Q2$coefficients[3], format = "e", digits = 1),
        'x^2+\n',
        formatC(Q2$coefficients[2], format = "e", digits = 1),
        'x+',
        formatC(Q2$coefficients[1], format = "e", digits = 1),
        sep = ''
      )
      
      #rankings
      StatTable[6, 1] <- which(names(IS3)[R0]==input$ISeval)
      StatTable[6, 2] <- which(names(IS3)[R1]==input$ISeval)
      StatTable[6, 3] <- which(names(IS3)[R2]==input$ISeval)
      StatTable[7, 1] <- which(names(IS3)[P0order]==input$ISeval)
      StatTable[7, 2] <- which(names(IS3)[P1order]==input$ISeval)
      StatTable[7, 3] <- which(names(IS3)[P2order]==input$ISeval)
      
      #p-value of quadratic term.
      StatTable[8, 1] <- formatC(PR0[3,input$ISeval], format = "e", digits = 2)
      StatTable[8, 2] <- formatC(PR1[3,input$ISeval], format = "e", digits = 2)
      StatTable[8, 3] <- formatC(PR2[3,input$ISeval], format = "e", digits = 2)
      
      #rename rows
      row.names(StatTable) <- c(
        'Correlation',
        'AAQ',
        'MA PRE',
        'MA CC Concentration',
        'Equation',
        'R Ranking',
        'PRE Ranking',
        'X^2 p-value'
      )
      
      #rename columns
      colnames(StatTable) <- c( '1', 'x^-1', 'x^-2')
      StatTable<-StatTable[-4,]
      
    } else {
      
      #log of concentrations
      x10<-log10(x)
      
      #log PREs
      PR0 <- sapply(IS3,
                    LogPRE,
                    Target = AAQdata()[CalVec,input$Targname],
                    x = x)
      PR1 <- sapply(IS3,
                    LogPRE,
                    Target = AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -1)
      PR2 <- sapply(IS3,
                    LogPRE,
                    Target = AAQdata()[CalVec,input$Targname],
                    x = x,
                    w = -2)
      
      #PRE rankings
      P0order <- order(PR0[2,],decreasing = FALSE)
      P1order <- order(PR1[2,],decreasing = FALSE)
      P2order <- order(PR2[2,],decreasing = FALSE)
      
      #correlation orders
      R0 <- order(PR0[1,], decreasing = TRUE)
      R1 <- order(PR1[1,], decreasing = TRUE)
      R2 <- order(PR2[1,], decreasing = TRUE)
      
      #Log Log models
      #no weight
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
      StatTable[1, 1] <- summary(w0)$r.squared
      
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
      StatTable[1, 2] <- summary(w1)$r.squared
      
      
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      StatTable[1, 3] <- summary(w2)$r.squared
      
      #AAQ
      PRE0 <- na.omit((logSolve(dummy,w0$coefficients[2],w0$coefficients[1])) / x)
      PRE1 <- na.omit((logSolve(dummy,w1$coefficients[2],w1$coefficients[1])) / x)
      PRE2 <- na.omit((logSolve(dummy,w2$coefficients[2],w2$coefficients[1])) / x)
      APRE0<- 10^abs(log10(PRE0))
      APRE1<- 10^abs(log10(PRE1))
      APRE2<- 10^abs(log10(PRE2))
      StatTable[2, 1] <- mean(APRE0)
      StatTable[2, 2] <- mean(APRE1)
      StatTable[2, 3] <- mean(APRE2)
      
      #PRE
      StatTable[3, 1] <- mean(na.omit(abs((logSolve(dummy,w0$coefficients[2],w0$coefficients[1])-x) / x)))
      StatTable[3, 2] <- mean(na.omit(abs((logSolve(dummy,w1$coefficients[2],w1$coefficients[1])-x) / x)))
      StatTable[3, 3] <- mean(na.omit(abs((logSolve(dummy,w2$coefficients[2],w2$coefficients[1])-x) / x)))
      StatTable[1:4, ] <- round(as.numeric(unlist(StatTable[1:4, ])), 3)
      
      #PRE as percent
      StatTable[3, ] <- paste(unlist(StatTable[3, ]) * 100, '%')
      
      
      #equation
      StatTable[5, 1] <- paste(
        'Y=',
        formatC(w0$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w0$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[5, 2] <- paste(
        'Y=',
        formatC(w1$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w1$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[5, 3] <- paste(
        'Y=',
        formatC(w2$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w2$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      
      #rankings
      StatTable[6, 1] <- which(names(IS3)[R0]==input$ISeval)
      StatTable[6, 2] <- which(names(IS3)[R1]==input$ISeval)
      StatTable[6, 3] <- which(names(IS3)[R2]==input$ISeval)
      StatTable[7, 1] <- which(names(IS3)[P0order]==input$ISeval)
      StatTable[7, 2] <- which(names(IS3)[P1order]==input$ISeval)
      StatTable[7, 3] <- which(names(IS3)[P2order]==input$ISeval)
      
      #Find equation of noIS
      dummy <- AAQdata()[CalVec,input$Targname]
      weighting <- x ^ 0
      dummy10<-log10(dummy)
      
      w0 <- lm(dummy10 ~ x10)
  
      
      weighting <- x ^ -1
      w1 <- lm(dummy10 ~ x10, weights = weighting)
  
      
      
      weighting <- x ^ -2
      w2 <- lm(dummy10 ~ x10, weights = weighting)
      
      
      StatTable[8, 1] <- paste(
        'Y=',
        formatC(w0$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w0$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[8, 2] <- paste(
        'Y=',
        formatC(w1$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w1$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      StatTable[8, 3] <- paste(
        'Y=',
        formatC(w2$coefficients[2], format = "e", digits = 3),
        'x+\n',
        formatC(w2$coefficients[1], format = "e", digits = 3),
        sep = ''
      )
      
      
      row.names(StatTable) <- c(
        'Correlation',
        'AAQ',
        'MA PRE',
        'MA CC Concentration',
        'Equation',
        'R Ranking',
        'PRE Ranking', 'No IS Slope Equation'
      )
      
      colnames(StatTable) <- c( '1', 'x^-1', 'x^-2')
      StatTable<-StatTable[-4,]
      
    }
    }
   datatable( StatTable,
              #disables ugly part of table
    options = list(
      searching = FALSE, # Disables the global search box
      ordering = FALSE,   # Disables column sorting/ordering
      paging=FALSE,
      info=FALSE,
      "drawCallback" = JS(js)
      )
    )# Render the 'iris' dataset as a DataTable
  }#,
 # width = "10px"
  )
  
  
  
}

shinyApp(ui, server)
#designer::designApp()
