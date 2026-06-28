#!/usr/bin/env Rscript
library(data.table)
library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)
library(DT)

##############################

aa <- fread('hap_range.txt', header=TRUE, sep='\t')
bb <- fread('markers.txt', header=TRUE, sep='\t')
cc <- fread('breakpoints_range.txt', header=TRUE, sep='\t')
hapcol = brewer.pal(9, 'Paired')
options(browser="firefox")


plotHap <- function(plotdf, parental='mother', chrome="contig_1",Xmin=0, Xmax=3e7){
    plotdt <- plotdf[chr==chrome & parent==parental]
    plotdt$sample <- factor(plotdt$sample)
    plotdt$hapid <- factor(plotdt$hapid, levels = c(1,2,3))
    ggplot(data=plotdt) + geom_rect(aes(xmin=ifelse(bp_s<Xmin, Xmin, bp_s),
                                        xmax=ifelse(bp_e>Xmax, Xmax, bp_e),
                                        ymin=as.integer(sample)-0.5, 
                                        ymax=as.integer(sample)+0.5, fill=hapid), color=NA) +
        scale_y_continuous(breaks=as.integer(unique(plotdt$sample)), expand=c(0,0),
                           labels=unique(plotdt$sample)) +
        scale_x_continuous(name=chrome, expand=c(0,0), limits = c(Xmin, Xmax)) + theme_bw() +
        scale_fill_manual(name='', labels=c("hap1","hap2",'na'), 
                          values=c('1'=hapcol[2],'2'=hapcol[7],'3'='grey')) +
        theme(legend.position = 'none')
}

plotSNP <- function(plotdf, parental='mother', chrome="contig_1", Xmin=0, Xmax=3e7){
    plotdt <- plotdf[CHROM==chrome & parent==parental & POS %between% c(Xmin, Xmax)]
    plotdt$snpid <- 1:nrow(plotdt)
    plotdt <- plotdt %>% gather("ss","hh",grep("_source",names(plotdt), value=TRUE))
    plotdt$ss <- factor(plotdt$ss)
    plotdt$hh <- factor(plotdt$hh, levels = c(1,2,3))
    ggplot(data=plotdt) + geom_rect(aes(xmin=snpid-0.5,xmax=snpid+0.5,ymin=as.integer(ss)-0.5, 
                                        ymax=as.integer(ss)+0.5, fill=hh, color=hh)) +
        scale_y_continuous(breaks=as.integer(unique(plotdt$ss)), expand=c(0,0),
                           labels=stringr::str_remove(levels(unique(plotdt$ss)),"_source")) +
        scale_x_continuous(name=chrome, expand=c(0,0)) + theme_bw() +
        scale_fill_manual(name='', labels=c("hap1","hap2"), 
                          values=c('1'=hapcol[2],'2'=hapcol[7],'3'='grey')) +
        scale_color_manual(name='', labels=c("hap1","hap2"), 
                    values=c('1'=hapcol[2],'2'=hapcol[7],'3'='grey')) +
        theme(legend.position = 'none')
}



plotBP <- function(plotdf, parental='mother', chrome="contig_1",Xmin=0, Xmax=3e7){
    plotdt <- plotdf[chr==chrome & parent==parental]
    plotdt$sample <- factor(plotdt$sample)
    ggplot(data=plotdt) + 
        geom_rect(aes(xmin=breakpoint_s,
                       xmax=ifelse(breakpoint_e>Xmax, Xmax, breakpoint_e),
                       ymin=as.integer(sample)-0.5, 
                       ymax=as.integer(sample)+0.5), color='black') +
        scale_y_continuous(breaks=as.integer(unique(plotdt$sample)), expand=c(0,0),
                           labels=unique(plotdt$sample)) +
        scale_x_continuous(name=chrome, expand=c(0,0), limits = c(Xmin, Xmax)) + theme_bw() +
        theme(legend.position = 'none')
}



ui <- fluidPage(
    titlePanel('Check Haplotypes'),
    sidebarLayout(
        sidebarPanel(
            selectInput('parental', 'Parental:', unique(aa$parent)),
            selectInput('contig','Contig:', unique(aa$chr)),
            numericInput('xmin', 'X_min:', value=0),
            numericInput('xmax', 'X_max:', value=3e7)
        ),
        mainPanel(
            plotOutput(outputId="plot1"),
            plotOutput(outputId="plot2"),
            plotOutput(outputId="plot3", click = "plot_click"),
            verbatimTextOutput("info"),
            DTOutput(outputId="table1")
        )
    )
)

server <- function(input, output) {
    output$plot1 <- renderPlot({
        plotHap(aa, parental=input$parental, chrome=input$contig, Xmin=input$xmin, Xmax=input$xmax)
    })
    output$plot2 <- renderPlot({
        plotSNP(bb, parental=input$parental, chrome=input$contig, Xmin=input$xmin, Xmax=input$xmax)
    })
    output$plot3 <- renderPlot({
        plotBP(cc, parental=input$parental, chrome=input$contig, Xmin=input$xmin, Xmax=input$xmax)
    })
    output$info <- renderText({
        paste0("x=", input$plot_click$x)
    })
    output$table1 <- renderDT({
        cc[parent==input$parental & chr==input$contig & 
               breakpoint_s %between% c(input$xmin, input$xmax) &
               breakpoint_e %between% c(input$xmin, input$xmax)]
    })
}

shinyApp(ui, server, options = list(launch.browser = TRUE))

 