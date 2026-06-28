#!/usr/bin/env Rscript
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library("argparse")


parser <- ArgumentParser()
parser$add_argument("--infile", help="variantst table, e.g. dsuz_01_allsample.snp.biallelic.GQ20.table.gz")
parser$add_argument("--chr", help="chromosome, e.g. contig_1")
parser$add_argument("--Xrange", help="plot range for x-axis, e.g. 0-100000")
parser$add_argument("--Xannot", help="vertical annotate lines on  x-axis, e.g. 50,60,80")



args <- parser$parse_args()
infile <- args$infile
chr <- args$chr
Xrange <- args$Xrange
Xannot <- args$Xannot


Xmin = as.integer(str_split(Xrange, '-')[[1]][1])
Xmax = as.integer(str_split(Xrange, '-')[[1]][2])
annot_line = as.integer(str_split(Xannot,',')[[1]])

aa <- fread(infile, header=TRUE, sep='\t')

# DP range: 10 - 250
aa.dp <- aa %>% select('CHROM', 'POS', ends_with('DP')) %>%
    filter_at(., vars(ends_with('DP')), all_vars(.>=10 & .<=250))

aa.dp.long <- aa.dp %>% gather('samples','depth', ends_with('DP')) %>%
    as.data.table()


plotDP <- function(plotdf, chrome='contig_3', Xmin=1550714, Xmax=2573444, annot_line){
    plotdf <- plotdf[CHROM==chrome & POS %between% c(Xmin, Xmax)]
    pp <- ggplot() + geom_point(data=plotdf, aes(x=POS, y=depth), size=0.1) + 
        geom_vline(xintercept = annot_line, color='red') + 
        facet_wrap(~samples, ncol=1)
    return(pp)
}

pp <- plotDP(aa.dp.long, chrome=chr, Xmin=Xmin, Xmax=Xmax, annot_line = annot_line)
X11()
plot(pp)
Sys.sleep(Inf)