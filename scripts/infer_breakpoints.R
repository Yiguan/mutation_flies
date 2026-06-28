#!/usr/bin/env Rscript

library("data.table")
library("dplyr")
library("argparse")

#setwd('/data/home/ywang120/myData/bbsrc2/idata/recomb/dsuz')
#hap_files <- list.files(pattern='hap_range.txt', full.names=TRUE, recursive=TRUE)

parser = ArgumentParser()
parser$add_argument("--chr_file", help='chromsome.config')
parser$add_argument("--marker_thres", help='Minimum number of SNP markers to support a hap', default=1000, type='integer')
parser$add_argument("--contig_min_len", help='Minimum length of contigs included', default=1000000, type='integer')
args <- parser$parse_args()
chr_file <- args$chr_file
marker_thres <- args$marker_thres
contig_len_thres <- args$contig_min_len

ff = 'hap_range.txt'

# contigs included
chr <- fread(chr_file, header=FALSE, sep=',')
contigs_included <- chr[V3>=contig_len_thres, V2]



cat('Using the threshold for SNP markers:\n')
cat(marker_thres, '\n')

tmp <- fread(ff, header=TRUE, sep='\t')
tmp <- tmp[chr %in% contigs_included]



aa <- data.table()
for(mf in c('mother','father')){
    tmp_mo <- tmp[parent==mf]
    test_dt <- tmp_mo[,c('sample','chr')] %>% unique()
    for(i in 1:nrow(test_dt)){
        isample = test_dt[i, sample]
        ichr = test_dt[i, chr]
        tmp_test <- tmp_mo[sample==isample & chr == ichr]
        line_fix <- which(tmp_test$snp_n < marker_thres)
        if(length(line_fix)==0) {
            aa <- rbind(aa, tmp_test)
            next
        }
        for(line in line_fix){
            if(line==1){
                j = 1
                while(tmp_test[j, snp_n] < marker_thres){
                        j = j + 1
                        if(j>tmp_test[,.N]){
                            # if all less than bp_thres, use the hap with most supporting markers
                            t_hap = tmp_test[,sum(snp_n),by=hapid][order(-V1)][1,hapid]
                            j = which(tmp_test$hapid==t_hap)[1]
                            break
                        }
                }
                t_hap <- tmp_test[j, hapid]
                tmp_test[line, hapid:=t_hap]
                next
            }
            t_hap <- tmp_test[line-1, hapid]
            tmp_test[line, hapid:=t_hap]
        }
        m1 <- rle(tmp_test[,hapid])
        m_fix <- data.table(ll=m1$lengths,vv=m1$values) %>% mutate(lineid=cumsum(ll))
        for(k in 1:nrow(m_fix)){
            fix_line_start  <- m_fix[k,lineid] - m_fix[k,ll] + 1
            fix_line_end <- m_fix[k,lineid]
            fix_snp_s <- tmp_test[fix_line_start,snp_s]
            fix_snp_e <- tmp_test[fix_line_end, snp_e]
            fix_snp_n <- sum(tmp_test[fix_line_start:fix_line_end,snp_n])
            fix_bp_s <- tmp_test[fix_line_start,bp_s]
            fix_bp_e <- tmp_test[fix_line_end, bp_e]
            fix_bp_n <- sum(tmp_test[fix_line_start:fix_line_end,bp_n])
            # make duplicate lines
            tmp_test[fix_line_start:fix_line_end,snp_s:=fix_snp_s]
            tmp_test[fix_line_start:fix_line_end,snp_e:=fix_snp_e]
            tmp_test[fix_line_start:fix_line_end,snp_n:=fix_snp_n]
            tmp_test[fix_line_start:fix_line_end,bp_s:=fix_bp_s]
            tmp_test[fix_line_start:fix_line_end,bp_e:=fix_bp_e]
            tmp_test[fix_line_start:fix_line_end,bp_n:=fix_bp_n]
        }
        aa <- rbind(aa, tmp_test)
    }
}


aa <- unique(aa)
#fwrite(aa,'all_hap.summary', row.names=F, col.names=T, quote=F, sep='\t')


# summary breakpoints

breakpoints <- data.table()
a_uni <- aa[,c('parent', 'sample','chr')] %>% unique()
for(i in 1:nrow(a_uni)){
    iparent = a_uni[i, parent]
    isample = a_uni[i, sample]
    ichr = a_uni[i, chr]
    tmp <- aa[parent==iparent & sample==isample & chr==ichr]
    if(tmp[,.N]==1){
        tmp_append <- data.table(parent=iparent, sample=isample, chr=ichr, bpoint_s = -9, bpoint_e = -9)
        breakpoints <- rbind(breakpoints, tmp_append)
        next
    }
    for(j in 2:nrow(tmp)){
        tmp_append <- data.table(parent=iparent, sample=isample, chr=ichr, 
                           bpoint_s = tmp[j-1,bp_e], bpoint_e = tmp[j,bp_s])
        breakpoints <- rbind(breakpoints, tmp_append)
    }
}


breakpoints <- unique(breakpoints)
breakpoints <- breakpoints[bpoint_s!=-9]

fwrite(breakpoints, stringr::str_glue('raw_breakpoints_markerThres{marker_thres}.txt'),
    col.names = TRUE, row.names = FALSE, sep='\t', quote = FALSE)
