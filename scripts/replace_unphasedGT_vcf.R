#!/usr/bin/env Rscript
library("data.table")
library("dplyr")
library("stringr")
library("argparse")
options(scipen=999)

parser <- ArgumentParser()
parser$add_argument("--infile_vcf", help="dmel_28_allsample.snp.biallelic.GQ20.vcf.gz")
parser$add_argument("--infile_phased_table", help="dmel_28_allsample.snp.biallelic.GQ20.phased.gz")
parser$add_argument("--chrfile", help="comma separated file, telling whether auto or X chromosome")


args <- parser$parse_args()
vcf <- args$infile_vcf
ff <- args$infile_phased_table
chrfile <- args$chrfile

out_vcf <- str_replace(vcf, 'vcf.gz', 'phased.vcf.gz')


# vcf='dsuz_01_allsample.snp.biallelic.GQ20.vcf.gz'
# ff='dsuz_01_allsample.snp.biallelic.GQ20.phased_fix.gz'
# chrfile = '/data/home/ywang120/myData/bbsrc2/idata/call_variants/dsuz/chromosome.config'
# out_vcf <- 'dsuz_01_allsample.snp.biallelic.GQ20.phased.vcf.gz'


SPECIES = str_split(vcf, '_')[[1]][1]
FAM = str_split(vcf, '_')[[1]][2]

chr <- fread(chrfile, header=F, sep=',')
AUTO_CHR <- chr[V1=='AUTO', V2]
SEX_CHR <- chr[V1=='X', V2]# do NOT cosider Y_chr


cmd1 = str_glue("zgrep -v '^##' {vcf}") 
aa <- fread(cmd=cmd1, header=TRUE, sep='\t')
names(aa)[1] <- 'CHROM'

bb <- fread(ff, header=TRUE, sep=',')

aa_out <- aa[CHROM %in% c(AUTO_CHR, SEX_CHR)][,1:9] 

for(ss in names(aa)[10:ncol(aa)]){
	print(ss)
	sex = ifelse(substr(ss,1,1)=='M','male','female')
	b1 <- bb %>% select(CHROM, POS, all_of(ss)) %>% rename(phased_gt=all_of(ss))
	ab <- aa %>% select(CHROM, POS, all_of(ss)) %>% rename(unphased_gt=all_of(ss)) %>%
		left_join(.,b1, by=c("CHROM", "POS"))

	if(sex=='male'){
		ab_male_auto <- ab[CHROM %in% AUTO_CHR]
		ab_male_sex <- ab[CHROM %in% SEX_CHR] %>% rename(phased_field=unphased_gt) %>%
			select(CHROM, POS, phased_field)
		ab_male_auto <- ab_male_auto %>% mutate(phased_field = ifelse(is.na(phased_gt), 
									unphased_gt,
									str_replace(unphased_gt, ".*?(?=:)", phased_gt)
									)
				) %>%
			select(CHROM, POS, phased_field)
		ab_out <- rbind(ab_male_auto, ab_male_sex)
	}else{
		ab_out <- ab[CHROM %in% c(AUTO_CHR, SEX_CHR)] %>%
			mutate(phased_field = ifelse(is.na(phased_gt), 
								unphased_gt,
								str_replace(unphased_gt, ".*?(?=:)", phased_gt)
								)
				) %>%
			select(CHROM, POS, phased_field)
	}
	names(ab_out)[3] <- str_glue('{SPECIES}_{FAM}_{ss}')
	aa_out <- left_join(aa_out, ab_out, by = c('CHROM', 'POS'))
}

names(aa_out)[1] <- '#CHROM'
###################

cmd2 = str_glue("zgrep '^##' {vcf} | gzip > {out_vcf}") 
system(cmd2)

fwrite(aa_out, out_vcf, col.names=TRUE, row.names=FALSE, sep='\t', quote=FALSE, append=TRUE)


