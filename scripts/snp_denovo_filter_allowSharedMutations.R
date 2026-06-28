#!/usr/bin/env Rscript
library("data.table")
library("dplyr")
library("tidyr")
library("progress")
library("argparse")

## allowed shared mutation among offspring
## all non-focal offspring, allow only one impurity (impurity: with AD_alt read, but fail to be focal)

parser <- ArgumentParser()
parser$add_argument("--infile", help="input file with relevant annotation table.gz")
parser$add_argument("--outfile", help="ouput file with condidate donovo")
parser$add_argument("--pedfile", help="pedigree file, all samples from one family!")
parser$add_argument("--chrfile", help="comma separated file, telling whether auto or X chromosome")
parser$add_argument("--famdir", help="eg: /data/home/ywang120/myData/bbsrc/idata/denovo_mutations/dmel")
parser$add_argument("--mindp", help="minimum read depth", default=10, type='integer')
parser$add_argument("--maxdp", help="maximum read depth", default=150, type='integer')
parser$add_argument("--mingq", help="minimum genotype quality", default=50, type='integer')
parser$add_argument("--minab", help="allelic balance", default=0.2, type='double')
parser$add_argument("--minalt", help="minimum read count for the alternates", default=5, type='integer')
parser$add_argument("--max_impurity_samples", help="how many impure samples are allowed", default=2, type='integer')
parser$add_argument("--max_impurity_reads", help="samples with alt reads (0, this_number] are impurity", default=1, type='integer')

argv <- parser$parse_args()

MIN_DP = argv$mindp 
MAX_DP = argv$maxdp
MIN_GQ = argv$mingq
AB     = argv$minab
MIN_ALT = argv$minalt
infile = argv$infile
outfile = argv$outfile
pedfile = argv$pedfile
chrfile = argv$chrfile
VARIANTS_FAM_DIR = argv$famdir
MAX_IMPURITY_SAMPLE = argv$max_impurity_samples
MAX_IMPURITY_READ = argv$max_impurity_reads # alt read number less than (or equal to) this, still considered as purity 
#################################################
# MIN_DP = 10
# MAX_DP = 150
# MIN_GQ = 50
# AB = 0.20
# MIN_ALT = 5

# # AUTO_CHR = c('2L','2R','3L','3R')
# # X_CHR = c('X')

SPECIES = stringr::str_split(basename(pedfile),'_')[[1]][1]
FAM = stringr::str_split(stringr::str_split(basename(pedfile),'_')[[1]][2],'\\.')[[1]][1]

####################################################
# check AD
checkAD <- function(ad){ #ad='20,0' ; ad='0,20,17', ad='5,0,0', ad='20,2'
    tt <- stringr::str_split(ad,',')
    alt_c <- tt[2:length(tt)]
    ret_v <- lapply(tt, function(x) x[1]!='0' & all(x[2:length(x)]=='0')) %>% unlist # change here to <=1 to relax filtering?!
    return(ret_v)
}
#####################################################

ped <- fread(pedfile, header=F, sep='\t')
ms <- unique(ped$V4)
if(length(ms)!=1){
    stop('PED: samples are NOT from the same mother!')
}
fs <- unique(ped$V3)
if(length(fs)!=1){
    stop('PED: samples are NOT from the same father!')
}

male_offspring <- ped[V5==1, V2]
female_offspring <- ped[V5==2, V2]
SAMPLE_N <- nrow(ped)+2


chr <- fread(chrfile, header=F, sep=',')
AUTO_CHR <- chr[V1=='AUTO', V2]
X_CHR <- chr[V1=='X', V2]
Y_CHR <- chr[V1=='Y', V2]
#####################################################

aa <- fread(infile, header = TRUE, sep = "\t")
names(aa) <- stringr::str_replace_all(names(aa), ms, "mother")
names(aa) <- stringr::str_replace_all(names(aa), fs, "father")


###################### autosome ##############################
## Filter parents
# autosome filtering
a_auto <- aa[CHROM %in% AUTO_CHR]

a_auto <- a_auto[(!mother.GT %like% "\\*") & (!father.GT %like% "\\*")] # parental should no contain deletions
# filter parents: Read depth and genotype quality
a_auto <- a_auto[mother.DP %between% c(MIN_DP, MAX_DP) & mother.GQ >=MIN_GQ & 
                father.DP %between% c(MIN_DP, MAX_DP) & father.GQ >= MIN_GQ]
# parents should be purity sample for reference allele. AD=x:0
mv_auto <- a_auto[checkAD(mother.AD) & checkAD(father.AD),]

pb1 <- progress_bar$new(
    format = '[:bar] :current/:total(:percent), :elapsed',
    total = nrow(mv_auto), clear = FALSE, width = 80
) 

mvdt_auto <- data.table()
for(i in 1:nrow(mv_auto)){
    pb1$tick()
    tmp <- mv_auto[i,]
    ref <- tmp[1,REF]
    refGT <- paste0(ref,"/",ref)
    alt <- stringr::str_split(tmp[1,ALT],",")[[1]]
    # only consider het offspring
    altGT <- paste0(ref,"/",alt) # assume and checked all GT, ref came as first
    
    tmp.gt <- tmp[,.SD,.SDcols=c("CHROM","POS","REF","ALT", grep(".*GT$", names(mv_auto), value=TRUE))]
    tmp.gt <- tmp.gt %>% gather("sid","igt",5:(SAMPLE_N+4)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.dp <- tmp[,.SD,.SDcols= grep(".*DP$", names(mv_auto), value=TRUE)]
    tmp.dp <- tmp.dp %>% gather("sid","idp",1:all_of(SAMPLE_N)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.gq <- tmp[,.SD,.SDcols= grep(".*GQ$", names(mv_auto), value=TRUE)]
    tmp.gq <- tmp.gq %>% gather("sid","igq",1:all_of(SAMPLE_N)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.ad <- tmp[,.SD,.SDcols= grep(".*AD$", names(mv_auto), value=TRUE)]
    tmp.adf <- tmp[,.SD,.SDcols= grep(".*ADF$", names(mv_auto), value=TRUE)]
    tmp.adr <- tmp[,.SD,.SDcols= grep(".*ADR$", names(mv_auto), value=TRUE)]
    if(length(alt)==1){
        tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iad",c("ad_ref","ad_alt1"),"(.*),(.*)")
        tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadf",c("adf_ref","adf_alt1"),"(.*),(.*)") 
        tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadr",c("adr_ref","adr_alt1"),"(.*),(.*)") 
    }
    if(length(alt)==2){
        tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iad",c("ad_ref","ad_alt1","ad_alt2"),"(.*),(.*),(.*)")
        tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadf",c("adf_ref","adf_alt1","adf_alt2"),"(.*),(.*),(.*)") 
        tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadr",c("adr_ref","adr_alt1","adr_alt2"),"(.*),(.*),(.*)") 
    }
    if(length(alt)>2){
        cat("> 2 alternative allele, skipped!\n")
        next
    }
    
    tmp_dt <- tmp.gt %>% left_join(.,tmp.gq, by = "sid") %>% left_join(.,tmp.dp, by="sid") %>%
        left_join(.,tmp.ad, by="sid") %>% left_join(.,tmp.adr, by="sid") %>% 
        left_join(.,tmp.adf, by="sid") 
    tmp_dt <- tmp_dt %>% mutate_at(names(tmp_dt)[7:ncol(tmp_dt)], as.integer) %>% 
        as.data.table  
    jalt = 1
    for(mu in altGT){
        adcol = paste0("ad_alt",jalt)
        adrcol = paste0("adr_alt",jalt)
        adfcol = paste0("adf_alt",jalt)
        jalt = jalt + 1
        cdt <- tmp_dt[get(adcol)!=0]
        # to ensure non-focals purity, all focals in cdt should meet following filtering
        filter_in_rows = vector()
        for(r in 1:nrow(cdt)){
            # focal child GQ and DP filter
            if(!((cdt[r,igq] >= MIN_GQ) && (cdt[r, idp] %between% c(MIN_DP, MAX_DP)))) next
            # focal child ALT count filter
            if(!(cdt[[r,adcol]] >= MIN_ALT)) next
            # "Candidate mutations must be present on both the forward and reverse strand in the offspring (ADF, ADR > 0)."
            if(!(cdt[[r,adrcol]] > 0 && cdt[[r,adfcol]] > 0)) next
            # "Candidate mutation must not have low allelic depth in the offspring" AB
            alti <- cdt[[r, adcol]]
            ab <- alti/(alti + cdt[r,ad_ref])
            if(!(ab %between% c(AB, 1-AB))) next
            filter_in_rows <- c(filter_in_rows, r)
        }
        if ((length(filter_in_rows) >= nrow(cdt)-MAX_IMPURITY_SAMPLE) && (length(filter_in_rows) >=1)){ 
            if(all(cdt[!filter_in_rows, get(adcol)] <= MAX_IMPURITY_READ)){
                mvdt_auto <- rbind(mvdt_auto, cdt[filter_in_rows,1:5])
            }
        }
    }
}


############################### X chromosomes ##################

# whatever male or female offspring, parents should be:
ax <- aa[CHROM %in% X_CHR]
ax <- ax[checkAD(mother.AD) & checkAD(father.AD)]

# asterisk indicates deletion in gatk genotype
ax <- ax[(!mother.GT %like% "\\*") & (!father.GT %like% "\\*")]

# mother need be filtered whether male or female offspring
mv_x <- ax[mother.DP %between% c(MIN_DP, MAX_DP) & mother.GQ >=MIN_GQ]

pb2 <- progress_bar$new(
    format = '[:bar] :current/:total(:percent), :elapsed',
    total = nrow(mv_x), clear = FALSE, width = 80
) 


mvdt_x <- data.table()
for(i in 1:nrow(mv_x)){
    pb2$tick()
    tmp <- mv_x[i,]
    ref <- tmp[1,REF]
    refGT <- paste0(ref,"/",ref)
    alt <- stringr::str_split(tmp[1,ALT],",")[[1]]
    #altGT <- paste0(alt,"/",alt) 
    
    tmp.gt <- tmp[,.SD,.SDcols=c("CHROM","POS","REF","ALT", grep(".*GT$", names(mv_x), value=TRUE))]
    tmp.gt <- tmp.gt %>% gather("sid","igt",5:(SAMPLE_N+4)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.dp <- tmp[,.SD,.SDcols= grep(".*DP$", names(mv_x), value=TRUE)]
    tmp.dp <- tmp.dp %>% gather("sid","idp",1:all_of(SAMPLE_N)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.gq <- tmp[,.SD,.SDcols= grep(".*GQ$", names(mv_x), value=TRUE)]
    tmp.gq <- tmp.gq %>% gather("sid","igq",1:all_of(SAMPLE_N)) %>% 
        extract("sid","sid","(.*)\\.") %>% as.data.table
    tmp.ad <- tmp[,.SD,.SDcols= grep(".*AD$", names(mv_x), value=TRUE)]
    tmp.adf <- tmp[,.SD,.SDcols= grep(".*ADF$", names(mv_x), value=TRUE)]
    tmp.adr <- tmp[,.SD,.SDcols= grep(".*ADR$", names(mv_x), value=TRUE)]
    if(length(alt)==1){
        tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% 
            extract("sid","sid","(.*)\\.") %>%
            extract("iad",c("ad_ref","ad_alt1"),"(.*),(.*)") 
        tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% 
            extract("sid","sid","(.*)\\.") %>%
            extract("iadf",c("adf_ref","adf_alt1"),"(.*),(.*)") 
        tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% 
            extract("sid","sid","(.*)\\.") %>%
            extract("iadr",c("adr_ref","adr_alt1"),"(.*),(.*)") 
    }
    if(length(alt)==2){
        tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iad",c("ad_ref","ad_alt1","ad_alt2"),"(.*),(.*),(.*)") 
        tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadf",c("adf_ref","adf_alt1","adf_alt2"),"(.*),(.*),(.*)") 
        tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
            extract("iadr",c("adr_ref","adr_alt1","adr_alt2"),"(.*),(.*),(.*)") 
    }
    if(length(alt)>2){
        cat("> 2 alternative allele, skipped!\n")
        next
    }
    
    tmp_dt <- tmp.gt %>% left_join(.,tmp.gq, by = "sid") %>% left_join(.,tmp.dp, by="sid") %>%
        left_join(.,tmp.ad, by="sid") %>% left_join(.,tmp.adr, by="sid") %>% 
        left_join(.,tmp.adf, by="sid") 
    tmp_dt <- tmp_dt %>% mutate_at(names(tmp_dt)[7:ncol(tmp_dt)], as.integer) %>% 
        as.data.table  
    
    jalt = 1
    for(mu in alt){
        adcol = paste0("ad_alt",jalt)
        adrcol = paste0("adr_alt",jalt)
        adfcol = paste0("adf_alt",jalt)
        jalt = jalt + 1
        cdt <- tmp_dt[get(adcol)!=0]
        # to ensure non-focals purity, all focals in cdt should meet following filtering
        filter_in_rows = vector()
        for(r in 1:nrow(cdt)){
            cid = cdt[r,sid]
            # "Candidate mutations must be present on both the forward and reverse strand in the offspring (ADF, ADR > 0)."
            if(!(cdt[[r,adrcol]] > 0 && cdt[[r,adfcol]] > 0)) next
            # focal child ALT count filter
            if(!(cdt[[r,adcol]] >= MIN_ALT)) next # We don't half minimum alt even if in males
            # allelic balance
            alti <- cdt[[r, adcol]]
            ab <- alti/(alti + cdt[r,ad_ref])
            if (cid %in% male_offspring){
                # focal child GQ and DP filter
                if(!((cdt[r,igq] >= MIN_GQ) && (cdt[r, idp] %between% c(MIN_DP/2, MAX_DP/2)))) next
                if(ab!=1) next
            }else{
                if(!((cdt[r,igq] >= MIN_GQ) && (cdt[r, idp] %between% c(MIN_DP, MAX_DP)))) next
                if(!(ab %between% c(AB, 1-AB))) next
                # check father for female offspring X
                if(!(tmp_dt[sid=='father',igq] >= MIN_GQ) && (tmp_dt[sid=='father',idp] %between% c(MIN_DP/2, MAX_DP/2))) next
            }
            filter_in_rows <- c(filter_in_rows, r)
        }
        if ((length(filter_in_rows) >= nrow(cdt)-MAX_IMPURITY_SAMPLE) && (length(filter_in_rows) >=1)){
            if(all(cdt[!filter_in_rows, get(adcol)] <= MAX_IMPURITY_READ)){
                mvdt_x <- rbind(mvdt_x, cdt[filter_in_rows,1:5])
            }
        }
    }
}



############################### Y chromosomes ##################

# whatever male or female offspring, parents should be:
ay <- aa[CHROM %in% Y_CHR]
mvdt_y <- data.table()
if(nrow(ay)!=0){
    ay <- ay[checkAD(father.AD)]
    # asterisk indicates deletion in gatk genotype
    ay <- ay[(!father.GT %like% "\\*")]
    # male offspring only need filter mother
    mv_y <- ay[father.DP %between% c(MIN_DP/2, MAX_DP/2) & father.GQ >=MIN_GQ]
    pb3 <- progress_bar$new(
        format = '[:bar] :current/:total(:percent), :elapsed',
        total = nrow(mv_y), clear = FALSE, width = 80
    ) 

    for(i in 1:nrow(mv_y)){
        pb3$tick()
        tmp <- mv_y[i,]
        ref <- tmp[1,REF]
        #refGT <- paste0(ref,"/",ref)
        alt <- stringr::str_split(tmp[1,ALT],",")[[1]]
        #altGT <- paste0(alt,"/",alt) # for males, should be alt homo !!!!!!!
        tmp.gt <- tmp[,.SD,.SDcols=c("CHROM","POS","REF","ALT", grep(".*GT$", names(mv_y), value=TRUE))]
        tmp.gt <- tmp.gt %>% gather("sid","igt",5:(SAMPLE_N+4)) %>% 
            extract("sid","sid","(.*)\\.") %>% as.data.table
        tmp.dp <- tmp[,.SD,.SDcols= grep(".*DP$", names(mv_y), value=TRUE)]
        tmp.dp <- tmp.dp %>% gather("sid","idp",1:all_of(SAMPLE_N)) %>% 
            extract("sid","sid","(.*)\\.") %>% as.data.table
        tmp.gq <- tmp[,.SD,.SDcols= grep(".*GQ$", names(mv_y), value=TRUE)]
        tmp.gq <- tmp.gq %>% gather("sid","igq",1:all_of(SAMPLE_N)) %>% 
            extract("sid","sid","(.*)\\.") %>% as.data.table
        tmp.ad <- tmp[,.SD,.SDcols= grep(".*AD$", names(mv_y), value=TRUE)]
        tmp.adf <- tmp[,.SD,.SDcols= grep(".*ADF$", names(mv_y), value=TRUE)]
        tmp.adr <- tmp[,.SD,.SDcols= grep(".*ADR$", names(mv_y), value=TRUE)]
        if(length(alt)==1){
            tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iad",c("ad_ref","ad_alt1"),"(.*),(.*)") 
            tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iadf",c("adf_ref","adf_alt1"),"(.*),(.*)") 
            tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iadr",c("adr_ref","adr_alt1"),"(.*),(.*)") 
        }
        if(length(alt)==2){
            tmp.ad <- tmp.ad %>% gather("sid","iad",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iad",c("ad_ref","ad_alt1","ad_alt2"),"(.*),(.*),(.*)") 
            tmp.adf <- tmp.adf %>% gather("sid","iadf",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iadf",c("adf_ref","adf_alt1","adf_alt2"),"(.*),(.*),(.*)") 
            tmp.adr <- tmp.adr %>% gather("sid","iadr",1:all_of(SAMPLE_N)) %>% extract("sid","sid","(.*)\\.") %>%
                extract("iadr",c("adr_ref","adr_alt1","adr_alt2"),"(.*),(.*),(.*)") 
        }
        if(length(alt)>2){
            cat("> 2 alternative allele, skipped!\n")
            next
        }
        
        tmp_dt <- tmp.gt %>% left_join(.,tmp.gq, by = "sid") %>% left_join(.,tmp.dp, by="sid") %>%
            left_join(.,tmp.ad, by="sid") %>% left_join(.,tmp.adr, by="sid") %>% 
            left_join(.,tmp.adf, by="sid") 
        tmp_dt <- tmp_dt %>% mutate_at(names(tmp_dt)[7:ncol(tmp_dt)], as.integer) %>% 
            as.data.table  
        
        jalt = 1
        for(mu in alt){
            adcol = paste0("ad_alt",jalt)
            adrcol = paste0("adr_alt",jalt)
            adfcol = paste0("adf_alt",jalt)
            jalt = jalt + 1
            cdt <- tmp_dt[get(adcol)!=0]
            if(cdt[,.N] == 0) next
            filter_in_rows = vector()
            for(r in 1:nrow(cdt)){
                # "Candidate mutations must be present on both the forward and reverse strand in the offspring (ADF, ADR > 0)."
                if(!(cdt[[r,adrcol]] > 0 && cdt[[r,adfcol]] > 0)) next
                # focal child GQ and DP filter
                if(!((cdt[r,igq] >= MIN_GQ) && (cdt[r, idp] %between% c(MIN_DP/2, MAX_DP/2)))) next
                # focal child ALT count filter
                if(!(cdt[[r,adcol]] >= MIN_ALT)) next # We don't half minimum alt even if in males
                # focal child pure sample
                alti <- cdt[[r, adcol]]
                ab <- alti/(alti + cdt[r,ad_ref])
                if(ab!=1) next
                filter_in_rows <- c(filter_in_rows, r)
                
            }
            if ((length(filter_in_rows) >= nrow(cdt)-MAX_IMPURITY_SAMPLE) && (length(filter_in_rows) >=1)){
                if(all(cdt[!filter_in_rows, get(adcol)] <= MAX_IMPURITY_READ)){
                    mvdt_y <- rbind(mvdt_y, cdt[filter_in_rows,1:5])
                }
            }
        }
    }
}



mv_all <- rbind(mvdt_auto, mvdt_x) %>% rbind(., mvdt_y)
mv_all <- mv_all[!is.na(CHROM)]
##########################################
### cross family check
#VARIANTS_FAM_DIR="/data/home/ywang120/myData/bbsrc/idata/denovo_mutations/dmel"

variants_file <- list.files(path = VARIANTS_FAM_DIR, pattern = paste0(SPECIES, "_[0-9A-Z]+_allsample.snp.table.gz"),
                               recursive = TRUE, full.names = TRUE)
cat("Cross family variants check:\n")
cat(paste(variants_file, collapse='\n'))
cat('\n')

vdf <- data.table()

for(vv in variants_file){
    fam <- stringr::str_split(basename(vv),'_')[[1]][2]
    tmp <- fread(vv, header=T, sep='\t')
    tmp <- tmp[,1:4]
    tmp$fam <- fam
    vdf <- rbind(vdf, tmp)
}

mv_all$cross_fam_check <- 'xxx'
for(i in 1:nrow(mv_all)){
    chr = mv_all[i, CHROM]
    pos = mv_all[i, POS]
    alt = mv_all[i, ALT]
    tmp <- vdf[CHROM==chr & POS==pos]
    tmp <- tmp[fam!=FAM]
    if(nrow(tmp)!=0 ){
        # print(i)
        # break
        ifam <- paste(tmp$fam, collapse=',')
        alts <-  paste(tmp$ALT, collapse=',') %>% stringr::str_split(.,',')
        alts <- alts[[1]]
        if(alt %in% alts){
            mv_all[i,cross_fam_check:=ifam]
        }   
    }
}

mv_all <- mv_all[cross_fam_check=='xxx', 1:5]

outdf <- left_join(mv_all, aa, by = c('CHROM', 'POS', 'REF', 'ALT'))
# formating output
outdf <- outdf %>% tidyr::unite('IGV_ID',CHROM, POS, sep=':', remove=FALSE) %>%
    dplyr::select(IGV_ID,CHROM,POS,REF,ALT,sid) %>% 
    cbind(.,dplyr::select(outdf,ends_with('AD'))) %>% 
    cbind(.,dplyr::select(outdf,ends_with('GT'))) %>%
    cbind(.,dplyr::select(outdf,ends_with('GQ'))) %>%
    cbind(.,dplyr::select(outdf,ends_with('ADF'))) %>%
    cbind(.,dplyr::select(outdf,ends_with('ADr'))) 

fwrite(outdf, outfile, col.names=T, row.names=F, sep="\t", quote=F)
