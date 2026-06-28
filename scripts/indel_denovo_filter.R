#!/usr/bin/env Rscript

library("data.table")
library("dplyr")
library("argparse")

parser <- ArgumentParser()
parser$add_argument("--infile", help="input file with relevant annotation ")
parser$add_argument("--outfile", help="ouput file with condidate donovo")
parser$add_argument("--pedfile", help="pedigree file, all samples from one family!")
parser$add_argument("--chrfile", help="chromosome to be analysed")
parser$add_argument("--mindp", help="minimum read depth", default=10, type='integer')
parser$add_argument("--maxdp", help="maximum read depth", default=150, type='integer')
parser$add_argument("--mingq", help="minimum genotype quality", default=50, type='integer')
parser$add_argument("--minab", help="allelic balance", default=0.2, type='double')
parser$add_argument("--minalt", help="minimum read count for the alternates", default=5, type='integer')
parser$add_argument("--famdir", help="eg: /data/home/ywang120/myData/bbsrc/idata/denovo_mutations/dmel")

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

IMPURITY_SAMPLES = 2
IMPURITY_READS = 1
# MIN_DP = 10
# MAX_DP = 150
# MIN_GQ = 50 
# MIN_ALT = 5
# AB = 0.2

#########################################

chr <- fread(chrfile, header=F, sep=',')
auto_chr <- chr[V1=='AUTO', V2]
X_chr = chr[V1=='X', V2]
Y_chr = chr[V1=='Y', V2]
X_male_prop = 0.5 # denovo in male offspring should have >=100% ALT reads,
# but that's too strict for indels. Some may regard as soft-clip
# we choose 0.5, which will remove the candidate of  the same proportion as that in autosomes


#########################################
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
sample_n <- nrow(ped) + 2

SPECIES = stringr::str_split(basename(pedfile),'_')[[1]][1]
FAM = stringr::str_split(stringr::str_split(basename(pedfile),'_')[[1]][2],'\\.')[[1]][1]

#########################################

aa <- fread(infile, header=T, sep="\t")
names(aa) <- stringr::str_replace_all(names(aa), ms, "mother")
names(aa) <- stringr::str_replace_all(names(aa), fs, "father")

# autosome filtering
a_auto <- aa[CHROM %in% auto_chr]
# filter parents:  depth, genotype quality, purity
a_auto <- a_auto[mother.NR %between% c(MIN_DP, MAX_DP)  & mother.NV==0 &
                 father.NR %between% c(MIN_DP, MAX_DP)  & father.NV==0]

# filter alt count
alt_count_filter <- a_auto  %>% select(ends_with('.NV')) %>% apply(., 1, function(x) any(x>=MIN_ALT)) 
a_auto <- a_auto[alt_count_filter] 

# impurity alt_count < MIN_ALT
impurity_count <- a_auto %>%  select(ends_with('.NV')) %>% apply(., 1, function(x) sum(x>0 & x<MIN_ALT))
a_auto <- a_auto[impurity_count <= IMPURITY_SAMPLES]

# impyrity sample should not have reads higher than IMPURITY_REDS
check_impurity_read <- function(x){
    x <- x[x>0 & x<MIN_ALT]
    if(length(x)==0) return(TRUE)
    if(any(x>IMPURITY_READS)){return(FALSE)}
    else{
        return(TRUE)
    }
}

impurity_read <- a_auto %>%  select(ends_with('.NV')) %>% apply(., 1, check_impurity_read)
a_auto <- a_auto[impurity_read]

# filter allelic balance
filterAB <- function(x){
    x <- x[x!=0 & !is.na(x)]
    if(all(x %between% c(AB, 1-AB))) {return(TRUE)}
    else {return(FALSE)}
}

alt1 <- a_auto[,.SD,.SDcols=grep(".*NV$", names(a_auto), value=TRUE)] %>% as.matrix()
alt1[alt1 <= IMPURITY_READS] <- 0
dp1 <-  a_auto[,.SD,.SDcols=grep(".*NR$", names(a_auto), value=TRUE)] %>% as.matrix()
dp1[!dp1 %between% c(MIN_DP, MAX_DP)] <- 0
ab1 <- alt1/dp1
AB_filter <- apply(ab1,1,filterAB)
a_auto <- a_auto[AB_filter]

# filter GQ
gq_mat <- a_auto[,.SD,.SDcols=grep(".*GQ$", names(a_auto), value=TRUE)] %>% as.matrix()
alt_mat <- a_auto[,.SD,.SDcols=grep(".*NV$", names(a_auto), value=TRUE)] %>% as.matrix()
alt_mat[alt_mat <= IMPURITY_READS] <- 0
alt_mat[,'father.NV'] <- 1
alt_mat[,'mother.NV'] <- 1
alt_mat[alt_mat>=1] <- 1
candidate_gq <- alt_mat * gq_mat
filterGQ <- function(x){
    x <- x[x!=0 & !is.na(x)]
    if(all(x >= MIN_GQ)) {return(TRUE)}
    else {return(FALSE)}
}

GQ_filter <- apply(candidate_gq,1,filterGQ)
denovo_auto <- a_auto[GQ_filter]



#######################################################################################
# X chromosome
ax <- aa[CHROM %in% X_chr]
ax <- ax[mother.NR %between% c(MIN_DP, MAX_DP)  & mother.NV==0 & mother.GQ >= MIN_GQ &
         father.NV == 0]

# filter alt count
alt_count_filter <- ax %>% select(ends_with('.NV')) %>% apply(., 1, function(x) any(x>=MIN_ALT)) 
ax <- ax[alt_count_filter] 


# impurity alt_count < MIN_ALT
impurity_count <- ax %>% select(ends_with('.NV')) %>% apply(., 1, function(x) sum(x>0 & x<MIN_ALT))
ax <- ax[impurity_count <= IMPURITY_SAMPLES]

# impyrity sample should not have reads higher than IMPURITY_REDS
impurity_read <- ax %>% select(ends_with('.NV')) %>% apply(., 1, check_impurity_read)
ax <- ax[impurity_read]

AD_AB_filter <- rep(FALSE, nrow(ax))
for(i in 1:nrow(ax)){
    nv <- ax[i,] %>% select(ends_with('.NV')) 
    t1 <- nv %>% apply(.,1,function(x) x >= MIN_ALT) %>% which() # change > to >=
    candidates_offspring <- stringr::str_replace_all(names(nv)[t1], '.NV','')
    nr <- ax[i,] %>% select(ends_with('.NR'))
    gq <- ax[i,] %>% select(ends_with('.GQ'))
    filter_in = 0
    for(cc in t1){
        candidate_offspring <- stringr::str_replace_all(names(nv)[cc], '.NV','')
        if(candidate_offspring  %in% female_offspring){
            ## nr[[1,father.NR]] %between% c(MIN_DP/2, MAX_DP/2) # not necessary to check father's depth
            if(!(nr[[cc]]  %between% c(MIN_DP, MAX_DP))) next # check depth
            if(!((nv[[cc]]/nr[[cc]]) %between% c(AB, 1-AB))) next # check AB
            if(!(gq[[cc]] >= MIN_GQ)) next 
            filter_in = filter_in + 1
        }else{
            if(!(nr[[cc]]  %between% c(MIN_DP/2, MAX_DP/2))) next
            if(!((nv[[cc]]/nr[[cc]]) >= X_male_prop)) next # check AB
            if(!(gq[[cc]] >= MIN_GQ)) next 
            filter_in = filter_in + 1
        }
    }
    if(filter_in == length(t1)){
        AD_AB_filter[i] <- TRUE
    } 
}


denovo_X <- ax[AD_AB_filter]




# Ingore Y-chr if exists
# #######################################################################################
# # Y chromosome
# ay <- aa[CHROM %in% Y_chr]

# ay <- ay[father.NR %between% c(MIN_DP/2, MAX_DP/2)  & mother.NV==0 &
#          father.NV == 0]
# denovo_ay <- data.table()
# # For male offspring
# if(nrow(ay) !=0){
#     ay$zeroAlt <- ay[,rowSums(.SD==0),.SDcols=grep(".*NV$", names(ay), value=TRUE)]
#     ay <- ay[zeroAlt==(sample_n - 1)]
#     ay$altCount <- ay[,rowSums(.SD),.SDcols=grep(".*NV$", names(ay), value=TRUE)]
#     ay <- ay[altCount >= MIN_ALT ]
#     if(nrow(ay)!=0){
#         for(i in 1:nrow(ay))
#         {
#             tmp <- ay[i,]
#             nr <- tmp[,.SD, .SDcols=c("CHROM","POS", "REF","ALT", grep(".*NR",names(tmp), value=TRUE))] %>% 
#                 tidyr::gather("sid","NR",5:ncol(.)) %>% tidyr::extract("sid","sid","(.*).NR")
#             nv <- tmp[,.SD, .SDcols=c("CHROM","POS", "REF","ALT", grep(".*NV",names(tmp), value=TRUE))] %>% 
#                 tidyr::gather("sid","NV",5:ncol(.)) %>% tidyr::extract("sid","sid","(.*).NV")
#             rv <- nr %>% dplyr::left_join(.,nv[,c("sid","NV")], by = "sid") %>% mutate(ab=NV/NR) %>%
#                 filter(ab!=0)
#             if(nrow(rv)> 1) stop("Impurity samples!")
#             if(rv[1,"sid"] %in% female_offspring) next
#             if(rv[1,"ab"] < X_male_prop) next 
#             denovo_ay <- rbind(denovo_ay, tmp)
#         }
#     }
# }

# denovo_XY <- rbind(denovo_X, denovo_ay)
denovo <- rbind(denovo_auto, denovo_X)

##############################################
##########################################
### cross family check
#VARIANTS_FAM_DIR="/data/home/ywang120/myData/bbsrc2/idata/denovo_mutations/dsuz"

variants_file <- list.files(path = VARIANTS_FAM_DIR, pattern = paste0("^", SPECIES, "_[0-9A-Z]+_platypus_indels_biallelic.table.gz"),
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

denovo$cross_fam_check <- 'xxx'
for(i in 1:nrow(denovo)){
    chr = denovo[i, CHROM]
    pos = denovo[i, POS]
    alt = denovo[i, ALT]
    tmp <- vdf[CHROM==chr & POS==pos]
    tmp <- tmp[fam!=FAM]
    if(nrow(tmp)!=0 ){
        # print(i)
        # break
        ifam <- paste(tmp$fam, collapse=',')
        alts <-  paste(tmp$ALT, collapse=',') %>% stringr::str_split(.,',')
        alts <- alts[[1]]
        if(alt %in% alts){
            denovo[i,cross_fam_check:=ifam]
        }   
    }
}

denovo <- denovo[cross_fam_check=='xxx', 1:4]

outdf <- left_join(denovo, aa, by = c('CHROM', 'POS', 'REF', 'ALT'))
# formating output
outdf <- outdf %>% tidyr::unite('IGV_ID',CHROM, POS, sep=':', remove=FALSE) %>%
    dplyr::select(IGV_ID,CHROM,POS,REF,ALT) %>% 
    cbind(.,dplyr::select(outdf,ends_with('NV'))) %>% 
    cbind(.,dplyr::select(outdf,ends_with('NR'))) %>%
    cbind(.,dplyr::select(outdf,ends_with('GQ'))) 

fwrite(outdf, outfile, col.names=T, row.names=F, sep="\t", quote=F)

