#!/usr/bin/env Rscript

# Randomly select sites along reference genome
# random samples, random chromosome, random position

library("data.table")
library("dplyr")
library("argparse")
library("progress")
parser <- ArgumentParser()
#parser$add_argument("--ref_fai", help="reference genome index file in fasta.fai format")
parser$add_argument("--outfile", help="output file: a table where mutations will be created")
parser$add_argument("--pedfile", help="pedigree file, all samples from one family")
parser$add_argument("--chrfile", help="comma-separated file about chromosomes")
parser$add_argument("--sample_size", help="the total number of mutations to be created", default=100000, type='integer')
parser$add_argument("--min_contig_length", help="the minimum length of contig in the reference genome to sample", default=10000, type='integer')
parser$add_argument("--pos_dist", help="the minimum distance between two mutations in each sample", 
                    default=600, type='integer')

args <- parser$parse_args()
#ref_file <- args$ref_fai # ref_file = '/data/home/ywang120/myData/PeterData/reference_genome/dmel_r5.44/dmel-all-chromosome-r5.44.fasta.fai'
ped_file <- args$pedfile # ped_file = '/data/home/ywang120/myData/PeterData/main_pipeline/idata/ped/dmel_fam1.ped'
chr_file <- args$chrfile
out_file <- args$outfile

sample_size = args$sample_size
min_contig = args$min_contig_length
pos_dist = args$pos_dist

#chr_list = c('2L', '2R', '3L', '3R', 'X')
options(scipen=999) # void scentific notation for pos
#############################


Rcpp::cppFunction('
    int my_pos(const std::string & sampleid, const std::vector<int> & posInd, 
                const std::vector<int> & posFam, const int & chr_len, const int & pos_dist)
    {
        int ss = 200; // assume no contig less than 400bp
        int ee = chr_len - 200;
        int pos = my_sample(ss, ee);
        int i = 0;
        while(true)
        {
            if(i > 1000){return 0;}
            if(posInd.size()!=0){
                int overlap = 0;
                for(int e:posInd)
                {
                    if(pos < e + pos_dist && pos > e - pos_dist) {overlap = 1; break;}
                }
                if(overlap==1){pos = my_sample(ss, ee);i++;continue;}
            }
            // check pos in other offspring
            if(posFam.size()!=0){
                int samepos = 0;
                for(int h:posFam)
                {
                    if(pos==h){samepos=1;break;}
                }
                if(samepos==1){pos = my_sample(ss, ee);i++;continue;}
            }
            return pos;
        }
    }
    ',
    includes = {'int my_sample(int min, int max)
    {
        static bool first = true;
        if(first)
        {
            srand(time(NULL));
            first  = false;
        }
        return min + rand()%((max+1)-min);
    }'})

# getPos <- function(sampleid, current_dt, chr_len){
#     ss = 100
#     ee = chr_len - 100 # assuming not contig length < 200
#     pos <- sample(ss:ee, 1) 
#     i = 1
#     while(TRUE){
#         # There should be no created mutation in the same sample and the same region.
#         nn <- current_dt[ipos %between% c(pos - pos_dist, pos + pos_dist) &  sid==sampleid,.N]
#         # although the pipeline can detect non-biallelic mutations,
#         # we avoid the mutations at the same site in the simulation
#         oo <- current_dt[ipos == pos,.N]
#         if(nn==0 & oo == 0){
#             return(pos)
#         }
#         pos <- sample(ss:ee, 1)
#         i = i + 1
#         if(i>1000) {return(0)} # avoid dead loop
#     }
# }


##############################

ped <- fread(ped_file, header=F, sep='\t')
ms <- unique(ped$V4)
if(length(ms)!=1){
    stop('PED: samples are NOT from the same mother!')
}
fs <- unique(ped$V3)
if(length(fs)!=1){
    stop('PED: samples are NOT from the same father!')
}

chr <- fread(chr_file, header=F, sep=',')
chr_list <- chr[V1 %in% c('AUTO', 'X'), V2]



male_offspring <- ped[V5==1, V2]
female_offspring <- ped[V5==2, V2]
sample_list <- c(male_offspring, female_offspring)

fa <- chr %>% filter(V3>=min_contig) %>% filter(V2 %in% chr_list) %>%
    mutate(prop=V3/sum(V3))

###########################

randsite <- data.table(sid = sample(sample_list, size=sample_size, replace = T),
                       snpidx = 1:sample_size,
                       ichr = sample(fa$V2, size=sample_size, prob=fa$prop, replace = T),
                       ipos = rep(0, sample_size))
pb <- progress_bar$new(
    format = '[:bar] :current/:total(:percent), :elapsed',
    total = sample_size, clear = FALSE, width = 80
) 
for(i in 1:sample_size){
    #print(i)
    pb$tick()
    sampleid <- randsite$sid[i]
    chr <- randsite$ichr[i]
    # pos <- getPos(sampleid, randsite[ichr==chr], fa[V1==chr,V2])
    indpos <- randsite[ichr==chr & sid==sampleid & ipos!=0, ipos]
    fampos <- randsite[ichr==chr & ipos!=0, ipos]
    chr_len <- fa[V2==chr,V3]
    pos <- my_pos(sampleid, indpos, fampos, chr_len, pos_dist)
    randsite[snpidx==i, ipos:=pos]
}

failed_sampling <- randsite[ipos==0,.N]
cat('\n', failed_sampling, ' sites are failed and removed.\n')
randsite <- randsite[ipos!=0]
fwrite(randsite, out_file, row.names=F, col.names=T, sep='\t')