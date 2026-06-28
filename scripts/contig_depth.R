library(data.table)
library(ggplot2)
library(dplyr)
chrfile = "/data/home/ywang120/myData/bbsrc2/idata/call_variants/dsuz/chromosome.config"
bamqcPATH = '/data/home/ywang120/myData/bbsrc2/idata/call_variants/dsuz/fam31' 
MIN_LEN = 1000000


ffs = list.files(path=bamqcPATH, pattern = 'genome_results.txt',  
    recursive = TRUE, full.names = TRUE)
ffs <- ffs[stringr::str_detect(ffs,'noDup')]





chr <- fread(chrfile, sep=',', header=F) %>%
    setNames(c('chrType','V1'))

bb <- data.table()
for(ff in ffs){
    print(ff)
    sid <- stringr::str_extract(ff,'sid_d..._.._...sort.noDup') %>%
        stringr::str_remove(.,'.sort.noDup') %>% 
        stringr::str_remove(.,'sid_')
    aa <- readLines(ff)
    a1 <- data.table()
    for(ll in aa){
        if(stringr::str_starts(ll,'\tcontig_')){
            tmp <- read.table(textConnection(ll))
            a1 <- rbind(a1, tmp)
        }
    }
    a1 <- a1 %>% arrange(-V2) %>% mutate(iid=1:nrow(a1)) %>%
        left_join(.,chr,by='V1') %>% filter(V2>=MIN_LEN) %>% 
        mutate(SID=sid)
    bb <- rbind(bb, a1)
}
ggplot(data=bb) + geom_point(aes(x=iid, y=V4, col=chrType)) +
    scale_y_continuous(name='median depth', limits = c(0,150)) +
    facet_grid(.~SID)