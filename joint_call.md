
# Parental Joint Call

## New call without phasing

Call variants for all the parental samples. We use bcftools to call for speed and consistency.
However, phasing info could not be retained in the variant files.

```bash
SPECIES='dmeU'
cd /data/home/ywang120/myData/bbsrc2/idata/call_variants/${SPECIES}

mkdir parental_joint && cd parental_joint

changeHeader() {
    tt=$(basename ${1})
    t1=${tt%%.*}
    sid=${t1/sid_/}
    ssid=${sid##*_}
    echo $sid $ssid
    samtools view -H ${1} > ${sid}.new_header
    sed -i -e "s/ID:${ssid}/ID:${sid}/g"  -e "s/SM:${ssid}/SM:${sid}/g"  ${sid}.new_header
    samtools reheader  ${sid}.new_header ${1} > ${sid}.new_header.bam
}

export -f changeHeader

find .. -name '*0.sort.noDup.bam' | parallel -j 4 changeHeader

ls *bam | parallel samtools index 

##########
## joint call with bcftools
export REF=$(find /data/home/ywang120/myData/bbsrc2/idata/input_dat/ref_genome/ -name "ref_${SPECIES}.fna")
find . -regex '.*new_header.bam$' | sort -k1 > bam.list
# create samples list
awk 'BEING{OFS="\t"}{split($0,a,"."); split(a[2],b,"\\/")}{print b[2],substr(b[2],length(b[2])-1,1)}' bam.list | sort -k1 > samples.config


callByChr() {
    echo ${1}
    bcftools mpileup -Ou --fasta-ref ${REF} -a DP,AD,ADF,ADR --max-depth 250 --min-MQ 20 --regions ${1} \
        --bam-list bam.list | \
        bcftools call -mv -Ob -f GQ \
        --ploidy-file  ../ploidy.config \
        --samples-file samples.config \
        -o temp_${1}.bcf
    bcftools view temp_${1}.bcf | bgzip > temp_${1}.vcf.gz
}

export -f callByChr
cut -d"," -f2 ../chromosome.config | parallel -j 12 callByChr

bcftools concat -Ou $(ls -v temp_*vcf.gz) | bcftools sort -Oz -o ${SPECIES}_parental.vcf.gz
tabix -p vcf ${SPECIES}_parental.vcf.gz

ls -v temp_*vcf.gz | xargs rm
ls -v temp_*bcf | xargs rm
ls *new_header | xargs rm
ls *bam | xargs rm
ls *bam.bai | xargs rm

# conda activate gatkspark
vcftools --gzvcf ${SPECIES}_parental.vcf.gz --min-alleles 2 --max-alleles 2  --remove-indels \
    --remove-filtered-all  --minGQ 20 --recode --stdout | \
    bgzip -c > ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz
tabix -p vcf ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz


# ## calculate pi
# vcftools --gzvcf ${SPECIES}_parental.vcf.gz --site-pi  --out nucleotide_diversity
vcftools --gzvcf ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz --window-pi 10000 \
    --out ${SPECIES}_parental_biallelic_snp_GQ20_nuclDiv_win10k

vcftools --gzvcf ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz --TajimaD 10000 \
    --out ${SPECIES}_parental_biallelic_snp_GQ20_TajimaD_win10k
```

## bcftools merge

```bash
SPECIES='dput'
cd /data/home/ywang120/myData/bbsrc2/idata/call_variants/${SPECIES}/parental_joint

find /data/home/ywang120/myData/bbsrc2/idata/recomb/${SPECIES} -name "*_allsample.snp.biallelic.GQ20.phased.vcf.bgz" > phased_bam.list

for ff in $(cat phased_bam.list);do
    sid=$(basename ${ff/_allsample.snp.biallelic.GQ20.phased.vcf.bgz/})
    parents=$(zgrep -m 1 '^#C' ${ff} | cut -f 10,11 | sed 's/\s\+/,/g') # assume first two samples are parents in vcf
    echo ${sid}
    bcftools view -s ${parents} ${ff} -Oz -o tmp_parents_${sid}.vcf.gz
    tabix -p vcf tmp_parents_${sid}.vcf.gz
done

ls tmp_parents_*vcf.gz > phased_bam_parents.list
bcftools merge -m all -0 -l phased_bam_parents.list -Oz -o ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased.vcf.gz
tabix -p vcf ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased.vcf.gz

ls tmp_parents_* | xargs rm
ls phased_bam* | xargs rm
# bcftools view -s dmel_1B1_M0,dmel_1B1_F0 fam1B1/dmel_1B1_allsample.snp.biallelic.GQ20.phased.vcf.bgz -Oz -o aa.vcf.gz
# tabix -p vcf aa.vcf.gz
# -i 'DP:avg,RO:avg,AO:avg'  -o merged.vcf --file-list merge.fofn

# vcftools --gzvcf ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased.vcf.gz --window-pi 10000 \
#     --out ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased_nuclDiv_win10k

# vcftools --gzvcf ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased.vcf.gz --TajimaD 10000 \
#     --out ${SPECIES}_parental_biallelic_snp_GQ20_bcftoolsMergedPhased_TajimaD_win10k




```




## Relatedness


```shell

SPECIES='dsub'
cd /data/home/ywang120/myData/bbsrc2/idata/call_variants/${SPECIES}/parental_joint

# conda activate gatkspark

# plink may only works for chr: 1,2,3...22
# select the first 22 contigs and only keep autosomes
bcftools view ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz \
    --regions $(head -10 ../chromosome.config | grep 'AUTO' | cut -d ',' -f2 | paste -s -d',') | \
    bgzip -c > ${SPECIES}_parental_biallelic_snp_GQ20_majorAUTO.vcf.gz
# tabix -p vcf ${SPECIES}_parental_biallelic_snp_GQ20_majorAUTO.vcf.gz

zcat ${SPECIES}_parental_biallelic_snp_GQ20_majorAUTO.vcf.gz | sed -e 's/^contig_//g' | \
    gzip > ${SPECIES}_parental_biallelic_snp_GQ20_majorAUTO_rename.vcf.gz

plink --vcf ${SPECIES}_parental_biallelic_snp_GQ20_majorAUTO_rename.vcf.gz --make-bed \
    --const-fid 0 --recode -out ${SPECIES}

# edit .fam file to make family ID (the first column) unique
mv ${SPECIES}.fam  ${SPECIES}.old.fam
awk '$1=$2' ${SPECIES}.old.fam > ${SPECIES}.fam
```


### KING


```bash
~/KING/king -b dsuz.bed --related --kinship
```

Relatedness heat plot

https://www.kingrelatedness.com/manual.shtml#RELATED
> Close relatives can be inferred fairly reliably based on the estimated kinship coefficients 
> as shown in the following simple algorithm: an estimated kinship coefficient 
> range >0.354, [0.177, 0.354], [0.0884, 0.177] and [0.0442, 0.0884] corresponds to 
> duplicate/MZ twin, 1st-degree, 2nd-degree, and 3rd-degree relationships respectively. 


```r
library(data.table)
library(dplyr)
library(ggplot2)
aa <- fread('king.kin0', header=TRUE, sep='\t') %>% select(2,4,8)

slevel <- unique(c(aa$ID1,aa$ID2))
aa$ID1 <- factor(aa$ID1, levels=slevel)
aa$ID2 <- factor(aa$ID2, levels=rev(slevel))

ggplot() + geom_tile(data=aa, aes(x=ID1,y=ID2, fill=Kinship)) +
    scale_fill_gradient(name='relatedness', low = "yellow", high = "red", na.value = NA, limits=c(-0.3,1.2)) +
    scale_x_discrete(name='') +
    scale_y_discrete(name='') + 
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.3))

ggsave('parents_relatedness_KING.pdf', width=8, height=6, unit='in')
```


### GCTA


```bash
conda activate gatkspark
gcta64  --bfile ${SPECIES} --maf 0.05 --make-grm  --out ${SPECIES}_gcta
```


Relatedness heat plot 

```r
#https://gcta.freeforums.net/thread/218/use-grm-check-relatedness
library(data.table)
library(ggplot2)
ss = 'dsub'

ReadGRMBin=function(prefix, AllN=F, size=4){
    sum_i=function(i){
        return((1+i)*i/2)
    }

    BinFileName=paste(prefix,".grm.bin",sep="")
    NFileName=paste(prefix,".grm.N.bin",sep="")
    IDFileName=paste(prefix,".grm.id",sep="")
    id = read.table(IDFileName)
    n=dim(id)[1]
    BinFile=file(BinFileName, "rb");
    grm=readBin(BinFile, n=n*(n+1)/2, what=numeric(0), size=size)
    NFile=file(NFileName, "rb");
    if(AllN==T){
    N=readBin(NFile, n=n*(n+1)/2, what=numeric(0), size=size)
    }
    else N=readBin(NFile, n=1, what=numeric(0), size=size)
    i=sapply(1:n, sum_i)
    return(list(diag=grm[i], off=grm[-i], id=id, N=N))
}


aa <- ReadGRMBin(paste0(ss, '_gcta'))

m <- matrix(NA, ncol = length(aa$diag), nrow = length(aa$diag))
# m[lower.tri(m)] <- aa$off  # WRONG CODE
# m[upper.tri(m)] <- t(m)[upper.tri(t(m))] # WRONG CODE
m[upper.tri(m)] <- aa$off
m[lower.tri(m)] <- t(m)[lower.tri(t(m))]
diag(m) <- aa$diag

dd <- expand.grid(y=ncol(m):1, x=1:nrow(m))

ggplot() + geom_tile(data=dd, aes(x=x,y=y, fill=c(m))) +
    scale_x_continuous(name='', breaks=seq(1,nrow(aa$id),1), labels=aa$id$V2, expand=c(0,0)) +
    scale_y_continuous(name='', breaks=seq(1,nrow(aa$id),1), labels=rev(aa$id$V2), expand=c(0,0)) +
    scale_fill_gradient(name='relatedness', low = "yellow", high = "red", na.value = NA, limits=c(-0.3,1.3)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.3)) 
ggsave(stringr::str_glue('parents_{ss}_relatedness_GCTA.pdf'), width=8, height=6, unit='in')
```


## Nucleotide Diversity 

### All Pi and Tajima's D

```bash
conda activate gatkspark
SPECIES='dpha'
cd ~/myData/bbsrc2/idata/call_variants/${SPECIES}/parental_joint

vcftools --gzvcf ${SPECIES}_parental_biallelic_snp_GQ20.vcf.gz --window-pi 10000 --out ${SPECIES}_nucDiversity_10k
vcftools --gzvcf ${SPECIES}_parental.vcf.gz --TajimaD 10000 --out ${SPECIES}_tajimaD_10k
```

```r
library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)
library(stringr)
SPECIES = 'dpha'
MIN_LEN = 2000000

chr_file = str_glue("/data/home/ywang120/myData/bbsrc2/idata/call_variants/{SPECIES}/chromosome.config")

# only for autosomes
chr <- fread(chr_file, header=FALSE, sep=',') %>% 
    filter(V3 >= MIN_LEN) %>% filter(V1 == 'AUTO')


aa <- fread(str_glue('{SPECIES}_nucDiversity_10k.windowed.pi'), header=TRUE, sep='\t') %>%
    filter(CHROM %in% chr$V2) %>%
    mutate(xx=1:nrow(.)) %>%
    extract(CHROM,'contigNO', 'contig_(.*)', remove=FALSE) %>%
    mutate(contigNO = as.numeric(contigNO)) 

bb <- fread(str_glue('{SPECIES}_tajimaD_10k.Tajima.D'), header=TRUE, sep='\t') %>%
    filter(CHROM %in% chr$V2) %>%
    mutate(xx=1:nrow(.)) %>%
    extract(CHROM,'contigNO', 'contig_(.*)', remove=FALSE) %>%
    mutate(contigNO = as.numeric(contigNO)) 

ggplot() + geom_point(data=bb, aes(x=xx,y=TajimaD, col=as.character(contigNO%%2))) +
    theme_bw() +
    theme(legend.position='none')
```

# Synonymous Nucleotide Diversity

for autosomes:

```bash
SPECIES='daff'
CHR="/data/home/ywang120/myData/bbsrc2/idata/call_variants/${SPECIES}/chromosome.config"
GTF=$(find /data/home/ywang120/myData/bbsrc2/idata/input_dat/ref_genome -regex ".*/anno_${SPECIES}.g.f")
cd /data/home/ywang120/myData/bbsrc2/idata/recomb/${SPECIES}

# split parental haps into multiple files, with one hap in each file
# use autosomes with length > 1Mb
for jj in $(find . -name ${SPECIES}_*parentalHaps.fa.gz);do
    echo ${jj}
    dir=${jj%_*}
    for chr in $(awk -F ',' '{if($3>1000000 && $1=="AUTO"){print $2}}' $CHR);do
        echo ${chr}
        samtools faidx ${jj} ${chr}_M0_h1 | sed "s/${chr}_M0_h1/${chr}/g" >> ${dir}_M0_h1.fa
        samtools faidx ${jj} ${chr}_M0_h2 | sed "s/${chr}_M0_h2/${chr}/g" >> ${dir}_M0_h2.fa
        # [[ ${chr} != 'X' ]] && samtools faidx ${jj} ${chr}_M0_h2  | sed "s/${chr}_M0_h2/${chr}/g" >> ${dir}_M0_h2.fa
        samtools faidx ${jj} ${chr}_F0_h1 | sed "s/${chr}_F0_h1/${chr}/g" >> ${dir}_F0_h1.fa
        samtools faidx ${jj} ${chr}_F0_h2 | sed "s/${chr}_F0_h2/${chr}/g" >> ${dir}_F0_h2.fa
    done
done


# select contigs match hap.fa file, otherwise error in gffread.
for chr in $(awk -F ',' '{if($3>1000000 && $1=="AUTO"){print $2}}' $CHR);do
    echo ${chr}
    awk -v cc=${chr} '{if($1==cc){print $0}}' ${GTF} >> tmp.gtf
done
# 
# https://www.biostars.org/p/488062/    in case of (e.g. dsub): "gffread Error: no valid ID found for GFF record"
# mv tmp.gtf tmp0.gtf
# awk '$3!="gene"' tmp0.gtf > tmp.gtf

for kk in $(find . -regex '.*/[dzsh]..._[A-Z0-9]*_.0_h..fa');do
    #echo ${kk}
    outfile=${kk/.fa/_cds.fas}
    gffread -g ${kk} -x ${outfile} tmp.gtf
    samtools faidx ${outfile}
done
```



Split CDS by gene

```bash

mkdir cds && cd cds
#using any cds.fas file to get the cds list.
find .. -name "*_h1_cds.fas" | head -1 | xargs -I {} grep '>' {} | sed 's/>//g' > cds.list

outcds() {
    #echo ${1}
    for cc in $(find .. -name "*_cds.fas");do
        tt=$(basename ${cc})
        hid=${tt/_cds.fas/}
        grep -q ${1} ${cc} && samtools faidx ${cc} ${1} | sed "s/${1}/${1}_${hid}/g"  | seqtk seq >> ${1}_CDS.fas
    done
}
export -f outcds
cat cds.list | parallel -j 24 outcds

```


```r
library(seqinr)
library(data.table) 
ffs = list.files(pattern='.*_CDS.fas')
ss = "dsub"
cal_ds <- function(ff){
    print(ff)
    tryCatch(
        {
        x = kaks(read.alignment(ff, format="fasta"),verbose=TRUE)
        pi_a <- mean(x$ka)
        pi_s <- mean(x$ks)
        pi_4d <- mean(x$a4+x$b4)
        ret <- data.table('transcript'=ff, 'Pi_s'=pi_s, 'Pi_a' = pi_a, 'Pi_4d'=pi_4d)
        return(ret)
        },
        error=function(error_message){
            ret <- data.table('transcript'=ff, 'Pi_s'=-9, 'Pi_a' = -9, 'Pi_4d'=-9)
            return(ret)
        }
    )
}

ret <- parallel::mclapply(ffs, cal_ds, mc.cores=12)


outdf <- do.call('rbind', ret)

aa <- outdf[Pi_s > 0 & Pi_s < 1]
aa[,kaks:=Pi_a/Pi_s]
#apply(aa[,2:4],2,mean)
apply(aa[,2:4],2,median)
fwrite(outdf, stringr::str_glue('{ss}_cds.div'), col.names=TRUE, row.names=FALSE, sep='\t', quote=FALSE)

```

```bash
rm *fas # remove temp files
cd ..
rm tmp.gtf

find . -name "*fas" | xargs rm
find . -name "*fas.fai" | xargs rm
```

===================

Summary all Nucdiv data

```R
setwd("/data/home/ywang120/myData/bbsrc2/idata/recomb")
library(data.table)
library(dplyr)

ffs <- list.files(pattern="...._cds.div", recursive=TRUE, full.names=TRUE)

aa <- data.table()

for(ff in ffs){
    ss = stringr::str_split(basename(ff),"_")
    ss = ss[[1]][1]
    tmp <- fread(ff, header=TRUE, sep='\t') %>%
        mutate(Species=ss)
    aa <- rbind(aa, tmp)
}


a1 <- aa[Pi_s > 0 & Pi_s < 1]

a1.summary <- a1[,.(Pi_s_median=median(.SD[, Pi_s], na.rm=TRUE),
        Pi_a_median=median(.SD[, Pi_a], na.rm=TRUE)), by=Species]


```






# All Samples Joint Call


```bash
SPECIES='dpse'
cd /data/home/ywang120/myData/bbsrc2/idata/call_variants/${SPECIES}

mkdir all_joint && cd all_joint

changeHeader() {
    tt=$(basename ${1})
    sid=${tt:4:11} # make sure this is correct
    #sid=${tt:4:10}
    ssid=${sid##*_}
    echo $ssid $sid
    samtools view -H ${1} > ${sid}.new_header
    sed -i -e "s/ID:${ssid}/ID:${sid}/g"  -e "s/SM:${ssid}/SM:${sid}/g"  ${sid}.new_header
    samtools reheader  ${sid}.new_header ${1} > ${sid}.new_header.bam
}

export -f changeHeader
find .. -name '*.sort.noDup.bam'  | parallel -j 8 changeHeader
ls *bam | parallel -j 4 samtools index 

##########
## joint call with bcftools
export REF=$(find /data/home/ywang120/myData/bbsrc2/idata/input_dat/ref_genome/ -name "ref_${SPECIES}.fna")
find . -regex '.*new_header.bam$' | sort -k1 > bam.list
# create samples list
awk 'BEING{OFS="\t"}{split($0,a,"."); split(a[2],b,"\\/")}{print b[2],substr(b[2],10,1)}' bam.list | sort -k1 > samples.config

callByChr() {
    echo ${1}
    bcftools mpileup -Ou --fasta-ref ${REF} -a DP,AD,ADF,ADR --max-depth 250 --min-MQ 20 --regions ${1} \
        --bam-list bam.list | \
        bcftools call -mv -Ob -f GQ \
        --ploidy-file  ../ploidy.config \
        --samples-file samples.config \
        -o temp_${1}.bcf
    bcftools view temp_${1}.bcf | bgzip > temp_${1}.vcf.gz
}
export -f callByChr
cut -d"," -f2 ../chromosome.config | parallel -j 28 callByChr


bcftools concat -Ou $(ls -v temp_*vcf.gz) | bcftools sort -Oz -o ${SPECIES}_all.vcf.gz
tabix -p vcf ${SPECIES}_all.vcf.gz

vcftools --gzvcf ${SPECIES}_all.vcf.gz --min-alleles 2 --max-alleles 2  --remove-indels \
    --remove-filtered-all  --minGQ 20 --recode --stdout | \
    bgzip -c > ${SPECIES}_all_biallelic_snp_GQ20.vcf.gz    
tabix -p vcf ${SPECIES}_all_biallelic_snp_GQ20.vcf.gz

ls -v temp_*vcf.gz | xargs rm
ls -v temp_*bcf | xargs rm
ls *new_header | xargs rm
ls *bam | xargs rm
ls *bam.bai | xargs rm
```



## Relatedness


```bash
# plink may only works for chr: 1,2,3...22
# select the first 22 contigs and only keep autosomes
bcftools view ${SPECIES}_all_biallelic_snp_GQ20.vcf.gz \
    --regions $(head -5 ../chromosome.config | grep 'AUTO' | cut -d ',' -f2 | paste -s -d',') | \
    bgzip -c > ${SPECIES}_all_biallelic_snp_GQ20_majorAUTO.vcf.gz
# tabix -p vcf ${SPECIES}_all_biallelic_snp_GQ20_majorAUTO.vcf.gz

zcat ${SPECIES}_all_biallelic_snp_GQ20_majorAUTO.vcf.gz | sed -e 's/^contig_//g' | \
    gzip > ${SPECIES}_all_biallelic_snp_GQ20_majorAUTO_rename.vcf.gz

plink --vcf ${SPECIES}_all_biallelic_snp_GQ20_majorAUTO_rename.vcf.gz --make-bed \
    --const-fid 0 --recode -out ${SPECIES}

# edit .fam file to make family ID (the first column) unique
mv ${SPECIES}.fam  ${SPECIES}.old.fam
awk '$1=$2' ${SPECIES}.old.fam > ${SPECIES}.fam
```

### KING

```bash
~/KING/king -b dsuz.bed --kinship #--related 
```

```r
library(data.table)
library(dplyr)
library(ggplot2)
ab <- fread('king.kin0', header=TRUE, sep='\t') %>% select(2,4,8)
# bb <- fread('king.kin', header=TRUE, sep='\t') %>% select(2,3,9)
# ab <- rbind(aa, bb)

# set self to 0.5 for plot
ab <- data.table(ID1=ab$ID2, ID2=ab$ID1, Kinship=ab$Kinship) %>% rbind(.,ab)

ab <- data.table(ID1=unique(ab$ID1), ID2=unique(ab$ID1), Kinship=0.5) %>% rbind(., ab)

ab[Kinship<0, Kinship:=0]
ab[Kinship>0.5, Kinship:=0.5]

# # batch
# tmp <- data.table(idd=unique(ab$ID1)) %>% tidyr::separate(idd, c('V0','V1','V2','V3'),'_', remove=FALSE) %>%
#     tidyr::extract(V3, 'V4', '(.)$') %>% arrange(V0,V2, V4)
tmp <- data.table(idd=unique(ab$ID1)) %>% tidyr::separate(idd, c('V1','V2','V3'),'_', remove=FALSE) %>%
    tidyr::extract(V3, 'V4', '(.)$') %>% arrange(V2, V4)

s_order <- tmp$idd
ab$ID1 <- factor(ab$ID1, levels=s_order)
ab$ID2 <- factor(ab$ID2, levels=rev(s_order))

ggplot() + geom_tile(data=ab, aes(x=ID1,y=ID2, fill=Kinship)) +
    scale_fill_gradient(name='relatedness', low = "yellow", high = "red", na.value = NA, limits=c(0,0.5)) +
    scale_x_discrete(name='') +
    scale_y_discrete(name='') + 
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.3)) 
ggsave('all_relatedness_KING.pdf', width=10, height=8, unit='in')
```

### GCTA


```bash
conda activate gatkspark
gcta64  --bfile ${SPECIES} --maf 0.05 --make-grm  --out ${SPECIES}_gcta
```

Relatedness heat plot 

```r
#https://gcta.freeforums.net/thread/218/use-grm-check-relatedness
library(data.table)
library(dplyr)
library(ggplot2)
ss = 'dpse'

ReadGRMBin=function(prefix, AllN=F, size=4){
    sum_i=function(i){
        return((1+i)*i/2)
    }

    BinFileName=paste(prefix,".grm.bin",sep="")
    NFileName=paste(prefix,".grm.N.bin",sep="")
    IDFileName=paste(prefix,".grm.id",sep="")
    id = read.table(IDFileName)
    n=dim(id)[1]
    BinFile=file(BinFileName, "rb");
    grm=readBin(BinFile, n=n*(n+1)/2, what=numeric(0), size=size)
    NFile=file(NFileName, "rb");
    if(AllN==T){
    N=readBin(NFile, n=n*(n+1)/2, what=numeric(0), size=size)
    }
    else N=readBin(NFile, n=1, what=numeric(0), size=size)
    i=sapply(1:n, sum_i)
    return(list(diag=grm[i], off=grm[-i], id=id, N=N))
}


aa <- ReadGRMBin(paste0(ss, '_gcta'))

m <- matrix(NA, ncol = length(aa$diag), nrow = length(aa$diag))
# m[lower.tri(m)] <- aa$off  # WRONG CODE
# m[upper.tri(m)] <- t(m)[upper.tri(t(m))] # WRONG CODE
m[upper.tri(m)] <- aa$off
m[lower.tri(m)] <- t(m)[lower.tri(t(m))]
diag(m) <- aa$diag

dd <- expand.grid(y=ncol(m):1, x=1:nrow(m))

# put parental samples first in each family
# tmp <- data.table(idd=aa$id$V2) %>% tidyr::separate(idd, c('V0','V1','V2','V3'),'_', remove=FALSE) %>%
#     tidyr::extract(V3, 'V4', '(.)$') %>% arrange(V0,V2, V4)
tmp <- data.table(idd=aa$id$V2) %>% tidyr::separate(idd, c('V1','V2','V3'),'_', remove=FALSE) %>%
    tidyr::extract(V3, 'V4', '(.)$') %>%
    arrange(V2,V4)
s_order <- tmp$idd

rownames(m) <- aa$id$V2
colnames(m) <- aa$id$V2

m <- m[s_order,s_order]

ggplot() + geom_tile(data=dd, aes(x=x,y=y, fill=c(m))) +
    scale_x_continuous(name='', breaks=seq(1,nrow(aa$id),1), labels=colnames(m)) +
    scale_y_continuous(name='', breaks=seq(1,nrow(aa$id),1), labels=rev(rownames(m))) +
    scale_fill_gradient(name='relatedness', low = "yellow", high = "red", na.value = NA, limits=range(c(m))) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.3)) 

ggsave(paste0(ss,'_all_relatedness_GCTA_final.pdf'), width=10, height=8, unit='in')
```
