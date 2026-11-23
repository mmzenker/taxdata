##################################################################################
##################################################################################
#This is part of the research article:
#"Low coverage of species constrains the use of DNA barcoding to assess biodiversity
#of dipteran taxa of medical relevance: building a monitoring approach to improve data 
#availability in the databases" to be published on the journal
#Medical and Veterinary Entomology
##################################################################################
##################################################################################

################                  INSTRUCTIONS               ####################

##################################################################################
##################################################################################

#You will need To install and load the following packages: library(tidyverse)
#library(rentrez) and library(openxlsx).

#Provide an object of the character class with a list of species with 100 or 
#less species names. Genus and specific epithet are allowed only (ex. Spodoptera 
#frugiperda, Sopoptera cosmioides, ...).

#Provide an object of the character class with the key words for the marker 
#region to be queried (ex. COI[GENE] OR COX1[GENE]) Only one marker region
#at  time is allowed.

#Create the taxdist function on your computer. 
#Run taxdist <- function(splst, markr){...} below.

#Run the function taxdist(splst = your species list, markr = your key words)

#It may take 90 minutes or more if the number of records for the species is high

#If it does not work, there may be a problem with GenBank. Try to make a 
#a manual search on GenBank and check if it works.

#If it still does not work, you may ask my help maurizenker@gmail.com

#The result (an Excel file) will be available at your working directory

##################################################################################
##################################################################################

taxdist <- function(splst, markr){
splstb <- splst
splst <- as.data.frame(splst)
splst <- splst %>% mutate(code = "[Organism]")
splst$splst = paste(splst$splst, splst$code, sep="")
splst <- splst[,1]
a <- list()
for (i in splst){
  b <- paste(markr, i)
  a[[i]] <- b
}
names(a) <- splstb
d <- list()
for (i in a){
  c <- entrez_search(db="nucleotide",term = i, retmax=50)
  d[[i]] <- c
}
names(d) <- splstb
z <- list()
y1 <- list()
for (i in splstb) {
  if(d[[i]][["count"]] < 50) {
    y <- d[[i]][[1]]
    z[[i]] <- y     
  } else {
    t <- paste(markr, i)
    y1[[i]] <- t
  }
}
f <- list()
for (i in unlist(z)){
  e <- entrez_fetch(db="nucleotide", id=i, rettype="CSV")
  f[[i]] <- e
  g <- unlist(f)
  g <- data.frame(g)
}
x1 <- list()
for (i in g) {
  x <- str_split(i, "\n")
  x1 <- x
}
x <- c()
for (i in 1:length(x1)) {
  x <- append(x, x1[[i]])
}
x1 <- as.data.frame(x)
d1 <- list()
for (i in y1){
  c1 <- entrez_search(db="nucleotide",term = i, use_history=TRUE)
  d1[[i]] <- c1
}
names(d1) <- names(y1)
for (x in names(d1)) {
  for(seq_start in seq(0, d1[[x]][["count"]], 71)){
    testForloop <- entrez_fetch(db="nucleotide", web_history=d1[[x]][["web_history"]],
                                rettype="csv", retmax=71, retstart=seq_start)
    cat(testForloop, file="large.csv", append=TRUE)
    cat(seq_start+71, "downloaded")
  }
}
t1 <- read.csv("large.csv", header = FALSE)
t1 <- subset(t1, select = c(V1))
k2 <- list()
for (i in t1) {
  k <- str_split(i, "\n")
  k2 <- k
}
k <- c()
for (i in 1:length(k2)) {
  k <- append(k, k2[[i]])
}
k2 <- as.data.frame(k)
colnames(x1) = c("k")
l <- rbind(x1, k2)
s <- c()
for (i in 1:nrow(l)) {
  if (grepl("VERSION", l[i,1]) == TRUE | 
      grepl("/organism=", l[i,1]) == TRUE|
      grepl("/geo_loc_name=", l[i,1]) == TRUE |
      grepl("/lat_lon=", l[i,1]) == TRUE| 
      grepl("/collection_date=", l[i,1]) == TRUE|
      grepl("/collected_by=", l[i,1]) == TRUE|
      grepl("/identified_by=", l[i,1]) == TRUE|
      grepl("/db_xref=", l[i,1]) == TRUE){
    s <- rbind(s, l[[i,1]])
    s <- as.data.frame(s)
  }
}
s1 <- grep("VERSION", s$V1)
s1 <- data.frame(s1)
s <- s %>% mutate(index = 1:nrow(s))
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("VERSION", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(s1, dd)
colnames(d) = c("index", "accession")
d$accession <- gsub("VERSION", "", d$accession)
d$accession <- str_trim(d$accession, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("/organism=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/organism=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(s1, dd)
colnames(d) = c("index", "species")
d$species <- gsub("/organism=", "", d$species)
d$species <- gsub("\"", "", d$species)
d$species <- str_trim(d$species, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("taxon:", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("taxon:", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "genBank_ref")
d$genBank_ref <- gsub("\"", "", d$genBank_ref)
d$genBank_ref <- gsub("/db_xref=taxon:", "", d$genBank_ref)
d$genBank_ref <- str_trim(d$genBank_ref, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("/geo_loc_name=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/geo_loc_name=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "locality")
d$locality <- gsub("\"", "", d$locality)
d$locality <- gsub("/geo_loc_name=", "", d$locality)
d$locality <- str_trim(d$locality, side = c("both"))
d <- d %>%
  separate(locality, into = c("country", "other"), sep = ":")
d <- d %>%
  separate(other, into = c("locality_1.0", "locality_1.1"), sep = ", ")
d$locality_1.0 <- gsub(",", "", d$locality_1.0)
d$locality_1.1 <- gsub(",", "", d$locality_1.1)
s <- full_join(s, d, by = "index")
s2 <- grep("/lat_lon=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/lat_lon=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "coordinates")
d$coordinates <- gsub("\"", "", d$coordinates)
d$coordinates <- gsub("/lat_lon=", "", d$coordinates)
d$coordinates <- str_trim(d$coordinates, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("/collection_date=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/collection_date=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "collection_date")
d$collection_date <- gsub("\"", "", d$collection_date)
d$collection_date <- gsub("/collection_date=", "", d$collection_date)
d$collection_date <- str_trim(d$collection_date, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("/collected_by=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/collected_by=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "collector")
d$collector <- gsub("\"", "", d$collector)
d$collector <- gsub("/collected_by=", "", d$collector)
d$collector <- str_trim(d$collector, side = c("both"))
s <- full_join(s, d, by = "index")
s2 <- grep("/identified_by=", s$V1)
s2 <- data.frame(s2)
b <- list()
for (i in 1:nrow(s2)) {
  a <- max(s1$s1[s1$s1 <= s2[i,]])
  b[[i]] <- a
  c <- unlist(b)
  c1 <- as.data.frame(c)
}
dd <- data.frame()
for (i in 1:nrow(s)){
  if(grepl("/identified_by=", s[i,1]) == TRUE) {
    dd <- rbind(dd, s[[i,1]])
  }
}
d <- cbind(c1, dd)
colnames(d) = c("index", "identifier")
d$identifier <- gsub("\"", "", d$identifier)
d$identifier <- gsub("/identified_by=", "", d$identifier)
d$identifier <- str_trim(d$identifier, side = c("both"))
s <- full_join(s, d, by = "index")
s <- s %>% select(accession: identifier)
s <- s[rowSums(is.na(s)) != ncol(s), ]
rownames(s) <- 1:nrow(s)
s <- distinct(s, accession, .keep_all= TRUE)
write.xlsx(s, "result.xlsx")
}
