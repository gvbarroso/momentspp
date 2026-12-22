library(tidyverse)
library(scales)
library(data.table)

setwd("~/Devel/momentspp/debug/B_vs_N")

options(digits=16) # precision

hrs <- as.data.frame(matrix(nrow=10, ncol=6))
names(hrs) <- c("s_-0.0001", "s_-0.00025", "s_-0.0005", "s_-0.00075", "s_-0.001", "pi0")

fnames <- list.files("s_-0.0001", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$`s_-0.0001` <- t(dplyr::select(right, V3))
}

fnames <- list.files("s_-0.00025", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$`s_-0.00025` <- t(dplyr::select(right, V3))
}

fnames <- list.files("s_-0.0005", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$`s_-0.0005` <- t(dplyr::select(right, V3))
}

fnames <- list.files("s_-0.00075", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$`s_-0.00075` <- t(dplyr::select(right, V3))
}

fnames <- list.files("s_-0.001", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$`s_-0.001` <- t(dplyr::select(right, V3))
}

fnames <- list.files("neutral", pattern="*_expectations.txt", full.names=TRUE)
for(l in 1:length(fnames)) {
  moms <- fread(fnames[l])
  str_sides <- strsplit(fnames[l], "_O_")[[1]]
  idx <- as.numeric(strsplit(str_sides[1], "model_")[[1]][2])
  
  right <- filter(moms, V1=="Hr_0_0")
  hrs[idx,]$pi0 <- t(dplyr::select(right, V3))
}

hrs$N <- c(seq(from=5000, to=25000, by=2500), 100000)

tbl <- pivot_longer(hrs, starts_with("s"), values_to="Hr", names_to="s")
tbl$B <- tbl$Hr / tbl$pi0

p <- ggplot(data=tbl, aes(x=N, y=B, color=s)) +
  theme_bw() + geom_point() + geom_line() + 
  scale_x_continuous(breaks=pretty_breaks()) +
  scale_y_continuous(breaks=pretty_breaks()) +
  labs(title=NULL, x="N", y="B") +
  theme(axis.title=element_text(size=16), 
        axis.text=element_text(size=12), 
        axis.text.x=element_text(size=12), 
        axis.text.y=element_text(size=12),
        legend.position="bottom")

ggsave("B_N.png", p, width=9, height=7)
