#libraries ----

library(rlang)
library(ergm)
library(network)
library(tergm)
library(statnet)
library(RDS)
library(plyr)
library(dplyr)
library(deSolve)
library(EpiModel)
#install.packages("ggplot2")
library(ggplot2)
library(lattice)
library(caret)
#install.packages("foreign")
library(foreign)
#install.packages("MASS")
library(MASS)
#install.packages("Hmisc")
library(Hmisc)
#install.packages("reshape2")
library(reshape2)
library("RStata")
library(igraph)
set.seed(678)

#data ----
load("~/Inde Study/Networks/SimNets_m25_N1000_mu25_hm5_dbar50.RData") # Update the path as necessary
nets.p <- sn.m  # Assign the loaded networks to 'nets.p'
rm("sn.m")      # Remove the original 'sn.m' to free up memory

#  Setup ----
n.pop      <- length(nets.p)
degs.ip    <- sapply(nets.p, function(x) degree(x)/2)
deg.ls     <- alply(degs.ip,2,function(x) x)
net.ls     <- lapply(nets.p,function(x) as.matrix(x))
n.nodes    <- nrow(degs.ip)

trials <- 20


#sampling for random seeds, same TE, Diff recruit ----
scenariosamples.randseeds <- NULL
total_sample_Random_diff <- NULL

for(j in 1:length(nets.p)){
  net <- nets.p[[j]] 
  Y <- net[,]
  el <- as.edgelist(net)
  network.info <- list(net,Y,el)
  
  #selecting seeds
  
  
  cat("Current Network:", j, "\n")
  for (i in 1:trials) {
    n <- 5
    N <- nrow(network.info[[2]])
    m <- 2
    
    
    ind.n <- sample(1:N, n, replace=F)
    
    #identifying seeds
    
    seed.ids <- data.frame(ind.n)
    colnames(seed.ids)[1]="seed id"
    #Treatment 0,1
    #treatment <- rbinom(nrow(seed.ids), 2, 1/3)
    #Treatment 0,1,2
    treatment <- sample(0:2, nrow(seed.ids), replace=TRUE, prob = c(1/3, 1/3, 1/3))
    seeds <- cbind(seed.ids, "seed",treatment)
    
    
    
    colnames(seeds) <- c("id", "recruiter_id","treatment")
    sample <- seeds
    
    #identifying seeds' alters 
    
    colnames(network.info[[3]]) <- c("Col1", "Col2")
    
    
    list.alters <- 
      function(r) {
        seeds.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == seed.ids[r,]|
                                               network.info[[3]][,"Col2"]== seed.ids[r,]] 
        alters <- seeds.andalters[!(seeds.andalters %in% sample$id) ]
        seeds.alters <- list(rbind(alters))
        
      }
    seeds.alters <- lapply(1:n, list.alters)
    
    wavealters <- lapply(seeds.alters, unlist, recursive = FALSE)
    wavealters.listed <- seeds.alters
    
    #wave one
    waves <- 0
    desired_size <- (nrow(seeds)) * m
    lastwave.ids <- seed.ids
    sample.size <- n
    
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    while (sample.size < 500) {
      x <- 1
      y <- 1
      xsize <- nrow(lastwave.ids)
      wave <- NULL
      selection <- NULL
      wave_withid <- NULL
      pair_recruiter <- NULL
      degree1 <- length(wavealters[[1]])
      
      while (x <= xsize) {
        selection <- NULL  
        if (x == 1) {
          if(degree1 == 0)
          {selection <- NULL
          }
          else{
            
            if(degree1 ==1 | degree1 ==2){
              selection <- c(wavealters[[1]])
              
            } else{
              
              degree <- length(wavealters[[1]])
              # Get the indices of wavealters for node x
              alters <- wavealters[[x]]
              
              # Define weights based on age
              weights <- ifelse(age[alters] == "A", 2, 1)  # Age A is twice as likely as Age B
              
              # Normalize weights
              weights <- weights / sum(weights)
              
              
              ind  <- sample(1:degree, m, replace = FALSE, prob = weights)
              selection <- wavealters[[x]][ind]
            }
          }
        }else{
          
          
          while ((length(selection)) != m) {
            degree    <- length(wavealters[[x]])
            
            if(degree == 0){
              break
            }
            else{
              
              if(degree == 1 | degree == 2 ){
                selection <- c(wavealters[[x]])
                break
              }
              
              else{
                
                alters <- wavealters[[x]]
                
                # Define weights based on age
                weights <- ifelse(age[alters] == "A", 2, 1)
                
                # Normalize weights
                weights <- weights / sum(weights)
                
                
                ind       <- sample(1:degree, m, replace = FALSE,prob = weights)
                selection <- wavealters[[x]][ind]
                selection <- selection[!selection %in% wave]
                
              }
            }
          }
        }
        if(is.null(selection)){
          x <- x + 1
          
          
        }else{
          #Treatment 0,1,2
          treatment <- sample(0:2, length(selection), replace=TRUE, prob = c(1/3, 1/3, 1/3))
          #Treatment 0,1
          #treatment <- rbinom(length(selection), 2,1/3)
          wave <- c(selection, wave)
          pair_recruiter <- cbind(selection, lastwave.ids[x,1], treatment)
          pair_recruiter <- as.data.frame(pair_recruiter)
          colnames(pair_recruiter) <- c("id", "recruiter_id", "treatment")
          wave_withid <- rbind(pair_recruiter, wave_withid)
          colnames(wave_withid) <- c("id", "recruiter_id", "treatment")
          
          
          wavealters <- lapply(wavealters, function(x) x[!x %in% selection])
          x <- x + 1
          y <- length(wave) 
          #print(treatment)
          #print(pair_recruiter)
          #print(selection)
          #print(wave_withid)
        }
        
      }
      
      sample <- rbind(wave_withid, sample)
      
      #wave two ---
      wave_withid <- data.frame(wave_withid)
      lastwave.ids <- data.frame(wave_withid$id)
      sample.ids <- data.frame(sample$id)
      wave_size <- nrow(lastwave.ids)
      
      list.alters <- 
        function(w) {
          wave.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == lastwave.ids[w,]|
                                                network.info[[3]][,"Col2"]== lastwave.ids[w,]] 
          alters <- wave.andalters[!(wave.andalters %in% lastwave.ids[w,] | 
                                       wave.andalters %in% sample$id)]
          wave.alters <- list(rbind(alters))
          
        }
      
      wavealters.listed <- sapply(1:wave_size, list.alters )
      wavealters <- lapply(wavealters.listed, unlist, recursive = FALSE)
      
      waves <- waves + 1
      desired_size <- (length(wave))*m
      sample.size <- nrow(sample)
    }
    
    #get vote information from selected sample 
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    df <- data.frame(sample$id,age[sample$id])    
    final_sample <- cbind(sample, df$age.sample.id.)
    colnames(final_sample) <- c("Node_id", "Recruiter_id","Treatment","Age")
    
    
    # Update treatment effect based on Age
    final_sample <- final_sample %>%
      mutate(Vote = ifelse(Age == "A",
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.32, 0.36, 0.32)), 
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.17, 0.18, 0.65)))),
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.55, 0.15, 0.30)),
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.40, 0.20, 0.40))))))
    
    
    final_sample
    rearrange_sample<-NULL
    
    for (q in 1:nrow(final_sample)) {
      row <- final_sample[q, ]
      if(row$Recruiter_id == "seed"){
        # add row into rearrange_sample
        rearrange_sample <- rbind(rearrange_sample, row)
      }
    }
    
    while(nrow(rearrange_sample) != nrow(final_sample)){
      
      for(w in 1:nrow(rearrange_sample)){
        node_id<-rearrange_sample[w,]$Node_id
        # if there is nodes' Recruiter_id in total_sample[[1]][[1]] equals to node_id
        for(e in 1:nrow(final_sample)){
          if(final_sample[e,]$Recruiter_id == node_id){
            if(!final_sample[e, ]$Node_id %in% rearrange_sample$Node_id){
              # Add the row if it's not already in rearrange_sample
              rearrange_sample <- rbind(rearrange_sample, final_sample[e, ])
            }
            
          }
        }
        
      }
      
      
    }
    
    print(i)
    scenariosamples.randseeds[[i]] <- rearrange_sample
    
    total_sample_Random_diff[[j]] <- scenariosamples.randseeds
    
  }
  
  
}






#sampling for random seeds, same TE, Random recruit ----
scenariosamples.randseeds <- NULL
total_sample_random_random <- NULL

for(j in 1:length(nets.p)){
  net <- nets.p[[j]] 
  Y <- net[,]
  el <- as.edgelist(net)
  network.info <- list(net,Y,el)
  
  #selecting seeds
  
  
  cat("Current Network:", j, "\n")
  for (i in 1:trials) {
    n <- 5
    N <- nrow(network.info[[2]])
    m <- 2
    
    
    ind.n <- sample(1:N, n, replace=F)
    
    #identifying seeds
    
    seed.ids <- data.frame(ind.n)
    colnames(seed.ids)[1]="seed id"
    #Treatment 0,1
    #treatment <- rbinom(nrow(seed.ids), 2, 1/3)
    #Treatment 0,1,2
    treatment <- sample(0:2, nrow(seed.ids), replace=TRUE, prob = c(1/3, 1/3, 1/3))
    seeds <- cbind(seed.ids, "seed",treatment)
    
    
    
    colnames(seeds) <- c("id", "recruiter_id","treatment")
    sample <- seeds
    
    #identifying seeds' alters 
    
    colnames(network.info[[3]]) <- c("Col1", "Col2")
    
    
    list.alters <- 
      function(r) {
        seeds.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == seed.ids[r,]|
                                               network.info[[3]][,"Col2"]== seed.ids[r,]] 
        alters <- seeds.andalters[!(seeds.andalters %in% sample$id) ]
        seeds.alters <- list(rbind(alters))
        
      }
    seeds.alters <- lapply(1:n, list.alters)
    
    wavealters <- lapply(seeds.alters, unlist, recursive = FALSE)
    wavealters.listed <- seeds.alters
    
    #wave one
    waves <- 0
    desired_size <- (nrow(seeds)) * m
    lastwave.ids <- seed.ids
    sample.size <- n
    
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    while (sample.size < 500) {
      x <- 1
      y <- 1
      xsize <- nrow(lastwave.ids)
      wave <- NULL
      selection <- NULL
      wave_withid <- NULL
      pair_recruiter <- NULL
      degree1 <- length(wavealters[[1]])
      
      while (x <= xsize) {
        selection <- NULL  
        if (x == 1) {
          if(degree1 == 0)
          {selection <- NULL
          }
          else{
            
            if(degree1 ==1 | degree1 ==2){
              selection <- c(wavealters[[1]])
              
            } else{
              
              degree <- length(wavealters[[1]])
              
              ind  <- sample(1:degree, m, replace = FALSE)
              selection <- wavealters[[x]][ind]
              
            }
          }
        }else{
          
          
          while ((length(selection)) != m) {
            degree    <- length(wavealters[[x]])
            
            if(degree == 0){
              break
            }
            else{
              
              if(degree == 1 | degree == 2 ){
                selection <- c(wavealters[[x]])
                break
              }
              
              else{
                
                ind       <- sample(1:degree, m, replace = FALSE)
                selection <- wavealters[[x]][ind]
                selection <- selection[!selection %in% wave]
                
              }
            }
          }
        }
        if(is.null(selection)){
          x <- x + 1
          
          
        }else{
          #Treatment 0,1,2
          treatment <- sample(0:2, length(selection), replace=TRUE, prob = c(1/3, 1/3, 1/3))
          #Treatment 0,1
          #treatment <- rbinom(length(selection), 2,1/3)
          wave <- c(selection, wave)
          pair_recruiter <- cbind(selection, lastwave.ids[x,1], treatment)
          pair_recruiter <- as.data.frame(pair_recruiter)
          colnames(pair_recruiter) <- c("id", "recruiter_id", "treatment")
          wave_withid <- rbind(pair_recruiter, wave_withid)
          colnames(wave_withid) <- c("id", "recruiter_id", "treatment")
          
          
          wavealters <- lapply(wavealters, function(x) x[!x %in% selection])
          x <- x + 1
          y <- length(wave) 
          #print(treatment)
          #print(pair_recruiter)
          #print(selection)
          #print(wave_withid)
        }
        
      }
      
      sample <- rbind(wave_withid, sample)
      
      #wave two ---
      wave_withid <- data.frame(wave_withid)
      lastwave.ids <- data.frame(wave_withid$id)
      sample.ids <- data.frame(sample$id)
      wave_size <- nrow(lastwave.ids)
      
      list.alters <- 
        function(w) {
          wave.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == lastwave.ids[w,]|
                                                network.info[[3]][,"Col2"]== lastwave.ids[w,]] 
          alters <- wave.andalters[!(wave.andalters %in% lastwave.ids[w,] | 
                                       wave.andalters %in% sample$id)]
          wave.alters <- list(rbind(alters))
          
        }
      
      wavealters.listed <- sapply(1:wave_size, list.alters )
      wavealters <- lapply(wavealters.listed, unlist, recursive = FALSE)
      
      waves <- waves + 1
      desired_size <- (length(wave))*m
      sample.size <- nrow(sample)
    }
    
    #get vote information from selected sample 
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    df <- data.frame(sample$id,age[sample$id])    
    final_sample <- cbind(sample, df$age.sample.id.)
    colnames(final_sample) <- c("Node_id", "Recruiter_id","Treatment","Age")
    

    # Update treatment effect based on Age
    final_sample <- final_sample %>%
      mutate(Vote = ifelse(Age == "A",
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.32, 0.36, 0.32)), 
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.17, 0.18, 0.65)))),
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.55, 0.15, 0.30)),
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.40, 0.20, 0.40))))))
    
    
    final_sample
    rearrange_sample<-NULL
    
    for (q in 1:nrow(final_sample)) {
      row <- final_sample[q, ]
      if(row$Recruiter_id == "seed"){
        # add row into rearrange_sample
        rearrange_sample <- rbind(rearrange_sample, row)
      }
    }
    
    while(nrow(rearrange_sample) != nrow(final_sample)){
      
      for(w in 1:nrow(rearrange_sample)){
        node_id<-rearrange_sample[w,]$Node_id
        # if there is nodes' Recruiter_id in total_sample[[1]][[1]] equals to node_id
        for(e in 1:nrow(final_sample)){
          if(final_sample[e,]$Recruiter_id == node_id){
            if(!final_sample[e, ]$Node_id %in% rearrange_sample$Node_id){
              # Add the row if it's not already in rearrange_sample
              rearrange_sample <- rbind(rearrange_sample, final_sample[e, ])
            }
            
          }
        }
        
      }
      
      
    }
    
    print(i)
    scenariosamples.randseeds[[i]] <- rearrange_sample
    
    total_sample_random_random[[j]] <- scenariosamples.randseeds
  }
  
  
}















#sampling seeds among A, same TE, Diff recruit----


#selecting seeds

scenariosamples.Aseeds <- NULL
total_sample_A_diff <- NULL

for(j in 1:length(nets.p)){
  net <- nets.p[[j]] 
  Y <- net[,]
  el <- as.edgelist(net)
  network.info <- list(net,Y,el)
  
  cat("Current Network:", j, "\n")
  for (i in 1:trials) {
    
    n <- 5
    N <- nrow(network.info[[2]])
    m <- 2
    
    
    ind.n <- sample(1:250, n, replace=F)
    
    #identifying seeds
    
    seed.ids <- data.frame(ind.n)
    colnames(seed.ids)[1]="seed id"
    #treatment <- rbinom(nrow(seed.ids),2,1/3)
    #Treatment 0,1,2
    treatment <- sample(0:2, nrow(seed.ids), replace=TRUE, prob = c(1/3, 1/3, 1/3))
    seeds <- cbind(seed.ids, "seed",treatment)
    
    
    
    colnames(seeds) <- c("id", "recruiter_id","treatment")
    sample <- seeds
    
    #identifying seeds' alters 
    
    colnames(network.info[[3]]) <- c("Col1", "Col2")
    
    
    list.alters <- 
      function(r) {
        seeds.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == seed.ids[r,]|
                                               network.info[[3]][,"Col2"]== seed.ids[r,]] 
        alters <- seeds.andalters[!(seeds.andalters %in% sample$id) ]
        seeds.alters <- list(rbind(alters))
        
      }
    seeds.alters <- lapply(1:n, list.alters)
    
    wavealters <- lapply(seeds.alters, unlist, recursive = FALSE)
    wavealters.listed <- seeds.alters
    
    
    #wave one
    waves <- 0
    desired_size <- (nrow(seeds)) * m
    lastwave.ids <- seed.ids
    sample.size <- n
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    while (sample.size < 500) {
      x <- 1
      y <- 1
      xsize <- nrow(lastwave.ids)
      wave <- NULL
      selection <- NULL
      wave_withid <- NULL
      pair_recruiter <- NULL
      degree1 <- length(wavealters[[1]])
      
      while (x <= xsize) {
        selection <- NULL  
        if (x == 1) {
          if(degree1 == 0)
          {selection <- NULL
          }
          else{
            
            if(degree1 ==1 | degree1 ==2){
              selection <- c(wavealters[[1]])
              
            } else{
              degree <- length(wavealters[[1]])
              # Get the indices of wavealters for node x
              alters <- wavealters[[x]]
              
              # Define weights based on age
              weights <- ifelse(age[alters] == "A", 2, 1)  # Age A is twice as likely as Age B
              
              # Normalize weights
              weights <- weights / sum(weights)
              
              
              ind  <- sample(1:degree, m, replace = FALSE, prob = weights)
              selection <- wavealters[[x]][ind]
            }
          }
        }else{
          
          
          while ((length(selection)) != m) {
            degree    <- length(wavealters[[x]])
            
            if(degree == 0){
              break
            }
            else{
              
              if(degree == 1 | degree == 2 ){
                selection <- c(wavealters[[x]])
                break
              }
              
              else{
                alters <- wavealters[[x]]
                
                # Define weights based on age
                weights <- ifelse(age[alters] == "A", 2, 1)
                
                # Normalize weights
                weights <- weights / sum(weights)
                
                
                ind       <- sample(1:degree, m, replace = FALSE,prob = weights)
                selection <- wavealters[[x]][ind]
                selection <- selection[!selection %in% wave]
                
              }
            }
          }
        }
        if(is.null(selection)){
          x <- x + 1
          
          
        }else{
          #treatment <- rbinom(length(selection), 2,.1/3)
          #Treatment 0,1,2
          treatment <- sample(0:2, length(selection), replace=TRUE, prob = c(1/3, 1/3, 1/3))
          wave <- c(selection, wave)
          pair_recruiter <- cbind(selection, lastwave.ids[x,1], treatment)
          pair_recruiter <- as.data.frame(pair_recruiter)
          colnames(pair_recruiter) <- c("id", "recruiter_id", "treatment")
          wave_withid <- rbind(pair_recruiter, wave_withid)
          colnames(wave_withid) <- c("id", "recruiter_id", "treatment")
          
          
          wavealters <- lapply(wavealters, function(x) x[!x %in% selection])
          x <- x + 1
          y <- length(wave) 
          #print(treatment)
          #print(pair_recruiter)
          #print(selection)
          #print(wave_withid)
        }
        
      }
      
      sample <- rbind(wave_withid, sample)
      
      #wave two ---
      wave_withid <- data.frame(wave_withid)
      lastwave.ids <- data.frame(wave_withid$id)
      sample.ids <- data.frame(sample$id)
      wave_size <- nrow(lastwave.ids)
      
      list.alters <- 
        function(w) {
          wave.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == lastwave.ids[w,]|
                                                network.info[[3]][,"Col2"]== lastwave.ids[w,]] 
          alters <- wave.andalters[!(wave.andalters %in% lastwave.ids[w,] | 
                                       wave.andalters %in% sample$id)]
          wave.alters <- list(rbind(alters))
          
        }
      
      wavealters.listed <- sapply(1:wave_size, list.alters )
      wavealters <- lapply(wavealters.listed, unlist, recursive = FALSE)
      
      waves <- waves + 1
      desired_size <- (length(wave))*m
      sample.size <- nrow(sample)
    }
    
    #get vote information from selected sample 
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    df <- data.frame(sample$id,age[sample$id])    
    final_sample <- cbind(sample, df$age.sample.id.)
    colnames(final_sample) <- c("Node_id", "Recruiter_id","Treatment","Age")
    
    # Update treatment effect based on Age
    final_sample <- final_sample %>%
      mutate(Vote = ifelse(Age == "A",
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.32, 0.36, 0.32)), 
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.17, 0.18, 0.65)))),
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.55, 0.15, 0.30)),
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.40, 0.20, 0.40))))))
    
    
    #calculate the # of treatments with diff sizes#######################
    #random & diff probability of people being sampled with Age A = twice and B
    
    #m number of networks
    #N = 1000 size(# of nodes) of each network
    #mu proportion of nodes with char A 25, 50, 75
    #hm homophily level 1, 5
    #dbar average degree 10, 50
    #random & diff probability of people being sampled with Age A = twice and B, 
    
    
    final_sample
    
    rearrange_sample<-NULL
    
    for (q in 1:nrow(final_sample)) {
      row <- final_sample[q, ]
      if(row$Recruiter_id == "seed"){
        # add row into rearrange_sample
        rearrange_sample <- rbind(rearrange_sample, row)
      }
    }
    
    while(nrow(rearrange_sample) != nrow(final_sample)){
      
      for(w in 1:nrow(rearrange_sample)){
        node_id<-rearrange_sample[w,]$Node_id
        # if there is nodes' Recruiter_id in total_sample[[1]][[1]] equals to node_id
        for(e in 1:nrow(final_sample)){
          if(final_sample[e,]$Recruiter_id == node_id){
            if(!final_sample[e, ]$Node_id %in% rearrange_sample$Node_id){
              # Add the row if it's not already in rearrange_sample
              rearrange_sample <- rbind(rearrange_sample, final_sample[e, ])
            }
            
          }
        }
        
      }
      
      
    }
    
    print(i)
    scenariosamples.Aseeds[[i]] <- rearrange_sample
    total_sample_A_diff[[j]] <- scenariosamples.Aseeds
  }
  
}





#all_samples <- list(total_sample1, total_sample2)





#sampling seeds among A, same TE, Random recruit----


#selecting seeds

scenariosamples.Aseeds <- NULL
total_sample_A_Random <- NULL

for(j in 1:length(nets.p)){
  net <- nets.p[[j]] 
  Y <- net[,]
  el <- as.edgelist(net)
  network.info <- list(net,Y,el)
  
  cat("Current Network:", j, "\n")
  for (i in 1:trials) {
    
    n <- 5
    N <- nrow(network.info[[2]])
    m <- 2
    
    
    ind.n <- sample(1:250, n, replace=F)
    
    #identifying seeds
    
    seed.ids <- data.frame(ind.n)
    colnames(seed.ids)[1]="seed id"
    #treatment <- rbinom(nrow(seed.ids),2,1/3)
    #Treatment 0,1,2
    treatment <- sample(0:2, nrow(seed.ids), replace=TRUE, prob = c(1/3, 1/3, 1/3))
    seeds <- cbind(seed.ids, "seed",treatment)
    
    
    
    colnames(seeds) <- c("id", "recruiter_id","treatment")
    sample <- seeds
    
    #identifying seeds' alters 
    
    colnames(network.info[[3]]) <- c("Col1", "Col2")
    
    
    list.alters <- 
      function(r) {
        seeds.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == seed.ids[r,]|
                                               network.info[[3]][,"Col2"]== seed.ids[r,]] 
        alters <- seeds.andalters[!(seeds.andalters %in% sample$id) ]
        seeds.alters <- list(rbind(alters))
        
      }
    seeds.alters <- lapply(1:n, list.alters)
    
    wavealters <- lapply(seeds.alters, unlist, recursive = FALSE)
    wavealters.listed <- seeds.alters
    
    
    #wave one
    waves <- 0
    desired_size <- (nrow(seeds)) * m
    lastwave.ids <- seed.ids
    sample.size <- n
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    while (sample.size < 500) {
      x <- 1
      y <- 1
      xsize <- nrow(lastwave.ids)
      wave <- NULL
      selection <- NULL
      wave_withid <- NULL
      pair_recruiter <- NULL
      degree1 <- length(wavealters[[1]])
      
      while (x <= xsize) {
        selection <- NULL  
        if (x == 1) {
          if(degree1 == 0)
          {selection <- NULL
          }
          else{
            
            if(degree1 ==1 | degree1 ==2){
              selection <- c(wavealters[[1]])
              
            } else{
              degree <- length(wavealters[[1]])
              
              ind  <- sample(1:degree, m, replace = FALSE)
              selection <- wavealters[[x]][ind]
              
            }
          }
        }else{
          
          
          while ((length(selection)) != m) {
            degree    <- length(wavealters[[x]])
            
            if(degree == 0){
              break
            }
            else{
              
              if(degree == 1 | degree == 2 ){
                selection <- c(wavealters[[x]])
                break
              }
              
              else{
                ind       <- sample(1:degree, m, replace = FALSE)
                selection <- wavealters[[x]][ind]
                selection <- selection[!selection %in% wave]
                
              }
            }
          }
        }
        if(is.null(selection)){
          x <- x + 1
          
          
        }else{
          #treatment <- rbinom(length(selection), 2,.1/3)
          #Treatment 0,1,2
          treatment <- sample(0:2, length(selection), replace=TRUE, prob = c(1/3, 1/3, 1/3))
          wave <- c(selection, wave)
          pair_recruiter <- cbind(selection, lastwave.ids[x,1], treatment)
          pair_recruiter <- as.data.frame(pair_recruiter)
          colnames(pair_recruiter) <- c("id", "recruiter_id", "treatment")
          wave_withid <- rbind(pair_recruiter, wave_withid)
          colnames(wave_withid) <- c("id", "recruiter_id", "treatment")
          
          
          wavealters <- lapply(wavealters, function(x) x[!x %in% selection])
          x <- x + 1
          y <- length(wave) 
          #print(treatment)
          #print(pair_recruiter)
          #print(selection)
          #print(wave_withid)
        }
        
      }
      
      sample <- rbind(wave_withid, sample)
      
      #wave two ---
      wave_withid <- data.frame(wave_withid)
      lastwave.ids <- data.frame(wave_withid$id)
      sample.ids <- data.frame(sample$id)
      wave_size <- nrow(lastwave.ids)
      
      list.alters <- 
        function(w) {
          wave.andalters <- network.info[[3]][network.info[[3]][,"Col1"] == lastwave.ids[w,]|
                                                network.info[[3]][,"Col2"]== lastwave.ids[w,]] 
          alters <- wave.andalters[!(wave.andalters %in% lastwave.ids[w,] | 
                                       wave.andalters %in% sample$id)]
          wave.alters <- list(rbind(alters))
          
        }
      
      wavealters.listed <- sapply(1:wave_size, list.alters )
      wavealters <- lapply(wavealters.listed, unlist, recursive = FALSE)
      
      waves <- waves + 1
      desired_size <- (length(wave))*m
      sample.size <- nrow(sample)
    }
    
    #get vote information from selected sample 
    
    age <- get.vertex.attribute(network.info[[1]], "Age")
    df <- data.frame(sample$id,age[sample$id])    
    final_sample <- cbind(sample, df$age.sample.id.)
    colnames(final_sample) <- c("Node_id", "Recruiter_id","Treatment","Age")
    
    # Update treatment effect based on Age
    final_sample <- final_sample %>%
      mutate(Vote = ifelse(Age == "A",
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.32, 0.36, 0.32)), 
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.17, 0.18, 0.65)))),
                           ifelse(Treatment == 0, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                  ifelse(Treatment == 1, sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.55, 0.15, 0.30)),
                                         sample(0:2, nrow(final_sample), replace = TRUE, prob = c(0.40, 0.20, 0.40))))))
    
    final_sample
    
    rearrange_sample<-NULL
    
    for (q in 1:nrow(final_sample)) {
      row <- final_sample[q, ]
      if(row$Recruiter_id == "seed"){
        # add row into rearrange_sample
        rearrange_sample <- rbind(rearrange_sample, row)
      }
    }
    
    while(nrow(rearrange_sample) != nrow(final_sample)){
      
      for(w in 1:nrow(rearrange_sample)){
        node_id<-rearrange_sample[w,]$Node_id
        # if there is nodes' Recruiter_id in total_sample[[1]][[1]] equals to node_id
        for(e in 1:nrow(final_sample)){
          if(final_sample[e,]$Recruiter_id == node_id){
            if(!final_sample[e, ]$Node_id %in% rearrange_sample$Node_id){
              # Add the row if it's not already in rearrange_sample
              rearrange_sample <- rbind(rearrange_sample, final_sample[e, ])
            }
            
          }
        }
        
      }
      
      
    }
    
    print(i)
    scenariosamples.Aseeds[[i]] <- rearrange_sample
    total_sample_A_Random[[j]] <- scenariosamples.Aseeds
  }
  
}


#Simple Random Sampling ----

# Initialize containers for samples
scenariosamples.srs <- NULL
total_sample_SRS <- NULL

# Number of trials and sample size
trials <- 20
n.sample <- 635

# Loop through networks
for (j in 1:length(nets.p)) {
  net <- nets.p[[j]]
  Y <- net[, ]
  el <- as.edgelist(net)
  network.info <- list(net, Y, el)
  
  # Check if network has enough nodes
  N <- nrow(network.info[[2]])
  if (N < n.sample) {
    warning(paste("Network", j, "has fewer nodes than the desired sample size. Skipping."))
    next
  }
  
  cat("Current Network:", j, "\n")
  
  # Initialize container for this network's samples
  network_samples <- NULL
  
  for (i in 1:trials) {
    # Perform simple random sampling
    sampled_ids <- sample(1:N, n.sample, replace = FALSE)
    
    # Retrieve attributes if available
    sample_data <- data.frame(Node_ID = sampled_ids)
    if (!is.null(get.vertex.attribute(network.info[[1]], "Age"))) {
      age <- get.vertex.attribute(network.info[[1]], "Age")
      sample_data$Age <- age[sampled_ids]
    }
    
    #treatment <- sample(0:2, n.sample, replace=TRUE, prob = c(1/3, 1/3, 1/3))
    #sample_data$Treatment <- treatment[sampled_ids]
    sample_data$Treatment <- sample(0:2, n.sample, replace = TRUE, prob = c(1/3, 1/3, 1/3))
    
    # Example: Simulate 'Vote' attribute based on 'Age' and 'Treatment' (if applicable)
    if ("Age" %in% colnames(sample_data) && "Treatment" %in% colnames(sample_data)) {
      sample_data <- sample_data %>%
        mutate(Vote = ifelse(Age == "A",
                             ifelse(Treatment == 0, sample(0:2, n.sample, replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                    ifelse(Treatment == 1, sample(0:2, n.sample, replace = TRUE, prob = c(0.32, 0.36, 0.32)),
                                           sample(0:2, n.sample, replace = TRUE, prob = c(0.17, 0.18, 0.65)))),
                             ifelse(Treatment == 0, sample(0:2, n.sample, replace = TRUE, prob = c(0.69, 0.10, 0.21)),
                                    ifelse(Treatment == 1, sample(0:2, n.sample, replace = TRUE, prob = c(0.55, 0.15, 0.30)),
                                           sample(0:2, n.sample, replace = TRUE, prob = c(0.40, 0.20, 0.40))))))
      cat("Trial:", i, "\n")
      }
    
    # Add sample to network_samples
    network_samples[[i]] <- sample_data
    
    #cat("Trial:", i, "completed for Network", j, "\n")
  }
  
  # Store samples for this network
  scenariosamples.srs[[j]] <- network_samples
  total_sample_SRS <- scenariosamples.srs
}



all_samples <- list(total_sample_Random_diff,total_sample_random_random, total_sample_A_diff, total_sample_A_Random, total_sample_SRS)






#log odds Regression and p-values ----
p_scenario<-list()

for (scenario in 1:length(all_samples)){ #scenario:1-2
  p_network <- list()  
  
  
  for (network in 1:length(all_samples[[scenario]])){
    p_trial <- list() 
    for(trial in 1:length(all_samples[[scenario]][[network]])){ #trial:2000
      p_size<-list()
      
      extra <- c(500, 250, 150, 50, 25)
      eachsample <- all_samples[[scenario]][[network]][[trial]]
      unique(eachsample$Vote)
      
      for(size in 1:5){ #size 5
        
        eachsample <- eachsample[1:extra[[size]], ]
        #print(paste("Size:", extra[[size]], "Unique Votes:", length(unique(eachsample$Vote))))
        
        if (length(unique(eachsample$Vote)) >= 3) { # Check if there are at least 3 levels
          eachsample$Vote <- factor(eachsample$Vote, ordered = TRUE)
          
          # Attempt to fit the model within try block to handle potential errors
          try({
            ord_fit <- polr(Vote ~ Treatment, data = eachsample, Hess = TRUE)
            summary_fit <- coef(summary(ord_fit))
            p_value <- pnorm(abs(summary_fit["Treatment", "t value"]), lower.tail = FALSE) * 2
            p_size[[size]] <- p_value  # Assign p_value to the k-th element of p_size
          }, silent = FALSE)
        } else {
          #print("Fewer than 3 categories of Vote, storing NA.")
          p_size[[size]] <- NA  # Assign NA if not enough levels
        }
      }
      
      
      #store p-value in a list
      p_trial[[trial]]<-p_size
    }
    p_network[[network]]<-p_trial
  }
  p_scenario[[scenario]]<-p_network
}

#p_values method 2 encountered with error ----
# Initialize lists to store p-values and error locations
p_scenario <- list()
error_locations <- list()  # To record samples that cause the glm.fit warning
error_samples <- list() 
for (scenario in 1:length(all_samples)) {  # Iterate over scenarios
  p_network <- list()
  
  for (network in 1:length(all_samples[[scenario]])) {  # Iterate over networks
    p_trial <- list()
    
    for (trial in 1:length(all_samples[[scenario]][[network]])) {  # Iterate over trials
      p_size <- list()
      
      extra <- c(150,125,100,75, 50, 35)
      eachsample <- all_samples[[scenario]][[network]][[trial]]
      
      for (size in 1:length(extra)) {  # Iterate over sizes
        eachsample_subset <- eachsample[1:extra[[size]], ]
        #print(paste("Size:", extra[[size]], "Unique Votes:", length(unique(eachsample_subset$Vote))))
        
        if (length(unique(eachsample_subset$Vote)) >= 3) {  # Check if there are at least 3 levels
          eachsample_subset$Vote <- factor(eachsample_subset$Vote, ordered = TRUE)
          
          # Attempt to fit the model and catch warnings
          result <- tryCatch({
            ord_fit <- polr(Vote ~ Treatment, data = eachsample_subset, Hess = TRUE)
            summary_fit <- coef(summary(ord_fit))
            p_value <- pnorm(abs(summary_fit["Treatment", "t value"]), lower.tail = FALSE) * 2
            p_size[[size]] <- p_value  # Assign p_value to the list if successful
            FALSE  # No error
          }, warning = function(w) {
            # Store NA if specific glm.fit warning occurs, record location
            if (grepl("fitted probabilities numerically 0 or 1 occurred", w$message)) {
              error_locations <<- append(error_locations, list(list(
                "Scenario" = scenario, "Network" = network, "Trial" = trial, "Size" = extra[[size]]
              )))
              error_samples <<- append(error_samples, list(eachsample_subset))
              return(TRUE)
            }
            FALSE
            
          })
          
          # If `result` is TRUE due to warning or error, ensure p_size[[size]] is NA
          if (result) {
            p_size[[size]] <- "Result_Warning occurs"
          }
          
        } else {
          print("Fewer than 3 categories of Vote, storing NA.")
          p_size[[size]] <- NA  # Assign NA if not enough levels
        }
      }
      
      # Store p-values for the trial
      p_trial[[trial]] <- p_size
    }
    
    # Store p-values for the network
    p_network[[network]] <- p_trial
  }
  
  # Store p-values for the scenario
  p_scenario[[scenario]] <- p_network
}

# Print the results
cat("Total samples causing 'fitted probabilities numerically 0 or 1 occurred' warnings:\n")
print(error_locations)



print(all_samples[[4]][[24]][[18]][1:25,])



#calculate the # of treatments with diff sizes ----
#control <- filter(scenariosamples.randseeds[[1]], Treatment == 0)
#full    <- filter(scenariosamples.randseeds[[1]], Treatment == 1)
#policy  <- filter(scenariosamples.randseeds[[1]], Treatment == 2)

#table(control$Vote)/nrow(control)
#table(full$Vote)/nrow(full)
#table(policy$Vote)/nrow(policy)

#Treatment Count ----
treatment_scenario<-list()
for (scenario in 1:length(all_samples)){ #scenario:1-2
  treatment_network <- list()  
  
  for (network in 1:length(all_samples[[scenario]])){
    treatment_trial <- list() 
    
    for(trial in 1:length(all_samples[[scenario]][[network]])){ #trial:2000
      treatment_size<-list()
      
      extra <- c(500, 250, 150, 50, 25)
      eachsample <- all_samples[[scenario]][[network]][[trial]]
      
      for(size in 1:5){ #size 5
        control <- filter(eachsample, Treatment == 0)
        policy  <- filter(eachsample, Treatment == 1)
        full    <- filter(eachsample, Treatment == 2)
        
        
        #table(control$Vote)/nrow(control)
        #table(full$Vote)/nrow(full)
        #table(policy$Vote)/nrow(policy)
        
        control_prop <- nrow(control) / nrow(eachsample) 
        full_prop  <- nrow(full) / nrow(eachsample) 
        policy_prop  <-nrow(policy) / nrow(eachsample) 
        
        # Combine into a data frame 
        proportions_df <- data.frame( Group = c("Control","Policy","Full"), 
                                      Proportion = c(control_prop, policy_prop, full_prop) )
        
        # Assign treatment_value to the k-th element of treatment_size
        treatment_size[[size]] <- proportions_df  
      }
      
      treatment_trial[[trial]]<-treatment_size
    }
    treatment_network[[network]]<-treatment_trial
  }
  treatment_scenario[[scenario]]<-treatment_network
}







#calculate the power ----
#power_trial <-list()

power_size  <- list()
power   <- list()

for(scenario in 1:length(p_scenario)){# i is which scenario
  power_network<-list()
  for (network in 1:length(p_scenario[[scenario]])){
    
    for(size in 1:6){ #k is which sample size
      sig <- 0
      insig <- 0
      
      for(trial in 1:trials){  #j is which sample trial
        p_value <- p_scenario[[scenario]][[network]][[trial]][[size]]
        #p_value <- p_scenario[[2]][[19]][[12]][[6]]
        
        if (!is.na(p_value)) {
          if (p_value < 0.05) {
            sig <- sig+1
          } else {
            insig <- insig +1
          }
        }else{
          break
        }
      }
      
      power_size[[size]] <- sig/trials
    }
    
    power_network[[network]]<-power_size
  }
  
  power[[scenario]] <- power_network
  
  
}

#summarize power----


power_scenario_list <- list()

for (scenario in 1:length(power)) {
  power_size_average <- list()
  
  for(size in 1:6){
    total_power_network_withsize <- 0
    for(network in 1:25){
      the_power <- power[[scenario]][[network]][[size]]
      total_power_network_withsize <-total_power_network_withsize + the_power
    }
    power_size_average[[size]] <- total_power_network_withsize/25
  }
  power_scenario_list[[scenario]] <- power_size_average
}

#visualize 1113----
# Define the scenario names
scenario_names <- c("total_sample_Random_diff", "total_sample_random_random", 
                    "total_sample_A_diff", "total_sample_A_Random", "total_sample_SRS")

# Convert power_scenario_list to a data frame
power_data <- data.frame()

for (scenario in 1:length(power_scenario_list)) {
  for (size in 1:length(power_scenario_list[[scenario]])) {
    power_data <- rbind(power_data, data.frame(
      Scenario = scenario_names[scenario],  # Use scenario name
      Size = size,
      Power = power_scenario_list[[scenario]][[size]]
    ))
  }
}

# Plot the data using ggplot2
ggplot(power_data, aes(x = Size, y = Power, color = Scenario, group = Scenario)) +
  geom_line() +
  geom_point() +
  geom_text(aes(label = round(Power, 3)), vjust = -0.5, size = 2) +  # Add labels
  labs(
    title = "Power Analysis Across Scenarios and Sample Sizes",
    x = "Sample Size",
    y = "Power",
    color = "Scenario"
  ) +
  theme_minimal() +
  scale_x_continuous(breaks = 1:6, labels = c(150,125, 100,75, 50, 35))








#visualization ----
#Scenario 1
yvar <- as.data.frame(power_scenario_list[[1]])
xvar <- c(500,250,150,100,50,35)
scenario1power <- data.frame(xvar, t(yvar))
colnames(scenario1power) <- c("Size","Power")

ggplot(data = scenario1power, mapping = aes(x=Size,y=Power)) + 
  geom_point() +
  xlim(0,500) + ylim(0,1)

#Scenario 2
yvar <- as.data.frame(power[[2]])
xvar <- c(500,250,150, 100,50,35)
scenario2power <- data.frame(xvar, t(yvar))
colnames(scenario2power) <- c("Size","Power")

ggplot(data = scenario2power, mapping = aes(x=Size,y=Power)) + 
  geom_point()+
  xlim(0,500) + ylim(0,1)

ggplot(data = scenario1power, mapping = aes(x=Size,y=Power)) + 
  geom_point(aes(color = "Random Seedsm, Same Treatment Effect"))+
  geom_line(data = scenario1power, aes(x = Size, y = Power, color = "Random Seedsm, Same Treatment Effect")) +
  geom_point(data = scenario2power, aes(color = "A Seeds, Same Treatment Effect"))+
  geom_line(data = scenario2power, aes(x = Size, y = Power, color = "A Seeds, Same Treatment Effect")) +
  labs(title = "Power of Proportional Odds Regression by Sample Size for 2000 Simulated RDS Samples")+
  xlim(0,500) + ylim(0,1)

ggplot(data = scenario1power, mapping = aes(x=Size,y=Power)) + 
  geom_point(aes(color = "Random Seedsm, Same Treatment Effect"))+
  geom_line(data = scenario1power, aes(x = Size, y = Power, color = "Random Seedsm, Same Treatment Effect")) +
  geom_point(data = scenario2power, aes(color = "A Seeds, Same Treatment Effect"))+
  geom_line(data = scenario2power, aes(x = Size, y = Power, color = "A Seeds, Same Treatment Effect")) +
  geom_point(aes(color = "SRS, Same Treatment Effect"))+
  geom_line(data = scenario1powerSRS, aes(x = Size, y = Power, color = "SRS, Same Treatment Effect")) +
  geom_point(data = scenario3powerSRS, aes(color = "SRS, Different Treatment Effect"))+
  geom_line(data = scenario3powerSRS, aes(x = Size, y = Power, color = "SRS, Different Treatment Effect")) +
  labs(title = "Power of Proportional Odds Regression by Sample Size for 2000 Simulated RDS and SRS Samples")+
  xlim(0,500) + ylim(0,1)










#detect NA ----
# Initialize counters
total_pvalues <- 0
total_na_pvalues <- 0
na_locations <- list()

# Loop over all scenarios, networks, trials, and sizes
for (scenario in 1:length(p_scenario)) {
  for (network in 1:length(p_scenario[[scenario]])) {
    for (trial in 1:length(p_scenario[[scenario]][[network]])) {
      for (size in 1:length(p_scenario[[scenario]][[network]][[trial]])) {
        p_value <- p_scenario[[scenario]][[network]][[trial]][[size]]
        total_pvalues <- total_pvalues + 1
        if (is.na(p_value)) {
          total_na_pvalues <- total_na_pvalues + 1
          na_locations <- append(na_locations, list(c("Scenario" = scenario, "Network" = network, "Trial" = trial, "Size" = size)))
        }
      }
    }
  }
}

# Print the results
cat("Total p-values:", total_pvalues, "\n")
cat("Number of NA p-values:", total_na_pvalues, "\n")
print(na_locations)





# Function to calculate the average of Age in each sample ----
#sample_list <-total_sample_Random_diff
calculate_age_average <- function(sample_list) {
  age_averages_50 <- list()  # Stores network averages for the first 50 nodes
  age_averages_500 <- list() # Stores network averages for the first 500 nodes
  sum_network_average_50 <- 0  # Sum of network averages for first 50 nodes
  sum_network_average_500 <- 0  # Sum of network averages for first 500 nodes
  
  for (network in 1:length(sample_list)) {
    sum_age_mean_50 <- 0
    sum_age_mean_500 <- 0
    trials <- length(sample_list[[network]])  # Number of trials in the network
    
    for (trial in 1:trials) {
      # Get the first 50 nodes and first 500 nodes in the trial data
      trial_data_50 <- sample_list[[network]][[trial]][1:50, ]
      trial_data_500 <- sample_list[[network]][[trial]][1:500, ]
      
      # Convert Age to numeric: A = 1, B = 0
      trial_data_50$Age_numeric <- ifelse(trial_data_50$Age == "A", 1, 0)
      trial_data_500$Age_numeric <- ifelse(trial_data_500$Age == "A", 1, 0)
      
      # Calculate average Age for the first 50 nodes
      age_mean_50 <- mean(trial_data_50$Age_numeric, na.rm = TRUE)
      sum_age_mean_50 <- sum_age_mean_50 + age_mean_50
      
      # Calculate average Age for the first 500 nodes
      age_mean_500 <- mean(trial_data_500$Age_numeric, na.rm = TRUE)
      sum_age_mean_500 <- sum_age_mean_500 + age_mean_500
    }
    
    # Calculate network averages for this network
    network_average_50 <- sum_age_mean_50 / trials
    network_average_500 <- sum_age_mean_500 / trials
    
    # Store the network averages
    age_averages_50[[network]] <- network_average_50
    age_averages_500[[network]] <- network_average_500
    
    # Add network averages to the respective sums
    sum_network_average_50 <- sum_network_average_50 + network_average_50
    sum_network_average_500 <- sum_network_average_500 + network_average_500
  }
  
  # Calculate overall averages across all networks
  overall_average_50 <- sum_network_average_50 / length(sample_list)
  overall_average_500 <- sum_network_average_500 / length(sample_list)
  
  # Return both overall averages
  return(list(overall_average_50 = overall_average_50, overall_average_500 = overall_average_500))
}


# Sample list (use total_sample_Random_diff as an example here)

# Calculate average age for each sample list
average_age_total_sample_Random_diff <- calculate_age_average(total_sample_Random_diff)
average_age_total_sample_random_random <- calculate_age_average(total_sample_random_random)
average_age_total_sample_A_diff <- calculate_age_average(total_sample_A_diff)
average_age_total_sample_A_Random <- calculate_age_average(total_sample_A_Random)
average_age_total_sample_SRS <- calculate_age_average(total_sample_SRS)


# Display results
print("Average age in total_sample_Random_diff:")
print(average_age_total_sample_Random_diff)

print("Average age in total_sample_random_random:")
print(average_age_total_sample_random_random)

print("Average age in total_sample_A_diff:")
print(average_age_total_sample_A_diff)

print("Average age in total_sample_A_Random:")
print(average_age_total_sample_A_Random)

print("Average age in total_sample_SRS:")
print(average_age_total_sample_SRS)









#-----
head(all_samples[[1]][[1]][[1]][1:250,])
samp.df <- all_samples[[1]][[1]][[1]][1:500,]
names(samp.df)[1:2] <- c("id","recruiter.id")
samp.df$network.size.variable <- 10
rds.df <- as.rds.data.frame(samp.df)
dim(rds.df)
reingold.tilford.plot(rds.df)

?as.rds.data.frame(all_samples[[1]][[1]][[1]][1:50,], "Node_id", "Recruiter_id", network.size = rep(10, 50))




#Age distribution -----
sample_data <- all_samples[[1]][[1]][[1]]  # Access the sample data frame

# Create a table of Age distribution
age_distribution <- table(sample_data$Age)

# Display the table
print(age_distribution)

sample_data <- all_samples[[2]][[1]][[1]]  # Access the sample data frame

# Create a table of Age distribution
age_distribution <- table(sample_data$Age)

# Display the table
print(age_distribution)





######
stest <-final_sample[1:35,]
stest <- all_samples[[1]][[1]][[5]][1:35,]
stest$Vote  <- factor(stest$Vote)
ord_fit <- polr(Vote ~ Treatment, data = stest, Hess = TRUE)
stest %>% 
  group_by(Vote,Treatment) %>% 
  dplyr::count()

summary_fit <- coef(summary(ord_fit))
p_value <- pnorm(abs(summary_fit["Treatment", "t value"]), lower.tail = FALSE) * 2
p_size[[size]] <- p_value  # Assign p_value to the list if successful




#SRS
#generate other 
#total 12 plots: 6DTE, 6Same TE, adding SRS repectively
#5lines for each, 12 pic total
#upload code to drive






# RDS Tree with Age-Based Coloring
# Example: Use a sample from your data
sample_data <- all_samples[[4]][[1]][[1]][1:100, ]  # Select a specific RDS sample

# Ensure column names match igraph requirements
colnames(sample_data)[1:2] <- c("Node_id", "Recruiter_id")

# Create an igraph object
rds_graph <- graph_from_data_frame(d = sample_data[, c("Recruiter_id", "Node_id")], directed = TRUE)

# Map the Age attribute explicitly
age_mapping <- setNames(sample_data$Age, sample_data$Node_id)  # Map Node_id to Age
V(rds_graph)$age <- age_mapping[V(rds_graph)$name]  # Assign Age to each node in the graph

# Assign colors based on Age
V(rds_graph)$color <- ifelse(V(rds_graph)$age == "A", "red", "blue")  # Red for Age A, Blue for Age B

# Label nodes
vertex_labels <- V(rds_graph)$name  # Use Node_id as labels

# Plot the RDS tree
plot(
  rds_graph,
  layout = layout_as_tree,        # Use tree layout
  vertex.size = 5,                # Adjust vertex size
  vertex.label = vertex_labels,   # Label nodes with their IDs
  vertex.label.cex = 0.5,         # Adjust label size
  vertex.label.color = "black",   # Label color
  vertex.color = V(rds_graph)$color,  # Set node colors based on Age
  edge.arrow.size = 0.2,          # Arrow size
  main = "RDS Tree Visualization with Correct Age Mapping"
)

# Add a legend
legend(
  "topright",
  legend = c("Age A", "Age B"),
  col = c("red", "blue"),
  pch = 19, # Circle marker
  cex = 0.8
)

class(sample_data)
names(sample_data)

sample_data<-all_samples[[4]][[1]][[1]][1:50,]
dat <- data.frame(id = sample_data$Node_id,
                  recruiter.id = sample_data$Recruiter_id,
                  network.size.variable = 10,
                  age = sample_data$Age)
rds_data <- as.rds.data.frame(dat)
reingold.tilford.plot(rds_data,vertex.color = "age",
                      vertex.size = 3)

# Extract the first network
original_network <- nets.p[[1]]

# Get the Age attribute for nodes
age <- get.vertex.attribute(original_network, "Age")

# Assign colors based on Age
vertex_colors <- ifelse(age == "A", "red", "blue")  # Red for Age A, Blue for Age B

# Plot the network with Age-based coloring
plot(
  original_network,
  vertex.cex = 0.7,       # Adjust vertex size
  vertex.col = vertex_colors, # Use Age-based colors
  edge.col = "gray",      # Edge color
  edge.lwd = 0.00001,            # Slightly increase edge width
  main = "Original Network Visualization by Age"
)

# Add a legend to explain the colors
legend(
  "topright",
  legend = c("Age A", "Age B"),
  col = c("red", "blue"),
  pch = 19, # Circle marker
  cex = 1
)

#TREE----
# Extract the first network
original_network <- nets.p[[1]]

# Get the Age attribute for nodes
age <- get.vertex.attribute(original_network, "Age")

# Assign colors based on Age
vertex_colors <- ifelse(age == "A", "red", "blue")  # Red for Age A, Blue for Age B

# Convert the network to an igraph object
igraph_network <- graph_from_adjacency_matrix(as.matrix(original_network), mode = "directed")

# Add Age attribute to the igraph object
V(igraph_network)$color <- vertex_colors



# Plot the network using a tree layout
plot(
  igraph_network,
  layout = layout_as_tree(igraph_network, root = which(V(igraph_network)$name == "seed")),        # Use tree layout
  vertex.size = 3,                # Adjust vertex size
  vertex.label = NA,              # Remove labels for clarity
  vertex.color = V(igraph_network)$color,  # Use Age-based colors
  edge.arrow.size = 0.2,          # Arrow size for directed edges
  edge.color = "gray",            # Edge color
  main = "Tree-Formatted Network Visualization by Age"
)

# Add a legend to explain the colors
legend(
  "topright",
  legend = c("Age A", "Age B"),
  col = c("red", "blue"),
  pch = 19,  # Circle marker
  cex = 0.8
)

# Select a subset of nodes (e.g., first 100 nodes)
subset_nodes <- 1:300  # Adjust the range as needed
subset_edges <- as.edgelist(original_network)
subset_edges <- subset_edges[subset_edges[, 1] %in% subset_nodes & subset_edges[, 2] %in% subset_nodes, ]

# Convert the subset into an igraph object
subset_graph <- graph_from_edgelist(subset_edges, directed = TRUE)

# Add Age-based colors
subset_age <- age[subset_nodes]
V(subset_graph)$color <- ifelse(subset_age == "A", "red", "blue")

# Plot the subset graph with a tree layout
plot(
  subset_graph,
  layout = layout_as_tree,        # Tree layout
  vertex.size = 3,                # Adjust vertex size
  vertex.label = NA,              # Remove labels for clarity
  vertex.color = V(subset_graph)$color,  # Use Age-based colors
  edge.arrow.size = 0.1,          # Arrow size
  edge.color = "gray",            # Edge color
  main = "Subset of Network in Tree Layout"
)

# Add a legend
legend(
  "topright",
  legend = c("Age A", "Age B"),
  col = c("red", "blue"),
  pch = 19,  # Circle marker
  cex = 0.8
)


#Proportion of B by waves:
calculate_wave_and_age_b_proportion <- function(samples) {
  wave_proportions <- list()
  
  for (network in 1:length(samples)) {
    network_proportions <- list()
    
    for (trial in 1:length(samples[[network]])) {
      trial_data <- samples[[network]][[trial]]
      
      # Initialize wave column
      trial_data$Wave <- NA
      trial_data$Wave[trial_data$Recruiter_id == "seed"] <- 0
      
      # Iteratively calculate waves
      current_wave <- 0
      while (any(is.na(trial_data$Wave))) {
        current_wave_nodes <- trial_data$Node_id[trial_data$Wave == current_wave]
        trial_data$Wave[trial_data$Recruiter_id %in% current_wave_nodes] <- current_wave + 1
        current_wave <- current_wave + 1
      }
      
      # Calculate proportions by wave
      wave_summary <- trial_data %>%
        group_by(Wave) %>%
        summarize(
          Total = n(),
          Age_B_Count = sum(Age == "B", na.rm = TRUE),
          Proportion_Age_B = Age_B_Count / Total
        )
      
      network_proportions[[trial]] <- wave_summary
    }
    
    wave_proportions[[network]] <- network_proportions
  }
  
  return(wave_proportions)
}

# Example usage
wave_proportions <- calculate_wave_and_age_b_proportion(total_sample_Random_diff)

# Display the result for the first network and trial
print(wave_proportions[[1]][[1]])


sample_data<-all_samples[[4]][[1]][[1]][1:500, ]
calculate_wave_proportions <- function(sample_data) {
  # Initialize wave column
  sample_data$Wave <- NA
  sample_data$Wave[sample_data$Recruiter_id == "seed"] <- 0
  
  # Determine waves iteratively
  current_wave <- 0
  while (any(is.na(sample_data$Wave))) {
    current_wave_nodes <- sample_data$Node_id[sample_data$Wave == current_wave]
    sample_data$Wave[sample_data$Recruiter_id %in% current_wave_nodes] <- current_wave + 1
    current_wave <- current_wave + 1
  }
  
  # Calculate the number of nodes and proportion of Age B for each wave
  unique_waves <- unique(sample_data$Wave)
  wave_summary <- data.frame(
    Wave = integer(),
    Total = integer(),
    Age_B_Count = integer(),
    Proportion_Age_B = numeric()
  )

  for (wave in unique_waves) {
    wave_nodes <- subset(sample_data, Wave == wave)
    total_nodes <- nrow(wave_nodes)
    age_b_count <- sum(wave_nodes$Age == "B", na.rm = TRUE)
    proportion_age_b <- round(age_b_count / total_nodes, 4)
    
    wave_summary <- rbind(
      wave_summary,
      data.frame(
        Wave = wave,
        Total = total_nodes,
        Age_B_Count = age_b_count,
        Proportion_Age_B = proportion_age_b
      )
    )
  }
  
  
  return(wave_summary)
}

wave_proportions <- calculate_wave_proportions(sample_data)

# Display the result
print(wave_proportions)


# Function to calculate wave proportions for all samples and average them across scenarios
calculate_average_proportions <- function(all_samples) {
  # Initialize a list to store average proportions for each scenario
  average_proportions <- list()
  
  
  scenario_idx<-1
  
  for (scenario_idx in 1:4) {
    scenario_samples <- all_samples[[scenario_idx]]
    scenario_wave_summaries <- list()
    cat("Processing Scenario:", scenario_idx, "\n")
    
    network_idx<-1
    for (network_idx in 1:length(scenario_samples)) {
      network_samples <- scenario_samples[[network_idx]]
      network_wave_summaries <- list()
      cat("  Processing Network:", network_idx)
      
      trial_idx<-2
      for (trial_idx in 1:length(network_samples)) {
        cat("    Processing Trial:", trial_idx, "in Network:", network_idx, "\n")
        sample_data <- network_samples[[trial_idx]]
        wave_summary <- calculate_wave_proportions(sample_data)
        network_wave_summaries[[trial_idx]] <- wave_summary
      }
      
      # Combine all trials for this network
      combined_network_summary <- do.call(rbind, network_wave_summaries)
      scenario_wave_summaries[[network_idx]] <- combined_network_summary
    }
    
    # Combine all networks for this scenario
    combined_scenario_summary <- do.call(rbind, scenario_wave_summaries)
    
    # Calculate average proportions by wave
    unique_waves <- unique(combined_scenario_summary$Wave)
    for (wave in unique_waves){
      # Calculate the average proportion of Age B for Wave = 0
      average_proportion_wave_0 <- combined_scenario_summary %>%
        filter(Wave == 0) %>%
        summarize(Avg_Proportion_Age_B = round(mean(Proportion_Age_B, na.rm = TRUE), 4))
      
      wave_summary1<- average_proportion_wave_0
    }

    
    # Store the average proportions for this scenario
    average_proportions[[scenario_idx]] <- average_summary
    cat("Completed Scenario:", scenario_idx, "\n")
  }
  
  return(average_proportions)
}

# Process all samples and calculate averages
average_proportions <- calculate_average_proportions(all_samples)

# Display results for the first scenario
print(average_proportions[[1]])


#reingold.tilford.plot
