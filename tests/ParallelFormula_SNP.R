
getGjoint = function(fvec,nTyped,fst=0.01) {
  Pa = function(fa,na,n) (na*fst + (1-fst)*fa)/(1+(n-1)*fst) #helpfunction for allele prob
  nLocs = length(fvec) #nLocs_overlap
  totTyped = rowSums(nTyped)
  f1 = fvec
  f2 = 1-fvec
  #Get required probabilities
  pList = list() #storing hierarchical (elem = nAlleles)
  genoLabel = c("11","12","22") #genotype label (allele index)
  nGenos = length(genoLabel) #number of genotpyes
  
  #Typing one allele:
  p1 = Pa(f1,nTyped[,1],totTyped)    
  p2 = Pa(f2,nTyped[,2],totTyped)    
  
  #Typing two alleles:
  pList[[1]] = cbind(p1*Pa(f1,nTyped[,1]+1,totTyped+1), #P(A,A) 
                     p1*Pa(f2,nTyped[,2],totTyped+1), #P(A,B) 
                     p2*Pa(f2,nTyped[,2]+1,totTyped+1)) #P(B,B)
  colnames(pList[[1]]) = genoLabel #"11","12","22"
  #rowSums(pList[[1]])
  
  #Typing three alleles:
  pList[[2]] = cbind(pList[[1]][,"11"]*Pa(f1,nTyped[,1]+2,totTyped+2), #P(A,A,A)   
                     pList[[1]][,"11"]*Pa(f2,nTyped[,2],totTyped+2), #P(A,A,B) 
                     pList[[1]][,"12"]*Pa(f2,nTyped[,2]+1,totTyped+2), #P(A,B,B) 
                     pList[[1]][,"22"]*Pa(f2,nTyped[,2]+2,totTyped+2)) #P(B,B,B) 
  colnames(pList[[2]]) = c("111","112","122","222")
  
  #Typing four alleles:
  pList[[3]] = cbind(pList[[2]][,"111"]*Pa(f1,nTyped[,1]+3,totTyped+3), #P(A,A,A,A)   
                     pList[[2]][,"111"]*Pa(f2,nTyped[,2],totTyped+3), #P(A,A,A,B) 
                     pList[[2]][,"112"]*Pa(f2,nTyped[,2]+1,totTyped+3), #P(A,A,B,B) 
                     pList[[2]][,"122"]*Pa(f2,nTyped[,2]+2,totTyped+3), #P(A,B,B,B) 
                     pList[[2]][,"222"]*Pa(f2,nTyped[,2]+3,totTyped+3)) #P(B,B,B,B) 
  colnames(pList[[3]]) = c("1111","1112","1122","1222","2222")      
  
  
  #Calculating JOINT genotype probability
  GjointK0 <- GjointK1 <- GjointK2 <- array(0,dim=c(nLocs,3,3))
  #None and two shared (Kappa0 and Kappa2)
  for(i in 1:nGenos) {
    scale_i = ifelse(i==2,2,1) #indicate if het/hom
    for(j in 1:nGenos) {
      #      i = 1; j=1
      scale_j = ifelse(j==2,2,1) #indicate if het/hom
      jointGenoLabel = paste0(genoLabel[i],genoLabel[j])
      jointGenoLabelSorted = paste0(sort(strsplit(jointGenoLabel,"")[[1]]),collapse="")
      GjointK0[,i,j] = scale_i*scale_j*pList[[3]][,jointGenoLabelSorted] #obtain prob
    }
    GjointK2[,i,i] = scale_i*pList[[1]][,genoLabel[i]] #shares same genotype (diagonal only)
  }
  #sum(GjointK0[3,,])
  #sum(GjointK2[3,,])
  #One shared (Kappa1)
  for(i in 1:nGenos) {
    for(j in i:nGenos) { #increment on i
      #i=1;j=1
      ij = c(i,j)
      if(i==2 & j==2) {
        probs = pList[[2]][,"122"] + pList[[2]][,"112"] #p(A,B,B) + p(B,A,A)
      } else {
        key <- paste(i, j, sep = "_")
        label <- switch(
          key,
          "1_1" = "111",
          "1_2" = "112",
          "2_3" = "122",
          "3_3" = "222",
          NA_character_
        )
        if(is.na(label)) next #skip if not label obtained
        probs = pList[[2]][,label] #otherwise get prob
      }
      GjointK1[,i,j] = probs
      if(j>i) GjointK1[,j,i] = probs #insert symmetry
    }
  }
  return(list( GjointK0, GjointK1, GjointK2))
}