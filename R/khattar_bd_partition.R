# khattar_bd_partition.R
# ==============================================================================
# BD_partition(): partition of total beta diversity of a site x time design into
# space, time and space-x-time components (Khattar et al. 2021, Ecography 44:1391,
# doi:10.1111/ecog.05726).
# Copied verbatim (function only, examples dropped) from the authors' supplement,
# file ecog12764-sup-0001-appendixs4.r, local copy in
# OneDrive-Pessoal/Humboldt Maio 2023 J Chase iDiv/Projeto/, on 2026-12-11.
# Needs adespatial::beta.div.comp. Row names must be 'T_S' (time_site).
# ==============================================================================

#Requires function "beta.div.comp" found in:
#Legendre 2014. Interpreting the replacement and richness difference components of beta diversity
#Global Ecology and Biogeography, doi:10.1111/geb.12207

#Function developed to parition BDtotal  into BDspace, BDtime, and BDSpxT
# It retunrs a list where:
#BDpartition= Partition of BDtotal among dimensions. These components sum up to BDtotal 
#but are not comparable when sample designs are not balanced. See more in main text

#Avg. Cont to BDtotal = correct BDspace, BDtime and BDspt in cases of unbalanced sampling designs: 
#As such, Avg. Cont to BDtotal = BDpartition/ Total_entries_per_dimension

#Total_entries_per_dimension= Number of entries in D representing 
#beta diversity in Space, Time and SPT

#x=Species-by-site-by-time matrix. It is critical that sample names (row names) indicate the the temporal (T) 
# and spatial (S) location of samples as follows (T_S). See example below

#Component= "Total" Calculates Sorensen Dissimilarity (Baselga family); "Turnover" Calculates Turnover; "Nestedness" Caculates Nestdedness 
# Other indexes can also be computed provided the required changes in the "beta.div.comp" function.


BD_partition<-function(x,Component){
  
  if(Component=="Total"){
  Diss_matrix<-beta.div.comp(x,coef="BS",quant=T)$D
  Diss_modify_total <- data.frame(t(combn(as.character(rownames(x)),2)), as.numeric(Diss_matrix))
  names(Diss_modify_total) <- c("c1", "c2", "distance")
  }
  
  if(Component=="Turnover"){
    Diss_matrix<-beta.div.comp(x,coef="BS",quant=T)$repl
    Diss_modify_total <- data.frame(t(combn(as.character(rownames(x)),2)), as.numeric(Diss_matrix))
    names(Diss_modify_total) <- c("c1", "c2", "distance")
  }
  
  if(Component=="Nestedness"){
    Diss_matrix<-beta.div.comp(x,coef="BS",quant=T)$rich
    Diss_modify_total <- data.frame(t(combn(as.character(rownames(x)),2)), as.numeric(Diss_matrix))
    names(Diss_modify_total) <- c("c1", "c2", "distance")
  }
  # Naming the dimension of each entry in Diss_matrix
  Dim<-vector()
  
  for(i in 1:nrow(Diss_modify_total)){
    s1.letter = strsplit(as.character(Diss_modify_total[i,1]), split = "_")[[1]]
    s2.letter = strsplit(as.character(Diss_modify_total[i,2]), split= "_") [[1]]
    if(s1.letter[1] == s2.letter[1] & s1.letter[2] != s2.letter[2]){
      Dim[i]<- "space"
    }else{
      if(s1.letter[1] != s2.letter[1] & s1.letter[2] == s2.letter[2]){
        Dim[i]<- "time"
      }else{
        Dim[i]<- "spt"
      }}
  } 
  
  Diss_modify_total$Dim<-Dim
  
  BDtotal<-sum(Diss_modify_total[,3])/(nrow(x)*(nrow(x)-1))
  
  Total_entries_per_dimension<-table(Dim)# Total entries in D representing each dimension
  
  BDspace<-sum(subset(Diss_modify_total,subset=Dim=="space")[,3])/(nrow(x)*(nrow(x)-1))
  BDtime<-sum(subset(Diss_modify_total,subset=Dim=="time")[,3])/(nrow(x)*(nrow(x)-1))
  BDspt<-sum(subset(Diss_modify_total,subset=Dim=="spt")[,3])/(nrow(x)*(nrow(x)-1))
  
  
  BD_partition<-c(BDtotal,BDspace,BDspt,BDtime)
  names(BD_partition)<-c("Total","Space","SPT","Time")
  
  Avg_Cont_to_BDtotal<-c(BDspace,BDspt,BDtime)/Total_entries_per_dimension
  names(Avg_Cont_to_BDtotal)<-c("Avg.Space","Avg.SPT","Avg.Time")
  
  Result<-list(BD_partition,Avg_Cont_to_BDtotal,Total_entries_per_dimension)
  names(Result)<-c("BDpartition","Avg. Cont to BDtotal","Total entries in D per dimension")
  return(Result)
  
}


