#set working directory to source files
library(psych)
library(tidyr)
library(dplyr)

#Run this workflow seperately for each Mummichog file
#1. read in mummichog file and Kegg name map file
mummichog<-read.csv("mummichog_matched_compound_19_all_wheat_n_all.csv") #read in mimmichog file with columns: (Query.Mass, Matched.Compound, Matched.Form, Mass.Diff)
mummichog<-mummichog %>% drop_na(Query.Mass)### Remove rows where querymass = NA
headTail(mummichog)
KEGG_name_map<-read.csv("KEGG_name_map_2.0.csv") #read in KEGG annotation file with columns: (Matched.Compound, Name.Map)
headTail(KEGG_name_map)


#2. look up kegg compound name from Matched compound
mummichog_kegg = merge(y = mummichog, x = KEGG_name_map, by = "Matched.Compound",
                       all.y = TRUE)
mummichog_kegg<-mummichog_kegg[,c("Query.Mass", "Matched.Compound", "Matched.Form", "Mass.Diff", "Name.Map")]
mummichog_kegg<-arrange(mummichog_kegg,Query.Mass)
headTail(mummichog_kegg) #look at head and tail of data

#3. Set lists of best ranked adducts: #choose which target list to use!
#Finch et al 2022 Negative adduct selection:
target <- c("M-H [1-]", "M+Cl [1-]", "M+Cl37 [1-]", "M+K-2H [1-]", "2M-H [1-]", "M-2H [2-]") # this is the order in which adducts will be kept. All other adducts will appear equally bottom of the list.
#Finch et al 2022 Positive adduct selection:
target <-c("M+H [1+]", "M+K [1+]", "M+Na [1+]", "2M+H [1+]", "M+2H [2+]") 

#4.Concatanate annotations with the same adduct information and select best adducts
# some Query.masses have the same aduct multiple times eg:87.00842 has M-H[-] assigned to Pyruvic acid and Malonic semialdehyde
#To address this:
#produces a table of sorted mz with Query.masses and Matched.Compounds concatenated
mummichog_concatinated <- mummichog_kegg %>%
  group_by(Query.Mass, Matched.Form) %>%
  summarise(
    Matched.Compound = paste(sort(unique(Matched.Compound)), collapse = ", "),
    Mass.Diff = min(abs(Mass.Diff), na.rm = TRUE),
    Name.Map = paste(sort(unique(Name.Map)), collapse = ", "),
    .groups = "drop"
  )
#this filters for the target adducts in the target list:
sorted_mummichog_concatinated<-arrange(mummichog_concatinated,Query.Mass,factor(mummichog_concatinated$Matched.Form, levels = target))


#(update 220724) after talking to Ash, if preferred adduct not in the target list, choose adduct with the lowest mass difference:
sorted_mummichog_concatinated<-arrange(mummichog_concatinated,Query.Mass,factor(mummichog_concatinated$Matched.Form, levels = target), Mass.Diff)

#Keep only the highest ranked adduct:
top_adduct_mummichog_concatinated<-sorted_mummichog_concatinated[!duplicated(sorted_mummichog_concatinated$Query.Mass), ]

#4. Write new table to file:
write.csv(top_adduct_mummichog_concatinated, "Filtered_mummichog_file.csv") #give this a name that makes sense!
