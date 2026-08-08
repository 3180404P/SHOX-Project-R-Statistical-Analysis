# load in file
library(readxl)
data <- read_excel("/Users/niamhpeters/Desktop/Dissertation/SHOX_R.xlsx")
data
#load in required packages
install.packages("dplyr")
library(dplyr)
# filter so only positive cases analysed
positive_data <- subset(data, Result == "Positive")

#GENOTYPE-PHENOTYPE CORRELATION 
#stats test to determine whether there is significant difference between the variant type and phenotype 
#significant; p = 0.003817
phengen_table <- table(positive_data$Variant, positive_data$Diagnosis)
fisher.test(phengen_table)

#relationship between DELETIONS and severity
#first distinguish between deletions and non-deletions
positive_data$deletion_status <- ifelse(positive_data$Variant %in% c("Heterozygous Deletion", "Homozygous and Heterozygous Deletion"),
                                        "Deletion",
                                        "Non-deletion")
#second distinguish phenotypes by mild (assymptomatic and short stature) and severe (SHOX-related disorder and LWD)
positive_data$severity <- ifelse(positive_data$Diagnosis %in% c("SHOX-related disorder", "LWD"),
                                 "Severe",
                                 "Mild")
#perform fisher test for relationship between deletions and phenotype; not significant; p = 0.0516
fisher.test(positive_data$deletion_status, positive_data$Diagnosis)
#perform fisher test for relationship between deletions and severe phenotype; not significant; p = 0.7965
fisher.test(positive_data$deletion_status, positive_data$severity)


#relationship between DUPLICATIONS and severity
#distinguish duplications from non-duplications
positive_data$duplication_status <- ifelse(positive_data$Variant %in% c("Duplication", "Duplication and Deletion"),
                                           "Duplication",
                                           "Non-duplication")

#perform fisher test for relationship between duplications and phenotype; significant; p = 0.009282
fisher.test(positive_data$duplication_status, positive_data$Diagnosis)
#perform fisher test for relationship between duplications and severity; significant; p = 0.001527
fisher.test(positive_data$duplication_status, positive_data$severity)


#see if there is significant difference in severity between duplications and deletions specifically
#make new data set for copy number variants (CNV) - duplications and deletions
cnv_data <- subset(positive_data, Variant %in% c("Heterozygous Deletion", "Homozygous and Heterozygous Deletion", "Duplication"))
#perform fisher test; significant p = 0.01319
cnv_table <- table(cnv_data$Variant, cnv_data$severity)
fisher.test(cnv_table)

#relationship between POINT VARIANTS (referred here as sequence variants) and severity
#distinguish sequence variants from non-sequence variants
positive_data$variant_status <- ifelse(positive_data$Variant %in% c("Heterozygous variant"),
                                           "Sequence variant",
                                           "Not sequence variant")

#perform fisher test for relationship between duplications and phenotype; significant; p = 0.003827
fisher.test(positive_data$variant_status, positive_data$Diagnosis)
#perform fisher test for relationship between duplications and severity; significant; p = 0.01082
fisher.test(positive_data$variant_status, positive_data$severity)

#severity compared between deletions and sequence variants specifically
vardel_data <- subset(positive_data, Variant %in% c("Heterozygous Deletion", "Homozygous and Heterozygous Deletion", "Heterozygous variant"))
#perform fisher test; significant p = 0.04636
vardel_table <- table(vardel_data$Variant, vardel_data$severity)
fisher.test(vardel_table)

#severity compared between duplications and sequence variants specifically
vardup_data <- subset(positive_data, Variant %in% c("Duplication", "Heterozygous variant"))
#perform fisher test; significant p = 0.001214
vardup_table <- table(vardup_data$Variant, vardup_data$severity)
fisher.test(vardup_table)


# SEX DIFFERENCES IN PHENOTYPE
# stats analysis to test if there is a phenotypic difference between male and female phenotype
# perform fisher test; significant p = 0.0002359
gender_table <- table(positive_data$Sex, positive_data$Diagnosis)
fisher.test(gender_table)

# stats analysis to test if females show more severe phenotype to males
#reassign positive dataset to new dataset for modification
severe_data <- positive_data
#Order clinical severity (high to low): LWD -> SHOX-related disorder -> Short Stature -> Asymptomatic
severe_data$Severity <- recode(
  severe_data$Diagnosis,
  "Asymptomatic" = 0,
  "Short Stature" = 1,
  "SHOX-related disorder" = 2,
  "LWD" = 3)
#perform Mann-Whitney U test; significant p = 0.002524
wilcox.test(Severity ~ Sex, data = severe_data)
