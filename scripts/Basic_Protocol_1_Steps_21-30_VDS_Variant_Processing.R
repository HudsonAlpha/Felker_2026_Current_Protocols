## 21.Set up environmental variables and load in the “tidyverse” and “bigquery” packages. 
#See Support Protocol 2 and Setting_up_python_environment.ipynb
source("Support_Protocol_2_Setting_up_R_environment.R")


## 22.	Read in the file generated in “Extract person_id of  participants with variants of interest,“ and examine the number of rows, loci, and participants from the screen of the VDS
gene <- "CFTR"
input_path <- paste0(gene, "_path.vcf.vds_screen.tsv")
gene_path <- read.csv(input_path, sep = "\t")
number_total <- dim(gene_path)[1]
number_loci <- dim(table(gene_path$locus))[1]
number_participants <- dim(table(gene_path$s))[1]
print(paste0("There are a total of ", number_total, " rows"))
print(paste0("There are ", number_loci, " loci"))
print(paste0("There are ", number_participants, " participants"))


## 23.	Parse locus, allele balance and read depth. The below code creates a variant identifier in a chrom-position-ref-alt format, as well as separating variant call data. 
variant_out <- gene_path
variant_out$chr <- vapply(strsplit(variant_out$locus,":"), `[`, 1, FUN.VALUE=character(1))
variant_out$pos <- vapply(strsplit(variant_out$locus,":"), `[`, 2, FUN.VALUE=character(1))
variant_out$ref <- vapply(strsplit(variant_out$alleles, ","), `[`, 1, FUN.VALUE=character(1))
variant_out$alt <- vapply(strsplit(variant_out$alleles, ","), `[`, 2, FUN.VALUE=character(1))
variant_out$ref <- gsub('\\[', '', variant_out$ref)
variant_out$alt <- gsub('\\]', '', variant_out$alt)
variant_out$ID <- paste0(variant_out$chr, "-", variant_out$pos, "-", variant_out$ref, "-", variant_out$alt)
variant_out$ref_call <- vapply(strsplit(variant_out$AD, ","), `[`, 1, FUN.VALUE=character(1))
variant_out$alt_call <- vapply(strsplit(variant_out$AD, ","), `[`, 2, FUN.VALUE=character(1))
variant_out$ref_call <- as.numeric(gsub('\\[', '', variant_out$ref_call))
variant_out$alt_call <- as.numeric(gsub('\\]', '', variant_out$alt_call))
variant_out$total <- variant_out$ref_call + variant_out$alt_call
variant_out$AB <- variant_out$alt_call / variant_out$total
print("Summary statistics for allele balance")
summary(variant_out$AB)
print("Summary statistics for read depth")
summary(variant_out$total)


## 24.	For the purposes of this analysis, remove calls with an allele balance less than 0.30 (i.e. alternate allele calls are less than 30% of the total calls for that position) as well as calls with less than 15 total reads. This is done as a conservative measure to ensure high-quality alternate allele calls. 
variant_out_strict <- variant_out[which(variant_out$AB >= 0.30 & variant_out$total >= 15 & variant_out$FT == "true"),]
new_rows <- dim(variant_out_strict)[1]
print(paste0(new_rows, " of the original ", number_total, " rows remain after filtering"))
print("New summary statistics for allele balance")
summary(variant_out_strict$AB)
print("New summary statistics for read depth")
summary(variant_out_strict$total)


## 25.	To visualize the distribution of allele balance and read depth, generate the following plots (Figure 1A and B).
options(repr.plot.width=7, repr.plot.height=5)

AB_plot <- ggplot(variant_out, aes(x = AB)) + xlim(-.05,1.3) +
            geom_histogram(bins = 50, aes(y=..density..), alpha=0.8, fill = "#345C75FF", color = "black") +
            geom_density(alpha=.4) + theme_classic() + theme(axis.title.y=element_blank(),
            axis.text.y=element_blank(),
            axis.ticks.y=element_blank(),
            axis.text.x=element_text(size=16),
            axis.title.x=element_text(size=20)) + geom_vline(xintercept=0.3) + xlab("Allele Balance")

pdf("AB_plot.pdf")
AB_plot
dev.off()

depth_plot <- ggplot(variant_out, aes(x = total)) + xlim(0,100) +
            geom_histogram(bins = 50, aes(y=..density..), alpha=0.8, fill = "#C3AF97FF", color = "black") +
            geom_density(alpha=.4) + theme_classic() + theme(axis.title.y=element_blank(),
            axis.text.y=element_blank(),
            axis.ticks.y=element_blank(),
            axis.text.x=element_text(size=16),
            axis.title.x=element_text(size=20)) + geom_vline(xintercept=15) + xlab("Depth")  
pdf("total_read_depth_plot.pdf")
depth_plot 
dev.off()

## 26.	Simplify the table and add All of Us variant count.
working_chr <- unique(variant_out_strict[,c("ID", "s", "GT", "AB", "total")])
variant_table <- data.frame(table(working_chr$ID))
variant_table$Var1 <- as.character(variant_table$Var1)
working_chr2 <- full_join(working_chr, variant_table, by = c("ID"="Var1"))
names(working_chr2)[names(working_chr2) == "Freq"] <- "AoU_Freq"


## 27.	Remove individuals flagged in the All of Us sequencing pipeline. Depending on the analysis, include or exclude related individuals. In this example, we also exclude related individuals. Lists of related individuals and individuals that failed quality control in the “vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux” directory within the version 9 release of the All of Us CDR. 
related <- read.csv("/home/rstudio/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux/relatedness/relatedness_flagged_samples.tsv", sep = "\t")
qc_flagged <- read.csv("/home/rstudio/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux/qc/flagged_samples.tsv", sep = "\t")
flagged <- data.frame(c(related$sample_id, qc_flagged$s))
names(flagged) <- "s"
samples_pass <- anti_join(working_chr2, flagged, by = c("s"))

## 28.	Write this file for future analysis. This file will have the same format as Table 2 in “Understanding Results,” with filtered variants. 
destination_filename <- paste0(gene, "_working_QC.tsv")
write.table(samples_pass, destination_filename, sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)


## 29.	Isolate individuals with different pathogenic variants. As cystic fibrosis is an autosomal recessive condition, we are primarily interested in individuals with homozygote alternate calls or compound heterozygotes. Below we isolate a list of individuals with the deltaF508 CFTR variants, which is responsible for 30-70% of cystic fibrosis cases, depending on ancestry. 
deltaF508 <- samples_pass[samples_pass$ID == "chr7-117559590-ATCT-A", ]
deltaF508_homozygotes <- deltaF508[grepl("^1[/|]1$", deltaF508$GT), ]
length(unique(deltaF508_homozygotes$s))
write.table(deltaF508_homozygotes, "deltaF508_homozygotes.tsv", sep = "\t", quote= FALSE, col.names = TRUE, row.names = FALSE)

#Additionally, extract other individuals with homozygous alternate variants:
other_homozygotes <-  samples_pass[samples_pass$ID != "chr7-117559590-ATCT-A" & grepl("^1[/|]1$", samples_pass$GT), ]
write.table(other_homozygotes, "other_CFTR_homozygotes.tsv", sep = "\t", quote= FALSE, col.names = TRUE, row.names = FALSE)

#As well as possible compound heterozygotes: 
#(phased data is required for determining compound heterozygous state (i.e.., 0|1, 1|0). The below command does not take phasing into consideration )
compound_hets <- samples_pass %>%
  group_by(s) %>%
  filter(n() > 1) %>%
  ungroup() %>% 
  arrange(s) 
write.table(compound_hets, "possible_compound_hets.tsv", sep = "\t", quote= FALSE, col.names = TRUE, row.names = FALSE)


## 30.	(Optional) Incorporate a list of individuals with desired phenotype, as described in Support Protocol 3. The resulting R script generated by the Data Explorer can be pasted here and will define a variable labeled “person_df.” This can be joined with the genomic data to isolate individuals with pathogenic variation and a cystic fibrosis diagnosis: 
dx_samples_pass <- left_join(samples_pass, person_df, by = c(“s” = “person_id”))
