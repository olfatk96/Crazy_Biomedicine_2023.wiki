# Introduction

The microbiome is the set of microbial organisms (microbiota) including its genes and
metabolites, which inhabit a certain niche. The human microbiome comprises the microbial
communities that line our skin and mucous membranes. Several studies have recognized its
essential role in the regulation of metabolic and physiological processes.

Our understanding of the human microbiome, largely formed by non cultivable organisms,
has historically been limited by the inability to study communities as a whole with classical
microbiological techniques. In the last decade, however, advances in next-generation
sequencing techniques (NGS) have allowed the simultaneous study of microbial
communities by analyzing nucleic acids present in a sample, identifying and characterizing,
in different niches and conditions, the different species: archaea, bacteria, viruses and fungi.
Currently, the most common strategies in microbiome studies are gene amplicon techniques
(16S ribosomal RNA-specific sequencing) and metagenomics (whole-genome shotgun
(WGS) sequencing). In both cases, the presence and abundance of the different taxa in
a sample can be determined. With these techniques, great scientific advances have been
achieved, from the description of the variation of the microbiome in different conditions or the
definition of new metabolic pathways, enzymes, antibiotics, etc.

The 16S subunit ribosomal gene has nine hypervariable regions that
can be amplified with the use of universal PCR primers. Sequencing of these amplicons and comparison to rRNA sequence
databases such as the SILVA database https://www.arb-silva.de/ , allows assessing
what taxa are present in a sample, and their relative abundances.
<p align="center">
<img src="https://www.repertoire.co.jp/en/asset/imgs/research/technology/16srrnainfo/thumb_01.png" width="500" >
</p>
Here we will be analyzing 16S rRNA sequencing from Fecal Immunochemical test samples. This samples are used here in Catalonia, as in other regions around the world, for Colorectal cancer (CRC) screening. They signal if there is the presence of hidden blood on the stool. If positive a colonoscopy is carried out. 

# Practical session

The input samples and different files that you will need during this session are available at: https://github.com/olfatk96/Crazy_Biomedicine_2022/tree/main/Metagenomics

## Quality control and filtering and trimming

{Part en el meu ordinador personal, fins out}

Dada2 pipeline, uses an algorithm (dada) that needs a matrix containing the error model of the data, in order to correct amplicon errors.

Let's create an object with the learning of the error rates for both forward and reverse reads:

```{r}
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
```


After that, dereplication, sample inference and merge of paired reads: So we want to combine identical sequence into unique sequences and assess their abundances. Here it is where we use the dada algorithm that uses the learning errors. 
We merge both forward and reverse reads to obtain full denoised sequences. 


```{r}
mergers <- vector("list", length(sample.names))
names(mergers) <- sample.names

for(sam in sample.names) {
  # cat("Processing:", sam, "\n")
  derepF <- derepFastq(filtFs[ startsWith(basename(filtFs), sprintf("%s_F",sam)) ], verbose = T)
  ddF <- dada(derepF, err=errF, multithread=TRUE)
  
  derepR <- derepFastq(filtRs[ startsWith(basename(filtRs), sprintf("%s_R",sam)) ], verbose = T)
  ddR <- dada(derepR, err=errR, multithread=TRUE)
  
  merger <- mergePairs(ddF, derepF, ddR, derepR)
  mergers[[sam]] <- merger
}
rm(derepF); rm(derepR)
```


Construct sequence table:
```{r}
seqtab <- makeSequenceTable(mergers)
```

Remove chimeras (the source of these sequences can be experimental, they are a combination of left-segment and right-segment from two more abundant "parent" sequences).

```{r}
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE)
dim(seqtab)
dim(seqtab.nochim)
(ncol(seqtab)-ncol(seqtab.nochim))
(ncol(seqtab)-ncol(seqtab.nochim))/ncol(seqtab)
1 - sum(seqtab.nochim)/sum(seqtab)
```

## Taxonomy assignment 

```{r}
#Indicate the path were the database is found
path.tut <- "path"
tax <- assignTaxonomy(seqtab.nochim, sprintf("%s/silva_nr_v132_train_set.fa.gz",path.tut), multithread=TRUE)
```


Add species
```{r}
tax_spec <- addSpecies(tax, sprintf("%s/silva_species_assignment_v132.fa.gz",path.tut))
```


Remove "." from any taxa names because it will break part of the pipeline later that relies on splitting names by "."
```{r}
tax[ grepl('\\.',tax) ] <- gsub('\\.','_',tax[grepl('\\.',tax)])
tax_spec[ grepl('\\.',tax_spec) ] <- gsub('\\.','_',tax_spec[grepl('\\.',tax_spec)])
```



Inspect taxonomic assignments
```{r}
tax.print <- tax # Removing sequence rownames for display only
rownames(tax.print) <- NULL
head(tax.print)

tax_spec.print <- tax_spec # Removing sequence rownames for display only
rownames(tax_spec.print) <- NULL
head(tax_spec.print)

summary(is.na(tax_spec.print[,"Phylum"]))
summary(is.na(tax_spec.print[,"Class"]))
summary(is.na(tax_spec.print[,"Order"]))
summary(is.na(tax_spec.print[,"Family"]))
summary(is.na(tax_spec.print[,"Genus"]))
summary(is.na(tax_spec.print[,"Species"]))
```


Application of some changes and filters in the result (Not shown here, for time constrains). We are going to upload the final tables and continue here with the exploration (Indicate the path in which you downloaded the tables): 

```{r}
asv_table <- readRDS("path/asv.rds")
tax_table <- readRDS("path/taxtable.rds")
metadata <- readRDS("path/metadata.rds")

```

## Alpha and beta diversity metrics and Comparison of groups

Creation of the phyloseq object for further exploration. Load the package to be used:
```{r}
library(phyloseq)
```

Creation of the phyloseq object: 

``` {r}
OTU = otu_table(asv_table, taxa_are_rows=TRUE)
TAX = tax_table(Tax_table)
samples = sample_data(Metadata)
```

```{r}
dim(OTU)
dim(TAX)
dim(samples)
```

``` {r}
ps <- phyloseq(OTU, TAX, samples)
```

```{r}
ps 
```

Exploration of the data: 

How many males and females you have in the group? Which is their median age?

```{r}
median(ps@sam_data$Age, na.rm = TRUE)
```

```{r}
ps_males <- subset_samples(ps, ps@sam_data$Sex == "Male")
ps_females <- subset_samples(ps, ps@sam_data$Sex == "Female")
```

```{r}
median(ps_males@sam_data$Age, na.rm = TRUE)
median(ps_females@sam_data$Age, na.rm = TRUE)
```

Which are the diagnostic groups (See variable Dx):

```{r}
table(ps@sam_data$Dx)
```


Calculation of alpha diversity metrics

```{r}
rich = estimate_richness(ps, measures = c("Observed","Shannon", "Simpson"))
```

Which is the sample that has more diversity (Observed index)?
```{r}
#Write the command 
```

Plotting and comparing between Diagnostic groups: 
```{r}
alpha_meas = c("Observed","Shannon","Simpson")
(p <- plot_richness(ps, "Dx", "Dx", measures=alpha_meas))
blue.bold.italic.16.text <- element_text(face = "bold.italic", color = "black", size = 10)
p1 <- p + geom_boxplot(data=p$data, aes(x=Dx, y=value, color = NULL ), alpha=0.1) + stat_compare_means( label.y.npc = "bottom", label.x.npc = "center") + theme(axis.text.x = blue.bold.italic.16.text)
```


Calculation of beta diversity metrics

``` {r}
bray_distance_samples <- as.matrix(distance(ps, method = "bray"))
```

Plot of diversity metrics

``` {r}
pslog <- transform_sample_counts(ps, function(x) log(1 + x))
out.pcoa.log <- ordinate(ps,  method = "MDS", distance = "bray")
evals <- out.pcoa.log$values[,1]


plot_ordination(pslog, out.pcoa.log, color = "Risk",
                  shape = "Phase") +
  labs(col = "Dx", shape = "Phase", size = 20)+
  coord_fixed(sqrt(evals[2] / evals[1]))
```

Comparison of a particular bacteria between groups of Diagnosis




