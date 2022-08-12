# Introduction


NCBI: National Center for Biotechnology information (https://www.ncbi.nlm.nih.gov/) <img src="https://www.ncbi.nlm.nih.gov/corehtml/logo256.gif" width="70">

The NCBI is responsible for constantly storing and updating sequence information genomics in the GenBank, to publish an index of scientific articles on biomedicine, biotechnology, biochemistry, genetics and genomics at PubMed, and compiling diseases human genetics in the OMIM,as well as collecting other relevant biotechnological data in various databases. All NCBI databases are available on the internet in a way and can be accessed using the Entrez search engine. The NCBI also offers some tools bioinformatics for DNA, RNA and protein sequence analysis; one of the most used tools is BLAST

BLAST: Basic Local Alignment Search Tool (https://blast.ncbi.nlm.nih.gov/) <img src="https://thebiologynotes.com/wp-content/uploads/2022/07/Basic-Local-Alignment-Search-Tool-BLAST.jpg" width="200">


The Basic Local Alignment Search Tool (BLAST) finds regions of local similarity between sequences. The program compares nucleotide or protein sequences to sequence databases and calculates the statistical significance of matches. BLAST can be used to infer functional and evolutionary relationships between sequences as well as help identify members of gene families.


# Practical session

**1. Sequence and Homology based annotation**

You received a fasta file (seq.fasta) with an unknown sequence from a disease outbreak at Hospital Clínic de Barcelona. In order to detect which is the cause, understand its level of danger and give recommendations to the patients, family members and staff you need to characterize it: 

   **1.1.** We will start the hands-on session with the Basic Local Alignment Sequences Tool (BLAST) https://blast.ncbi.nlm.nih.gov/Blast.cgi which will enable us to compare the sequence with characterized sequences present in different databases. First of all, decide which of the blast are you going to choose according to the type of sequence you have (DNA, RNA or protein). Can you identify the sequence? From which organism the sequence belongs to?


   **1.2.** Visit NCBI https://www.ncbi.nlm.nih.gov/, and make a search from the organism. Indicate the id of the reference sequence belonging to this organism. Download the complete sequence. Identify the coding regions and the corresponding protein product, how many are there?. Locate the secreted TNF binding protein. Which are its coordinates and which are the three last aminoacids that contains?

   **1.3** Identify three homologous species with different genus (tip: Use BLAST!)

**2.** **Bash utility** (use the downloaded file: sequence.fasta)

**2.1.** Can you identify the identifier that is given to the sequence without opening the file (command line) ?


**2.2.** Find the TGGCTT pattern in the fasta file


**2.3.** How many times the pattern appears?


**2.4.** See how many times each TGXCTT appears within the sequence (where X can be A,C,G or T)







