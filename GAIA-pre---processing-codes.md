**GAIA: What is it?** 

GAIA is an online software developed by Sequentia Biotech that is aimed to functional and taxonomical analyze metagenomics data (https://metagenomics.sequentiabiotech.com/). GAIA is aimed to taxonomically classify microorganisms, starting from their DNA sequences. As well as others bioinformatics' tool, GAIA has the ability to detect until strains level. This, makes GAIA a great choice, since strains detection has been demonstrated to give a strong support in clinical and environmental issues.

On the other hand, working in this context could lead to obtain some false positive during the analysis. The high number of false positive detected by GAIA, is due to the great similarity of microorganisms' genomes having the same species but different strains. 

The aim of our project has been to improve GAIA's ability to correctly detect and classify strains. To accomplish this, we used some machine learning classification techniques, benchmarking different models. 

We obtained a final model that improved GAIA. Since this, that model has been integrated into GAIA pipeline. 

**Pre-processing part of the research**

In order to train a machine learning model of classification, the first thing we did was looking for data. In fact, in this field, higher the number of samples, better the prediction made by the model. We used public repositories, such as SRA and ENA, searching for datasets with some characteristics: 

1. Mock communities of metagenomics
2. Analyzed by WGS 
3. WGS by Illumina Platform 

We found seven datasets: 

1. SRR6392275  
https://trace.ncbi.nlm.nih.gov/Traces/sra/?run=SRR6392275

2. SRR172902
https://trace.ncbi.nlm.nih.gov/Traces/sra/?run=SRR172902

3. ERR3413876
https://www.ebi.ac.uk/ena/browser/view/ERR3413876

4. SRR2822457 
https://trace.ncbi.nlm.nih.gov/Traces/sra/?run=SRR2822457

5. ERR3597814
https://www.ebi.ac.uk/ena/browser/view/ERR3597814

6. SRR172903
https://trace.ncbi.nlm.nih.gov/Traces/sra/?run=SRR172903

7. SRR5275893 
https://trace.ncbi.nlm.nih.gov/Traces/sra/?run=SRR5275893

Each dataset was in FASTQ format, so the first thing we did was the quality control and trimming: 

**1.	python /scripts/trimming.py/ -i Data -o Data/output -t 10 -v -P illumina**

Then, the data were processed by GAIA: 

**2.	/scripts/gaia2/main_server.sh --pairs pairs.json --input /Trimmed_files --output Gaia_output --threads 10 --mode wgs --index /media/sequentia/synology_office/andreu/Gaia_db_202004/WGS+WTS/Prokaryotes/db.prokaryotes.1.fasta.gz**

The pairs.json files have been created for each sample using

**3.	echo ‘[{“forward”: SRR2822457_1.fastq.gz”, “reverse”:” SRR2822457_2. fastq”}}’ | jq “.” > pairs.json**

Then we ran GAIA other three times. Why? Because we have million of prokaryotes’ sequences and it is not possible to archive them into one unique file. So, we have 4 databases and we have to use all of them with our sequences, to ensure higher coverage. We obtained from this step four folders: Gaia_output, Gaia_output2, Gaia_output3 and Gaia_output4. In each folder, there are two important files: one is the **parsed1.txt** and the other is the **strain.count.txt**. 
Then we had to merge the results. We first had have created a folder named merged_analysis and then we used:  

**4.	ls Gaia_output3/ | grep SRR | while read line ; do mkdir merged_analysis/$line ; done** 

**5.	ls Gaia_output3/ | grep SRR | while read line ; do cat Gaia_output1/$line/parsed1.txt Gaia_output2/$line/parsed1.txt Gaia_output3/$line/parsed1.txt Gaia_output4/$line/parsed1.txt | sort -k1,1V -S 5G | python /scripts/gaia2/merge.py > merged_analysis/$line/parsed1.txt ; done**

We obtained a parsed1.txt file from the previous results. Now, we have to run GAIA for the last time, specifying as output merged_analysis folder and –start 3. Since this moment we’ll work on parsed file. 

Let's explore the composition of this file: 

There are 9 columns: 

ERR3413876.2	98	100	439375	0		439375_CP000758.1	1785239	1784948

_Column1: This is the name indicating the reads_
_Column2: identity %_
_Columns3: coverage %_
_Columns4: TAX ID, according to NCBI nomenclature_
_Columns5: code indicating the multiple mapped, uniquely mapped and uniquely + unique region mapped (0,1,2)._
_Column6: this is an empty column_
_Column7: TAX ID_locus (chromosome), according to NCBI nomenclature_
_Columns8: bp in forward and reverse strand_

We have to obtain now a file with strain ID and genome length. The first thing we have to do is select only the TAX ID_locus of the whole genome: 

**6.	grep ‘CP\|AE\|CY’ parsed1.txt > parsed1_unique.txt**

We need only these patterns because we are looking for the whole genome length. We have to focus our research only on the CP – AE – CY (from NCBI we know that they refer to the whole genome sequencing of those strains). 

Then we selected only the ones that has the fifth columns different from zero, indicating the uniquely mapped and uniquely + unique region mapped. 
In fact, zero indicates multi-mapped reads, that are the sequences that map more than one time on the genome, so we have to ignore the features with this code. We are interest in those that have code = 1 or code = 2. Now, we have to take into account one thing: the features with code = 2 are strains’ candidates because if a strain it is present inside the sample it has to be in a unique region and uniquely mapped.  So, why we decide to retrieve also the ones with code = 1 if then we’ll use only those with code = 2? We want to know if the coverage is uniform across the genome, it means if we have two strains A and B that belong to the same species, could be that they are different only for the presence of one gene in one of the two strains. So we can know which of the two strains is present in our sample considering the ones that has reads mapping on the unique region (the gene that the other strain hasn’t); and so we can conclude that the strain A is present and not the B in our sample. But, to confirm that the strain A is present in the sample it should have a uniform y constant coverage across the genome (if this not happen, it is a false positive). 

**7.	awk ‘( != 0){print;}’ parsed1_unique.txt > parsed1_final.txt**

Then:

**8.	awk '(==2)' parsed1_final.txt | cut -f7 | sort -u | grep -w -F -f - db.prokaryotes.1.fasta.gz.fai > match1.txt**
**9.	awk '(==2)' parsed1_final.txt | cut -f7 | sort -u | grep -w -F -f - db.prokaryotes.2.fasta.gz.fai > match2.txt**
**10.	awk '(==2)' parsed1_final.txt | cut -f7 | sort -u | grep -w -F -f - db.prokaryotes.3.fasta.gz.fai > match3.txt**
**11.	awk '(==2)' parsed1_final.txt | cut -f7 | sort -u | grep -w -F -f - db.prokaryotes.4.fasta.gz.fai > match4.txt**

We used these four functions to obtain the genome length of the candidates’ strains comparing the parsed file with the databases in fai format. So we used awk to specify that we want to match only those features that have the code = 2 of the parsed file, then we cut the column 7 that contains the tax id + the locus (CP, AE or CY), because we only are interested in these tags. We used sort -u to eliminate duplicates and order the results and finally the function grep -w -F -f to intersect our list with the databases lists. 

**12.	 for i in match_*.txt; do cat $i >> merged.txt; done**

Then we used this command to merge the results of the four steps below and then we use this: 

**13.	awk ‘BEGIN{FS="\t"}{print "\t""\t"}’ merged.txt > db.sizes**

The output should be like this: 

_223283_AE016853.1 6397126_
_314225_CP000157.1 3052398_
_292415_CP000116.1 2909809_


We need this output to use bedtools makewindows with the chromosome and the genome length (it is not a BED file). Now we need to create a FASTA file with the sequences of the candidates’ strains. To do this we can use the Seqtk toolkit: 

**15.	for i in $(cat strain.txt) ; do samtools faidx db.prokaryotes.1.fasta.gz $i; done  >> out_1.fa**

(we have to do the same for the 4 databases and then merge the outputs). 

The same function has been used for the other databases and the final output file is the result of the merged previous outputs. The strains.txt is the first line of the merged.txt file (containing the tax id and the chromosome of interest). We did the merge using this command: 
 
**16.	awk ‘BEGIN{RS=">"; FS="\n"; ORS=""} (FNR==1){next} { name=; seq=; gsub(/(^[^\n]*|)\n/,"",seq) }  !(seen[seq]++){ print ">"  }' out1.fa out2.fa out3.fa > outfinal.fasta**

To merge the output in FASTA format from the previous steps we have to specify with awk that we don’t want replicates, because this could affect our results. So: 
1.	Awk RS defines a line. Awk reads line by line by default. In our case we fix it into the symbol of the FASTA ID, 
2.	Awk FS is any single character or regular expression which you want to use as a input field separator, 
3.	Awk ORS is an Output equivalent of RS. Each record in the output will be printed with this delimiter.
4.	Awk FNR will give your number of records for each input file.
5.	The ‘g’ in gsub() stands for “global,” which means replace everywhere.
6.	The following command: !(seen[seq]++) remove the duplicates lines. 
7.	Then we specify our output

**17.	bedtools makewindows -g db.sizes -w 1000 | nucBed -fi output_final.fa -bed stdin | awk 'BEGIN{FS="\t"}{print "\t""\t""\t""\t"0}' | grep -v "#" > db.windows**
The output should be like this: 

           
_223283_AE016853.1	1000	2000	0.557000	0_
_223283_AE016853.1	2000	3000	0.565000	0_
_223283_AE016853.1	3000	4000	0.569000	0_


The aim of this step is to create windows of 1000 bp of the genome (makewindows – bedtools), then we use nucBed to retrieve different information about those windows such as: 

-	%AT content
-	%GC content
-	Number of As observed
-	Number of Cs observed
-	Number of Gs observed
-	Number of Ts observed
-	Number of Ns observed
-	Number of other bases observed
-	The length of the explored sequence/interval.
-	The sequence extracted from the FASTA file. (optional, if -seq is used)
-	The number of times a user defined pattern was observed. (optional, if -pattern is used.)
Then we use awk to print only the columns of interest: chr, start and end position, GC % content and undefined nucleotides. Finally, with grep -v we exclude the # symbols that can lie in our data. 
Finally, to construct the final file:

**18.	awk ‘BEGIN{FS="\t”}{if (!=”NA” && NF==9 && >=99 && >=99) {if (>) {start= ; end=} else {start= ; end=} ; print ”\t”start”\t”end}}’ parsed1_final.txt | sortBed -i stdin | bgzip > trustful.alignments.bed.gz**

The file trustful.alignments.bed.gz is formed by the last three columns of parsed1_final.txt and it is a BED file, containing chromosome name, start and end position. 

**19.	 bedtools intersect -a db.windows -b trustful.alignments.bed.gz -c | bgzip > trustful.alignments.windows.bed.gz**

Then we do an intersect with bedtools of the previous file with the db.windows and we obtain the trustful.alignments.windows.bed.gz. This file would be like this: 

_223283_AE016853.1	0	1000	0.571000	0	0_
_223283_AE016853.1	1000	2000	0.557000	0	0_


**20.	nReads=$(cut -f1 parsed1_final.txt| uniq | wc -l) ; zcat trustful.alignments.windows.bed.gz | awk -v totalReads=$nReads ‘BEGIN{FS=”\t”}; {split(,a,”_”) genomeLen[a[1]]+=- ; mappedReads[a[1]]+= ; if (>0) {binsCovered[a[1]]++} else {binsNotCovered[a[1]]++ ; GCcontentNotCovered[a[1]]+= ; NcontentNotCovered[a[1]]+=/(-)}}END{for (x in genomeLen) {print x”\t”genomeLen[x]”\t”binsCovered[x]/(binsCovered[x]+binsNotCovered[x])”\t”GccontentNotCovered[x]/+binsNotCovered[x]”\t”NcontentNotCovered[x]/binsNotCovered[x]”\t”mappedReads[x]”\t”totalReads}}’ | sort -k1,1V  > final_table.txt**

First of all, we create the final_table.txt in which there are all the columns but not the last, indicating the presence (1) or absence (0) of strains. 
We first added the last column with all zero: 

**21.	 awk ‘NR==1 {print} NR>1 {printf(“%s\t%s\n”, , “0”) }’ final_table.txt. > final_table.txt**

Then we detect which tax ids were present in our final dataset, using grep -w (names of tax ids of all the strains of the paper). The ones that were present in our list have to be the 1 in the last column instead of the 0, so we use the following code to change it: 

**22.	awk ‘BEGIN{FS=OFS=”\t”} ~/^(tax ids of the strains that are present in the dataset)$/ {=”1”}1’ final_table.txt > final_table.txt**

Strains	Genome length Ratio 1kbp – bins covered	Ratio GC content uncovered bins Ratio N content uncovered bins 	Reads mapped Total Reads Class
293	6771240 	0.000295	        0.676373	                 0.00015	                 2	    4579282	   0



The results of our analysis: 

29.	SRR6392275: 23/25 21 
30.	SRR172902: 7/22 7 
31.	ERR3413876: 21/30 8 
32.	SRR2822457: 2/20 2 
33.	ERR3597814: 0/10 0
34.	SRR172903: 2/20 2
35.	SRR5275893: 2/20  2

