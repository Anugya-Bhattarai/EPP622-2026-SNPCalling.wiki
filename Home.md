# Lab Notebook Wiki 

**Instructions:** Copy each the template to your own github wiki. You are welcome to break into multiple pages if that makes it easier for you, just keep all the sections.

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Your Name: ANUGYA BHATTARAI

Server: SPHINX

Repository URL: 

## Setup

Create directory and symbolically link provided files.

```
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses 
mkdir snpcalling_project
cd snpcalling_project
ln -s /lustre/isaac24/proj/UTK0505/test2/ref
ln -s /lustre/isaac24/proj/UTK0505/test2/reads

```

## Step 1: Quality Control (FastQC + MultiQC)

snps conda envrionment from class was used to run all the downstream pipelines


In snpcalling_project
```
mkdir fastqc 
cd fastqc
nano fastqc.sh
```
In nano file        
```
 for file in ../reads/*fastq.gz
    do
         fastqc -t 2 $file -o . #fastqc on all files in reads folder, thread = 2 and save output in current folder
   done
```
```
bash fastqc.sh
#ran multiqc for fastqc output files present in the current directory

multiqc . 
```
In a new terminal in my home computer, saved the report using
```
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastqc/multiqc_report.html .
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastqc/multiqc_report.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 1609300 | 241395000 | Best Quality |
| B | 321860 | 48279000 | Low coverage |
| C | 1609300 | 241395000 | Adapter and PolyG |
| D | 1609300 | 241395000 | Low quality |

## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

In snpcalling_project directory make a new directory called `fastp` 

```
mkdir fastp
cd fastp
#symlinked the reads:
ln -s ../reads/*gz .

mkdir fastp_trimmed

nano fastp.sh
```
```
for R1 in *_R1.fastq.gz
do
basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
echo $R1
echo $basename

fastp --in1 ${basename}_R1.fastq.gz \
--out1 fastp_trimmed/${basename}_R1.trimmed.fastq.gz \  #directed to trimmed folder
--in2 ${basename}_R2.fastq.gz \
--out2 fastp_trimmed/${basename}_R2.trimmed.fastq.gz \
--detect_adapter_for_pe \
--trim_poly_g \  #added the adapter flag
--thread 2 \
--json fastp_trimmed/${basename}.fastp.json \
--html fastp_trimmed/${basename}.fastp.html

done
```
Now running the fastqc and multiqc again:

In same folder made fastqc_trimmed.sh
```
nano fastqc_trimmed.sh
```
```
for file in *.trimmed.fastq.gz
do
    fastqc -t 2 $file -o . #fastqc on all files in trimmed folder, thread = 2 and save output in current folder
done
```
```
bash fastqc_trimmed.sh
multiqc .
```
In local computer:
```
~$ scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastp/fastp_trimmed/multiqc_report_trimmed.html ~/Documents/EPP_622
multiqc_report_trimmed.html       
```
MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastp/fastp_trimmed/multiqc_report_trimmed.html 
`

For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 1609300| 1609300 | 150.0 | 150.0 |
| B | 321860 | 321860 | 150 | 150 |
| C | 1609300 | 1577258 | 150 | 125.9 |
| D | 1609300 | 1609300 | 150 | 150 |

## Step 3: Alignment (bwa-mem2 + samtools)

```
mkdir mapping #in snpcalling_project
cd mapping
nano bwamem

 Loop over every trimmed R1 file.
for R1 in ../fastp/fastp_trimmed/*_R1.trimmed.fastq.gz
do
    # Get R2 name by switching R1 with R2, retaining the full path
    R2="${R1/_R1/_R2}"

    # Find the short sample name - no path
    # first, extract the filename from a full file path.
    # The ## tells Bash to find the longest possible match from
    # the beginning of the string and delete it.
    # The */ matches any text ending with a forward slash.
    SAMPLE="${R1##*/}"
    # second, remove _R1.trimmed.fastq.gz from the file name
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    echo "$R1"
    echo "$R2"
    echo "$SAMPLE"

    bwa-mem2 mem \
        ../ref/sacCer3.fa \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        -t 2 \
	$R1 \
	$R2 \
      | samtools sort \
        -@ 2 \
        -o ${SAMPLE}.sorted.bam \
        -

    ## Build an index
    samtools index "${SAMPLE}.sorted.bam"

done
```
In terminal
```
bash bwamem.sh
```
to run multiqc
```
nano multiqc.sh
```

```
for bamfile in *bam
do
	# The ${VAR%pattern} syntax removes "pattern" from the END of the value.
	SAMPLE=${bamfile%.sorted.bam}
	echo $SAMPLE

	samtools stats -@ 2 $bamfile > $SAMPLE.stats.txt
	samtools flagstat -@ 2 $bamfile > $SAMPLE.flagstat.txt
	samtools coverage $bamfile > $SAMPLE.coverage.txt

done
```
In terminal

```
bash multiqc.sh
multiqc .
```

### Results

MultiQC report path and name: `lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/mapping/multiqc_bwamem_report.html
`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100| 100| 20.0|
| B | 100 | 100 | 4.0 |
| C | 100 | 100 | 16.4 |
| D | 100 | 100 | 19.1 |

## Step 4: Variant Calling (bcftools mpileup + call)

```
mkdir bcftools
cd bcftools

#make a list of BAM files that points to the bam files folder
ls ../mapping/*.sorted.bam > bam_list.txt

nano variant_calling.sh

module load bcftools/1.19-gcc

bcftools mpileup \
  -Ou \
  -q 5 \
  -b bam_list.txt \
  -f ../ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call \
  -m \
  -v \
  --ploidy 1 \
  -Oz \
  -o snpcalling_project.raw.vcf.gz

```
```
bash variant_calling.sh

bcftools index -t snpcalling_project.raw.vcf.gz

bcftools stats snpcalling_project.raw.vcf.gz > snpcalling_project.raw.stats.txt

grep "^SN" snpcalling_project.raw.stats.txt

```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/snpcalling_project.raw.stats.txt 
`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
#filtering gentle
bcftools filter -e 'QUAL<20 || INFO/DP<5' -Oz -o gentle.vcf.gz snpcalling_project.raw.vcf.gz

#filtering stringent
bcftools filter -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' -Oz -o stringent.vcf.gz snpcalling_project.raw.vcf.gz
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/gentle.vcf.gz
`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/stringent.vcf.gz`

To get stats in same place
```
nano stats.sh

bcftools index -t gentle.vcf.gz
bcftools index -t stringent.vcf.gz

bcftools stats gentle.vcf.gz > gentle.stats.txt
bcftools stats stringent.vcf.gz > stringent.stats.txt

grep "^SN" gentle.stats.txt
grep "^SN" stringent.stats.txt

bash stats.sh


```

| VCF | number of SNPs |
| --- | --- |
| raw | 4920|
| gentle | 4869 |
| stringent | 4774 |

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

```
cp /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py .
cp /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf .

```

evaluate_snps_v4.py:

```bash
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls snpcalling_project.raw.vcf.gz --all-samples --tag raw --outdir eval_raw
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls gentle.vcf.gz --all-samples --tag gentle --outdir eval_gentle
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls stringent.vcf.gz --all-samples --tag strict --outdir eval_stringent

```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
cat eval_raw/summary_all_runs.tsv eval_gentle/summary_all_runs.tsv eval_stringent/summary_all_runs.tsv

```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 |1.0000 | 0.9728 | 0.9862 | 
| A | strict | 4772 | 0 | 228| 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:

Date generated:

Exact prompt:

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?