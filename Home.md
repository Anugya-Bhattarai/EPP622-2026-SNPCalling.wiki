# SNP CALLING Lab Notebook Wiki 

Your Name: ANUGYA BHATTARAI

Server: SPHINX

Repository URL: https://github.com/Anugya-Bhattarai/EPP622-2026-SNPCalling/wiki

## Setup

Create directory and symbolically link provided files.

```
# Navigate to the analyses project directory
cd /lustre/isaac24/proj/UTK0505/abhatt18/analyses 

# Create main directory for the SNP calling project
mkdir snpcalling_project
cd snpcalling_project

# Symbolically link reference genome and raw FASTQ read directories
ln -s /lustre/isaac24/proj/UTK0505/test2/ref
ln -s /lustre/isaac24/proj/UTK0505/test2/reads

```

## Step 1: Quality Control (FastQC + MultiQC)

snps conda envrionment from class was used to run all the downstream pipelines.
In snpcalling_project:
```
mkdir fastqc 
cd fastqc
nano fastqc.sh
```
In nano file        
```
# Run FastQC on all paired-end FASTQ files in the raw reads directory
 for file in ../reads/*fastq.gz
    do
         fastqc -t 2 $file -o . #fastqc on all files in reads folder, thread = 2 and save output in current folder
   done
```
```
# Execute FastQC quality assessment
bash fastqc.sh

#ran multiqc for fastqc output files present in the current directory
multiqc . 
```
To view the HTML report locally on local machine terminal
```
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastqc/multiqc_report.html .
```

Calculate exact total reads, total bases, and average read lengths per sample

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastqc/multiqc_report.html`


| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 1609300 | 241395000 | Best Quality |
| B | 321860 | 48279000 | Low coverage |
| C | 1609300 | 241395000 | Adapter and PolyG |
| D | 1609300 | 241395000 | Low quality |

## Step 2: Read Trimming and Filtering (fastp)

In snpcalling_project directory make a new directory called `fastp` 

```
mkdir fastp
cd fastp

#symlinked the reads:
ln -s ../reads/*gz .

mkdir fastp_trimmed

nano fastp.sh
```
In `fastp.sh`

```
# Loop through all R1 raw read files and process paired-end reads with fastp
for R1 in *_R1.fastq.gz
do
# Extract base sample name without path or extension
basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
echo $R1
echo $basename

# Run fastp with automatic adapter detection and polyG tail trimming
fastp --in1 ${basename}_R1.fastq.gz \
--out1 fastp_trimmed/${basename}_R1.trimmed.fastq.gz \  
--in2 ${basename}_R2.fastq.gz \
--out2 fastp_trimmed/${basename}_R2.trimmed.fastq.gz \
--detect_adapter_for_pe \
--trim_poly_g \  #added the adapter flag
--thread 2 \
--json fastp_trimmed/${basename}.fastp.json \
--html fastp_trimmed/${basename}.fastp.html

done
```
Execute `fastp.sh`:
```
bash fastp.sh
```

Now running the fastqc and multiqc again:
In same folder made fastqc_trimmed.sh
```
nano fastqc_trimmed.sh
```
In `fastqc_trimmed.sh`:

```
for file in *.trimmed.fastq.gz
do
    fastqc -t 2 $file -o . #fastqc on all files in trimmed folder, thread = 2 and save output in current folder
done
```
Ran Fastqc and Multiqc
```
bash fastqc_trimmed.sh
multiqc .
```
In local computer:
```
~$ scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastp/fastp_trimmed/multiqc_report_trimmed.html ~/Documents/EPP_622
multiqc_report_trimmed.html       
```
Calculate the total reads, then the total bases, then the average read length for each file.

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

### Results

MultiQC report path and name: `lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/fastp/fastp_trimmed/multiqc_report_trimmed.html` 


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

#Loop over every trimmed R1 file.
# Align trimmed paired-end reads to reference genome, add read groups, and sort BAM files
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
In multiqc.sh:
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
```
In variant_calling.sh:

```
module load bcftools/1.19-gcc

# Align trimmed paired-end reads to reference genome, add read groups, and sort BAM files
bcftools mpileup \
  -Ou \
  -q 5 \
  -b bam_list.txt \
  -f ../ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o snpcalling_project.raw.vcf.gz

```
```
bash variant_calling.sh

# Index the raw VCF file
bcftools index -t snpcalling_project.raw.vcf.gz

# Generate summary statistics for the raw callset
bcftools stats snpcalling_project.raw.vcf.gz > snpcalling_project.raw.stats.txt

# Display Summary Numbers (SN) section of raw variant statistics
grep "^SN" snpcalling_project.raw.stats.txt

```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/snpcalling_project.raw.stats.txt 
`

## Step 5: Filtering (bcftools filter)

### Commands

Two filtering thresholds were evaluated:

Gentle: Exclude variants with quality score QUAL < 20 OR total depth INFO/DP < 5.

Stringent: Exclude variants with QUAL < 30 OR total depth INFO/DP < 10 OR root mean square mapping quality INFO/MQ < 40.

```bash
#filtering gentle
bcftools filter -e 'QUAL<20 || INFO/DP<5' -Oz -o gentle.vcf.gz snpcalling_project.raw.vcf.gz

#filtering stringent
bcftools filter -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' -Oz -o stringent.vcf.gz snpcalling_project.raw.vcf.gz

# Create script to index and generate stats for filtered callsets
nano stats.sh
```
In stats.sh:

```
# Index filtered VCF files
bcftools index -t gentle.vcf.gz
bcftools index -t stringent.vcf.gz

# Generate stats for gentle and stringent callsets
bcftools stats gentle.vcf.gz > gentle.stats.txt
bcftools stats stringent.vcf.gz > stringent.stats.txt

# Extract Summary Numbers for verification
grep "^SN" gentle.stats.txt
grep "^SN" stringent.stats.txt

bash stats.sh
```
### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/gentle.vcf.gz
`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/stringent.vcf.gz`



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
# Benchmark raw, gently filtered, and stringently filtered callsets against ground truth
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls snpcalling_project.raw.vcf.gz --all-samples --tag raw --outdir eval_raw
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls gentle.vcf.gz --all-samples --tag gentle --outdir eval_gentle
python3 evaluate_snps_v4.py --truth truth_snps.vcf --calls stringent.vcf.gz --all-samples --tag strict --outdir eval_stringent

```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project$ tree .
.
├── bcftools
│   ├── bam_list.txt
│   ├── eval_gentle
│   │   ├── Sample_A_gentle_false_negatives.tsv
│   │   ├── Sample_A_gentle_false_positives.tsv
│   │   ├── Sample_A_gentle_genotype_confusion.tsv
│   │   ├── Sample_B_gentle_false_negatives.tsv
│   │   ├── Sample_B_gentle_false_positives.tsv
│   │   ├── Sample_B_gentle_genotype_confusion.tsv
│   │   ├── Sample_C_gentle_false_negatives.tsv
│   │   ├── Sample_C_gentle_false_positives.tsv
│   │   ├── Sample_C_gentle_genotype_confusion.tsv
│   │   ├── Sample_D_gentle_false_negatives.tsv
│   │   ├── Sample_D_gentle_false_positives.tsv
│   │   ├── Sample_D_gentle_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── eval_raw
│   │   ├── Sample_A_raw_false_negatives.tsv
│   │   ├── Sample_A_raw_false_positives.tsv
│   │   ├── Sample_A_raw_genotype_confusion.tsv
│   │   ├── Sample_B_raw_false_negatives.tsv
│   │   ├── Sample_B_raw_false_positives.tsv
│   │   ├── Sample_B_raw_genotype_confusion.tsv
│   │   ├── Sample_C_raw_false_negatives.tsv
│   │   ├── Sample_C_raw_false_positives.tsv
│   │   ├── Sample_C_raw_genotype_confusion.tsv
│   │   ├── Sample_D_raw_false_negatives.tsv
│   │   ├── Sample_D_raw_false_positives.tsv
│   │   ├── Sample_D_raw_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── eval_stringent
│   │   ├── Sample_A_strict_false_negatives.tsv
│   │   ├── Sample_A_strict_false_positives.tsv
│   │   ├── Sample_A_strict_genotype_confusion.tsv
│   │   ├── Sample_B_strict_false_negatives.tsv
│   │   ├── Sample_B_strict_false_positives.tsv
│   │   ├── Sample_B_strict_genotype_confusion.tsv
│   │   ├── Sample_C_strict_false_negatives.tsv
│   │   ├── Sample_C_strict_false_positives.tsv
│   │   ├── Sample_C_strict_genotype_confusion.tsv
│   │   ├── Sample_D_strict_false_negatives.tsv
│   │   ├── Sample_D_strict_false_positives.tsv
│   │   ├── Sample_D_strict_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── evaluate_snps_v4.py
│   ├── gentle.stats.txt
│   ├── gentle.vcf.gz
│   ├── gentle.vcf.gz.tbi
│   ├── snpcalling_project.raw.stats.txt
│   ├── snpcalling_project.raw.vcf.gz
│   ├── snpcalling_project.raw.vcf.gz.tbi
│   ├── stats.sh
│   ├── stringent.stats.txt
│   ├── stringent.vcf.gz
│   ├── stringent.vcf.gz.tbi
│   ├── truth_snps.vcf
│   ├── truth_snps.vcf.gz
│   └── variant_calling.sh
├── fastp
│   ├── fastp.sh
│   ├── fastp_trimmed
│   │   ├── fastqc_trimmed.sh
│   │   ├── multiqc_data
│   │   │   ├── multiqc_fastqc.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   └── multiqc_sources.txt
│   │   ├── multiqc_report_trimmed.html
│   │   ├── Sample_A.fastp.html
│   │   ├── Sample_A.fastp.json
│   │   ├── Sample_A_R1.trimmed_fastqc.html
│   │   ├── Sample_A_R1.trimmed_fastqc.zip
│   │   ├── Sample_A_R1.trimmed.fastq.gz
│   │   ├── Sample_A_R2.trimmed_fastqc.html
│   │   ├── Sample_A_R2.trimmed_fastqc.zip
│   │   ├── Sample_A_R2.trimmed.fastq.gz
│   │   ├── Sample_B.fastp.html
│   │   ├── Sample_B.fastp.json
│   │   ├── Sample_B_R1.trimmed_fastqc.html
│   │   ├── Sample_B_R1.trimmed_fastqc.zip
│   │   ├── Sample_B_R1.trimmed.fastq.gz
│   │   ├── Sample_B_R2.trimmed_fastqc.html
│   │   ├── Sample_B_R2.trimmed_fastqc.zip
│   │   ├── Sample_B_R2.trimmed.fastq.gz
│   │   ├── Sample_C.fastp.html
│   │   ├── Sample_C.fastp.json
│   │   ├── Sample_C_R1.trimmed_fastqc.html
│   │   ├── Sample_C_R1.trimmed_fastqc.zip
│   │   ├── Sample_C_R1.trimmed.fastq.gz
│   │   ├── Sample_C_R2.trimmed_fastqc.html
│   │   ├── Sample_C_R2.trimmed_fastqc.zip
│   │   ├── Sample_C_R2.trimmed.fastq.gz
│   │   ├── Sample_D.fastp.html
│   │   ├── Sample_D.fastp.json
│   │   ├── Sample_D_R1.trimmed_fastqc.html
│   │   ├── Sample_D_R1.trimmed_fastqc.zip
│   │   ├── Sample_D_R1.trimmed.fastq.gz
│   │   ├── Sample_D_R2.trimmed_fastqc.html
│   │   ├── Sample_D_R2.trimmed_fastqc.zip
│   │   └── Sample_D_R2.trimmed.fastq.gz
│   ├── Sample_A_R1.fastq.gz -> ../reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> ../reads/Sample_A_R2.fastq.gz
│   ├── Sample_B_R1.fastq.gz -> ../reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> ../reads/Sample_B_R2.fastq.gz
│   ├── Sample_C_R1.fastq.gz -> ../reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> ../reads/Sample_C_R2.fastq.gz
│   ├── Sample_D_R1.fastq.gz -> ../reads/Sample_D_R1.fastq.gz
│   └── Sample_D_R2.fastq.gz -> ../reads/Sample_D_R2.fastq.gz
├── fastqc
│   ├── fastqc.sh
│   ├── multiqc_data
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   └── multiqc_sources.txt
│   ├── multiqc_report.html
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   └── Sample_D_R2_fastqc.zip
├── mapping
│   ├── bwamem.sh
│   ├── multiqc_bwamem_report.html
│   ├── multiqc_data
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc.sh
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.coverage.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   └── Sample_D.stats.txt
├── reads -> /lustre/isaac24/proj/UTK0505/test2/reads
└── ref -> /lustre/isaac24/proj/UTK0505/test2/ref

13 directories, 151 files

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

Read count determines how deep the genome is covered overall while read quality shows how accurately bases are called and sequence fidelity. In our data set Samples A, C and D all had read counts (1,609,300 paired reads give about 20x depth) but Sample B had low coverage (321,860 paired reads give about 4x depth). Regarding read quality Sample A acted as high-quality control data. Sample C had adapter contamination and poly‑G tailing. Sample D had base‑call error rates across reads. Read count is critical for SNP calling because enough depth makes sure both alleles at a locus appear times giving statistical confidence to separate real biological variants from random noise. High read quality is equally important because sequencing errors, such as low Phred scores or synthetic artifacts, like poly‑G runs or uncleaved adapter sequences misalign to the reference genome creating mismatches that variant callers think are true single nucleotide polymorphisms.

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

Filtering represents an inherent trade-off between precision (minimizing false positives) and recall (minimizing false negatives). In the benchmarking results, raw unfiltered callsets for lower-quality or low-coverage samples contained notable false positives: Sample B had 23 FPs due to low coverage depth, Sample C had 2 FPs from adapter/poly-G artifacts, and Sample D had 15 FPs driven by base quality errors. Applying gentle filtering (QUAL < 20 || INFO/DP < 5) completely eliminated false positives in Samples B and C and reduced FPs in Sample D to 1, while incurring only a minimal increase in false negatives (e.g., Sample A FN increased from 125 to 136), resulting in the highest overall F1 score for Sample B (0.9383) and Sample D (0.9848). However, applying stringent filtering (QUAL < 30 || INFO/DP < 10 || INFO/MQ < 40) caused a drastic drop in true positives across all samples (e.g., Sample A FN increased to 228; Sample B FN increased to 653), reducing recall significantly. Filtering is beneficial when the primary objective is high-precision variant discovery (e.g., clinical diagnostics or GWAS follow-up where false positives lead to costly misinterpretations). Conversely, overly stringent filtering is detrimental when maximizing sensitivity is paramount (e.g., population genetics or rare variant discovery in low-coverage sequencing), as strict thresholds discard real biological variants located in low-depth or moderately repetitive regions.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

Downloaded the necessary files for jbrowse:

```
# Executed on local machine terminal to download reference genome, BAM alignments, and VCF callsets
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/ref/sacCer3.fa* .
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/mapping/Sample_A.sorted.bam* .
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/mapping/Sample_B.sorted.bam* .
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/snpcalling_project.raw.vcf.gz* .
scp abhatt18@sphinx.ag.utk.edu:/lustre/isaac24/proj/UTK0505/abhatt18/analyses/snpcalling_project/bcftools/gentle.vcf.gz* .
```
### 1. False Positive #1 (FP) — Low-Coverage Base Call Error
* **Sample:** Sample B (Raw VCF)
* **Location:** `NC_001136.10:139,214` (Ref: `T`, Alt: `A`)
* **Screenshot:**
  <img src="https://github.com/user-attachments/assets/c6c7c537-dc19-40e9-987f-0e12e0ad4c79" width="100%" alt="Sample B False Positive 1" />
* **Explanation:** At coordinate `NC_001136.10:139,214`, raw variant calling identified a candidate heterozygous variant (`T -> A`). In JBrowse, `Sample_A.sorted.bam` displays clean reference coverage, whereas `Sample_B.sorted.bam` shows low local depth with only two overlapping reads supporting the green `A` mismatch. Because Sample B was sequenced at low overall coverage (~4x mean depth), random sequencing errors on two reads represented a large fraction of local depth, triggering a raw false positive call in `snpcalling_project.raw.vcf.gz`. Applying gentle filtering (`QUAL < 20`) successfully eliminated this artifact, as shown by the empty track at this coordinate in `gentle.vcf.gz`.

### 2. False Positive #2 (FP) — Low-Depth Strand Error
* **Sample:** Sample B (Raw VCF)
* **Location:** `NC_001136.10:801,926` (Ref: `T`, Alt: `C`)
* **Screenshot:**
  <img src="https://github.com/user-attachments/assets/d81bc919-8735-4ed5-9897-dbde2d08af95" width="100%" alt="Sample B False Positive 2" />
* **Explanation:** At coordinate `NC_001136.10:801,926`, raw calling flagged a `T -> C` variant situated between two valid biological variants (`801,910` and `801,940`). In `Sample_B.sorted.bam`, only two reads contain the blue `C` mismatch at low local depth. This low-confidence base substitution was called in `snpcalling_project.raw.vcf.gz` due to insufficient depth penalty in raw calling, but was discarded under gentle filtering (`gentle.vcf.gz`), demonstrating how basic quality and depth filters purge false positives in low-coverage alignment regions.

### 3. False Negative #1 (FN) — Stochastic Coverage Dropout
* **Sample:** Sample B (Gentle VCF)
* **Location:** `NC_001133.9:8,027` (Ref: `A`, Alt: `G`, Truth Genotype: `0/1` heterozygous)
* **Screenshot:**
  <img src="https://github.com/user-attachments/assets/b51c311a-1a6e-4c9f-95d1-39f917b3043e" width="100%" alt="Sample B False Negative 1" />
* **Explanation:** At coordinate `NC_001133.9:8,027`, a true heterozygous variant exists in the ground truth set (`Sample_B_gentle_false_negatives.tsv`). Visualizing the alignment tracks in JBrowse reveals that while `Sample_A.sorted.bam` exhibits high coverage with clear read support for the orange `G` alternate allele, `Sample_B.sorted.bam` has a complete coverage dropout ($0\times$ depth) across this entire window. Because Sample B was sequenced with low total read depth (321,860 paired reads), random sampling variation left this locus unsequenced, making variant detection for Sample B impossible.

### 4. False Negative #2 (FN) — Local Depth Drop in High-Coverage Sample
* **Sample:** Sample A (Gentle VCF)
* **Location:** `NC_001133.9:160,949` (Ref: `G`, Alt: `A`, Truth Genotype: `0/1` heterozygous)
* **Screenshot:**
  <img src="https://github.com/user-attachments/assets/1aa325b9-f17c-437a-acbe-51508723072e" width="100%" alt="Sample A False Negative 2" />
* **Explanation:** At coordinate `NC_001133.9:160,949`, a valid biological SNP defined in `truth_snps.vcf` (`Sample_A_gentle_false_negatives.tsv`) was completely missed by the variant caller in both raw and gentle callsets. Inspection of `Sample_A.sorted.bam` in JBrowse reveals that despite Sample A's high average genome coverage (~20x depth), local coverage drops sharply to a single read carrying the green `A` mismatch at `160,949`. Because allele support fell below the threshold required for candidate variant evaluation, `bcftools` failed to make a call, producing a false negative driven by localized depth reduction.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:Claude Opus 5 (High effort): done from claude in my scratch space.

Date generated:2026-09-17

Exact prompt:
The following task is for a different project than I am currently working on right now. Write me a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired end FASTQ and ending at a filtered VCF. PLease save the pipeline as a single md file inside the research_plan directory as 622_snp_calling_pipeline. Do not run the pipeline, give me complete annotations and in language that I prefer. 

> Three things it got right.
The pipeline uses ploidy --1 which is true for haploid organisms which was not used in our case due to the diploid nature of the simulated reads. The pipeline performs joint genotyping that allows higher confidence in the variant called. Third, the documentation of software version and a snakemake workflow makes the whole pipeline reproducible. 

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.
The pipeline uses GATK caller whereas I am now familiar with bcftools and thus the whole variant calling process, filtering matrices, quality assessment steps used is something that I would like to learn further about. 

> How specifically would you assess the results of this pipeline for accuracy?
Assessing the pipeline output versus my own pipeline output and against a ground truth set is one way I would be able to access the pipeline accuracy. I can also randomly select candidate false positives and false negatives, alongside the VCF tracks into JBrowse or IGV to manually inspect read alignments for mapping artifacts, strand bias, or coverage dropouts.

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?
From the labs, I learnt to use evaluation matrices and use ground truth data if available to compare against the AI generated codes. Having basic idea of what each tools requires, what output it produces helps to evaluate if there are additional jargons used in AI codes. 

> What is the value of learning about a computational genomics task before using AI for it — or is there none?
Understanding the basic biology of the organism that we are dealing with and the main tools, their limitations, their main working principles is very important before using AI, because that allows us to decide on data specific toolset, can help validate the AI generated workflows. In certain cases, the computational biology knowledge also helps to simply the task as compared to very complicated workflow suggested by AI. 