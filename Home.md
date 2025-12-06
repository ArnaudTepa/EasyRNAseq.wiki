Welcome to the EasyRNAseq wiki!


## 🚀 Pipeline for RNA‑seq & Polymorphism Analysis

Below is a step‑by‑step command‑line workflow with inline comments (`#`).  
**Prerequisites**: Activate your conda env (e.g., `conda activate agam_resist_env`) and verify all tools are on PATH.

---

## Pipeline for RNAseq Analysis

---

## 1. Quality Checking
### Note: It is advised to change the name of each raw data at the beginning

```bash
path/to/./fastqc.sh path/to/input_dir path/to/output_dir
```

---

## 2. Mapping using HISAT2 (if everything is ok with quality)

```bash
path/to/./mapping_hisat2.sh path/to/hisat2_index path/to/read_dir path/to/output_dir
```

---

## 3. Generate the Count using featureCounts and Curate It

```bash
featureCounts -T 40 -p -M -O -t CDS -g gene_id -a path/to/reference/annotation.gff -o path/to/output_dir/$output_name.txt --countReadPairs path/to/sorted/bam/*.sorted.bam

cat path/to/output_dir/$output_name.txt | tail -n+2 | cut -f1,6- | perl -ne '$_=~s/\.\.\/alignment\///g; print $_' > path/to/output_dir/$output_name.parsed.txt
```

---

## 4. Run DESeq2 R Script and Prepare Output
### Notes:
- Check all parameters before running
- Prepare all required input files like in the attached model

```bash
Rscript Script_DESEQ2.R
```

### Inspect the output manually and select candidate genes

```bash
Rscript Script_volcano_venn_plot.R
```

---

## 5. Merge BAM Files

```bash
path/to/./Merged_bam.sh path/to/bam_files
```

---

## 6. Generate mpileup, sync, and VCF Files

```bash
path/to/./Variant_call.sh path/to/popoolation2_1201/mpileup2sync.pl path/to/reference.fasta path/to/reference.fasta.fai BAM_DIR WORK_DIR VARSCAN_PATH
```

---

## 7. Fisher Exact Test

```bash
path/to/./fisher.sh path/to/sync_file path/to/popoolation2_1201/fisher-test.pl OUTPUT_DIR path/to/sample.txt
```

---

## 8. Annotation and Filtering using SnpEff

### Rename Samples from VCF

```bash
path/to/./rename_vcf.sh path/to/merged.vcf path/to/sample.txt path/to/VCF_with_new_name.vcf
```

### Annotate VCF File with SnpEff

```bash
cat path/to/VCF_with_new_name.vcf \
  | java -Xmx2000g -jar path/to/snpEff/snpEff.jar \
    -c path/to/snpEff/snpEff.config \
    -csvStats path/to/VCF_with_new_name.csv \
    -stats path/to/VCF_with_new_name.html \
    -chr 'list of chrom of interest' \
    -v Ref_Name \
  > path/to/VCF_with_new_name.ann.vcf
```

### Extract TSV File Containing All Frequencies

```bash
cat path/to/VCF_with_new_name.ann.vcf \
  | path/to/snpEff/scripts/vcfEffOnePerLine.pl \
  | java -jar path/to/snpEff/SnpSift.jar extractFields -e "NA" - CHROM POS REF ALT \
    "ANN[*].EFFECT" "ANN[*].IMPACT" "ANN[*].HGVS_C" "ANN[*].HGVS_P" "ANN[*].GENE" "ANN[*].GENEID" \
    "GEN[*].FREQ" \
    > path/to/VCF_with_new_name.ann.tsv
```

---

## 9. PCA and Clustering Analysis

### Filtering of Transcripts using BED File

```bash
bgzip -c path/to/VCF_with_new_name.vcf > path/to/VCF_with_new_name.vcf.gz
bcftools index -t path/to/VCF_with_new_name.vcf.gz

bcftools view -R path/to/selected_candidates.bed path/to/VCF_with_new_name.vcf.gz -O v -o path/to/VCF_with_new_name_transcript.vcf
```

### Plink Pipeline

#### Define Input VCF
```bash
VCF=path/to/VCF_with_new_name_transcript.vcf
```

#### Step 1: Apply Basic QC Filters (Missingness)
```bash
path/to/plink \
  --vcf $VCF \
  --double-id \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --make-bed \
  --out out_prefix_nofilter
```

#### Step 2: LD Pruning
```bash
path/to/plink \
  --bfile out_prefix_nofilter \
  --indep-pairwise 50 10 0.1 \
  --out out_prefix_prune \
  --allow-extra-chr
```

#### Step 3: Extract Pruned SNPs and Run PCA
```bash
path/to/plink \
  --bfile out_prefix_nofilter \
  --extract out_prefix_prune.prune.in \
  --pca 20 \
  --out out_prefix_PCA \
  --allow-extra-chr
```

#### Step 4: Distance Matrix
```bash
path/to/plink \
  --bfile out_prefix_nofilter \
  --extract out_prefix_prune.prune.in \
  --distance square \
  --const-fid \
  --out out_prefix_distance \
  --allow-extra-chr
```

#### Step 5: Run R Population Structure Script
```bash
Rscript Script_volcano_venn_plot.R
```

---

## 10. Compute Diversity Metrics for Candidate Genes

### Ensure a Clean Sync File

#### Sort by Chromosome and Position
```bash
sort -k1,1 -k2,2n path/to/sync_file > path/to/sync_file_sorted
```

#### Remove Duplicates
```bash
awk '!seen[$1,$2]++' path/to/sync_file_sorted > path/to/sync_file_sorted_clean
```

#### Run FST Script
```bash
path/to/./fst_grenedalf_sync.sh sync_file output_dir pool_size threads prefix grenedalf_path bed_file file_suffix sample_file
```

#### Run Diversity Script
```bash
path/to/./diversity_grenedalf_sync.sh sync_file output_dir pool_size threads prefix grenedalf_path bed_file file_suffix sample_file
```

---

## 11. Visualize FST, Nucleotide Diversity, Tajima’s D, and Heatmap of SNPs

```bash
Rscript visual_TWAS.R
```
```

