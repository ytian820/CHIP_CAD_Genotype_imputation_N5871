version 1.0

# Report sample missingness and KING-robust kinship; no phenotype.
# Input: autosomal PGEN/PVAR/PSAM from 04, one cohort/sample_set.
# Outputs: SMISS, FID/IID list with F_MISS > 0.02, KING table of pairs with kinship >= 0.0884,
# suggested related-sample exclusion list, PLINK logs.
# Call rate = 1 - F_MISS; the high-missingness and related-sample lists do not remove samples.
# Related-sample list: PLINK2 greedily excludes samples to resolve pairs with kinship > 0.0884.
# It aims to retain a large unrelated set, without guaranteeing the largest possible set.
# For HWE and unrelated-sample analyses, not for imputation upload.
# Retain all samples and variants; no new PGEN dataset or MAF/HWE/LD filtering.

# Part 1. Workflow interface
workflow SampleCallRateAndKing {
    input {
        File pgen
        File pvar
        File psam
    }

    call ReportSampleQcAndKing {
        input: pgen = pgen, pvar = pvar, psam = psam
    }

    output {
        File sample_missingness = ReportSampleQcAndKing.sample_missingness
        File sample_qc_out_missing = ReportSampleQcAndKing.sample_qc_out_missing
        File related_pairs = ReportSampleQcAndKing.related_pairs
        File related_samples_out = ReportSampleQcAndKing.related_samples_out
        Array[File] plink_logs = ReportSampleQcAndKing.plink_logs
    }
}

# Part 2. Sample missingness and relatedness reports
task ReportSampleQcAndKing {
    input {
        File pgen
        File pvar
        File psam
    }

    command <<<
        set -euo pipefail
        echo "Flag sample missingness > 0.02; report KING-robust; retain all samples and variants"
        plink2 --version

        ## Step 1. Report missingness for every input sample.
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --missing sample-only \
            --threads 4 --memory 3000 \
            --out N5871cohort.autosomes.sample_qc

        ## Step 2. List samples with missingness > 2% without removing them.
        # .smiss columns: #FID  IID  MISSING_CT  OBS_CT  F_MISS
        awk -F '\t' 'BEGIN { OFS = "\t" }
            NR == 1 {
                if ($1 != "#FID" || $2 != "IID" || $5 != "F_MISS") {
                    print "ERROR: unexpected .smiss header" > "/dev/stderr"
                    exit 1
                }
                print "#FID", "IID"
                next
            }
            $5 > 0.02 { print $1, $2 }
        ' N5871cohort.autosomes.sample_qc.smiss > 05a_sample_qc_out_missing.tsv

        ## Step 3. List the pairs with KING-robust kinship >= 0.0884 (2nd degree or closer).
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --make-king-table --king-table-filter 0.0884 \
            --threads 4 --memory 3000 \
            --out N5871cohort.autosomes.related_pairs

        ## Step 4. Suggest one sample to exclude per related pair, without removing anyone.
        # Writes .king.cutoff.in.id (unrelated set) and .king.cutoff.out.id (excluded samples).
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --king-cutoff 0.0884 \
            --threads 4 --memory 3000 \
            --out N5871cohort.autosomes.related

        echo "Sample QC reports: complete"
    >>>

    output {
        File sample_missingness = "N5871cohort.autosomes.sample_qc.smiss"
        File sample_qc_out_missing = "05a_sample_qc_out_missing.tsv"
        File related_pairs = "N5871cohort.autosomes.related_pairs.kin0"
        File related_samples_out = "N5871cohort.autosomes.related.king.cutoff.out.id"
        Array[File] plink_logs = [
            "N5871cohort.autosomes.sample_qc.log",
            "N5871cohort.autosomes.related_pairs.log",
            "N5871cohort.autosomes.related.log"
        ]
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 4
        memory: "4 GB"
        disks: "local-disk 50 SSD"
    }
}
