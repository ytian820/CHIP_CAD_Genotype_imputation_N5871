version 1.0

# Purpose: GRCh37 chrX variant QC; statistics exclude 05f samples, output retains all input samples.
# Inputs: 03 chrX VCF, 05f exclusion list, reviewed 05e table (#FID, IID, SNPSEX), 05c ancestry assignments.
# Outputs: filtered PGEN/PVAR/PSAM with sex and PLINK logs.
# Filters: biallelic A/C/G/T SNPs; geno <= 0.02 and minor allele count >= 2 (all ancestries);
# two-sided HWE 1e-6 midp (EUR-predicted samples).
# Split PAR before clearing invalid haploid calls.

workflow ChrXVariantQC {
    input {
        File chrX_vcf
        File sample_qc_out
        File sex_labels
        File ancestry_assignments
    }

    call FilterChrXVariants {
        input: chrX_vcf = chrX_vcf,
               sample_qc_out = sample_qc_out, sex_labels = sex_labels,
               ancestry_assignments = ancestry_assignments
    }

    output {
        File filtered_pgen = FilterChrXVariants.filtered_pgen
        File filtered_pvar = FilterChrXVariants.filtered_pvar
        File filtered_psam = FilterChrXVariants.filtered_psam
        Array[File] plink_logs = FilterChrXVariants.plink_logs
    }
}

task FilterChrXVariants {
    input {
        File chrX_vcf
        File sample_qc_out
        File sex_labels
        File ancestry_assignments
    }

    command <<<
        set -euo pipefail

        echo "GRCh37 chrX QC; statistics exclude 05f samples; output retains all input samples"
        echo "Biallelic A/C/G/T; geno 0.02; MAC 2; HWE 1e-6 midp in EUR-predicted samples"

        ## Step 1. Prepare reviewed sex codes for all samples.
        Rscript - <<'RS'
        library(tidyverse)

        sex <- read_tsv("~{sex_labels}", col_types = cols(.default = col_character())) %>%
            dplyr::select(`#FID`, IID, SEX = SNPSEX)
        stopifnot(all(sex$SEX %in% c("1", "2")), !anyDuplicated(sex[c("#FID", "IID")]))
        write_tsv(sex, "sex.update")
        RS

        ## Step 2. Update sex, split PAR and clear invalid haploid calls.
        plink2 --vcf "~{chrX_vcf}" --double-id --vcf-half-call missing \
            --update-sex sex.update --split-par b37 \
            --snps-only just-acgt --min-alleles 2 --max-alleles 2 \
            --make-pgen --threads 1 --memory 3000 --out imported

        plink2 --pfile imported \
            --set-invalid-haploid-missing --make-pgen \
            --threads 1 --memory 3000 --out prepared

        ## Step 3. List EUR-predicted samples for the HWE test.
        # ancestry_assignments columns: #FID  IID  predicted_group  ...
        awk -F '\t' 'NR == 1 || $3 == "EUR" { print $1 "\t" $2 }' "~{ancestry_assignments}" > eur_samples.tsv

        ## Step 4. Missingness and minor allele count on all samples outside the 05f list.
        plink2 --pfile prepared --remove "~{sample_qc_out}" \
            --geno 0.02 --mac 2 \
            --write-snplist --threads 1 --memory 3000 --out N5871cohort.chrX.geno_mac

        ## Step 5. Two-sided HWE on EUR-predicted samples outside the 05f list.
        plink2 --pfile prepared --keep eur_samples.tsv --remove "~{sample_qc_out}" \
            --extract N5871cohort.chrX.geno_mac.snplist --hwe 1e-6 0 midp \
            --write-snplist --threads 1 --memory 3000 --out N5871cohort.chrX.hwe

        ## Step 6. Extract passing variants while retaining all samples.
        plink2 --pfile prepared --extract N5871cohort.chrX.hwe.snplist \
            --make-pgen --threads 1 --memory 3000 --out N5871cohort.chrX.qc
    >>>

    output {
        File filtered_pgen = "N5871cohort.chrX.qc.pgen"
        File filtered_pvar = "N5871cohort.chrX.qc.pvar"
        File filtered_psam = "N5871cohort.chrX.qc.psam"
        Array[File] plink_logs = ["imported.log", "prepared.log", "N5871cohort.chrX.geno_mac.log",
                                  "N5871cohort.chrX.hwe.log", "N5871cohort.chrX.qc.log"]
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 20 SSD"
    }
}
