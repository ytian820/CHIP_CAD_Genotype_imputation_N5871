version 1.0

# Purpose: autosomal variant QC before TOPMed imputation; QC statistics exclude the 05f sample list, output keeps all samples.
# Inputs: 04 PGEN/PVAR/PSAM, 05f sample list, 05c ancestry assignments. Outputs: filtered PGEN/PVAR/PSAM and PLINK logs.
# Filters: geno <= 0.02 and minor allele count >= 2 (all ancestries); two-sided HWE 1e-6 midp (EUR-predicted samples).

workflow AutosomalVariantQC {
    input {
        File pgen
        File pvar
        File psam
        File sample_qc_out
        File ancestry_assignments
    }

    call FilterAutosomalVariants {
        input:
            pgen = pgen, pvar = pvar, psam = psam,
            sample_qc_out = sample_qc_out, ancestry_assignments = ancestry_assignments
    }

    output {
        File filtered_pgen = FilterAutosomalVariants.filtered_pgen
        File filtered_pvar = FilterAutosomalVariants.filtered_pvar
        File filtered_psam = FilterAutosomalVariants.filtered_psam
        Array[File] plink_logs = FilterAutosomalVariants.plink_logs
    }
}

task FilterAutosomalVariants {
    input {
        File pgen
        File pvar
        File psam
        File sample_qc_out
        File ancestry_assignments
    }

    command <<<
        set -euo pipefail

        echo "GRCh37 autosomal QC; statistics exclude the reviewed 05f list; output keeps all samples"
        echo "Biallelic A/C/G/T; geno 0.02; MAC 2; HWE 1e-6 midp in EUR-predicted samples"

        ## Step 1. List EUR-predicted samples for the HWE test.
        # ancestry_assignments columns: #FID  IID  predicted_group  ...
        awk -F '\t' 'NR == 1 || $3 == "EUR" { print $1 "\t" $2 }' "~{ancestry_assignments}" > eur_samples.tsv

        ## Step 2. Missingness and minor allele count on all samples outside the 05f list.
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --remove "~{sample_qc_out}" --autosome --snps-only just-acgt \
            --min-alleles 2 --max-alleles 2 \
            --geno 0.02 --mac 2 \
            --write-snplist --threads 1 --memory 3000 --out N5871cohort.autosomes.geno_mac

        ## Step 3. Two-sided HWE on EUR-predicted samples outside the 05f list.
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --keep eur_samples.tsv --remove "~{sample_qc_out}" \
            --extract N5871cohort.autosomes.geno_mac.snplist --hwe 1e-6 0 midp \
            --write-snplist --threads 1 --memory 3000 --out N5871cohort.autosomes.hwe

        ## Step 4. Keep the passing variants in all samples.
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --extract N5871cohort.autosomes.hwe.snplist \
            --make-pgen --threads 1 --memory 3000 --out N5871cohort.autosomes.qc
    >>>

    output {
        File filtered_pgen = "N5871cohort.autosomes.qc.pgen"
        File filtered_pvar = "N5871cohort.autosomes.qc.pvar"
        File filtered_psam = "N5871cohort.autosomes.qc.psam"
        Array[File] plink_logs = ["N5871cohort.autosomes.geno_mac.log", "N5871cohort.autosomes.hwe.log", "N5871cohort.autosomes.qc.log"]
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 20 SSD"
    }
}
