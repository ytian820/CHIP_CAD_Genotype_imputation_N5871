version 1.0

# Purpose: combine reviewed sample exclusion lists; no phenotype or genotype processing.
# Inputs: 05a missingness, 05d heterozygosity and manually reviewed 05e sex discrepancies.
# Output: unique #FID/IID pairs for PLINK --remove.
# Rule: union of all three lists, deduplicated by the exact (#FID, IID) pair.

workflow CombineQcSamples {
    input {
        File sample_qc_out_missing
        File sample_qc_out_het
        File sample_qc_out_sexdiscrepancy
    }

    call CombineLists {
        input:
            sample_qc_out_missing = sample_qc_out_missing,
            sample_qc_out_het = sample_qc_out_het,
            sample_qc_out_sexdiscrepancy = sample_qc_out_sexdiscrepancy
    }

    output {
        File sample_qc_out = CombineLists.sample_qc_out
    }
}

task CombineLists {
    input {
        File sample_qc_out_missing
        File sample_qc_out_het
        File sample_qc_out_sexdiscrepancy
    }

    command <<<
        set -euo pipefail
        Rscript - <<'RS'
        library(tidyverse)

        missing <- read_tsv("~{sample_qc_out_missing}", col_types = cols(.default = col_character()))
        het <- read_tsv("~{sample_qc_out_het}", col_types = cols(.default = col_character()))
        sex <- read_tsv("~{sample_qc_out_sexdiscrepancy}", col_types = cols(.default = col_character()))

        combined <- bind_rows(missing, het, sex) %>%
            dplyr::select(`#FID`, IID) %>%
            distinct()
        write_tsv(combined, "combined_sample_qc_out.tsv")
        cat("Samples per list:", nrow(missing), nrow(het), nrow(sex), " Union:", nrow(combined), "\n")
        RS
    >>>

    output {
        File sample_qc_out = "combined_sample_qc_out.tsv"
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "1 GB"
        disks: "local-disk 10 SSD"
    }
}
