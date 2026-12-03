version 1.0

# Purpose: export QC-passed genotypes as per-chromosome GRCh37 VCFs for the TOPMed Imputation Server; all samples kept.
# Inputs: 06a autosomal and 06b chrX PGEN/PVAR/PSAM; GRCh37 reference FASTA and its index.
# Outputs: bgzipped VCF 4.2 files for chromosomes 1-22 and X, their indexes and PLINK logs.

workflow PrepareImputation {
    input {
        File autosome_pgen
        File autosome_pvar
        File autosome_psam
        File chrX_pgen
        File chrX_pvar
        File chrX_psam
        File reference_fasta
        File reference_fasta_index
    }

    call ExportAutosomes {
        input:
            pgen = autosome_pgen, pvar = autosome_pvar, psam = autosome_psam,
            reference_fasta = reference_fasta, reference_fasta_index = reference_fasta_index
    }

    call ExportChrX {
        input:
            pgen = chrX_pgen, pvar = chrX_pvar, psam = chrX_psam,
            reference_fasta = reference_fasta, reference_fasta_index = reference_fasta_index
    }

    output {
        Array[File] autosome_vcfs = ExportAutosomes.vcfs
        Array[File] autosome_vcf_indexes = ExportAutosomes.vcf_indexes
        File chrX_vcf = ExportChrX.vcf
        File chrX_vcf_index = ExportChrX.vcf_index
        Array[File] autosome_plink_logs = ExportAutosomes.plink_logs
        File chrX_plink_log = ExportChrX.plink_log
    }
}

task ExportAutosomes {
    input {
        File pgen
        File pvar
        File psam
        File reference_fasta
        File reference_fasta_index
    }

    command <<<
        set -euo pipefail
        plink2 --version
        bcftools --version

        for chr in $(seq 1 22); do
            ## Step 1. Export one chromosome as VCF 4.2; id-paste=iid keeps the original sample IDs.
            plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
                --chr ${chr} --export vcf-4.2 bgz id-paste=iid \
                --threads 1 --memory 3000 --out plink_export.chr${chr}

            ## Step 2. Keep only the header lines the server needs; drop the array metadata
            ##         inherited from one input VCF.
            bcftools view -h plink_export.chr${chr}.vcf.gz \
                | grep -E '^##fileformat|^##contig|^##FORMAT|^#CHROM' > header.txt
            bcftools reheader -h header.txt -o N5871cohort.chr${chr}.vcf.gz plink_export.chr${chr}.vcf.gz

            ## Step 3. Stop if any REF allele differs from the reference genome, then index.
            bcftools norm --check-ref e --fasta-ref "~{reference_fasta}" \
                --output-type u --output /dev/null N5871cohort.chr${chr}.vcf.gz
            bcftools index --tbi N5871cohort.chr${chr}.vcf.gz
            echo "chr${chr}: $(bcftools index -n N5871cohort.chr${chr}.vcf.gz) variants"
        done
    >>>

    output {
        Array[File] vcfs = [
            "N5871cohort.chr1.vcf.gz", "N5871cohort.chr2.vcf.gz", "N5871cohort.chr3.vcf.gz",
            "N5871cohort.chr4.vcf.gz", "N5871cohort.chr5.vcf.gz", "N5871cohort.chr6.vcf.gz",
            "N5871cohort.chr7.vcf.gz", "N5871cohort.chr8.vcf.gz", "N5871cohort.chr9.vcf.gz",
            "N5871cohort.chr10.vcf.gz", "N5871cohort.chr11.vcf.gz", "N5871cohort.chr12.vcf.gz",
            "N5871cohort.chr13.vcf.gz", "N5871cohort.chr14.vcf.gz", "N5871cohort.chr15.vcf.gz",
            "N5871cohort.chr16.vcf.gz", "N5871cohort.chr17.vcf.gz", "N5871cohort.chr18.vcf.gz",
            "N5871cohort.chr19.vcf.gz", "N5871cohort.chr20.vcf.gz", "N5871cohort.chr21.vcf.gz",
            "N5871cohort.chr22.vcf.gz"
        ]
        Array[File] vcf_indexes = [
            "N5871cohort.chr1.vcf.gz.tbi", "N5871cohort.chr2.vcf.gz.tbi", "N5871cohort.chr3.vcf.gz.tbi",
            "N5871cohort.chr4.vcf.gz.tbi", "N5871cohort.chr5.vcf.gz.tbi", "N5871cohort.chr6.vcf.gz.tbi",
            "N5871cohort.chr7.vcf.gz.tbi", "N5871cohort.chr8.vcf.gz.tbi", "N5871cohort.chr9.vcf.gz.tbi",
            "N5871cohort.chr10.vcf.gz.tbi", "N5871cohort.chr11.vcf.gz.tbi", "N5871cohort.chr12.vcf.gz.tbi",
            "N5871cohort.chr13.vcf.gz.tbi", "N5871cohort.chr14.vcf.gz.tbi", "N5871cohort.chr15.vcf.gz.tbi",
            "N5871cohort.chr16.vcf.gz.tbi", "N5871cohort.chr17.vcf.gz.tbi", "N5871cohort.chr18.vcf.gz.tbi",
            "N5871cohort.chr19.vcf.gz.tbi", "N5871cohort.chr20.vcf.gz.tbi", "N5871cohort.chr21.vcf.gz.tbi",
            "N5871cohort.chr22.vcf.gz.tbi"
        ]
        Array[File] plink_logs = [
            "plink_export.chr1.log", "plink_export.chr2.log", "plink_export.chr3.log", "plink_export.chr4.log",
            "plink_export.chr5.log", "plink_export.chr6.log", "plink_export.chr7.log", "plink_export.chr8.log",
            "plink_export.chr9.log", "plink_export.chr10.log", "plink_export.chr11.log", "plink_export.chr12.log",
            "plink_export.chr13.log", "plink_export.chr14.log", "plink_export.chr15.log", "plink_export.chr16.log",
            "plink_export.chr17.log", "plink_export.chr18.log", "plink_export.chr19.log", "plink_export.chr20.log",
            "plink_export.chr21.log", "plink_export.chr22.log"
        ]
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 30 SSD"
    }
}

task ExportChrX {
    input {
        File pgen
        File pvar
        File psam
        File reference_fasta
        File reference_fasta_index
    }

    command <<<
        set -euo pipefail
        plink2 --version
        bcftools --version

        ## Step 1. Export chrX as VCF 4.2. PAR1/PAR2 are merged back into X automatically,
        ##         and males are written as haploid outside the PAR.
        plink2 --pgen "~{pgen}" --pvar "~{pvar}" --psam "~{psam}" \
            --export vcf-4.2 bgz id-paste=iid \
            --threads 1 --memory 3000 --out plink_export.chrX

        ## Step 2. Keep only the header lines the server needs; drop the array metadata
        ##         inherited from one input VCF.
        bcftools view -h plink_export.chrX.vcf.gz \
            | grep -E '^##fileformat|^##contig|^##FORMAT|^#CHROM' > header.txt
        bcftools reheader -h header.txt -o N5871cohort.chrX.vcf.gz plink_export.chrX.vcf.gz

        ## Step 3. Stop if any REF allele differs from the reference genome, then index.
        bcftools norm --check-ref e --fasta-ref "~{reference_fasta}" \
            --output-type u --output /dev/null N5871cohort.chrX.vcf.gz
        bcftools index --tbi N5871cohort.chrX.vcf.gz
        echo "chrX: $(bcftools index -n N5871cohort.chrX.vcf.gz) variants"
    >>>

    output {
        File vcf = "N5871cohort.chrX.vcf.gz"
        File vcf_index = "N5871cohort.chrX.vcf.gz.tbi"
        File plink_log = "plink_export.chrX.log"
    }

    runtime {
        docker: "ytian820/chip_cad_genotype:1.1.0"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk 30 SSD"
    }
}
