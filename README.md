# Bioinformatic analysis of metagenomes from nursing home manhole wastewater

- scripts/
    - analyze_args.R: R script used to analyze the ARGs-OAP data
        - The following commands were used to run ARGs-OAP: `args_oap stage_one -i input -o output -f fastq.gz -t 8` and `args_oap stage_two -i output -t 8`
    - analyze_virus.R: R script used to analyze the viral detection and metagenomic sequencing read data (supplementary figure 1)
    - ll_bb_wf.sh: Bash script used to run the metagenomic sequencing data analysis workflow
    - wgs_metaphlan_analysis.R: R script used to analyze MetaPhlAn results
