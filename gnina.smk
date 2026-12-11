IDS = [line.strip() for line in open("subset_ids.txt")]

rule all:
    input:
        expand("benchmark/gnina/{id}_performance.tsv", id=IDS), 
        "benchmark/gnina/gnina_results.csv"

#copy output files to mirror benchmark organization of vina and rdock
rule move_files:
    input:
        "gnina/outputs/{id}/{id}_performance.tsv"
    output:
        "benchmark/gnina/{id}_performance.tsv"
    shell:
        """
        mkdir -p benchmark/gnina/
        cp {input} {output}
        """

#calculate rmsd of gnina poses using spyrmsd script
rule rmsd:
    input:
        ref=expand("CASF_subset/{id}/{id}_ligand.mol2", id=IDS),
        docked=expand("gnina/outputs/{id}/{id}_gnina_out.sdf", id=IDS)
    output:
        "benchmark/gnina/gnina_results.csv"
    conda:
        "docking_pipeline"
    script:
        "scripts/calc_rmsd.py"

rule clean:
    shell:
        """
        rm benchmark/gnina/gnina_results.csv
        """