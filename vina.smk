IDS = [line.strip() for line in open("subset_ids.txt")]

rule all:
    input:
        expand("vina/outputs/{id}/{id}_vina_out.pdbqt", id=IDS),
        expand("vina/outputs/{id}/{id}_docking.log", id=IDS),
        expand("vina/outputs/{id}/{id}_vina_out.sdf", id=IDS),
        "benchmark/vina/vina_results.csv",
        "benchmark/vina/vina_results2.csv"

#run vina using config file
rule run_vina:
    input:
        "vina/inputs/{id}/{id}_config.txt"
    output:
        pose="vina/outputs/{id}/{id}_vina_out.pdbqt",
        scores="vina/outputs/{id}/{id}_docking.log"
    benchmark:
        "benchmark/vina/{id}.tsv"
    shell:
        """
        mkdir -p vina/outputs/{wildcards.id}/
        vina --config {input} --exhaustiveness 16 --out {output.pose} > {output.scores} 
        """

#convert output file to .sdf for rmsd analysis using meeko
rule pdbqt_to_sdf:
    input:
        "vina/outputs/{id}/{id}_vina_out.pdbqt"
    output:
        "vina/outputs/{id}/{id}_vina_out.sdf"
    shell:
        """
        mk_export.py {input} -s {output}
        """

#calculate rmsd between docked and native ligand using spyrmsd package
#output to .csv file
rule rmsd:
    input:
        ref=expand("CASF_subset/{id}/{id}_ligand.mol2", id=IDS),
        docked=expand("vina/outputs/{id}/{id}_vina_out.sdf", id=IDS)
    output:
        result="benchmark/vina/vina_results.csv"
    conda:
        "docking_pipeline"
    script:
        "scripts/calc_rmsd.py"

rule clean:
    shell:
        """
        rm -r vina/outputs
        rm -r benchmark/vina
        """