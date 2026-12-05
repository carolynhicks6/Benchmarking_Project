IDS = [line.strip() for line in open("subset_ids.txt")]

rule all:
    input:
        expand("vina/outputs/{id}/{id}_vina_out.pdbqt", id=IDS),
        expand("vina/outputs/{id}/{id}_docking.log", id=IDS)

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
        vina --config {input} --exhaustiveness 32 --out {output.pose} > {output.scores} 
        """