IDS = [line.strip() for line in open("subset_ids.txt")]

rule all: 
    input:
        expand("rdock/outputs/{id}_rdock_out.sd", id=IDS),
        "benchmark/rdock/rdock_results.csv"

#command to run rdock given ligand and system definition file
#rbdock will look at cavity definition file with same prefix as .prm file
rule run_rdock:
    input:
        ligand="rdock/inputs/{id}/{id}_ligand_fixed.sdf",
        receptor="rdock/inputs/{id}/{id}_protein.prm"
    output:
        docked="rdock/outputs/{id}_rdock_out.sd"
    benchmark:
        "benchmark/rdock/{id}_performance.tsv"
    shell:
        """
        mkdir -p rdock/outputs/
        OUT_PREFIX="{output.docked}"
        rbdock -i {input.ligand} -o rdock/outputs/{wildcards.id}_rdock_out -r {input.receptor} -p dock.prm -n 32
        """

#calculate rmsd for rdock using spyrmsd
rule rdock_rmsd:
    input:
        ref=expand("rdock/inputs/{id}/{id}_ligand_ref.sdf", id=IDS),
        docked=expand("rdock/outputs/{id}_rdock_out.sd", id=IDS)
    output:
        result="benchmark/rdock/rdock_results.csv"
    conda:
        "docking_pipeline"
    script:
        "scripts/calc_rmsd.py"

rule clean:
    shell:
        """
        rm -r rdock/outputs
        rm -r benchmark/rdock
        """
