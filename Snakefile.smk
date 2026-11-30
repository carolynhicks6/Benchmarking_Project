import os

IDS = [line.strip() for line in open("subset_ids.txt")]

VALID_IDS = [
    pdb_id for pdb_id in IDS
    if os.path.exists(f"vina/inputs/{pdb_id}/{pdb_id}_proteinH.pdb")
]

rule all:
    input:
        expand("vina/inputs/{id}/{id}_proteinH.pdb", id=IDS), 
        expand("vina/inputs/{id}/{id}_protein.pqr", id=IDS),
        expand("vina/inputs/{id}/{id}_protein.pdbqt", id=IDS),
        expand("vina/inputs/{id}/{id}_ligand.pdbqt", id=IDS),
        expand("vina/inputs/{id}/{id}_config.txt", id=IDS),
        expand("vina/outputs/{id}_vina_out.pdbqt", id=IDS), 
        expand("rdock/inputs/{id}/{id}_protein.prm", id=IDS),
        expand("rdock/inputs/{id}/{id}_protein.as", id=IDS),
        expand("rdock/inputs/{id}/{id}_ligand_fixed.sdf", id=IDS),
        expand("rdock/outputs/{id}_rdock_out.sd", id=IDS),
        expand("gnina/inputs/{id}/{id}_proteinH.pdb", id=VALID_IDS),
        expand("gnina/inputs/{id}/{id}_ligand_fixed.sdf", id=VALID_IDS),
        expand("gnina/inputs/{id}/{id}_config.txt", id=VALID_IDS)

#remove unwanted water molecules, add heavy atoms and hydrogens where needed to new pdb file
#pqr file contains additional info about atomic radii and atomic charges
rule fix_pdb:
    input:
        "sample_data/{id}/{id}_protein.pdb"
    output:
        pdb = "vina/inputs/{id}/{id}_proteinH.pdb",
        pqr = "vina/inputs/{id}/{id}_protein.pqr"
    shell:
        """
        mkdir -p vina/inputs/{wildcards.id}/
        pdb2pqr --pdb-output={output.pdb} --pH=7.4 {input} {output.pqr} --whitespace
        """

#output of previous rule to pdbqt
# -xr preserve residues and treat as rigid
# -r retain hydrogens
rule protein_pdbqt:
    input:
        "vina/inputs/{id}/{id}_protein.pqr"
    output:
        "vina/inputs/{id}/{id}_protein.pdbqt"
    shell:
        """
        obabel {input} -O {output} -xr -r
        """

#ligand preparation using meeko - specialized for small molecules
rule ligand_pdbqt:
    input:
        "sample_data/{id}/{id}_ligand_opt.mol2"
    output:
        "vina/inputs/{id}/{id}_ligand.pdbqt"
    shell:
        """
        mk_prepare_ligand.py -i {input} -o {output}
        """

#parse coordinates of crystal ligand from optimized mol2 and write config.txt
#run with --use-conda
rule config:
    input:
        mol2 = "sample_data/{id}/{id}_ligand_opt.mol2",
        receptor = "vina/inputs/{id}/{id}_protein.pdbqt",
        ligand = "vina/inputs/{id}/{id}_ligand.pdbqt"
    output:
        "vina/inputs/{id}/{id}_config.txt"
    conda:
        "docking_pipeline"
    script:
        "scripts/config.py"

#run vina using config file
rule run_vina:
    input:
        "vina/inputs/{id}/{id}_config.txt"
    output:
        "vina/outputs/{id}_vina_out.pdbqt"
    shell:
        """
        mkdir -p vina/outputs/
        vina --config {input} --out {output}
        """

#fix ligand file using rdkit sanitation python script - checks valences, hybridization, and aromaticity 
#add hydrogens
#kekulize aromatic bonds
rule rebuild_sdf:
    input:
        mol2="sample_data/{id}/{id}_ligand.mol2",
        sdf="sample_data/{id}/{id}_ligand.sdf"
    output:
        fixed="rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    conda:
        "docking_pipeline"
    script:
        "scripts/clean_ligand.py"

#write prm file using command line
#similar to vina config file - includes inputs and parameters to pass to rdock
rule write_prm:
    input:
        receptor="sample_data/{id}/{id}_protein.mol2",
        ligand="rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    output:
        "rdock/inputs/{id}/{id}_protein.prm"
    shell:
        """
        cat << 'EOF' > {output} 
RBT_PARAMETER_FILE_V1.00
TITLE {wildcards.id}

RECEPTOR_FILE {input.receptor}
RECEPTOR_FLEX 3.0

SECTION MAPPER
    SITE_MAPPER RbtLigandSiteMapper
    REF_MOL {input.ligand}
    RADIUS 6.0
    SMALL_SPHERE 1.0
    MIN_VOLUME 100
    MAX_CAVITIES 1
    VOL_INCR 0.0
    GRIDSTEP 0.5
END_SECTION

SECTION CAVITY
    SCORING_FUNCTION RbtCavityGridSF
    WEIGHT 1.0
END_SECTION
EOF
        """

#cavity mapping is the process that rdock uses to define the docking site
#RbtLigandSiteMapper is method defined in .prm
#this defines docking site in receptor relative to reference ligand
rule cavity_mapping:
    input:
        "rdock/inputs/{id}/{id}_protein.prm"
    output:
        "rdock/inputs/{id}/{id}_protein.as"
    shell:
        """
        rbcavity -r {input} -W
        """

#command to run rdock given ligand and system definition file
#rbdock will look at cavity definition file with same prefix as .prm file
rule run_rdock:
    input:
        ligand="rdock/inputs/{id}/{id}_ligand_fixed.sdf",
        receptor="rdock/inputs/{id}/{id}_protein.prm"
    output:
        docked="rdock/outputs/{id}_rdock_out.sd"
    shell:
        """
        mkdir -p rdock/outputs/
        OUT_PREFIX="{output.docked}"
        rbdock -i {input.ligand} -o rdock/outputs/{wildcards.id}_rdock_out -r {input.receptor} -p dock.prm
        """

#organize input files for gnina
#copying files from vina/inputs/ and rdock/inputs/
rule gnina_files:
    input:
        receptor="vina/inputs/{id}/{id}_proteinH.pdb",
        ligand="rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    output:
        r_out="gnina/inputs/{id}/{id}_proteinH.pdb",
        l_out="gnina/inputs/{id}/{id}_ligand_fixed.sdf"
    shell:
        """
        mkdir -p gnina/inputs/{wildcards.id}/
        cp {input.receptor} {output.r_out}
        cp {input.ligand} {output.l_out}
        """

#write gnina config file - very similar to vina config file
#main difference is receptor and ligand input files
#also defines coordinates for docking
rule write_gnina_config:
    input:
        mol2="sample_data/{id}/{id}_ligand_opt.mol2",
        receptor="gnina/inputs/{id}/{id}_proteinH.pdb",
        ligand="gnina/inputs/{id}/{id}_ligand_fixed.sdf"
    output:
        "gnina/inputs/{id}/{id}_config.txt"
    conda:
        "docking_pipeline"
    script:
        "scripts/config.py"

rule clean:
    shell:
        """
        rm -r vina/
        rm -r rdock/
        rm -r gnina/
        """