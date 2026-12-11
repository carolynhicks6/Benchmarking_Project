IDS = [line.strip() for line in open("subset_ids.txt")]

rule all:
    input:
        expand("vina/inputs/{id}/{id}_protein_H.pdb", id=IDS), 
        expand("vina/inputs/{id}/{id}_protein.pqr", id=IDS),
        expand("vina/inputs/{id}/{id}_protein.pdbqt", id=IDS),
        expand("vina/inputs/{id}/{id}_ligand.pdbqt", id=IDS),
        expand("vina/inputs/{id}/{id}_config.txt", id=IDS),
        expand("rdock/inputs/{id}/{id}_ligand_ref.sdf", id=IDS),
        expand("rdock/inputs/{id}/{id}_protein.prm", id=IDS),
        expand("rdock/inputs/{id}/{id}_protein.as", id=IDS),
        expand("rdock/inputs/{id}/{id}_ligand_fixed.sdf", id=IDS),
        expand("gnina/{id}/{id}_protein_H.pdb", id=IDS),
        expand("gnina/{id}/{id}_ligand_fixed.sdf", id=IDS),
        expand("gnina/{id}/{id}_config.txt", id=IDS)

#remove unwanted water molecules, add heavy atoms and hydrogens where needed to new pdb file
#pqr file contains additional info about atomic radii and atomic charges
rule fix_pdb:
    input:
        "CASF_subset/{id}/{id}_protein.pdb"
    output:
        pdb = "vina/inputs/{id}/{id}_protein_H.pdb",
        pqr = "vina/inputs/{id}/{id}_protein.pqr"
    shell:
        """
        mkdir -p vina/inputs/{wildcards.id}/
        pdb2pqr --pdb-output={output.pdb} --pH=7.4 {input} {output.pqr} --whitespace
        """

#taking output of previous rule and converting to pdbqt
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

#use cleaned ligand from rdock input to generate ligand pdbqt file
#ligand preparation using meeko - specialized for small molecules
rule ligand_pdbqt:
    input:
        "rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    output:
        "vina/inputs/{id}/{id}_ligand.pdbqt"
    shell:
        """
        mk_prepare_ligand.py -i {input} -o {output}
        """

#parse coordinates of crystal ligand from co-crystallized .mol2 using RDkit
#write config file which contains file paths for ligand and receptor, search coordinates, and search box size
rule write_vina_config:
    input:
        mol2 = "CASF_subset/{id}/{id}_ligand.mol2",
        receptor = "vina/inputs/{id}/{id}_protein.pdbqt",
        ligand = "vina/inputs/{id}/{id}_ligand.pdbqt"
    output:
        "vina/inputs/{id}/{id}_config.txt"
    conda:
        "docking_pipeline"
    script:
        "scripts/config.py"

#fix ligand file using rdkit sanitation python script - checks valences, hybridization, and aromaticity, add hydrogens
#kekulize aromatic bonds
rule rebuild_sdf:
    input:
        mol2="CASF_subset/{id}/{id}_ligand.mol2",
        sdf="CASF_subset/{id}/{id}_ligand.sdf"
    output:
        fixed="rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    conda:
        "docking_pipeline"
    script:
        "scripts/clean_ligand.py"

#generate 3d reference ligand for rdock to use in cavity mapping
rule ref_ligand:
    input:
        "CASF_subset/{id}/{id}_ligand.mol2"
    output:
        "rdock/inputs/{id}/{id}_ligand_ref.sdf"
    shell:
        """
        obabel {input} -O {output} --gen3d
        """

#write prm file using command line
#similar to vina config file - includes inputs and parameters to pass to rdock
rule write_prm:
    input:
        receptor="CASF_subset/{id}/{id}_protein.mol2",
        ligand="rdock/inputs/{id}/{id}_ligand_ref.sdf"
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

#organize input files for gnina
#copying files from vina/inputs/ and rdock/inputs/
rule gnina_files:
    input:
        receptor="vina/inputs/{id}/{id}_protein_H.pdb",
        ligand="rdock/inputs/{id}/{id}_ligand_fixed.sdf"
    output:
        r_out="gnina/{id}/{id}_protein_H.pdb",
        l_out="gnina/{id}/{id}_ligand_fixed.sdf"
    shell:
        """
        mkdir -p gnina/{wildcards.id}/
        cp {input.receptor} {output.r_out}
        cp {input.ligand} {output.l_out}
        """

#write gnina config file - very similar to vina config file
#main difference is receptor and ligand input files
#also defines coordinates for docking
rule write_gnina_config:
    input:
        mol2="CASF_subset/{id}/{id}_ligand.mol2",
        receptor="gnina/{id}/{id}_protein_H.pdb",
        ligand="gnina/{id}/{id}_ligand_fixed.sdf"
    output:
        "gnina/{id}/{id}_config.txt"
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