# BIOI 500 Benchmarking Project: Assessing accuracy, memory usage, and runtime of Autodock Vina, rDock, and GNINA for redocking using the PDBind CASF-2016 Dataset
### Code overview
Autodock Vina, rDock, and GNINA are three popular tools for molecular docking. Using snakemake files, my pipeline filters file errors, prepares input files for all three tools utilizing a combination of CLI commands and python scripts, runs docking simulations for AutoDock Vina and rDock, and outputs docked poses for each PDB ID as well as performance metrics from the snakemake benchmark directive. Lastly, root mean square deviation (RMSD) accuracy metrics are calculated for each docked pose using a python script. Due to GPU constraints, a web-based colab script was used to run GNINA separate from the rest of the project workflow. Data was generated using a random subset of PDB IDs and associated files from the PDBind CASF-2016 Dataset, which is commonly used for benchmarking docking tools. 

### Useful Links to Data and Software
CASF: https://www.pdbbind-plus.org.cn/casf \
Snakemake: https://snakemake.readthedocs.io/en/stable/ \
AutoDock: https://autodock-vina.readthedocs.io/en/latest/ \
rDock: https://rdock.sourceforge.net/documentation/ \
gNINA: https://colab.research.google.com/github/MolSSI-Education/iqb-2025/blob/main/04_Cheminfo_crash_course.ipynb \
RDKit: https://rdkit.org \
Meeko: https://meeko.readthedocs.io/en/develop/ \
Obabel: https://open-babel.readthedocs.io/en/latest/Command-line_tools/babel.html \
MDAnalysis: https://www.mdanalysis.org \
spyrmsd: https://spyrmsd.readthedocs.io/en/develop/

### Initial project setup
First, clone the repo into your machine and navigate into the project directory. 
```
git clone https://github.com/carolynhicks6/Benchmarking_Project.git
cd Benchmarking_Project/
```
### Creating conda environment, installing packages, and running code
The conda environment for this project was created using Miniconda3. For directions on installing on Linux, see https://www.anaconda.com/docs/getting-started/miniconda/install/linux-install. 
Check for successful installation using:
```
which conda
```
If this outputs a file path, the installation was successful. 
Once verifying this, create and activate the conda environment. 
```
conda create --name docking_pipeline
conda activate docking_pipeline
```
When the environment is active, the terminal prompt should look like this:
```
(docking_pipeline) user/path_to_directory
```
Next, install the required packages. 
```
conda install -c conda-forge meeko vina rDock obabel mdanalysis pdb2pqr rdkit
pip install spyrmsd
```
First, run the file preparation snakemake using the following command.
```
snakemake -s fie_prep.smk -c 1 --use-conda
```
Next, the vina and rdock snakemake files can be run using the same command with the respective file name.
```
snakemake -s vina.smk -c 1 --use-conda
snakemake -s rdock.smk -c 1 --use-conda
```
To deactivate the conda environment, run the following command:
```
conda deactivate docking_pipeline
```
To run snakemake files again, the output directories must be removed. Each file has cleaning rules to do so. Run the following command replacing <script_name> with the actual file name.
```
snakemake -s <script_name> -c 1 clean
```
NOTE: Each snakemake in this repo runs off of PDB IDs listed in the subset_ids.txt file. This has the total subset used for analysis, but for initial testing and reproduction of code, I'd recommend running only on a small portion of these codes (n=5) by manually editing the file.

### Colab script: GNINA 
The colab script developed to run GNINA on the dataset can be found here: https://colab.research.google.com/drive/1h4TUzSvdzbtBM25J6mjCzUu7nFRLLsYs?usp=sharing
In order to run the code, first connect to T4 GPU runtime by pressing the connect button in the upper right corner and selecting the correct runtime type. 
Before running code, your screen should look like this with a checkmark in the upper right corner and T4 (Python 3) in the lower right corner:
<img width="1339" height="662" alt="Screenshot 2026-12-07 at 9 37 53 PM" src="https://github.com/user-attachments/assets/d6565446-060f-4759-a189-5fc7d9f2bbd8" />
Then, upload the gnina/ directory generated from file_prep.smk into your Google Drive and run each code chunk in order. Make sure to upload subset_ids.txt with the desired PDB IDs to gnina/ in Drive as well. A snakefile will be written to gnina/ and file path conflicts from the gnina_config.txt files will be resolved. Upon running the snakemake, an outputs/ directory will be made within gnina in Google Drive containing docked poses, a scoring log, and benchmark performance metrics.
To complete the gnina portion of analysis, upload the gnina/outputs subdirectory into the original gnina/ folder in your Benchmarking_Project/ workspace. For this portion, I would recommend dowloading outputs/ and uploading to your VS code workspace as drag and is not permitted. Next, run the following command to copy files and calculate RMSD:
```
snakemake -s gnina.smk -c 1 --use-conda
```

### Inputs
The initial input is shown in CASF_subset, with each subdirectory corresponding to a pdb code. The files in each subdirectory correspond to .pdb formats for the protein and binding pocket, .mol2 for the protein, ligand, and geometry optimized ligand, and .sdf for the ligand. These files have to undergo certain fixes and format conversions specific to each tool, and the inputs for each section of analysis are outlined in the snakemake files. 

### Expected outputs
The outputs for Autodock Vina is a .pdbqt file, GNINA is a .sdf file, and rDock is a .sd file. To look at actual scores of the docking runs, AutoDock Vina and GNINA have a separate output .log file which organizes overall affinity (Kcal/mol) and tool scoring into a table. Kcal/mol should be a negative number while the tool scoring should be close to 1. For rDock, the score is written in the .sf file after the coordinates underneath <score>. The number underneath represents the affinity in kJ/mol and should also be negative. 
In addition to docked coordinate files, a benchmark/ directory will contain .tsv files for each docking run. This contains metrics such as runtime and memory usage, which will be used to compare the tools to each other.
Lastly, an RMSD report will be generated in the form of a .csv file. 
 
### Making Figures
Randomized PDB ID subsets were made of n=1, n=6, n=11...n=41 using shuf -n 5 in the command line. These subsets were used to scale runtime and memory across the whole dataset. These metrics, along with RMSD calculations were compiled from the benchmark/ folder into an excel spreadsheet. Graphs for analysis were also created in excel and the file can be found here: https://loyolauniversitychicago-my.sharepoint.com/:x:/g/personal/chicks6_luc_edu/IQDhFmWaQsp2S7Ik7co894JqASdoJEyHdiQJzwqOZC84wyM?e=a2dPC9 

### Visualizing Outputs
Lastly, to visualize outputs, files for docked and reference can be saved to your local environment and then uploaded into a molecular visualization software like PyMOL. Specifically in this experiment, I visualized the PDB IDs with the highest and lowest average RMSD for each tool. 
