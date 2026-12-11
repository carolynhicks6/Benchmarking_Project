import csv
from pathlib import Path
from spyrmsd import io, rmsd #package used to calculate rmsd

#read in inputs as lists from snakemake 
refs = list(snakemake.input.ref)
docked_files = list(snakemake.input.docked)
output_csv = str(snakemake.output[0])

#list to store pdb id codes
rows = []
max_poses = 0

#iterate through the reference ligands and docked poses at the same time
for ref_path, docked_path in zip(refs, docked_files):
    pdb_id = Path(ref_path).parent.name #get path of parent directory
    try:
        ref = io.loadmol(str(ref_path)) #load the reference ligand
        poses = io.loadallmols(str(docked_path)) #load all docked poses
    #continue if a certain pdb id fails
    #add none to these rows
    except Exception as e: 
        print(f"Warning: failed to load {pdb_id}: {e}")
        rows.append([pdb_id])
        continue

    #list to store calculations
    rmsds = []
    #iterate through all generated poses
    for pose in poses:
        try:
            #compute rmsds
            r = rmsd.rmsdwrapper(
                ref, pose, symmetry=True, center=False, minimize=False, strip=True
            )[0]
            #round to 2 and append to list
            rmsds.append(round(float(r), 2))
        except Exception: #format rows with none if it fails
            rmsds.append(None)

    #keep track of max poses so that each row can be same length 
    max_poses = max(max_poses, len(rmsds))
    rows.append([pdb_id] + rmsds)

#build csv file - pdb_1, pose_1, pose_2...up to max_poses
headers = ["pdb_id"] + [f"pose_{i + 1}" for i in range(max_poses)]
#shorter rows get none
padded_rows = [r + [None] * (max_poses + 1 - len(r)) for r in rows]

#write to output csv file
with open(output_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(headers)
    writer.writerows(padded_rows)